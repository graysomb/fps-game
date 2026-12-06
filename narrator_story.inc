/* The queue owns copies of the caption segments. One worker renders the
 * next segment while the game thread plays and captions the current one. */
typedef struct { StoryCue cue; int level; char text[513]; } StoryPart;
typedef size_t (*StoryRender)(const char *,const char *,const char *,uint8_t,float *,size_t);
static struct {
    StoryPart queue[128],current,next;
    unsigned head,count;
    Sound sound;
    double until;
    pthread_t thread;
    atomic_bool done;
    bool preparing,threaded,discard,preview;
    double pausedAt;
    float *pcm;
    size_t frames;
    bool openingBannerPending;
    bool bossSpoke;
    float bossDelay;
    int bossIndex;
} story;

static bool narration_playing(void) {
    if(story.sound.frameCount && sfxEnabled && IsSoundPlaying(story.sound))return true;
    for(int i=0;i<NARRATOR_COUNT;i++) {
        Sound sound=narrator.clips[i].sound;
        if(sound.frameCount && IsSoundPlaying(sound))return true;
    }
    return false;
}

static bool story_enabled(void) {
    return gameMode==GAME_MODE_FIREFIGHT && !firefightPractice && !enemyLab;
}

static bool story_busy(void) {
    return story.count || (story.preparing && !story.discard) || story.until>0;
}

static void story_stop_sound(void) {
    if(story.sound.frameCount){StopSound(story.sound);UnloadSound(story.sound);}
    story.sound=(Sound){0};
    story.until=0;
}

static void story_reset(void) {
    story_stop_sound();
    story.head=story.count=0;
    story.preview=false;story.pausedAt=0;
    story.discard=story.preparing;
    story.openingBannerPending=false;
    storyOpeningWave=0;
    storyIntroPending=false;
    story.bossSpoke=false;
    story.bossDelay=8;
    story.bossIndex=0;
}

static void story_join(void) {
    if(story.threaded)pthread_join(story.thread,NULL);
    story.threaded=false;
}

static void story_shutdown(void) {
    story_reset();
    story_join();
    free(story.pcm);
    story.pcm=NULL;
    story.preparing=false;
}

static void *story_worker(void *unused) {
    (void)unused;
#ifdef _WIN32
    HMODULE lib=LoadLibraryA(narrator.library);
    StoryRender render=lib?(StoryRender)GetProcAddress(lib,"fps_narrator_render_story"):NULL;
#else
    void *lib=dlopen(narrator.library,RTLD_NOW|RTLD_LOCAL);
    StoryRender render=lib?(StoryRender)dlsym(lib,"fps_narrator_render_story"):NULL;
#endif
    const size_t capacity=18*48000;
    if(render && (story.pcm=malloc(capacity*sizeof(float))))
        story.frames=render(narrator.directory,storyKeys[story.next.cue],story.next.text,
                            story.next.level,story.pcm,capacity);
#ifdef _WIN32
    if(lib)FreeLibrary(lib);
#else
    if(lib)dlclose(lib);
#endif
    atomic_store(&story.done,true);
    return NULL;
}

static bool story_ambient(StoryCue cue) {
    return cue>=STORY_shift && cue<=STORY_lagrangian;
}

static void story_skip_summary(void) {
    if(story.until && story.current.cue==STORY_summary)story_stop_sound();
    if(story.preparing && story.next.cue==STORY_summary)story.discard=true;
    unsigned kept=0;
    for(unsigned i=0;i<story.count;i++) {
        StoryPart *part=&story.queue[(story.head+i)%128];
        if(part->cue==STORY_summary)continue;
        if(kept!=i)story.queue[(story.head+kept)%128]=*part;
        kept++;
    }
    story.count=kept;
}

static bool ff_skip_pressed(void) {
    int seats=netTransport.role==NET_ROLE_OFFLINE?firefightHumans:netLocalPlayerCount;
    for(int seat=0;seat<seats;seat++)
        if(ct_pressed(seat,CT_READY))return true;
    return false;
}

static const char *ff_skip_hint(int actor,const char *what) {
    return TextFormat("Press %s to skip %s",ct_hint(actor,CT_READY),what);
}

static bool story_golem_cue(StoryCue cue) { return story_ambient(cue) || cue==STORY_rise; }

static void story_queue(StoryCue cue,int level) {
    if(cue==STORY_summary && !story.preview) {
        story.openingBannerPending=true;
        firefightWaveBannerTimer=0;
    }
    if(cue==STORY_rise) {
        // A recovery interrupts ambient speech. Keep any preceding supervisor dialogue.
        if(story.until && story_ambient(story.current.cue))story_stop_sound();
        if(story.preparing && story_ambient(story.next.cue))story.discard=true;
        while(story.count && story_ambient(story.queue[(story.head+story.count-1)%128].cue))story.count--;
    }
    const char *start=storyCatalog[cue];
    while(*start) {
        const char *separator=strchr(start,'|');
        size_t length=separator?(size_t)(separator-start):strlen(start);
        if(length) {
            if(story.count==128){TraceLog(LOG_WARNING,"Story dialogue queue full");return;}
            StoryPart *part=&story.queue[(story.head+story.count++)%128];
            part->cue=cue;part->level=level;
            memcpy(part->text,start,length);
            part->text[length]=0;
        }
        if(!separator)break;
        start=separator+1;
    }
}

static void story_emit(StoryCue cue,int level) {
    if(!story_enabled() || netTransport.role==NET_ROLE_CLIENT)return;
    story_queue(cue,level);
    clarity_net_event((ClarityEffect){.id=clarityNextId++,.kind=CLARITY_STORY,.type=cue*3+level,.attacker=-1});
}

static void story_round_start(int wave,int round) {
    static const StoryCue opening[][3]={
        {STORY_beyond,STORY_both,STORY_nothing},{STORY_control,STORY_fair_play,STORY_specificity},
        {STORY_shape,STORY_destruction,STORY_symbols},{STORY_being,STORY_contradiction,STORY_illumine},
        {STORY_free_will,STORY_particles,STORY_shadow}
    };
    if(wave<1 || wave>11 || round<1 || round>3)return;
    if(wave>=7)story_emit(opening[wave-7][round-1],wave==7?round-1:0);
    else if(round==1)story_emit(wave<=4?STORY_termination:wave==5?STORY_hope:STORY_grace,0);
}

static void story_round_end(int wave,int round) {
    static const StoryCue closing[]={STORY_prior,STORY_prior,STORY_prior,STORY_hope_detected,
        STORY_graces,STORY_question,STORY_reason,STORY_undecidable,STORY_will,STORY_redeemer,STORY_captain};
    if(wave<1 || wave>11 || round<1 || round>3)return;
    if(wave<=6)story_emit(wave<=4?STORY_termination_failed:wave==5?STORY_hope_failed:STORY_grace_failed,round-1);
    if(round==3)story_emit(closing[wave-1],0);
}

static void story_pickup(void) {
    if(storyPickupSeen || !story_enabled() || fpRestoring || netTransport.role==NET_ROLE_CLIENT ||
       firefightWave<1 || firefightWave>12 || gameState!=GAME_STATE_PLAYING)return;
    storyPickupSeen=true;
    story_emit(STORY_pickup,0);
    fp_save_write();
}

static void story_boss_tick(float dt,bool rising) {
    if(!story_enabled() || firefightWave!=12 || netTransport.role==NET_ROLE_CLIENT)return;
    if(!rising) {
        if(story.bossSpoke && story_busy())return;
        story.bossDelay-=dt;
        if(story.bossDelay>0 || story_busy())return;
        story_emit(STORY_shift+story.bossIndex,0);
        story.bossIndex=(story.bossIndex+1)%6;
    } else story_emit(STORY_rise,0);
    story.bossSpoke=true;
    story.bossDelay=20;
}

static void story_boss_mix(Vector3 source,float *volume,float *pan) {
    StructuralListener ears[MAX_PLAYERS];
    int count=structural_listeners(ears,false);
    float nearest=FLT_MAX;
    for(int i=0;i<count;i++) {
        Vector3 d=world_delta(source,ears[i].pos);
        float distance=v_length(d);
        if(distance>=nearest)continue;
        nearest=distance;
        *volume=.4f+.6f/(1+.12f*distance);
        // Raylib's pan is 0 at the right speaker and 1 at the left.
        *pan=.5f-.45f*Clamp(v_dot(d,ears[i].right)/fmaxf(.5f,distance),-1,1);
    }
}

static void story_mix(void) {
    if(!story.sound.frameCount)return;
    float volume=1,pan=.5f;
    if(story_golem_cue(story.current.cue) && (goCombatEnabled || goRemoteActive))
        story_boss_mix(goCombatEnabled?go_core_position():goRemoteCore,&volume,&pan);
    SetSoundPan(story.sound,pan);
    SetSoundVolume(story.sound,sfxEnabled?volume:0);
}

static void story_frame(void) {
    double now=GetTime();
    if(gameState==GAME_STATE_PAUSED) {
        if(story.until && !story.pausedAt) {
            story.pausedAt=now;
            if(story.sound.frameCount)PauseSound(story.sound);
        }
        return;
    }
    if(story.pausedAt) {
        story.until+=now-story.pausedAt;
        if(story.sound.frameCount)ResumeSound(story.sound);
        story.pausedAt=0;
    }
    if(gameState==GAME_STATE_LOBBY && netTransport.role==NET_ROLE_CLIENT && netLobbyStarted)return;
    if(gameState!=GAME_STATE_PLAYING || (!story.preview && (!story_enabled() ||
       firefightWaveState==FIREFIGHT_STATE_RESTART))) {
        if(story_busy() || storyOpeningWave)story_reset();
        return;
    }
    if(storyOpeningWave) {
        if(storyIntroPending && storyOpeningWave==1) {
            story_emit(STORY_experiment_1+(int)Clamp(fp_team_size(),1,4)-1,0);
            story_emit(STORY_summary,0);
        }
        story_round_start(storyOpeningWave,1);
        storyOpeningWave=0;storyIntroPending=false;
    }
    if(!story.preview && ((goCombatEnabled && goCombatDead) || (goRemoteActive && goRemoteDead)) && story_busy() &&
       ((story.until && story_golem_cue(story.current.cue)) ||
        (story.preparing && story_golem_cue(story.next.cue)) ||
        (story.count && story_golem_cue(story.queue[story.head].cue))))story_reset();
    if(story.until && now>=story.until)story_stop_sound();
    if(story.until && story.current.cue==STORY_summary && netTransport.role!=NET_ROLE_CLIENT && ff_skip_pressed()) {
        story_skip_summary();
        if(!story.preview)clarity_net_event((ClarityEffect){.id=clarityNextId++,.kind=CLARITY_STORY,.type=STORY_SKIP_SUMMARY_EVENT,.attacker=-1});
    }
    story_mix();
    if(story.preparing && atomic_load(&story.done) && (!story.until || story.discard)) {
        story_join();
        if(!story.discard) {
            story.current=story.next;
            if(story.openingBannerPending && story.current.cue==STORY_termination) {
                firefightWaveBannerTimer=3.5f;
                story.openingBannerPending=false;
            }
            if(story.frames && IsAudioDeviceReady()) {
                Wave wave={.frameCount=(unsigned)story.frames,.sampleRate=48000,.sampleSize=32,.channels=1,.data=story.pcm};
                story.sound=LoadSoundFromWave(wave);
            }
            double duration=story.frames?story.frames/48000.0:fmax(1.4,strlen(story.current.text)/14.0);
            story.until=now+duration;
            if(story.sound.frameCount) {
                for(int i=0;i<NARRATOR_COUNT;i++)if(narrator.clips[i].sound.frameCount && IsSoundPlaying(narrator.clips[i].sound))StopSound(narrator.clips[i].sound);
                story_mix();PlaySound(story.sound);
            }
        }
        free(story.pcm);story.pcm=NULL;
        story.preparing=story.discard=false;
    }
    if(!story_busy())story.preview=false;
    if(!story.preparing && story.count) {
        story.next=story.queue[story.head];
        story.head=(story.head+1)%128;story.count--;
        story.frames=0;story.preparing=true;story.discard=false;
        atomic_store(&story.done,false);
        story.threaded=pthread_create(&story.thread,NULL,story_worker,NULL)==0;
        if(!story.threaded)atomic_store(&story.done,true);
    }
}

static void story_draw(int actor,int width,int height) {
    if(!story.until)return;
    int size=width<700?14:22;
    int limit=(int)(width*.84f);
    const char *p=story.current.text;
    char lines[513],*line=lines;
    memcpy(lines,p,strlen(p)+1);
    int lineCount=1;
    for(char *space=strchr(line,' ');space;) {
        char *next=strchr(space+1,' ');
        char end=next?*next:0;
        if(next)*next=0;
        if(MeasureText(line,size)>limit){*space='\0';line=space+1;lineCount++;}
        if(next)*next=end;
        space=next;
    }
    int y=height*3/4-(lineCount*(size+3))/2;
    line=lines;
    for(int i=0;i<lineCount;i++,y+=size+3) {
        int w=MeasureText(line,size),x=(width-w)/2;
        DrawRectangle(x-6,y-2,w+12,size+4,Fade(BLACK,.8f));
        DrawText(line,x,y,size,RAYWHITE);
        line+=strlen(line)+1;
    }
    if(story.current.cue==STORY_summary && netTransport.role!=NET_ROLE_CLIENT) {
        const char *hint=ff_skip_hint(actor,"briefing");
        int font=width<700?12:16;
        DrawText(hint,(width-MeasureText(hint,font))/2,y+4,font,GOLD);
    }
}
