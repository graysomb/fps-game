#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>

static void enemy_kill(int victim,int scorer,bool debris) {
    init_firefight_bot_entity(victim,ENEMY_TYPE_STANDARD,INPUT_TYPE_BOT_EASY);
    players[victim].respawn_timer=0;
    kill_player(victim,scorer,!debris,debris);
}

static void chains(void) {
    gameMode=GAME_MODE_FIREFIGHT;
    multiplayerActivePlayers=2;
    multiplayerPlayerInput[0]=multiplayerPlayerInput[1]=INPUT_TYPE_KEYBOARD;
    ResetGame();
    gameState=GAME_STATE_PLAYING;
    firefightWaveEnemiesRemaining=32; /* Exercise streak playback away from a round transition. */
    enemy_kill(4,0,false);
    enemy_kill(5,1,true);
    assert(!IsSoundPlaying(narrator.clips[0][NARRATOR_MULTI].sound) && !narratorChains[0].announced);
    clarityClock+=3.01f;
    enemy_kill(6,0,true);
    assert(!IsSoundPlaying(narrator.clips[0][NARRATOR_MULTI].sound));
    enemy_kill(7,0,true);
    assert(narratorChains[0].announced && IsSoundPlaying(narrator.clips[0][NARRATOR_MULTI].sound));
    StopSound(narrator.clips[0][NARRATOR_MULTI].sound);
    enemy_kill(8,0,false);
    assert(!IsSoundPlaying(narrator.clips[0][NARRATOR_MULTI].sound));
    for(int n=5;n<=11;n++) {
        clarityClock+=4;
        enemy_kill(8,0,false);
        assert(narratorChains[0].streak==n);
        assert(IsSoundPlaying(narrator.clips[0][NARRATOR_RAMPAGE].sound)==(n==5));
        assert(IsSoundPlaying(narrator.clips[0][NARRATOR_UNSTOPPABLE].sound)==(n==10));
        for(int i=0;i<NARRATOR_COUNT;i++)StopSound(narrator.clips[0][i].sound);
    }
    start_firefight_wave(2);
    assert(!narratorChains[0].streak);
    enemy_kill(4,0,false);
    players[0].invuln_timer=0;
    kill_player(0,4,false,false);
    assert(!narratorChains[0].streak);
}

// Use separate ENet endpoints and the production game-event encoder/receiver.
// The remote console has two seats sharing one raylib sound.
static int cues,storyPackets;
static void hear(NetTransport *client,int peer,uint8_t channel,const uint8_t *bytes,size_t len,void *ctx) {
    NetReader r; NetPacketHeader h;
    net_reader_init(&r,bytes,len);
    assert(net_read_header(&r,&h) && h.type==NET_MSG_GAME_EVENT);
    if(channel==FPS_NET_CHANNEL_WORLD) {
        unsigned before=story.count;
        net_on_receive(client,peer,channel,bytes,len,ctx);
        assert(story.count==before+1 && story.queue[(story.head+before)%128].cue==STORY_pickup);
        net_on_receive(client,peer,channel,bytes,len,ctx);
        assert(story.count==before+1);
        ++storyPackets;
        return;
    }
    assert(channel==FPS_NET_CHANNEL_CONTROL);
    story_reset();
    net_on_receive(client,peer,channel,bytes,len,ctx);
    assert(IsSoundPlaying(narrator.clips[1][cues].sound));
    assert(narratorCaptionCue==(NarratorCue)cues && narratorCaptionUntil>GetTime());
    double shownUntil=narratorCaptionUntil;
    StopSound(narrator.clips[1][cues].sound);
    net_on_receive(client,peer,channel,bytes,len,ctx);
    assert(!IsSoundPlaying(narrator.clips[1][cues].sound));
    assert(narratorCaptionUntil==shownUntil);
    ++cues;
}

static void squad(void) {
    NetTransport client={0};
    assert(net_transport_host(&netTransport,27964));
    net_set_host_local_players(1);
    netPlayerPresent[0]=true;
    assert(net_transport_connect(&client,"127.0.0.1",27964));
    double end=GetTime()+5;
    while(!netTransport.peers[1].connected && GetTime()<end) {
        net_transport_pump(&client,NULL,NULL,NULL);
        net_transport_pump(&netTransport,NULL,NULL,NULL);
        WaitTime(.001);
    }
    assert(netTransport.peers[1].connected);
    netTransport.peers[1].welcomed=true;
    client.session_id=netTransport.session_id;
    firefightWave=7;firefightRound=1;
    sfxEnabled=false;
    memset(narratorChains,0,sizeof narratorChains);
    for(int i=0;i<11;i++)narrator_credit(0,4);
    assert(!IsSoundPlaying(narrator.clips[0][NARRATOR_MULTI].sound));
    assert(narratorCaptionCue==NARRATOR_UNSTOPPABLE && narratorCaptionUntil>GetTime());
    netPlayerPresent[1]=true;
    players[1].respawn_timer=0;eq_reset(1);
    assert(eq_pickup(1,PICKUP_SHOTGUN,false) && storyPickupSeen);
    assert(!eq_pickup(1,PICKUP_SHOTGUN,false));
    assert(eq_pickup(1,PICKUP_RAILGUN,true) && story.count==1);
    story_reset(); /* Swap the in-process host presentation for the client. */
    enet_host_flush(netTransport.host);
    sfxEnabled=true;
    firefightWave=8;firefightRound=1; // The event must use the host’s stage at the kill.
    netLocalPlayerCount=2;
    netLocalPlayerSlots[0]=1; netLocalPlayerSlots[1]=2;
    while((cues<NARRATOR_COUNT || !storyPackets) && GetTime()<end) {
        net_transport_pump(&client,hear,NULL,NULL);
        WaitTime(.001);
    }
    assert(cues==NARRATOR_COUNT && storyPackets==1);
    story_reset();
    net_transport_shutdown(&client);
    net_transport_shutdown(&netTransport);
}

static void callout_effects(void) {
    gameMode=GAME_MODE_FIREFIGHT;
    gameState=GAME_STATE_PLAYING;
    story_reset();
    for(int i=0;i<NARRATOR_COUNT;i++){
        assert(narrator.clips[0][i].sound.frameCount);
        for(int stage=1;stage<NARRATOR_STAGE_COUNT;stage++){
            assert(narrator.clips[stage][i].frames>narrator.clips[stage-1][i].frames);
            assert(narrator.clips[stage][i].sound.frameCount);
        }
    }
    firefightWave=6;firefightRound=3;
    narrator_announce(NARRATOR_MULTI);
    assert(narrator.playing==&narrator.clips[0][NARRATOR_MULTI] && narration_playing());
    firefightWave=7;
    for(int round=1;round<=3;round++){
        narrator_stop_callout();
        firefightRound=round;
        narrator_announce(NARRATOR_MULTI);
        assert(narrator.playing==&narrator.clips[round][NARRATOR_MULTI] && narration_playing());
    }
    firefightWave=11;firefightRound=3;
    narrator_announce(NARRATOR_RAMPAGE);
    assert(narrator.playing==&narrator.clips[15][NARRATOR_RAMPAGE]);
    assert(!IsSoundPlaying(narrator.clips[3][NARRATOR_MULTI].sound));
    narrator_announce(NARRATOR_MULTI);
    assert(narrator.playing==&narrator.clips[15][NARRATOR_RAMPAGE]);
    narrator_stop_callout();
}

static void caption_rendering(int width,int height) {
    RenderTexture2D view=LoadRenderTexture(width,height);
    for(int visible=1;visible>=0;visible--) {
        narratorCaptionUntil=visible?GetTime()+2:0;
        BeginTextureMode(view);
        ClearBackground(BLACK);
        narrator_draw_caption(width,height);
        EndTextureMode();
        Image frame=LoadImageFromTexture(view.texture);
        bool found=false;
        for(int y=0;y<height && !found;y++)for(int x=0;x<width;x++) {
            if(GetImageColor(frame,x,y).r>128){found=true;break;}
        }
        UnloadImage(frame);
        assert(found==(bool)visible);
    }
    UnloadRenderTexture(view);
}

static void story_script(void) {
    gameMode=GAME_MODE_FIREFIGHT;gameState=GAME_STATE_PLAYING;
    firefightPractice=enemyLab=false;
    for(int wave=1;wave<=11;wave++)for(int round=1;round<=3;round++) {
        story_reset();
        story_round_start(wave,round);
        if(wave>=7 || round==1)assert(story.count && story.queue[0].level==(wave==7?round-1:0));
        else assert(!story.count);
        if(wave==11) {
            const StoryCue openings[]={STORY_free_will,STORY_particles,STORY_shadow};
            assert(story.queue[0].cue==openings[round-1]);
        }
        unsigned before=story.count;
        story_round_end(wave,round);
        if(wave<=6) {
            assert(story.queue[before].cue==(wave<=4?STORY_termination_failed:wave==5?STORY_hope_failed:STORY_grace_failed));
            assert(story.queue[before].level==round-1);
        }
        if(wave==11 && round==3)assert(story.queue[before].cue==STORY_captain);
        if(round==3)assert(story.count>before && story.queue[story.count-1].level==0);
    }
    for(int n=1;n<=4;n++) {
        story_reset();firefightHumans=n;storyIntroPending=true;storyOpeningWave=1;
        story_frame();
        assert(story.next.cue==STORY_experiment_1+n-1 && story.count==9);
        for(unsigned i=0;i<8;i++)assert(story.queue[(story.head+i)%128].cue==STORY_summary);
        assert(story.queue[(story.head+8)%128].cue==STORY_termination);
        assert(story.openingBannerPending && firefightWaveBannerTimer==0 && !ff_input_blocked(0));
        if(n==2) {
            double deadline=GetTime()+10;
            while((!story.until || story.current.cue!=STORY_summary) && GetTime()<deadline) {
                story_frame();
                WaitTime(.001);
            }
            assert(story.until && story.current.cue==STORY_summary);
        }
        clarity_effect((ClarityEffect){.kind=CLARITY_STORY,.type=STORY_SKIP_SUMMARY_EVENT},false);
        if(n==2)assert(!story.until && (!story.preparing || story.discard));
        assert(story.count==1 && story.queue[story.head].cue==STORY_termination);
        story_shutdown();
    }
    story_reset();firefightWave=12;
    story_boss_tick(7,false);assert(!story.count);
    story_boss_tick(1,false);assert(story.queue[story.head].cue==STORY_shift);
    story_boss_tick(40,false);assert(story.count==1);
    story_boss_tick(.1f,true);assert(story.count==1 && story.queue[story.head].cue==STORY_rise);
    for(int i=1;i<=6;i++) {
        story.head=story.count=0;
        story_boss_tick(19,false);assert(!story.count);
        story_boss_tick(1,false);assert(story.queue[0].cue==STORY_shift+(i%6));
    }
    story_reset();sfxEnabled=false;
    story_queue(STORY_shape,0);assert(story.count==1);
    double end=GetTime()+10;
    while(!story.until && GetTime()<end){story_frame();WaitTime(.001);}
    assert(story.current.cue==STORY_shape && story.sound.frameCount && story.until>GetTime());
    sfxEnabled=true;narrator_announce(NARRATOR_MULTI);
    assert(!IsSoundPlaying(narrator.clips[0][NARRATOR_MULTI].sound) && narratorCaptionUntil>GetTime());
    for(int width=320;width<=960;width+=640) {
        RenderTexture2D view=LoadRenderTexture(width,width*9/16);
        BeginTextureMode(view);ClearBackground(BLACK);story_draw(0,width,width*9/16);EndTextureMode();
        Image image=LoadImageFromTexture(view.texture);
        int lit=0;
        for(int y=0;y<image.height;y++)for(int x=0;x<width;x++)if(GetImageColor(image,x,y).r>128) {
            assert(x>4 && x<width-4);lit++;
        }
        assert(lit>0);
        UnloadImage(image);UnloadRenderTexture(view);
    }
    story_shutdown();

    netTransport.role=NET_ROLE_CLIENT;
    netLocalPlayerCount=2;netLocalPlayerSlots[0]=1;netLocalPlayerSlots[1]=2;
    activePlayers=firefightHumans=4;
    for(int i=0;i<3;i++) {
        netPlayerPresent[i]=true;playerInput[i]=INPUT_TYPE_KEYBOARD;
        players[i].respawn_timer=0;players[i].yaw=0;
        players[i].pos=(Vector3){12*i,0,0};
    }
    float gain=1,pan=.5f;
    story_boss_mix((Vector3){11,0,0},&gain,&pan);
    assert(gain>.9f && pan>.9f); /* Closest local ear is seat 1, source to its left. */
    story_boss_mix((Vector3){25,0,0},&gain,&pan);
    assert(gain>.9f && pan<.1f);
    story_boss_mix((Vector3){25,100,0},&gain,&pan);
    assert(gain>=.4f && gain<.5f);
    netTransport.role=NET_ROLE_OFFLINE;

    story_queue(STORY_rise,0);goCombatEnabled=goCombatDead=true;
    story_frame();assert(!story_busy());
    goCombatEnabled=goCombatDead=false;
    firefightPractice=true;story_round_start(7,2);assert(!story_busy());
    firefightPractice=false;enemyLab=true;story_round_end(10,3);assert(!story_busy());
    enemyLab=false;
}

static void wave_twelve_opening(void) {
    gameMode=GAME_MODE_FIREFIGHT;
    gameState=GAME_STATE_PLAYING;
    firefightHumans=multiplayerActivePlayers=1;
    firefightFoundry=true;
    ResetGame();
    start_firefight_wave(12);
    story_frame();
    assert(story.preparing && story.next.cue==STORY_boss_opening);
    assert(!strcmp(story.next.text,"What is dark in me, illumine."));
    assert(!story_golem_cue(story.next.cue));
    update_firefight_logic(6);
    assert(!goCombatEnabled && firefightEnemiesSpawned==0);

    double timeout=GetTime()+15;
    bool heardOpening=false;
    while(story_busy() && GetTime()<timeout) {
        story_frame();
        if(story.current.cue==STORY_boss_opening && story.sound.frameCount && IsSoundPlaying(story.sound))
            heardOpening=true;
        if(story_busy()) {
            update_firefight_logic(.05f);
            assert(!goCombatEnabled && firefightEnemiesSpawned==0);
        }
        WaitTime(.001);
    }
    assert(heardOpening && !story_busy());
    update_firefight_logic(1.01f);
    assert(goCombatEnabled && firefightEnemiesSpawned==1);
    go_combat_prepare(7.99f);
    assert(!story.count);
    go_combat_prepare(.02f);
    assert(story.count==1 && story.queue[story.head].cue==STORY_shift && story_golem_cue(STORY_shift));
    story_reset();
}

static void round_spawn_timing(void) {
    gameMode=GAME_MODE_FIREFIGHT;
    gameState=GAME_STATE_PLAYING;
    firefightHumans=multiplayerActivePlayers=1;
    ResetGame();
    for(int round=1;round<=2;round++) {
        if(round==2)ff_wave_complete();
        story_frame();
        assert(story_busy());
        update_firefight_logic(6);
        assert(firefightEnemiesSpawned==0);
        double timeout=GetTime()+60;
        bool sawBriefing=false,sawBanner=false;
        while(story_busy() && GetTime()<timeout) {
            story_frame();
            if(story.until && story.current.cue==STORY_summary) {
                sawBriefing=true;
                assert(!ff_input_blocked(0) && firefightEnemiesSpawned==0 && firefightWaveBannerTimer==0);
            }
            if(story.until && story.current.cue==STORY_termination && firefightWaveBannerTimer>0)sawBanner=true;
            if(story_busy())update_firefight_logic(.05f);
            WaitTime(.01);
        }
        if(round==1)assert(sawBriefing && sawBanner);
        assert(!story_busy());
        update_firefight_logic(.9f);
        assert(firefightEnemiesSpawned==0);
        update_firefight_logic(.11f);
        assert(firefightEnemiesSpawned>0);
    }
}

int main(void) {
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(320,240,"Announcer regression");
    double start=GetTime();
    init_sfx();
    while(narrator.started && GetTime()-start<15) { narrator_update(); WaitTime(.001); }
    for(int i=0;i<NARRATOR_COUNT;i++) {
        char command[64];
        snprintf(command,sizeof command,"narrator preview %s",narratorKeys[i]);
        assert(narrator.clips[0][i].sound.frameCount);
        debug_console_exec(command);
        assert(IsSoundPlaying(narrator.clips[0][i].sound));
        StopSound(narrator.clips[0][i].sound);
    }
    double before=GetTime();
    narrator_play_at(NARRATOR_MULTI,0);
    fprintf(stderr,"Cached playback submission: %.3f ms (%u device frames)\n",(GetTime()-before)*1000,narrator.clips[0][NARRATOR_MULTI].sound.frameCount);
    StopSound(narrator.clips[0][NARRATOR_MULTI].sound);
    chains();
    callout_effects();
    squad();
    caption_rendering(320,180);
    caption_rendering(960,540);
    story_script();
    wave_twelve_opening();
    round_spawn_timing();
    shutdown_sfx();
    CloseWindow();
    puts("Firefight narrator script, captions, Golem audio, streaks and LAN playback passed");
}
