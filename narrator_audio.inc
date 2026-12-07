// The loader and synthesizer run on one startup worker. Only the game thread
// owns the raylib sound and submits playback to the device.
#ifdef _WIN32
#define NARRATOR_LIBRARY "fps_narrator.dll"
#else
#include <dlfcn.h>
#ifdef __APPLE__
#define NARRATOR_LIBRARY "libfps_narrator.dylib"
#else
#define NARRATOR_LIBRARY "libfps_narrator.so"
#endif
#endif
typedef size_t (*NarratorRender)(const char *,const char *,float *,size_t);
typedef enum { NARRATOR_MULTI, NARRATOR_RAMPAGE, NARRATOR_UNSTOPPABLE, NARRATOR_COUNT } NarratorCue;
typedef size_t (*NarratorEffects)(const char *,float *,size_t,size_t);
static const StoryCue narratorEffectCues[]={
    STORY_COUNT,
    STORY_beyond,STORY_both,STORY_nothing,
    STORY_control,STORY_fair_play,STORY_specificity,
    STORY_shape,STORY_destruction,STORY_symbols,
    STORY_being,STORY_contradiction,STORY_illumine,
    STORY_free_will,STORY_particles,STORY_shadow,STORY_shift
};
enum { NARRATOR_STAGE_COUNT=sizeof(narratorEffectCues)/sizeof(narratorEffectCues[0]) };
static int narrator_stage(void) {
    if(gameMode!=GAME_MODE_FIREFIGHT || firefightWave<7)return 0;
    if(firefightWave>=12)return NARRATOR_STAGE_COUNT-1;
    return (firefightWave-7)*3+firefightRound;
}
static const char *const narratorKeys[NARRATOR_COUNT]={"multi_kill","rampage","unstoppable"};
static char narratorCaptions[NARRATOR_COUNT][513]={"Multi-kill!","Rampage!","Unstoppable!"};
static NarratorCue narratorCaptionCue;
static double narratorCaptionUntil;
typedef struct { float *pcm; size_t frames; Sound sound; } NarratorClip;
static struct {
    char library[1024], directory[1024];
    pthread_t thread;
    bool started, pending;
    double pendingUntil;
    atomic_bool done;
    NarratorCue pendingCue,playingCue;
    int pendingStage;
    NarratorClip *playing;
    NarratorClip clips[NARRATOR_STAGE_COUNT][NARRATOR_COUNT];
} narrator;

static void *narrator_worker(void *unused) {
    (void)unused;
#ifdef _WIN32
    HMODULE lib=LoadLibraryA(narrator.library);
    NarratorRender render=lib?(NarratorRender)GetProcAddress(lib,"fps_narrator_render_cue"):NULL;
    NarratorEffects effects=lib?(NarratorEffects)GetProcAddress(lib,"fps_narrator_apply_story_effects"):NULL;
#else
    void *lib=dlopen(narrator.library,RTLD_NOW|RTLD_LOCAL);
    NarratorRender render=lib?(NarratorRender)dlsym(lib,"fps_narrator_render_cue"):NULL;
    NarratorEffects effects=lib?(NarratorEffects)dlsym(lib,"fps_narrator_apply_story_effects"):NULL;
#endif
    size_t capacity=48000*12;
    for(int i=0;render && i<NARRATOR_COUNT;i++) {
        NarratorClip *dry=&narrator.clips[0][i];
        dry->pcm=malloc(capacity*sizeof(float));
        if(dry->pcm)dry->frames=render(narrator.directory,narratorKeys[i],dry->pcm,capacity);
        if(!effects || !dry->frames)continue;
        size_t effectCapacity=dry->frames+2*48000;
        for(int stage=1;stage<NARRATOR_STAGE_COUNT;stage++) {
            NarratorClip *clip=&narrator.clips[stage][i];
            clip->pcm=malloc(effectCapacity*sizeof(float));
            if(!clip->pcm)continue;
            memcpy(clip->pcm,dry->pcm,dry->frames*sizeof(float));
            clip->frames=effects(storyKeys[narratorEffectCues[stage]],clip->pcm,dry->frames,effectCapacity);
        }
    }
#ifdef _WIN32
    if(lib)FreeLibrary(lib);
#else
    if(lib)dlclose(lib);
#endif
    atomic_store(&narrator.done,true);
    return NULL;
}

static void narrator_init(void) {
    if(narrator.started)return;
    for(int i=0;i<NARRATOR_COUNT;i++)if(narrator.clips[0][i].sound.frameCount)return;
    const char *app=GetApplicationDirectory();
    const char *assets="assets/audio/announcer";
    snprintf(narrator.directory,sizeof narrator.directory,"%s%s",app,assets);
    if(!DirectoryExists(narrator.directory))snprintf(narrator.directory,sizeof narrator.directory,"%s",assets);
    char path[sizeof narrator.directory+8];
    snprintf(path,sizeof path,"%s/en.txt",narrator.directory);
    char *catalog=LoadFileText(path);
    if(catalog) {
        for(char *line=strtok(catalog,"\n");line;line=strtok(NULL,"\n")) {
            char *equals=strchr(line,'=');
            if(!equals)continue;
            *equals=0;
            char *key=line+strspn(line," \t");
            char *value=equals+1+strspn(equals+1," \t");
            key[strcspn(key," \t\r")]=0;
            size_t len=strlen(value);
            while(len && strchr(" \t\r",value[len-1]))len--;
            if(!len || len>=sizeof narratorCaptions[0])continue;
            for(int i=0;i<STORY_COUNT;i++)if(!strcmp(key,storyKeys[i])) {
                memcpy(storyCatalog[i],value,len);
                storyCatalog[i][len]=0;
            }
            for(int i=0;i<NARRATOR_COUNT;i++)if(!strcmp(key,narratorKeys[i])) {
                memcpy(narratorCaptions[i],value,len);
                narratorCaptions[i][len]=0;
            }
        }
        UnloadFileText(catalog);
    }
    if(snprintf(narrator.library,sizeof narrator.library,"%s%s",app,NARRATOR_LIBRARY)>=(int)sizeof narrator.library)return;
    if(!IsAudioDeviceReady())return;
    atomic_store(&narrator.done,false);
    narrator.started=pthread_create(&narrator.thread,NULL,narrator_worker,NULL)==0;
}

static bool narrator_callout_playing(void) {
    return narrator.playing && IsSoundPlaying(narrator.playing->sound);
}

static void narrator_stop_callout(void) {
    if(narrator_callout_playing())StopSound(narrator.playing->sound);
    narrator.playing=NULL;
}

static void narrator_play_at(NarratorCue cue,int stage) {
    if(!sfxEnabled || !sfxReady || story_busy())return;
    if(narrator.started) {
        narrator.pendingCue=cue;
        narrator.pendingStage=stage;
        narrator.pending=true;
        narrator.pendingUntil=GetTime()+1;
        return;
    }
    NarratorClip *clip=&narrator.clips[stage][cue];
    if(!clip->sound.frameCount)clip=&narrator.clips[0][cue];
    if(!clip->sound.frameCount || (narrator_callout_playing() && narrator.playingCue>=cue))return;
    narrator_stop_callout();
    narrator.playing=clip;
    narrator.playingCue=cue;
    PlaySound(clip->sound);
}

static void narrator_announce_at(NarratorCue cue,int stage) {
    narratorCaptionCue=cue;
    narratorCaptionUntil=GetTime()+2.0;
    narrator_play_at(cue,stage);
}

static void narrator_announce(NarratorCue cue) {
    narrator_announce_at(cue,narrator_stage());
}

static void narrator_draw_caption(int width,int height) {
    double remaining=narratorCaptionUntil-GetTime();
    if(remaining<=0)return;
    const char *text=narratorCaptions[narratorCaptionCue];
    int size=width<700?22:36;
    int textWidth=MeasureText(text,size);
    if(textWidth>width-24) {
        size=(int)fmax(1,size*(width-24.0)/textWidth);
        textWidth=MeasureText(text,size);
    }
    int x=(width-textWidth)/2, y=height*3/8;
    float opacity=(float)fmin(1,remaining/0.35);
    DrawRectangle(x-8,y-4,textWidth+16,size+8,Fade(BLACK,0.70f*opacity));
    DrawText(text,x,y,size,Fade(GOLD,opacity));
}

static void narrator_update(void) {
    if(!narrator.started || !atomic_load(&narrator.done))return;
    pthread_join(narrator.thread,NULL);
    narrator.started=false;
    for(int stage=0;stage<NARRATOR_STAGE_COUNT;stage++)for(int i=0;i<NARRATOR_COUNT;i++) {
        NarratorClip *clip=&narrator.clips[stage][i];
        if(clip->frames) {
            Wave wave={.data=clip->pcm,.frameCount=(unsigned)clip->frames,.sampleRate=48000,.sampleSize=32,.channels=1};
            clip->sound=LoadSoundFromWave(wave);
        } else if(stage==0)TraceLog(LOG_WARNING,"Narrator could not render %s from %s",narratorKeys[i],narrator.directory);
        free(clip->pcm);
        clip->pcm=NULL;
    }
    if(narrator.pending && GetTime()<narrator.pendingUntil)narrator_play_at(narrator.pendingCue,narrator.pendingStage);
    narrator.pending=false;
}

static void narrator_shutdown(void) {
    story_shutdown();
    narrator_stop_callout();
    if(narrator.started)pthread_join(narrator.thread,NULL);
    for(int stage=0;stage<NARRATOR_STAGE_COUNT;stage++)for(int i=0;i<NARRATOR_COUNT;i++) {
        NarratorClip *clip=&narrator.clips[stage][i];
        free(clip->pcm);
        if(clip->sound.frameCount)UnloadSound(clip->sound);
        *clip=(NarratorClip){0};
    }
    narrator.started=narrator.pending=false;
}
