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
static const char *const narratorKeys[NARRATOR_COUNT]={"multi_kill","rampage","unstoppable"};
typedef struct { float *pcm; size_t frames; Sound sound; } NarratorClip;
static struct {
    char library[1024], directory[1024];
    pthread_t thread;
    bool started, pending;
    double pendingUntil;
    atomic_bool done;
    NarratorCue pendingCue;
    NarratorClip clips[NARRATOR_COUNT];
} narrator;

static void *narrator_worker(void *unused) {
    (void)unused;
#ifdef _WIN32
    HMODULE lib=LoadLibraryA(narrator.library);
    NarratorRender render=lib?(NarratorRender)GetProcAddress(lib,"fps_narrator_render_cue"):NULL;
#else
    void *lib=dlopen(narrator.library,RTLD_NOW|RTLD_LOCAL);
    NarratorRender render=lib?(NarratorRender)dlsym(lib,"fps_narrator_render_cue"):NULL;
#endif
    size_t capacity=48000*12;
    for(int i=0;render && i<NARRATOR_COUNT;i++) {
        NarratorClip *clip=&narrator.clips[i];
        clip->pcm=malloc(capacity*sizeof(float));
        if(clip->pcm)clip->frames=render(narrator.directory,narratorKeys[i],clip->pcm,capacity);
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
    if(!IsAudioDeviceReady() || narrator.started)return;
    for(int i=0;i<NARRATOR_COUNT;i++)if(narrator.clips[i].sound.frameCount)return;
    const char *app=GetApplicationDirectory();
    if(snprintf(narrator.library,sizeof narrator.library,"%s%s",app,NARRATOR_LIBRARY)>=(int)sizeof narrator.library)return;
    const char *assets="assets/audio/announcer";
    snprintf(narrator.directory,sizeof narrator.directory,"%s%s",app,assets);
    if(!DirectoryExists(narrator.directory))snprintf(narrator.directory,sizeof narrator.directory,"%s",assets);
    atomic_store(&narrator.done,false);
    narrator.started=pthread_create(&narrator.thread,NULL,narrator_worker,NULL)==0;
}

static void narrator_play(NarratorCue cue) {
    if(!sfxEnabled || !sfxReady)return;
    if(narrator.started) {
        narrator.pendingCue=cue;
        narrator.pending=true;
        narrator.pendingUntil=GetTime()+1;
    } else if(narrator.clips[cue].sound.frameCount) {
        for(int i=0;i<NARRATOR_COUNT;i++) {
            Sound sound=narrator.clips[i].sound;
            if(sound.frameCount && IsSoundPlaying(sound)) {
                if(i>=(int)cue)return;
                StopSound(sound);
            }
        }
        PlaySound(narrator.clips[cue].sound);
    }
}

static void narrator_update(void) {
    if(!narrator.started || !atomic_load(&narrator.done))return;
    pthread_join(narrator.thread,NULL);
    narrator.started=false;
    for(int i=0;i<NARRATOR_COUNT;i++) {
        NarratorClip *clip=&narrator.clips[i];
        if(clip->frames) {
            Wave wave={.data=clip->pcm,.frameCount=(unsigned)clip->frames,.sampleRate=48000,.sampleSize=32,.channels=1};
            clip->sound=LoadSoundFromWave(wave);
        } else TraceLog(LOG_WARNING,"Narrator could not render %s from %s",narratorKeys[i],narrator.directory);
        free(clip->pcm);
        clip->pcm=NULL;
    }
    if(narrator.pending && GetTime()<narrator.pendingUntil)narrator_play(narrator.pendingCue);
    narrator.pending=false;
}

static void narrator_shutdown(void) {
    if(narrator.started)pthread_join(narrator.thread,NULL);
    for(int i=0;i<NARRATOR_COUNT;i++) {
        NarratorClip *clip=&narrator.clips[i];
        free(clip->pcm);
        if(clip->sound.frameCount)UnloadSound(clip->sound);
        *clip=(NarratorClip){0};
    }
    narrator.started=narrator.pending=false;
}
