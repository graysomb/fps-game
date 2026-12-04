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
typedef size_t (*NarratorRender)(const char *,float *,size_t);
static struct {
    char library[1024], directory[1024];
    pthread_t thread;
    bool started, pending;
    double pendingUntil;
    atomic_bool done;
    float *pcm;
    size_t frames;
    Sound sound;
} narrator;

static void *narrator_worker(void *unused) {
    (void)unused;
#ifdef _WIN32
    HMODULE lib=LoadLibraryA(narrator.library);
    NarratorRender render=lib?(NarratorRender)GetProcAddress(lib,"fps_narrator_render"):NULL;
#else
    void *lib=dlopen(narrator.library,RTLD_NOW|RTLD_LOCAL);
    NarratorRender render=lib?(NarratorRender)dlsym(lib,"fps_narrator_render"):NULL;
#endif
    size_t capacity=48000*12;
    if(render && (narrator.pcm=malloc(capacity*sizeof(float))))
        narrator.frames=render(narrator.directory,narrator.pcm,capacity);
#ifdef _WIN32
    if(lib)FreeLibrary(lib);
#else
    if(lib)dlclose(lib);
#endif
    atomic_store(&narrator.done,true);
    return NULL;
}

static void narrator_init(void) {
    if(!IsAudioDeviceReady() || narrator.started || narrator.sound.frameCount)return;
    const char *app=GetApplicationDirectory();
    if(snprintf(narrator.library,sizeof narrator.library,"%s%s",app,NARRATOR_LIBRARY)>=(int)sizeof narrator.library)return;
    const char *assets="assets/audio/announcer";
    snprintf(narrator.directory,sizeof narrator.directory,"%s%s",app,assets);
    if(!DirectoryExists(narrator.directory))snprintf(narrator.directory,sizeof narrator.directory,"%s",assets);
    atomic_store(&narrator.done,false);
    narrator.started=pthread_create(&narrator.thread,NULL,narrator_worker,NULL)==0;
}

static void narrator_play(void) {
    if(!sfxEnabled || !sfxReady)return;
    if(narrator.started) {
        narrator.pending=true;
        narrator.pendingUntil=GetTime()+1;
    } else if(narrator.sound.frameCount && !IsSoundPlaying(narrator.sound)) {
        PlaySound(narrator.sound);
    }
}

static void narrator_update(void) {
    if(!narrator.started || !atomic_load(&narrator.done))return;
    pthread_join(narrator.thread,NULL);
    narrator.started=false;
    if(narrator.frames) {
        Wave wave={.data=narrator.pcm,.frameCount=(unsigned)narrator.frames,.sampleRate=48000,.sampleSize=32,.channels=1};
        narrator.sound=LoadSoundFromWave(wave);
    } else TraceLog(LOG_WARNING,"Narrator could not render multi_kill from %s",narrator.directory);
    free(narrator.pcm);
    narrator.pcm=NULL;
    if(narrator.pending && GetTime()<narrator.pendingUntil)narrator_play();
    narrator.pending=false;
}

static void narrator_shutdown(void) {
    if(narrator.started)pthread_join(narrator.thread,NULL);
    free(narrator.pcm);
    if(narrator.sound.frameCount)UnloadSound(narrator.sound);
    narrator.started=narrator.pending=false;
    narrator.pcm=NULL;
    narrator.frames=0;
    narrator.sound=(Sound){0};
}
