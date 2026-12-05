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
    if(narrator.started)return;
    for(int i=0;i<NARRATOR_COUNT;i++)if(narrator.clips[i].sound.frameCount)return;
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

static void narrator_play(NarratorCue cue) {
    if(!sfxEnabled || !sfxReady || story_busy())return;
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

static void narrator_announce(NarratorCue cue) {
    narratorCaptionCue=cue;
    narratorCaptionUntil=GetTime()+2.0;
    narrator_play(cue);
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
    story_shutdown();
    if(narrator.started)pthread_join(narrator.thread,NULL);
    for(int i=0;i<NARRATOR_COUNT;i++) {
        NarratorClip *clip=&narrator.clips[i];
        free(clip->pcm);
        if(clip->sound.frameCount)UnloadSound(clip->sound);
        *clip=(NarratorClip){0};
    }
    narrator.started=narrator.pending=false;
}
