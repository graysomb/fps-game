#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>

static void set_living(int living)
{
    for(int i=MAX_PLAYERS;i<MAX_COMBATANTS;i++) {
        combatantLife[i]=i<MAX_PLAYERS+living?LIFE_ALIVE:LIFE_UNUSED;
        players[i].respawn_timer=i<MAX_PLAYERS+living?0:9999;
    }
}

static void receive_music(NetTransport *client,int peer,uint8_t channel,const uint8_t *data,size_t length,void *unused)
{
    NetReader r;NetPacketHeader h;
    net_reader_init(&r,data,length);
    if(net_read_header(&r,&h) && h.type==NET_MSG_FIREFIGHT && net_read_u8(&r)==0)
        net_on_receive(client,peer,channel,data,length,unused);
}

static void crowded_lan_join(void)
{
    NetTransport client={0};
    assert(net_transport_host(&netTransport,27976));
    net_set_host_local_players(1);
    assert(net_transport_connect(&client,"127.0.0.1",27976));
    double end=GetTime()+5;
    while(!netTransport.peers[1].connected && GetTime()<end) {
        net_transport_pump(&client,NULL,NULL,NULL);
        net_transport_pump(&netTransport,NULL,NULL,NULL);
        WaitTime(.001);
    }
    assert(netTransport.peers[1].connected);
    client.session_id=netTransport.session_id;
    netTransport.peers[1].welcomed=true;netPlayerPresent[1]=true;
    firefightHumans=2;firefightWaveState=FIREFIGHT_STATE_ACTIVE;
    set_living(6);update_game_music(1.5f);
    assert(intenseMusicWanted);
    set_living(5); /* New client joins in the band where count alone is ambiguous. */
    fp_snapshot(1);enet_host_flush(netTransport.host);

    netTransport.role=NET_ROLE_CLIENT;replicatedMusicWanted=-1;
    set_living(0);intenseMusicWanted=false;stop_game_music();
    while(replicatedMusicWanted<0 && GetTime()<end) {
        net_transport_pump(&client,receive_music,NULL,NULL);WaitTime(.001);
    }
    update_game_music(1.5f);
    assert(replicatedMusicWanted==1 && intenseMusicPlaying);
    netTransport.role=NET_ROLE_HOST;
    net_transport_shutdown(&client);net_transport_shutdown(&netTransport);
}

int main(void)
{
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(320,180,"Firefight music regression");
    InitAudioDevice();
    init_game_music();
    assert(gameMusicReady && intenseMusic.frameCount && intenseMusic.looping);
    gameMode=GAME_MODE_FIREFIGHT;gameState=GAME_STATE_PLAYING;
    firefightWaveState=FIREFIGHT_STATE_ACTIVE;
    static short samples[48000];
    Sound voice=LoadSoundFromWave((Wave){.frameCount=48000,.sampleRate=48000,.sampleSize=16,.channels=1,.data=samples});
    story.sound=voice;
    PlaySound(voice);
    update_game_music(.1f);
    assert(musicNarrationGain==.25f);
    StopSound(voice);
    story.sound=(Sound){0};
    update_game_music(.25f);
    assert(musicNarrationGain==.5f);
    narrator.clips[NARRATOR_MULTI].sound=voice;
    PlaySound(voice);
    update_game_music(.1f);
    assert(musicNarrationGain==.25f);
    ctLibrary.musicMuted=true;
    update_game_music(.1f);
    assert(!gameMusicPlaying && !intenseMusicPlaying && IsSoundPlaying(voice));
    StopSound(voice);
    narrator.clips[NARRATOR_MULTI].sound=(Sound){0};
    UnloadSound(voice);
    ctLibrary.musicMuted=false;
    update_game_music(1);
    assert(gameMusicPlaying && musicNarrationGain==1);
    const int high[]={4,6,7,8},low[]={2,3,3,4};
    for(int n=1;n<=4;n++) {
        firefightHumans=n;
        set_living(high[n-1]);firefightWave=4;
        assert(!firefight_music_target(true));
        firefightWave=5;
        assert(firefight_music_target(false));
        set_living(high[n-1]-1);
        assert(!firefight_music_target(false) && firefight_music_target(true));
        set_living(low[n-1]);
        assert(!firefight_music_target(true));
    }
    firefightHumans=1;set_living(4);
    update_game_music(.75f);
    assert(intenseMusicMix==.5f && intenseMusicPlaying);
    set_living(2);update_game_music(.375f);
    assert(intenseMusicMix==.25f);
    set_living(4);update_game_music(1.125f);
    assert(intenseMusicMix==1 && originalMusicPaused);
    float position=GetMusicTimePlayed(gameMusic);
    double start=GetTime(),end=start+2*GetMusicTimeLength(intenseMusic)+.5;
    float last=0;int wraps=0;
    while(GetTime()<end) {
        update_game_music(.01f);
        float t=GetMusicTimePlayed(intenseMusic);
        if(t<last-1)wraps++;
        last=t;WaitTime(.01);
    }
    assert(wraps==2 && fabsf(GetMusicTimePlayed(gameMusic)-position)<.05f);
    firefightWaveState=FIREFIGHT_STATE_LOOT;update_game_music(1.5f);
    assert(!intenseMusicPlaying && !originalMusicPaused && intenseMusicMix==0);
    crowded_lan_join();
    gameState=GAME_STATE_MENU;update_game_music(.016f);assert(!gameMusicPlaying && !intenseMusicPlaying);
    shutdown_game_music();CloseAudioDevice();CloseWindow();
    puts("Firefight thresholds, fade reversal, two loop wraps, original resume and LAN target passed");
}
