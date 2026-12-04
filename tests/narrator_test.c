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
    enemy_kill(4,0,false);
    enemy_kill(5,1,true);
    assert(!IsSoundPlaying(narrator.sound) && !narratorChains[0].announced);
    clarityClock+=3.01f;
    enemy_kill(6,0,true);
    assert(!IsSoundPlaying(narrator.sound));
    enemy_kill(7,0,true);
    assert(narratorChains[0].announced && IsSoundPlaying(narrator.sound));
    StopSound(narrator.sound);
    enemy_kill(8,0,false);
    assert(!IsSoundPlaying(narrator.sound));
    start_firefight_wave(2);
    assert(!narratorChains[0].active);
    enemy_kill(4,0,false);
    players[0].invuln_timer=0;
    kill_player(0,4,false,false);
    assert(!narratorChains[0].active);
}

// Use separate ENet endpoints and the production game-event encoder/receiver.
// The remote console has two seats sharing one raylib sound.
static int cues;
static void hear(NetTransport *client,int peer,uint8_t channel,const uint8_t *bytes,size_t len,void *ctx) {
    NetReader r; NetPacketHeader h;
    net_reader_init(&r,bytes,len);
    assert(net_read_header(&r,&h) && h.type==NET_MSG_GAME_EVENT && channel==FPS_NET_CHANNEL_CONTROL);
    net_on_receive(client,peer,channel,bytes,len,ctx);
    assert(IsSoundPlaying(narrator.sound));
    StopSound(narrator.sound);
    net_on_receive(client,peer,channel,bytes,len,ctx);
    assert(!IsSoundPlaying(narrator.sound));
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
    sfxEnabled=false;
    memset(narratorChains,0,sizeof narratorChains);
    narrator_credit(0,4);
    narrator_credit(0,5);
    narrator_credit(0,6);
    assert(!IsSoundPlaying(narrator.sound));
    enet_host_flush(netTransport.host);
    sfxEnabled=true;
    netLocalPlayerCount=2;
    netLocalPlayerSlots[0]=1; netLocalPlayerSlots[1]=2;
    while(!cues && GetTime()<end) {
        net_transport_pump(&client,hear,NULL,NULL);
        WaitTime(.001);
    }
    assert(cues==1);
    net_transport_shutdown(&client);
    net_transport_shutdown(&netTransport);
}

int main(void) {
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(320,240,"Announcer regression");
    double start=GetTime();
    init_sfx();
    while(narrator.started && GetTime()-start<15) { narrator_update(); WaitTime(.001); }
    assert(narrator.sound.frameCount);
    debug_console_exec("narrator preview multi_kill");
    assert(IsSoundPlaying(narrator.sound));
    StopSound(narrator.sound);
    double before=GetTime();
    narrator_play();
    fprintf(stderr,"Cached playback submission: %.3f ms (%u device frames)\n",(GetTime()-before)*1000,narrator.sound.frameCount);
    StopSound(narrator.sound);
    chains();
    squad();
    shutdown_sfx();
    CloseWindow();
    puts("Announcer preview, kill chains, wave/death reset and squad playback passed");
}
