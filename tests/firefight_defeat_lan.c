#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
bool ffTestReviveHeld[4];
static bool joined;
static void receive(NetTransport *t,int peer,uint8_t channel,const uint8_t *data,size_t length,void *user){
    NetReader r;NetPacketHeader h;net_reader_init(&r,data,length);
    if(!net_read_header(&r,&h))return;
    net_on_receive(t,peer,channel,data,length,user);
    if(t->role==NET_ROLE_HOST&&h.type==NET_MSG_HELLO&&netPeerPlayerMask[peer]){
        net_host_start_match();gameState=GAME_STATE_PLAYING;joined=true;
    }
}
int main(int argc,char **argv){
    bool host=argc>1&&!strcmp(argv[1],"host"),defeated=false,watched=false,results=false,restarted=false,moved=false;
    SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(640,360,"Defeat LAN regression");SetExitKey(KEY_NULL);
    character_renderer_init();weapon_renderer_init();duck_renderer_init(NULL);
    gameMode=GAME_MODE_FIREFIGHT;firefightFoundry=true;firefightPractice=false;
    multiplayerActivePlayers=1;ResetGame();assert(net_transport_global_init());
    if(host){assert(net_transport_host(&netTransport,27944));net_set_host_local_players(1);netLobbyStarted=false;gameState=GAME_STATE_LOBBY;}
    else{netRequestedLocalPlayers=1;net_prepare_client_local_players(1);assert(net_transport_connect(&netTransport,"127.0.0.1",27944));}
    double start=GetTime(),at=-1,last=start,finished=-1;
    uint32_t defeatGeneration=0;
    while(GetTime()-start<60){
        net_transport_pump(&netTransport,receive,net_on_connect,NULL);
        double now=GetTime();float dt=(float)(now-last);last=now;
        if((host&&joined)||(!host&&netWorldReady)){
            if(at<0)at=now;
            if(host&&now-at>5&&!defeated){
                firefightWave=7;firefightWaveState=FIREFIGHT_STATE_DEFEAT;
                firefightScore=1234;firefightKillsTotal=42;gameState=GAME_STATE_GAMEOVER;defeated=true;
            }
            if(host)net_host_tick();
            if(ffloss.phase==FFLOSS_MOVIE&&ffloss.elapsed<2){
                int local=netLocalPlayerSlots[0];ffloss_move(local,(Vector2){1,0},dt);
            }
            ffloss_frame(dt);
            if(ffloss.phase==FFLOSS_MOVIE){
                assert(gameState==GAME_STATE_GAMEOVER&&firefightWaveState==FIREFIGHT_STATE_DEFEAT);
                assert(firefightWave==7&&firefightScore==1234&&firefightKillsTotal==42);
                watched=true;defeatGeneration=fpGeneration;
                moved|=Vector2Length(ffloss.offset[host?1:0])>.1f;
            }
            if(ffloss.phase==FFLOSS_RESULTS){
                assert(watched&&ffloss.elapsed>=10);results=true;
                for(int i=0;i<4;i++)assert(!ffloss.ratImages[i].id);
                if(finished<0)finished=now;
            }
            if(host&&results&&now-finished>8&&!restarted){
                ResetGame();gameState=GAME_STATE_PLAYING;fp_network_reset();
                assert(fpGeneration!=defeatGeneration&&ffloss.phase==FFLOSS_NONE);restarted=true;
            }
            if(!host&&results&&gameState==GAME_STATE_PLAYING&&ffloss.phase==FFLOSS_NONE){
                assert(fpGeneration!=defeatGeneration);restarted=true;break;
            }
            if(host&&restarted&&now-finished>23)break;
        }
        WaitTime(.008);
    }
    fprintf(stderr,"Defeat LAN %s: watched=%d results=%d restart=%d state=%d phase=%d ready=%d connected=%d generation=%u previous=%u\n",host?"host":"client",watched,results,restarted,gameState,ffloss.phase,netWorldReady,netTransport.connected,fpGeneration,defeatGeneration);
    assert(watched&&results&&restarted&&moved);
    ffloss_reset();net_transport_shutdown(&netTransport);net_transport_global_shutdown();
    camp_shutdown();duck_renderer_shutdown();character_renderer_shutdown();weapon_renderer_shutdown();CloseWindow();return 0;
}
