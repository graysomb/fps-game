#define VSWIN_LAN
#include "versus_victory_test.c"
#undef main
static bool joined;
static void receive(NetTransport*t,int peer,uint8_t channel,const uint8_t*data,size_t length,void*user){
 NetReader r;NetPacketHeader h;net_reader_init(&r,data,length);if(!net_read_header(&r,&h))return;
 net_on_receive(t,peer,channel,data,length,user);
 if(t->role==NET_ROLE_HOST&&h.type==NET_MSG_HELLO&&netPeerPlayerMask[peer])joined=true;
}
int main(int argc,char**argv){
 bool host=argc>1&&!strcmp(argv[1],"host");SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
 InitWindow(320,240,"Victory LAN");init_pbd_thread_pool();physicsBackend.requested=PHYSICS_BACKEND_CPU_ST;assert(initialize_physics_backend());
 gameMode=GAME_MODE_DEATHMATCH;multiplayerActivePlayers=2;currentWorldType=WORLD_TYPE_TEST;ResetGame();
 assert(net_transport_global_init());
 if(host){assert(net_transport_host(&netTransport,27942));net_set_host_local_players(1);netLobbyStarted=true;}
 else{netRequestedLocalPlayers=1;net_prepare_client_local_players(1);assert(net_transport_connect(&netTransport,"127.0.0.1",27942));}
 double start=GetTime(),next=start,last=start;bool aim=false,results=false,restarted=false;float observed=0;
 while(GetTime()-start<18){
  net_transport_pump(&netTransport,receive,net_on_connect,NULL);double now=GetTime();
  if(host&&joined&&!vswin_active()&&!results){players[1].kills=7;vswin_start(1);}
  if(now>=next){next=now+1./60;
   if(host){net_host_tick();if(vswin_live())vswin_tick(now-last);aim|=fabsf(vswin.yaw-205)<.01f;
    if(vswin.phase==VSWIN_RESULTS){if(!results){observed=vswin.elapsed;results=true;last=now;}
     else if(now-last>.5){netLobbyStarted=false;net_host_start_match();restarted=true;last=now;}}
   }else if(vswin_active()){
    assert(vswin.winner==1&&vswin.kills[1]==7);aim=true;
    if(vswin_live()){
     uint8_t bytes[64];NetWriter w;net_writer_init(&w,bytes,sizeof(bytes));net_write_header(&w,NET_MSG_VERSUS_AIM,0,netTransport.session_id,0);
     net_write_u32(&w,vswin.serial);net_write_u8(&w,1);net_write_f32(&w,205);net_write_f32(&w,15);
     net_transport_send(&netTransport,0,FPS_NET_CHANNEL_INPUT,bytes,w.length,false);
    }else{results=true;observed=vswin.elapsed;}
   }else if(results&&gameState==GAME_STATE_PLAYING){restarted=true;break;}
   if(!results)last=now;
  }
  if(host&&restarted&&now-last>1)break;
  WaitTime(.001);
 }
 fprintf(stderr,"LAN %s aim=%d results=%d elapsed=%.3f restart=%d\n",host?"host":"client",aim,results,observed,restarted);
 assert(aim&&results&&observed==10&&restarted);vswin_reset();net_transport_shutdown(&netTransport);net_transport_global_shutdown();clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();return 0;
}
