#define TETHER_GRAPPLE_LAN
#include "tether_grapple_test.c"
static bool joined,sawStair,predictedStair;
static void receive(NetTransport *t,int peer,uint8_t channel,const uint8_t *data,size_t length,void *user){
    NetReader reader;NetPacketHeader header;net_reader_init(&reader,data,length);
    if(!net_read_header(&reader,&header))return;
    net_on_receive(t,peer,channel,data,length,user);
    if(t->role==NET_ROLE_HOST && header.type==NET_MSG_HELLO && netPeerPlayerMask[peer]){
        players[1].pos=(Vector3){-.6f,BASE_EYE_HEIGHT,.25f};players[1].vel=(Vector3){0};
        players[1].respawn_timer=0;players[1].onGround=true;joined=true;
    }
    if(t->role==NET_ROLE_CLIENT){
        sawStair|=players[1].pos.x>.5f && players[1].pos.y>1.49f && players[1].onGround;
    }
}
int main(int argc,char **argv){
    bool host=argc>1&&!strcmp(argv[1],"host");SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);
    SetConfigFlags(FLAG_WINDOW_HIDDEN);InitWindow(320,240,"Grapple LAN");
    init_pbd_thread_pool();
#if defined(GRAPHICS_API_OPENGL_43)
    physicsBackend.requested=PHYSICS_BACKEND_GPU_GL43;
#else
    physicsBackend.requested=PHYSICS_BACKEND_CPU_ST;
#endif
    assert(initialize_physics_backend());
    gameMode=GAME_MODE_DEATHMATCH;multiplayerActivePlayers=2;currentWorldType=WORLD_TYPE_TEST;ResetGame();fixture();
    for(int x=0;x<24;x++)for(int y=0;y<=x/6;y++)for(int z=-2;z<=2;z++)assert(add_static_voxel_at_grid(x,y,z,GRAY,0)>=0);
    rebuild_static_hash_if_dirty();rebuild_voxel_hash();
    players[0].pos.x=20;players[1].pos=(Vector3){-.6f,BASE_EYE_HEIGHT,.25f};
    assert(net_transport_global_init());
    if(host){assert(net_transport_host(&netTransport,27942));net_set_host_local_players(1);netLobbyStarted=true;}
    else{netRequestedLocalPlayers=1;net_prepare_client_local_players(1);assert(net_transport_connect(&netTransport,"127.0.0.1",27942));}
    double start=GetTime(),begin=-1,next=start;uint32_t sequence=0;bool hostStepped=false;
    while(GetTime()-start<8){
        net_transport_pump(&netTransport,receive,net_on_connect,NULL);double now=GetTime();
        if((host&&joined)||(!host&&netWorldReady)){
            if(begin<0)begin=now;float age=now-begin;
            if(host){if(now>=next){next=now+1./60;net_host_tick();prepare_tether_forces();simulate_voxel_pbd_steps(1.f/60,1);}
                hostStepped|=players[1].pos.x>.5f && players[1].pos.y>1.49f && players[1].onGround;
                if(age>3)break;
            }else if(now>=next){
                next=now+1./60;NetInputCommand command={.sequence=++sequence,.mouse_look=true};
                if(age<1.3f)command.move_x=32767;
                uint8_t packet[128];NetWriter w;net_writer_init(&w,packet,sizeof(packet));
                net_write_header(&w,NET_MSG_INPUT,0,netTransport.session_id,0);net_write_u8(&w,netLocalPlayerSlots[0]);net_write_input(&w,&command);
                net_transport_send(&netTransport,0,FPS_NET_CHANNEL_INPUT,packet,w.length,false);
                net_apply_movement_command(&players[1],&command,1.f/60);
                net_integrate_player(&players[1],1.f/60,true);
                predictedStair|=players[1].onGround && players[1].pos.y>1.49f && players[1].pos.x>.5f;
                if(age>2.7f)break;
            }
        }
        WaitTime(.001);
    }
    if(host){assert(joined && hostStepped);puts("Stairs LAN host passed");}
    else{assert(sawStair && predictedStair);puts("Stairs LAN client snapshots and prediction passed");}
    net_transport_shutdown(&netTransport);net_transport_global_shutdown();clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();return 0;
}
