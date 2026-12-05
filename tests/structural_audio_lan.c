/* Run two copies: structural_audio_lan host --physics=gpu-metal, then
 * structural_audio_lan client. A muted host releases the real Foundry pillar.
 * Only the second couch seat on the client is close enough to hear it. */
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>

static int received;
static double rightEnergy, leftEnergy;

static void receive(NetTransport *transport,int peer,uint8_t channel,const uint8_t *data,size_t size,void *ctx) {
    NetReader reader;
    NetPacketHeader header;
    net_reader_init(&reader,data,size);
    assert(net_read_header(&reader,&header));
    if (header.type==NET_MSG_STRUCTURAL_AUDIO) players[2].yaw=received<5?0:180;
    net_on_receive(transport,peer,channel,data,size,ctx);
    if (header.type!=NET_MSG_STRUCTURAL_AUDIO || !structuralReceived || structuralReceivedTick!=header.server_tick) return;
    unsigned write=atomic_load(&structuralWrite);
    net_on_receive(transport,peer,channel,data,size,ctx);
    assert(atomic_load(&structuralWrite)==write);
    float samples[2*STRUCT_RATE/STRUCT_NET_RATE];
    structural_render(samples,STRUCT_RATE/STRUCT_NET_RATE);
    for (int i=0;i<STRUCT_RATE/STRUCT_NET_RATE;++i) {
        double l=samples[i*2],r=samples[i*2+1];
        if (players[2].yaw==0) rightEnergy+=r*r-l*l;
        if (players[2].yaw==180) leftEnergy+=l*l-r*r;
    }
    ++received;
}

int main(int argc,char **argv) {
    assert(argc>=2 && parse_physics_arguments(argc,argv));
    bool host=!strcmp(argv[1],"host");
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(320,240,"LAN structural audio");
    init_pbd_thread_pool();
    if (host) assert(initialize_physics_backend());
    clear_world_voxels();
    init_static_hash();
    worldPeriodic=false;
    worldFloorHalfSize=40;
    gameMode=GAME_MODE_FIREFIGHT;
    firefightFoundry=true;
    firefightHumans=3;
    if (host) {
        assert(net_transport_host(&netTransport,27963));
        net_set_host_local_players(1);
        foundry_selection_seed(1);
        buildFoundryHoldout();
        netLastStaticGenerationSent=staticHashGeneration;
        netLobbyStarted=true;
        sfxEnabled=false;
    } else {
        netRequestedLocalPlayers=2;
        net_prepare_client_local_players(2);
        assert(net_transport_connect(&netTransport,"127.0.0.1",27963));
        structural_configure_filters();
    }
    int tick=0;
    bool released=false, sentReadyInput=false;
    double start=GetTime();
    while (GetTime()-start<25) {
        net_transport_pump(&netTransport,receive,net_on_connect,NULL);
        if (host && (netHasPendingInput[2] || tick>0)) {
            gameState=GAME_STATE_PLAYING;
            if (tick==0) {
                FoundryTrap *t=&foundryTraps[3];
                assert(t->kind==FOUNDRY_PILLAR);
                Vector3 trigger={(t->rx+.5f)*VOXEL_SIZE,(t->ry+.5f)*VOXEL_SIZE,(t->rz+.5f)*VOXEL_SIZE};
                players[0].pos=players[1].pos=v_add(trigger,(Vector3){-80,0,0});
                players[2].pos=v_add(trigger,(Vector3){-12,1.6f,0});
                players[2].respawn_timer=0;
            }
            if (tick==20) {
                FoundryTrap *t=&foundryTraps[3];
                assert(foundry_trap_hit(table_get_static_only(t->rx,t->ry,t->rz),2,false));
                foundry_traps_prepare();
                released=t->active;
            }

            simulate_voxel_pbd_steps(1.f/60,1);
            for (int i=0;i<structuralCount;++i)
                assert(!structuralProbes[i].gain[0] && !structuralProbes[i].gain[1]);
            net_host_tick();
            if (++tick==360) break;
        } else if (!host && netWorldReady) {
            if (!sentReadyInput) {
                NetInputCommand command={.sequence=1};
                uint8_t packet[128];
                NetWriter w;
                net_writer_init(&w,packet,sizeof(packet));
                net_write_header(&w,NET_MSG_INPUT,0,netTransport.session_id,0);
                net_write_u8(&w,2);
                net_write_input(&w,&command);
                sentReadyInput=net_transport_send(&netTransport,0,FPS_NET_CHANNEL_INPUT,packet,w.length,true);
            }
            structuralPlaying=true; /* Device callback replaced by deterministic capture. */
            if (netServerTick>=350) break;
        }
        WaitTime(1.f/60);
    }
    if (host) assert(released && tick==360);
    else {
        fprintf(stderr,"Received %d frames; directional energy before/after turn %.3f/%.3f\n",received,rightEnergy,leftEnergy);
        assert(received>10 && rightEnergy>0 && leftEnergy>0);
    }
    structuralPlaying=false;
    net_transport_shutdown(&netTransport);
    clear_world_voxels();
    shutdown_pbd_thread_pool();
    gpu_physics_shutdown();
    CloseWindow();
}
