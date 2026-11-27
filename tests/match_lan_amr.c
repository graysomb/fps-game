// Drive the shipping frame loop on both ENet peers. Only scripted input and the
// starting positions/loadouts replace the keyboard and map spawn roll.
#define _DARWIN_C_SOURCE
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#include "raylib.h"
#include "../net_transport.h"
#include <assert.h>
static float match_dt(void) { return 1.0f/60; }
static bool match_frame(void);
static bool match_key(int key);
static void match_pump(NetTransport *t, NetReceiveFn receive, NetConnectFn connect, void *user);
static void match_window(int width, int height, const char *title) {
    (void)width; (void)height;
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(480, 270, title);
}
#define GetFrameTime match_dt
#define WindowShouldClose match_frame
#define InitWindow match_window
#define IsKeyPressed match_key
#define net_transport_pump match_pump
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#undef net_transport_pump
#undef IsKeyPressed
#undef InitWindow
#undef WindowShouldClose
#undef GetFrameTime
#include "match_amr_fixture.h"
#if defined(__APPLE__)
#include <OpenGL/gl3.h>
#else
#include <GL/gl.h>
#endif

enum { GX = -62, GZ = -58, PORT = 28376 };
static const float tunnelX = (GX + 7.5f) * .5f, wallX = 20.25f, clearX = 17.25f;
static bool host, passed, initialWorld, proxySeen, died, respawned, cutSeen, won, restart;
static int stage, clientShots[3];
static double lastShot;
static uint64_t tracked, wallIdentity;
static VoxelHit wall;
static double started, transition, frameStart;
enum { WINDOW_FRAMES=120 };
static double workMs[WINDOW_FRAMES];
static int workCount, proofFd=-1, probeIndex=-1, authorityFrames;
static bool measuring, sawResultScreen;
typedef struct PoseSample { uint64_t identity; uint32_t tick; Vector3 center; } PoseSample;

// The world packet replaces static construction with newly allocated dynamics.
// Identify a real surface voxel after wake and compare the two peers at a common
// snapshot tick. The file carries only the comparison data, outside ENet.
static void publish_pose(void) {
    if(probeIndex<0 || stage>4 || voxels[probeIndex].identity!=tracked) return;
    Voxel *v=&voxels[probeIndex];
    if (!v->simulate || !v->particles[0]) return;
    Vector3 center={0};
    for (int c=0;c<8;c++) center=v_add(center,v->particles[c]->pos);
    PoseSample sample={.identity=v->identity,.tick=netServerTick+1,.center=v_mul(center,.125f)};
    off_t offset=sizeof(tracked)+(sample.tick%256)*sizeof(sample);
    assert(pwrite(proofFd,&sample,sizeof sample,offset)==sizeof sample);
}
static void check_received_pose(void) {
    if(proxySeen || !netVoxelProxyCount || pread(proofFd,&tracked,sizeof tracked,0)!=sizeof tracked) return;
    int slot=net_proxy_find_slot(tracked,false);
    if(slot<0)return;
    NetVoxelProxy *p=&netVoxelProxies[netVoxelProxyMap[slot]];
    PoseSample sample;
    off_t offset=sizeof(tracked)+(p->last_tick%256)*sizeof(sample);
    if(pread(proofFd,&sample,sizeof sample,offset)!=sizeof sample ||
       sample.identity!=tracked || sample.tick!=p->last_tick)return;
    float distance=v_length(v_sub(p->center,sample.center));
    if(distance>.0001f)return;
    fprintf(stderr,"LAN_PROXY id=%llu tick=%u host=(%.5f,%.5f,%.5f) client=(%.5f,%.5f,%.5f)\n",
            (unsigned long long)tracked,sample.tick,sample.center.x,sample.center.y,sample.center.z,
            p->center.x,p->center.y,p->center.z);
    proxySeen=true;
}


static void change_stage(int next) {
    stage = next;
    transition = GetTime();
    fprintf(stderr, "%s stage=%d score=%d/%d players=%d voxels=%d proxies=%d\n",
            host ? "host" : "client", stage, players[1].kills, players[0].deaths,
            activePlayers, voxel_count, netVoxelProxyCount);
}
static bool match_key(int key) {
    return key == KEY_R && restart && host && gameState == GAME_STATE_GAMEOVER;
}
static void match_pump(NetTransport *t, NetReceiveFn receive, NetConnectFn connect, void *user) {
    net_transport_pump(t,receive,connect,user);
    if (host) {
        if (netHasPendingInput[1] && (netPendingInput[1].pressed & NET_INPUT_FIRE)) {
            Player aiming=players[1];
            aiming.yaw=netPendingInput[1].aim_yaw; aiming.pitch=netPendingInput[1].aim_pitch;
            Ray ray={aiming.pos,player_forward(&aiming)};
            float length=eqGuns[EQ_DMR].range;
            VoxelHit hit;
            if(rifle_shield_ray(ray,length,-1,1,&hit)) length=hit.t;
            int target=eq_actor_ray(1,ray,&length);
            fprintf(stderr,"LAN_AIM phase=%d seq=%u target=%d range=%.3f gun=%d matter=%.2f invuln=%.2f\n",
                    stage,netPendingInput[1].sequence,target,length,eq_gun(1),players[0].matter,players[0].invuln_timer);
        }
        return;
    }
    if (!netWorldReady || gameState!=GAME_STATE_PLAYING) return;
    // net_sample_local_input consumes this frame's input cache for prediction,
    // action handling and ENet's reliable delivery of pressed buttons.
    NetInputCommand c={.mouse_look=1};
    bool ready=stage>=1 && stage<=3 && players[1].kills==(stage==1 ? 0 : 1) &&
               GetTime()-transition > eqGuns[EQ_DMR].cooldown+.25f &&
               GetTime()-lastShot > 1.25 &&
               (stage!=2 || (workCount==WINDOW_FRAMES && authorityFrames==WINDOW_FRAMES));
    if (ready) {
        c.pressed=NET_INPUT_FIRE;
        c.held=NET_INPUT_FIRE;
        clientShots[stage-1]++;
        lastShot=GetTime();
        fprintf(stderr,"LAN_FIRE phase=%d attempt=%d shooterX=%.3f targetX=%.3f yaw=0 pitch=0\n",
                stage,clientShots[stage-1],players[1].pos.x,players[0].pos.x);
    }
    ctCommands[0]=c;
    ctCommandValid[0]=true;
}
static void place(float x, float eye, float shooterZ, float targetZ) {
    players[1].pos = (Vector3){x, eye, shooterZ};
    players[0].pos = (Vector3){x, eye, targetZ};
    players[0].vel = players[1].vel = (Vector3){0};
}
static int cell_identity(int x, int y, int z, uint64_t *identity) {
    int id = table_get_static_only(x,y,z);
    if (id < 0) return -1;
    *identity = voxels[id].identity;
    return id;
}
static void host_frame(void) {
    if (!stage && netPlayerReady[1] && net_lobby_can_start()) {
        gameMode=GAME_MODE_DEATHMATCH; currentWorldType=WORLD_TYPE_CROSSCUT;
        multiplayerActivePlayers=2; winningScore=2;
        net_host_start_match();
        assert(crosscut_versus() && crosscutCenterTrap>=0 && activePlayers==2);
        match_cover_create(GX,0,GZ);
        equipment[1].gun[0]=EQ_DMR; equipment[1].selected=0;
        players[0].invuln_timer=players[1].invuln_timer=0;
        players[0].matter=1;
        change_stage(1);
    }
    if (stage==1) {
        if (!players[1].kills) place(tunnelX,3.75f,-19,-30.5f);
        else {
            assert(players[1].kills==1 && players[0].deaths==1 && players[0].respawn_timer>0);
            died=true;
            match_cover_wake(1);
            change_stage(2);
        }
    } else if (stage==2 && gpuPhysics.sync_count>match_initial_syncs) {
        match_cover_verify();
        for (int i=0;i<voxel_count;i++) if(voxels[i].debugClusterTag==MATCH_SECONDARY_TAG) {
            if (!voxels[i].simulate || !voxels[i].particles[0]) continue;
#ifdef AMR_MAX_BODY_LEAVES
            if (!net_voxel_has_dynamic_pose(&voxels[i])) continue;
#endif
            probeIndex=i;tracked=voxels[i].identity;break;
        }
        assert(probeIndex>=0 && pwrite(proofFd,&tracked,sizeof tracked,0)==sizeof tracked);
        change_stage(3);
    } else if (stage==3 && players[0].respawn_timer<=0) {
        respawned=players[0].matter>1 && v_length(world_delta(players[0].pos,(Vector3){tunnelX,3.75f,-30.5f}))>2;
        assert(respawned);
        place(wallX,BASE_EYE_HEIGHT,22.5f,17.5f);
        assert(first_voxel_hit_detailed((Ray){players[1].pos,{0,0,-1}},4,-1,false,&wall));
        assert(cell_identity(wall.x,wall.y,wall.z,&wallIdentity)>=0);
        change_stage(4);
    } else if (stage==4) {
        place(wallX,BASE_EYE_HEIGHT,22.5f,17.5f);
        uint64_t id=0;
        if (cell_identity(wall.x,wall.y,wall.z,&id)<0 || id!=wallIdentity) {
            assert(players[1].kills==1 && players[0].matter==players[0].matterMax);
            cutSeen=true;
            players[0].matter=1;
            change_stage(5);
        }
    } else if (stage==5 && !won) {
        if (players[1].kills==1) place(clearX,BASE_EYE_HEIGHT,22.5f,17.5f);
        else if (gameState==GAME_STATE_GAMEOVER) {
            assert(winnerId==2 && players[1].kills==2 && players[0].deaths==2);
            won=true; change_stage(6);
        }
    } else if (stage==6 && GetTime()-transition>1.5) {
        restart=true;
        if (gameState==GAME_STATE_PLAYING && players[1].kills==0) {
            match_cover_verify_reset();
            uint64_t id;
            assert(cell_identity(wall.x,wall.y,wall.z,&id)>=0 && crosscutCenterTrap>=0);
            change_stage(7);
        }
    } else if (stage==7 && GetTime()-transition>3) passed=true;
}
static void client_frame(void) {
    if (!netLobbyStarted && netTransport.connected && netTransport.local_player_slot>=0 && !netPlayerReady[1]) net_send_ready(true);
    if (!netWorldReady) return;
    check_received_pose();
    int score=players[1].kills;
    uint64_t initialId;
    if (!stage && netLocalPlayerSlots[0]==1 && fabsf(players[0].pos.x-tunnelX)<.1f &&
        cell_identity(GX,0,GZ,&initialId)>=0 && table_get_static_only(GX+7,7,GZ+15)<0) {
        uint64_t check;
        assert(cell_identity(GX+5,7,GZ+15,&check)>=0);
        initialWorld=true; change_stage(1);
    }
    if (stage==1 && score==1 && players[0].respawn_timer>0) died=true;
    if (stage==1 && died && score==1 && players[0].respawn_timer<=0 &&
        fabsf(players[0].pos.x-wallX)<.1f) {
        respawned=true;
        Ray ray={{wallX,BASE_EYE_HEIGHT,22.5f},{0,0,-1}};
        assert(first_voxel_hit_detailed(ray,4,-1,false,&wall));
        assert(cell_identity(wall.x,wall.y,wall.z,&wallIdentity)>=0);
        change_stage(2);
    }
    if (stage==2 && fabsf(players[0].pos.x-clearX)<.1f && score==1) {
        uint64_t id;
        if (cell_identity(wall.x,wall.y,wall.z,&id)<0 || id!=wallIdentity) {
            cutSeen=true; change_stage(3);
        }
    }
    if (stage==3 && score==2 && players[0].deaths==2) { won=true; change_stage(4); }
    if (stage==4 && !score && players[0].deaths==0 && table_get_static_only(GX,0,GZ)<0 &&
        tracked && net_proxy_find_slot(tracked,false)<0) {
        uint64_t id;
        assert(cell_identity(wall.x,wall.y,wall.z,&id)>=0);
        assert(initialWorld && proxySeen && died && respawned && cutSeen && won && clientShots[0] && clientShots[1] && clientShots[2]);
        passed=true;
    }
}
static bool match_frame(void) {
    if (measuring && workCount<WINDOW_FRAMES) glFinish();
    double now=GetTime();
    if (!started) { started=now; SetTargetFPS(0); }
    if (measuring && workCount<WINDOW_FRAMES) {
        workMs[workCount++]=(now-frameStart)*1000;
        if(host && workCount==WINDOW_FRAMES)
            assert(pwrite(proofFd,&workCount,sizeof workCount,16384)==sizeof workCount);
    }
    if(!host && stage==2) (void)pread(proofFd,&authorityFrames,sizeof authorityFrames,16384);
    if(gameState==GAME_STATE_GAMEOVER)sawResultScreen=true;

    if (host) host_frame(); else client_frame();
    if(host) publish_pose();
    measuring=host ? stage==4 : stage==2;
    if (!passed && GetTime()-started>90) {
        fprintf(stderr,"timeout role=%s stage=%d ready=%d connected=%d world=%d x=%g,%g y=%g,%g kills=%d deaths=%d shots=%d proxy=%d state=%d\n",
                host?"host":"client",stage,netPlayerReady[1],netTransport.connected,netWorldReady,
                players[0].pos.x,players[1].pos.x,players[0].pos.y,players[1].pos.y,players[1].kills,
                players[0].deaths,clientShots[0]+clientShots[1]+clientShots[2],proxySeen,gameState);
        return true;
    }
    double remaining=match_dt()-(GetTime()-frameStart);
    if(remaining>0)WaitTime(remaining);
    frameStart=GetTime();
    return passed;
}
static int pair(const char *app) {
    char name[]="/tmp/fps-lan-pose-XXXXXX";
    int fd=mkstemp(name);assert(fd>=0);close(fd);
    assert(setenv("FPS_MATCH_POSE_FILE",name,1)==0);
    pid_t peers[2];
    for(int i=0;i<2;i++) {
        peers[i]=fork();assert(peers[i]>=0);
        if(!peers[i]) { execl(app,app,i?"client":"host",(char*)NULL); _exit(127); }
    }
    int result=0;
    for(int i=0;i<2;i++) {
        int status;assert(waitpid(peers[i],&status,0)==peers[i]);
        if(!WIFEXITED(status) || (WEXITSTATUS(status)!=0 && WEXITSTATUS(status)!=3)) result=1;
        else if (!result && WEXITSTATUS(status)==3) result=3;
    }
    unlink(name);
    return result;
}
int main(int argc,char **argv) {
    if(argc==2 && !strcmp(argv[1],"pair")) return pair(argv[0]);
    if (argc!=2 || (strcmp(argv[1],"host") && strcmp(argv[1],"client"))) return 2;
    host=!strcmp(argv[1],"host");
    const char *proof=getenv("FPS_MATCH_POSE_FILE");
    if(!proof){fprintf(stderr,"Run %s pair to provide the shared comparison file.\n",argv[0]);return 2;}
    proofFd=open(proof,O_RDWR);assert(proofFd>=0);
    char endpoint[64];
    snprintf(endpoint,sizeof endpoint,host?"--lan-host=%d":"--lan-connect=127.0.0.1:%d",PORT);
    char *args[]={argv[0],endpoint,"--physics=auto"};
    int code=fps_application_main(3,args);
    fprintf(stderr,"%s %s opening=%d dynamicProxy=%d respawn=%d cut=%d won=%d\n",argv[1],
            passed?"PASS":"FAIL",host?died:initialWorld,proxySeen,respawned,cutSeen,won);
    fprintf(stderr,"%s resultScreen=%d timedFrames=%d\n",argv[1],sawResultScreen,workCount);
    if(passed)assert(workCount==WINDOW_FRAMES);
    for(int i=0;i<workCount;i++)fprintf(stderr,"LAN_FRAME_MS %s %.6f\n",argv[1],workMs[i]);
    close(proofFd);
    return code ? code : !passed ? 1 : host ? match_cover_result() : 0;
}
