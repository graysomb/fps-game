#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
bool ffTestReviveHeld[4];

static void fixture(void){
    enemy_cleanup(true);clear_all_chunks();clear_world_voxels();init_static_hash();
    memset(players,0,sizeof(players));memset(enemySpecial,0,sizeof(enemySpecial));
    gameMode=GAME_MODE_FIREFIGHT;gameState=GAME_STATE_PLAYING;firefightHumans=1;activePlayers=5;
    worldPeriodic=false;worldFloorHalfSize=40;netTransport.role=NET_ROLE_OFFLINE;
    for(int i=0;i<MAX_COMBATANTS;i++){players[i].respawn_timer=9999;combatantLife[i]=LIFE_UNUSED;combatantTeam[i]=i<4?0:1;}
    players[0].pos=(Vector3){0,2,-18};players[0].respawn_timer=0;players[0].matter=100;combatantLife[0]=LIFE_ALIVE;
    enemy_lab_spawn(4,ENEMY_TYPE_LOBBER,(Vector3){0,2,0});enemySpecial[4].target=0;
}
static float closest_approach(Vector3 from,Vector3 target,Vector3 velocity,float *apex){
    float nearest=FLT_MAX,dt=PBD_MAX_STEP_DT/PBD_SUBSTEPS;*apex=from.y;
    for(int n=0;n<480*PBD_SUBSTEPS;n++){
        velocity=v_mul(velocity,VELOCITY_DAMPING);velocity.y-=GRAVITY*dt;from=v_add(from,v_mul(velocity,dt));
        *apex=fmaxf(*apex,from.y);nearest=fminf(nearest,v_length(world_delta(target,from)));
    }
    return nearest;
}
static void trajectories(void){
    fixture();Vector3 from={0,3,-3},extent={.75f,.75f,.75f},velocity;bool direct;float apex;
    assert(enemy_throw_velocity(4,from,players[0].pos,extent,&velocity,&direct)&&direct);
    assert(closest_approach(from,players[0].pos,velocity,&apex)<.05f&&apex<4);
    add_static_box_at_grid(-10,10,0,9,-20,-20,GRAY);init_static_hash();rebuild_voxel_hash();
    assert(enemy_throw_velocity(4,from,players[0].pos,extent,&velocity,&direct)&&!direct);
    assert(closest_approach(from,players[0].pos,velocity,&apex)<.05f&&apex>=7);
    clear_world_voxels();init_static_hash();
    add_static_box_at_grid(1,1,0,7,-20,-20,GRAY);init_static_hash();rebuild_voxel_hash();
    assert(enemy_clear_line(players[4].pos,players[0].pos));
    assert(enemy_throw_velocity(4,from,players[0].pos,extent,&velocity,&direct)&&!direct);
    clear_world_voxels();init_static_hash();worldPeriodic=true;
    players[4].pos=(Vector3){38,2,0};players[0].pos=(Vector3){-35,2,0};from=(Vector3){39,3,0};
    assert(enemy_throw_velocity(4,from,players[0].pos,extent,&velocity,&direct)&&direct&&velocity.x>0);
    assert(closest_approach(from,players[0].pos,velocity,&apex)<.05f);
    puts("Direct aim, covered lob, full-payload clearance and periodic targeting PASS");
}
static void held_payload(void){
    for(int cover=0;cover<2;cover++){
    fixture();int root=voxel_count;
    for(int x=-1;x<=0;x++)for(int y=5;y<=6;y++)for(int z=-7;z<=-6;z++)addVoxel((x+.5f)*.5f,(y+.5f)*.5f,(z+.5f)*.5f,false,true,BROWN,0);
    rebuild_voxel_hash();for(int v=root;v<voxel_count;v++)glue_neighbor_faces_for_voxel(v);
    players[4].goldTetherCharged=true;acquire_tether_hit(4,root,(Vector3){0,0,1});assert(players[4].tetherHolding);
    enemySpecial[4].aim=(Vector3){0,2,-18};players[0].pos=(Vector3){4,2,-18};
    if(cover){add_static_box_at_grid(-10,12,0,9,-20,-20,GRAY);init_static_hash();rebuild_voxel_hash();}
    assert(enemy_launch(4));assert(!players[4].tetherHolding);
    EnemyLob *lob=&enemyLobs[MAX_COMBATANTS*2-1];assert(lob->count==8&&Vector3Distance(lob->target,players[0].pos)<.001f);
    int v=enemy_voxel(lob->ids[0]);assert(v>=0&&voxels[v].vel.x>0&&voxels[v].vel.z<0);
    if(cover)assert(voxels[v].vel.y>10);
    else{
        assert(voxels[v].vel.z<-20&&voxels[v].vel.y<10);float nearest=FLT_MAX;
        for(int step=0;step<60;step++){
            simulate_voxel_pbd_steps(1.f/60,2);Vector3 center={0};
            for(int k=0;k<lob->count;k++){int member=enemy_voxel(lob->ids[k]);assert(member>=0);center=v_add(center,voxels[member].pos);}
            center=v_mul(center,1.f/lob->count);nearest=fminf(nearest,v_length(world_delta(players[0].pos,center)));
        }
        printf("Actual launched group closest approach: %.3f m\n",nearest);assert(nearest<1.5f);
    }
    }
    puts("Held group exclusion, current target aim, physical flight and release-time cover recheck PASS");
}
int main(void){
    SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);InitWindow(320,240,"Lobber throws");
    init_pbd_thread_pool();physicsBackend.requested=PHYSICS_BACKEND_CPU_ST;assert(initialize_physics_backend());
    trajectories();held_payload();enemy_cleanup(true);clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();return 0;
}
