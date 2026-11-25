#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>

enum { span=12, layers=2, width=3, deckY=10, pieces=span*layers*width };
static bool elbow;
static const float dt=1.f/60;
static const Color deckColor={110,200,211,255};
static const Vector3 aimPoint={4.25f,5.25f,1.f};
static const Camera3D camera={{7.6f,7.4f,12},{2.4f,3.1f,0},{0,1,0},38};

static void build_platform(int tier,bool live,bool mixed,bool supported) {
    debug_reset_world();
    for(int x=-2;supported && x<=0;x++)for(int y=0;y<deckY+layers;y++)for(int z=-1;z<width-1;z++)
        assert(debug_add_cell(x,y,z,true,false,(Color){134,151,163,255},DEBUG_SUPPORT_TAG)>=0);
    for(int x=1;x<=span;x++)for(int y=deckY;y<deckY+layers;y++)for(int z=-1;z<width-1;z++) {
        bool turn=elbow && x>span/2;
        int gx=turn?span/2-1+z:x;
        int gz=turn?x-span/2+1:z;
        int id=debug_add_cell(gx,y,gz,!live,live,deckColor,DEBUG_TEST_TAG);
        assert(id>=0);
        voxels[id].strength=mixed && x==2?VOXEL_FRAGILE:tier;
        if(live)glue_neighbor_faces_for_voxel(id);
    }
    debug_rebuild_world_state();
}

static bool tip_cell(const Voxel *v) {
    return v->debugClusterTag==DEBUG_TEST_TAG &&
           (elbow?v->orig_min_gz==span/2+1:v->orig_min_gx==span);
}
static float tip_y(void) {
    float sum=0; int count=0;
    for(int i=0;i<voxel_count;i++)if(tip_cell(&voxels[i])){
        sum+=voxels[i].pos.y;count++;
    }
    return count?sum/count:0;
}

// A uniform acceleration on the exposed end face, once per unique particle.
static void pull_tip(float acceleration) {
    int stamp=++particle_sync_stamp;
    for(int i=0;i<voxel_count;i++) {
        Voxel *v=&voxels[i];
        if(!tip_cell(v))continue;
        for(int c=0;c<8;c++){
            if(!(c & (elbow?4:1)))continue;
            Particle *p=v->particles[c];
            if(!p || p->sync_stamp==stamp)continue;
            p->sync_stamp=stamp;
            if(elbow)p->vel.z+=.8f*acceleration*dt;
            else p->vel.x+=.8f*acceleration*dt;
            p->vel.y-=.6f*acceleration*dt;
        }
    }
}

static int count_deck(bool fallen) {
    int count=0;
    for(int i=0;i<voxel_count;i++)if(voxels[i].debugClusterTag==DEBUG_TEST_TAG &&
        (!fallen || voxels[i].pos.y < (deckY-1)*VOXEL_SIZE))count++;
    return count;
}

int main(int argc,char **argv) {
    assert(parse_physics_arguments(argc,argv));
    const char *scene=getenv("STRENGTH_SCENE"),*dir=getenv("STRENGTH_FRAMES");
    int tier=atoi(getenv("STRENGTH_TIER"));bool rocket=!strcmp(scene,"rocket"), mixed=!strcmp(scene,"mixed");
    SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(384,336,"Voxel strength comparison");init_pbd_thread_pool();assert(initialize_physics_backend());
    gameState=GAME_STATE_PLAYING;activePlayers=1;worldPeriodic=false;worldFloorHalfSize=50;
    players[0].pos=v_add(aimPoint,(Vector3){0,0,7});players[0].matter=players[0].matterMax=100;
    eq_reset(0);equipment[0].gun[0]=EQ_ROCKET;equipment[0].selected=0;
    elbow=!strcmp(scene,"elbow");
    bool freeSpan=!strcmp(scene,"free");
    build_platform(tier,!rocket,mixed,!freeSpan);
    RenderTexture2D rt={0};if(dir){voxel_ca_init();rt=LoadRenderTexture(384,336);}
    float initial=tip_y(),firstLoad=-1,load=0,earlyDrop=0;int deleted=0,impact=-1,firstX=-1;
    for(int tick=0;tick<216+(rocket?27:0);tick++){
        if(tick==30 && rocket)assert(eq_fire(0));
        if(tick>=30 && tick<174+(rocket?27:0) && !(impact>=0 && tick>impact && tick<=impact+27)) {
            if(!rocket && !freeSpan){load=(tick-29)*12.f;pull_tip(load);}
            bool flying=eqRockets[0].active;
            eq_tick(dt);
            if(flying && !eqRockets[0].active){impact=tick;deleted=pieces-count_deck(false);}
            if(impact!=tick)simulate_voxel_pbd_steps(dt,1);
            assert(physicsBackend.active==physicsBackend.requested);
            if(tick==46)earlyDrop=initial-tip_y();
            if(!rocket && firstLoad<0)for(int i=0;i<voxel_count;i++){
                Voxel *v=&voxels[i];
                if(v->debugClusterTag==DEBUG_TEST_TAG && !v->vgs_active){
                    firstLoad=load;firstX=v->orig_min_gx;break;
                }
            }
        }
        if(!dir || tick%3)continue;
        voxel_render_frame++;drawViewPlayerIndex=-1;
        BeginTextureMode(rt);ClearBackground((Color){36,49,62,255});BeginMode3D(camera);
        DrawPlane((Vector3){0,-.02f,0},(Vector2){80,80},(Color){68,81,89,255});
        for(int k=-12;k<=12;k+=2){
            Color line={87,100,108,255};
            DrawLine3D((Vector3){k,0,-12},(Vector3){k,0,12},line);
            DrawLine3D((Vector3){-12,0,k},(Vector3){12,0,k},line);
        }
        DrawVoxels(camera);
        if(!rocket)DrawLine3D((Vector3){0,initial,1.05f},(Vector3){8,initial,1.05f},GOLD);
        if(rocket && impact<0)DrawSphere(aimPoint,.08f,GOLD);
        if(eqRockets[0].active)DrawCylinderEx(eqRockets[0].pos,v_add(eqRockets[0].pos,(Vector3){0,0,.65f}),.09f,.025f,8,ORANGE);
        if(impact>=0 && tick-impact<27)DrawSphereWires(aimPoint,.13f,8,12,GOLD);
        EndMode3D();
        DrawRectangle(0,297,384,39,(Color){29,41,51,255});
        DrawText(voxel_strength_name(tier),16,12,24,RAYWHITE);
        const char *metric=rocket?(impact>=0?TextFormat("%d deleted   /   %d fallen",deleted,count_deck(true)):"Rocket aimed at gold mark"):
            TextFormat("Tip drop  %.2f m",initial-tip_y());
        DrawText(metric,16,306,17,RAYWHITE);
        if(!rocket)DrawText(firstLoad<0?TextFormat("Tip load  %.0f m/s^2",load):TextFormat("First break  %.0f m/s^2",firstLoad),16,43,16,GOLD);
        EndTextureMode();Image im=LoadImageFromTexture(rt.texture);ImageFlipVertical(&im);
        assert(ExportImage(im,TextFormat("%s/frame-%03d.png",dir,tick/3)));UnloadImage(im);
    }
    printf("%s %s %s  early_drop=%.4f first_load=%.0f final_drop=%.4f first_column=%d deleted=%d fallen=%d impact_tick=%d\n",
        physics_backend_name(physicsBackend.active),scene,voxel_strength_name(tier),earlyDrop,firstLoad,initial-tip_y(),firstX,deleted,count_deck(true),impact);
    if(rocket)assert(impact>=0 && deleted>0);
    else if(freeSpan)assert(earlyDrop>.25f && count_deck(true)==pieces);
    else if(mixed)assert(firstX==2);
    else if(tier==VOXEL_REINFORCED)assert(firstLoad<0 && initial-tip_y()>0 && initial-tip_y()<(elbow?2.25f:2.8f));
    else assert(firstLoad>0);
    if(dir){UnloadRenderTexture(rt);voxel_ca_shutdown();}
    clear_world_voxels();gpu_physics_shutdown();shutdown_pbd_thread_pool();CloseWindow();
}
