// Run with STRESS_PLATFORMS set to a multiple of eight and --physics=cpu-mt or gpu-metal.
// CSV on stdout. Each sample includes one fixed tick and one completed 1280x720 world draw.
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
#ifdef __APPLE__
#include <OpenGL/gl3.h>
#elif defined(_WIN32)
__declspec(dllimport) void __stdcall glFinish(void);
#else
#include <GL/gl.h>
#endif

enum { max_platforms=512, face_cells=6 };

int main(int argc,char **argv) {
    if(!parse_physics_arguments(argc,argv))return 2;
    int count=getenv("STRESS_PLATFORMS")?atoi(getenv("STRESS_PLATFORMS")):64;
    if(count<8 || count>max_platforms || count%8)return 2;
    const char *material=getenv("STRESS_MATERIAL");
    int strength=VOXEL_REINFORCED;
    if(material) {
        if(!strcmp(material,"fragile"))strength=VOXEL_FRAGILE;
        else if(!strcmp(material,"standard"))strength=VOXEL_STANDARD;
        else if(strcmp(material,"reinforced"))return 2;
    }
    SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(1280,720,"Loaded platform field");init_pbd_thread_pool();
    if(!initialize_physics_backend())return 1;
    debug_reset_world();worldPeriodic=false;worldFloorHalfSize=128;activePlayers=0;
    int tips[max_platforms*face_cells],tipCount=0,roots[max_platforms*face_cells],rootCount=0;
    for(int i=0;i<count;i++) {
        int ox=(i%8-4)*16,oz=(i/8-count/16)*6;
        for(int y=0;y<12;y++)for(int z=0;z<3;z++)
            if(debug_add_cell(ox,y,oz+z,true,false,GRAY,DEBUG_SUPPORT_TAG)<0)return 1;
        for(int x=1;x<=12;x++)for(int y=10;y<12;y++)for(int z=0;z<3;z++) {
            int id=debug_add_cell(ox+x,y,oz+z,false,true,SKYBLUE,DEBUG_TEST_TAG);
            if(id<0)return 1;
            voxels[id].strength=strength;
            glue_neighbor_faces_for_voxel(id);
            if(x==1)roots[rootCount++]=id;
            if(x==12)tips[tipCount++]=id;
        }
    }
    debug_rebuild_world_state();voxel_ca_init();
    Camera3D camera={{4,48,44},{0,2,0},{0,1,0},49,CAMERA_PERSPECTIVE};
    RenderTexture2D rt=LoadRenderTexture(1280,720);
    puts("phase,frame,total_ms,physics_ms,draw_ms");
    for(int frame=0;frame<144;frame++){
        double start=GetTime();
        if(frame==72)for(int i=0;i<rootCount;i++)break_face_link(&voxels[roots[i]],1);
        if(frame<72){
            int stamp=++particle_sync_stamp;
            for(int i=0;i<tipCount;i++)for(int c=1;c<8;c+=2){
                Particle *p=voxels[tips[i]].particles[c];
                if(p->sync_stamp!=stamp){p->sync_stamp=stamp;p->vel.y-=30.f/60.f;}
            }
        }
        simulate_voxel_pbd_steps(1.f/60,1);
        if(physicsBackend.active!=physicsBackend.requested)return 1;
        double simulated=GetTime();
        voxel_render_frame++;drawViewPlayerIndex=-1;
        BeginTextureMode(rt);ClearBackground(DARKGRAY);BeginMode3D(camera);
        DrawPlane((Vector3){0,-.01f,0},(Vector2){180,180},GRAY);DrawVoxels(camera);
        EndMode3D();EndTextureMode();rlDrawRenderBatchActive();glFinish();
        double end=GetTime();
        if(frame>=12)printf("%s,%d,%.4f,%.4f,%.4f\n",frame<72?"loaded":"released",frame,
            (end-start)*1000,(simulated-start)*1000,(end-simulated)*1000);
    }
    UnloadRenderTexture(rt);voxel_ca_shutdown();clear_world_voxels();
    gpu_physics_shutdown();shutdown_pbd_thread_pool();CloseWindow();
    return 0;
}
