#define VSWIN_LAN
#include "versus_victory_test.c"
static int surface_pixels(Texture2D texture){
 float *pixels=rlReadTexturePixels(texture.id,texture.width,texture.height,texture.format);assert(pixels);
 int count=0;for(int i=0;i<texture.width*texture.height;i++)if(pixels[i*4]>.0001f)count++;
 RL_FREE(pixels);return count;
}
int main(void){
 SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);InitWindow(320,240,"Fluid occlusion");
 init_pbd_thread_pool();physicsBackend.requested=PHYSICS_BACKEND_CPU_ST;assert(initialize_physics_backend());
 particle_scale_test();setup(2,0);clear_world_voxels();
 float scale=pbfParticleScale;pbfParticleScale=1.f/3;int id=add_fluid_cell(0,1,0,WHITE);pbfParticleScale=scale;assert(id>=0);
 vsfluid_init(320,240);assert(vsfluid.ready);
 Camera3D camera={{0,1,5},{0,1,0},{0,1,0},43,CAMERA_PERSPECTIVE};
 RenderTexture outer=LoadRenderTexture(320,240);
 for(int hidden=0;hidden<2;hidden++){
  BeginTextureMode(vsfluid.scene);ClearBackground(BLACK);BeginMode3D(camera);
  if(hidden)DrawCube((Vector3){0,1,2},5,5,.2f,RED);
  EndMode3D();EndTextureMode();
  BeginTextureMode(outer);vsfluid_draw(camera,outer.id,320,240);assert(rlGetActiveFramebuffer()==outer.id);EndTextureMode();
  int front=surface_pixels(vsfluid.front.texture),thickness=surface_pixels(vsfluid.thickness.texture);
  fprintf(stderr,"Surface occlusion hidden=%d front_pixels=%d thickness_pixels=%d\n",hidden,front,thickness);
  if(hidden)assert(front==0&&thickness==0);else assert(front>0&&thickness>0);
 }
 vsfluid_init(640,360);assert(vsfluid.scene.texture.width==640&&vsfluid.ready);vsfluid_init(320,240);assert(vsfluid.scene.texture.width==320);
 vsfluid_shutdown();assert(!vsfluid.scene.id&&!vsfluid.material.maps);
 UnloadRenderTexture(outer);vswin_reset();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();puts("Fluid scale, material, depth+thickness occlusion, outer FBO, resize, cleanup PASS");return 0;
}
