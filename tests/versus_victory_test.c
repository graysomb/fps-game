#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
bool ffTestReviveHeld[4];
static void setup(int count,int winner){
 vswin_reset();memset(players,0,sizeof(players));activePlayers=multiplayerActivePlayers=count;
 gameMode=GAME_MODE_DEATHMATCH;gameState=GAME_STATE_PLAYING;netTransport.role=NET_ROLE_OFFLINE;
 worldPeriodic=true;worldFloorHalfSize=48;fluidRenderMode=FLUID_RENDER_PARTICLES;
 for(int i=0;i<count;i++){players[i].kills=10+i;players[i].deaths=i;playerInput[i]=INPUT_TYPE_KEYBOARD;players[i].matter=42;}
 vswin_start(winner);assert(vswin.winner==winner&&vswin.count==count&&vswin.phase==VSWIN_SPRAY);
}
static void network_boundary(void){
 setup(3,2);netTransport.role=NET_ROLE_HOST;netTransport.session_id=345;netPeerPlayerMask[1]=1u<<2;
 uint8_t bytes[32];NetWriter w;NetReader r;NetPacketHeader h={.type=NET_MSG_VERSUS_AIM,.session_id=345};
 for(int test=0;test<3;test++){
  net_writer_init(&w,bytes,sizeof(bytes));net_write_u32(&w,vswin.serial);net_write_u8(&w,test==1?1:2);net_write_f32(&w,200+test);net_write_f32(&w,20);
  net_reader_init(&r,bytes,w.length);h.session_id=test==2?346:345;vswin_receive(&netTransport,1,&h,&r);
  assert(vswin.yaw==200);
 }
 netTransport.role=NET_ROLE_OFFLINE;vswin_reset();puts("Winner ownership/session validation PASS");
}
static void restart_ordering(void){
 for(int order=0;order<2;order++){
  setup(2,1);netTransport.role=NET_ROLE_CLIENT;netTransport.session_id=990+order;vswin.lastTick=300;
  uint32_t serial=vswin.serial;NetReader r;NetPacketHeader h={.session_id=netTransport.session_id,.server_tick=301};uint8_t b[128];
  net_reader_init(&r,b,0);h.type=order?NET_MSG_WORLD_BEGIN:NET_MSG_START;
  assert(!vswin_receive(&netTransport,0,&h,&r));assert(!vswin_active()&&gameState==GAME_STATE_LOBBY);
  NetWriter w;net_writer_init(&w,b,sizeof(b));net_write_u32(&w,serial);net_write_u8(&w,VSWIN_RESULTS);net_write_u8(&w,1);net_write_u8(&w,2);
  net_write_f32(&w,10);net_write_f32(&w,180);net_write_f32(&w,12);for(int i=0;i<2;i++){for(int j=0;j<3;j++)net_write_u32(&w,0);for(int j=0;j<3;j++)net_write_u8(&w,255);}
  net_reader_init(&r,b,w.length);h.type=NET_MSG_VERSUS_CELEBRATION;assert(vswin_receive(&netTransport,0,&h,&r));assert(!vswin_active());
  netTransport.role=NET_ROLE_OFFLINE;
 }
 puts("START/WORLD_BEGIN reorder and retired-state rejection PASS");
}
static void particle_scale_test(void){
 setup(2,0);float kernel=pbf_poly6(.01f),mass=PBF_PARTICLE_MASS;
 pbfParticleScale=1.f/3;assert(fabsf(pbf_poly6(.01f/9)/(kernel*27)-1)<.0001f);pbfParticleScale=1;
 vswin_emit();int id=find_voxel_by_identity(vswin.cells[0]);assert(id>=0);
 assert(fabsf(voxels[id].particle_radius-.0375f)<1e-6f);
 assert(fabsf(voxels[id].rest_edge-1.f/12)<1e-6f);
 assert(fabsf(1/voxels[id].particles[0]->inv_mass-mass/27)<1e-5f);
 assert(pbfParticleScale==1&&pbf_poly6(.01f)==kernel);
 vswin_tick(1.f/60);assert(pbfParticleScale==1);
 vswin_reset();id=add_fluid_cell(0,1,0,BLUE);
 assert(fabsf(voxels[id].particle_radius-.1125f)<1e-6f&&fabsf(1/voxels[id].particles[0]->inv_mass-mass)<1e-5f);
 clear_world_voxels();
 assert(vsfluid_foam(1000,0)==0&&vsfluid_foam(100,0)==1&&vsfluid_foam(1000,6)==1);
 puts("1/3 simulation spacing/radius/kernel/mass, restored normal water, density/speed material PASS");
}
#ifndef VSWIN_LAN
int main(int argc,char **argv){
 assert(parse_physics_arguments(argc,argv));SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
 InitWindow(960,540,"Versus celebration");init_pbd_thread_pool();assert(initialize_physics_backend());
 for(int count=2;count<=4;count++)for(int win=0;win<count;win++){setup(count,win);for(int i=0;i<count;i++){assert(v_isfinite(vswin.spots[i]));assert(vswin.kills[i]==10+i);}vswin_reset();assert(worldPeriodic&&worldFloorHalfSize==48&&voxel_count==0);}
 network_boundary();restart_ordering();particle_scale_test();setup(4,0);vswin_set_aim(180,12);
 bool capture=getenv("VSWIN_CAPTURE")!=NULL;RenderTexture rt={0};if(capture){MakeDirectory("artifacts/versus-victory");rt=LoadRenderTexture(960,540);}
 int density=0,contacts=0,foamSamples=0,liquidSamples=0;float minY=100,maxDensity=0;double begin=GetTime();
 for(int frame=0;frame<600;frame++){
  if(capture)vswin_set_aim(180+sin(frame/60.f*1.1f)*27,12);
  vswin_tick(1.f/60);
  assert(vswin.peakParticles<=VSWIN_MAX_CELLS*8);
  for(int p=0;p<fluid_particle_count;p++){
   Particle *part=fluid_particles[p];float foam=vsfluid_foam(part->pbf_density,v_length(part->vel));foamSamples+=foam>.75f;liquidSamples+=foam<.25f;assert(v_isfinite(part->pos));assert(v_length(part->pos)<30);
   if(part->pbf_density>0){density++;maxDensity=fmaxf(maxDensity,part->pbf_density);}
   float floorLimit=part->radius;assert(part->pos.y>=floorLimit-.001f);
   minY=fminf(minY,part->pos.y);if(part->pos.y<=floorLimit+.01f)contacts++;
  }
  if(capture&&frame%3==0){BeginTextureMode(rt);vswin_draw();assert(rlGetActiveFramebuffer()==rt.id);EndTextureMode();Image im=LoadImageFromTexture(rt.texture);ImageFlipVertical(&im);ExportImage(im,TextFormat("artifacts/versus-victory/frame-%03d.png",frame/3));UnloadImage(im);}
 }
 vswin_tick(.001f);assert(vswin.phase==VSWIN_RESULTS&&vswin.elapsed==10);unsigned emitted=vswin.emitted;vswin_tick(1);assert(vswin.emitted==emitted);
 assert(contacts>0 && minY>-.02f);assert(vswin.wet[1]||vswin.wet[2]||vswin.wet[3]);
 assert(density>0&&foamSamples>0&&liquidSamples>0);
 printf("Actual foam_samples=%d dense_yellow_samples=%d\n",foamSamples,liquidSamples);
 for(int i=0;i<4;i++){assert(players[i].kills==10+i&&players[i].matter==42);}
 printf("10s PBF PASS cells=%u peak=%d density_samples=%d max_density=%.3f floor_contacts=%d minY=%.3f wet=%g/%g/%g runtime=%.2fs\n",emitted,vswin.peakParticles,density,maxDensity,contacts,minY,vswin.wet[1],vswin.wet[2],vswin.wet[3],GetTime()-begin);
 if(capture){assert(vsfluid.surface.id!=rlGetShaderIdDefault());vsfluid_init(480,270);assert(vsfluid.scene.texture.width==480);vsfluid_init(960,540);assert(vsfluid.scene.texture.width==960);}
 vswin_reset();assert(!vsfluid.scene.id&&!vsfluid.material.maps);assert(voxel_count==0&&fluid_particle_count==0&&worldPeriodic&&fluidRenderMode==FLUID_RENDER_PARTICLES);
 gameMode=GAME_MODE_FIREFIGHT;vswin_start(0);assert(!vswin_active());
 if(capture)UnloadRenderTexture(rt);character_renderer_shutdown();clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();puts("Versus victory PASS");return 0;
}

#endif
