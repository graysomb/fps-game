/* Run with --physics=cpu-mt and --physics=gpu. The default suite covers
 * 30/60/120/144 Hz, exposed/full Matter, versus/Firefight, support contacts,
 * falling slabs, and sideways strikes. PLATFORM_CAPTURE=1 writes deterministic
 * PNG sequences under artifacts/platform-safe and artifacts/platform-impact.
 * PLATFORM_SHORT=1, PLATFORM_RATE, and PLATFORM_TRACE isolate landing failures. */
#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
bool ffTestReviveHeld[4];
static int testRate=120;static float testMatter=100;
static void fixture(bool firefight){
 enemy_cleanup(true);clear_all_chunks();clear_world_voxels();clear_pickups();init_static_hash();
 memset(players,0,sizeof(players));memset(enemySpecial,0,sizeof(enemySpecial));
 netTransport.role=NET_ROLE_OFFLINE;gameMode=firefight?GAME_MODE_FIREFIGHT:GAME_MODE_DEATHMATCH;gameState=GAME_STATE_PLAYING;
 activePlayers=multiplayerActivePlayers=firefightHumans=2;firefightWaveState=FIREFIGHT_STATE_ACTIVE;
 enemyLab=enemyLabPaused=creativeModeActive=firefightPractice=firefightFoundry=false;worldPeriodic=false;worldFloorHalfSize=40;
 for(int i=0;i<MAX_COMBATANTS;i++){playerInput[i]=INPUT_TYPE_KEYBOARD;combatantLife[i]=i<2?LIFE_ALIVE:LIFE_UNUSED;combatantTeam[i]=firefight?0:i;players[i].matter=players[i].matterMax=100;players[i].pos=(Vector3){20*i,BASE_EYE_HEIGHT,0};}
 eq_reset_all();clarity_reset();players[0].matter=testMatter;players[0].isExposed=testMatter==0;
 for(int x=-1;x<=1;x++)for(int z=-1;z<=1;z++)assert(add_static_voxel_at_grid(x,10,z,GRAY,0)>=0);
 refresh_static_voxel_beliefs();rebuild_static_hash_if_dirty();rebuild_voxel_hash();
 players[0].pos=(Vector3){.25f,BASE_EYE_HEIGHT+11*VOXEL_SIZE,.25f};players[0].onGround=true;
}
static bool lost(void){return players[0].respawn_timer>0 || combatantLife[0]!=LIFE_ALIVE || players[0].deaths>0;}
static void checked_hits(int frame){
 if(getenv("PLATFORM_TRACE"))for(int i=0;i<voxel_count;i++)if(voxels[i].simulate){Voxel *v=&voxels[i];BoundingBox b=expand_bounds(combatant_bounds(0,PLAYER_SIZE*.5f),v->rest_edge*.5f+.1f);
  if(v->pos.x>=b.min.x&&v->pos.x<=b.max.x&&v->pos.y>=b.min.y&&v->pos.y<=b.max.y&&v->pos.z>=b.min.z&&v->pos.z<=b.max.z&&!debris_contact_is_safe(i,0)){
   VoxelWorldBounds box;voxel_particle_world_bounds(v,&box);printf("UNSAFE f=%d v=%d centerY=%.4f physicalY=%.4f..%.4f feet=%.4f startFeet=%.4f normal=%.1f support=%llu id=%llu velY=%.3f\n",frame,i,v->pos.y,box.miny,box.maxy,players[0].pos.y-1,playerSupport[0].start.y-1,playerSupport[0].normal.y,(unsigned long long)playerSupport[0].identity,(unsigned long long)v->identity,v->vel.y);
  }}
 handle_pbd_projectile_hits();
}
static void scenario(bool firefight,int kind){
 fixture(firefight);const char *label=kind==0?"static standing":kind==1?"activation immediate":kind==2?"activation simulated":"landing active";
 if(kind){assert(activate_static_voxel_for_tether(table_get_static_only(0,10,0),-1,ACTIVATION_TETHER_BELIEF));rebuild_static_hash_if_dirty();rebuild_voxel_hash();}
 if(kind==3){players[0].pos.x=20;for(int warm=0;warm<12;warm++){prepare_tether_forces();simulate_voxel_pbd_steps(PBD_MAX_STEP_DT,1);rebuild_voxel_hash();}int surface=0;for(int v=1;v<voxel_count;v++)if(voxels[v].pos.y>voxels[surface].pos.y)surface=v;players[0].pos=voxels[surface].pos;players[0].pos.y+=voxels[surface].rest_edge*.5f+BASE_EYE_HEIGHT;players[0].pos.y+=getenv("REPRO_DROP")?strtof(getenv("REPRO_DROP"),NULL):.1f;players[0].onGround=false;players[0].vel.y=-4;}
 float accumulator=0,dt=1.f/testRate;int frame=0;for(;frame<testRate*2&&!lost();frame++){
  if(kind!=1){net_integrate_player(&players[0],dt,true);prepare_tether_forces();accumulator+=dt;while(accumulator>=PBD_MAX_STEP_DT){simulate_voxel_pbd_steps(PBD_MAX_STEP_DT,1);accumulator-=PBD_MAX_STEP_DT;}rebuild_voxel_hash();}
  checked_hits(frame);
  if(kind==1)break;
 }
 printf("rate=%d startingMatter=%.0f ",testRate,testMatter);printf("RESULT mode=%s case=%s frames=%d lost=%d matter=%.1f deaths=%d life=%d respawn=%.2f voxels=%d\n",firefight?"firefight":"versus",label,frame,lost(),players[0].matter,players[0].deaths,combatantLife[0],players[0].respawn_timer,voxel_count);fflush(stdout);
 assert(!lost());assert(players[0].matter==testMatter);assert(voxel_count==9);
}
static void falling_slab(bool firefight){
 fixture(firefight);assert(activate_static_voxel_for_tether(table_get_static_only(0,10,0),-1,ACTIVATION_TETHER_BELIEF));rebuild_static_hash_if_dirty();rebuild_voxel_hash();
 players[0].pos=(Vector3){0,BASE_EYE_HEIGHT,0};players[0].onGround=true;
 int frame=0;for(;frame<180&&!lost();frame++){net_integrate_player(&players[0],PBD_MAX_STEP_DT,true);prepare_tether_forces();simulate_voxel_pbd_steps(PBD_MAX_STEP_DT,1);rebuild_voxel_hash();handle_pbd_projectile_hits();}
 printf("Falling slab mode=%d frames=%d lost=%d life=%d matter=%.0f\n",firefight,frame,lost(),combatantLife[0],players[0].matter);fflush(stdout);assert(lost());
}

static void geometry_checks(void){
 testMatter=100;fixture(false);assert(activate_static_voxel_for_tether(table_get_static_only(0,10,0),-1,ACTIVATION_TETHER_BELIEF));
 int id=0;Voxel *v=&voxels[id];players[0].pos=v_add(v->pos,(Vector3){0,BASE_EYE_HEIGHT+.25f,0});
 assert(debris_contact_is_safe(id,0));
 v->sleeping=true;handle_pbd_projectile_hits();assert(!lost()&&voxel_count==9);v->sleeping=false;handle_pbd_projectile_hits();assert(!lost()&&players[0].matter==100);
 // Tilt/deform the physical surface; feet remain above its highest point.
 Matrix rotation=MatrixRotateZ(.22f);for(int k=0;k<8;k++)v->particles[k]->pos=v_add(v->pos,Vector3Transform(v_sub(v->particles[k]->pos,v->pos),rotation));
 VoxelWorldBounds bounds;voxel_particle_world_bounds(v,&bounds);players[0].pos.y=bounds.maxy+BASE_EYE_HEIGHT;
 assert(debris_contact_is_safe(id,0));
 // A genuine movement contact permits small grid/physical mismatches only.
 players[0].pos.y-=.06f;playerSupport[0]=(PlayerSupportContact){v->identity,{0,1,0},players[0].pos};assert(debris_contact_is_safe(id,0));
 playerSupport[0].identity++;assert(!debris_contact_is_safe(id,0));playerSupport[0].identity=v->identity;
 playerSupport[0].position.x+=.1f;assert(!debris_contact_is_safe(id,0));
 uint64_t removed=v->identity;remove_voxel_index(id);assert(voxels[id].identity!=removed);playerSupport[0]=(PlayerSupportContact){removed,{0,1,0},players[0].pos};
 assert(playerSupport[0].identity!=voxels[id].identity);net_integrate_player(&players[0],0,true);assert(!playerSupport[0].identity);
 fixture(false);assert(!playerSupport[0].identity);
 // Supporting one member must not exempt the connected upright part striking the torso.
 assert(activate_static_voxel_for_tether(table_get_static_only(0,10,0),1,ACTIVATION_TETHER_BELIEF));
 for(int y=0;y<3;y++){int cell=addVoxel(.75f,5.75f+.5f*y,.25f,false,true,GRAY,1);assert(cell>=0);glue_neighbor_faces_for_voxel(cell);}
 rebuild_voxel_hash();rebuild_glue_constraints();handle_pbd_projectile_hits();assert(lost());
 puts("Tilted surfaces, sleeping/waking, stale identities, relocation, and same-structure torso strikes passed");
}
static void sideways(void){
 testMatter=100;fixture(false);assert(activate_static_voxel_for_tether(table_get_static_only(0,10,0),1,ACTIVATION_TETHER_BELIEF));
 for(int i=0;i<voxel_count;i++){translate_voxel_particles(&voxels[i],(Vector3){-1,1,0});voxels[i].pos=v_add(voxels[i].pos,(Vector3){-1,1,0});set_voxel_velocity(&voxels[i],(Vector3){12,0,0});}
 rebuild_static_hash_if_dirty();rebuild_voxel_hash();
 handle_pbd_projectile_hits();
 int frame=0;for(;frame<90&&!lost();frame++){prepare_tether_forces();simulate_voxel_pbd_steps(PBD_MAX_STEP_DT,1);rebuild_voxel_hash();handle_pbd_projectile_hits();}
 printf("Sideways structure: lost=%d frames=%d attacker debris kills=%d\n",lost(),frame,players[1].debrisKills);fflush(stdout);assert(lost()&&players[1].debrisKills==1);
}
static void capture_demo(bool falling){
 fixture(false);character_renderer_init();weapon_renderer_init();players[0].pos.x=0;players[0].pos.z=0;
 if(falling)players[0].pos.y=BASE_EYE_HEIGHT;
 Camera3D camera={{9,7,11},{0,2.8f,0},{0,1,0},42,CAMERA_PERSPECTIVE};RenderTexture2D target=LoadRenderTexture(640,360);
 const char *folder=falling?"artifacts/platform-impact":"artifacts/platform-safe";MakeDirectory(folder);
 for(int frame=0;frame<180;frame++){
  if(frame==30){assert(activate_static_voxel_for_tether(table_get_static_only(0,10,0),-1,ACTIVATION_TETHER_BELIEF));rebuild_static_hash_if_dirty();rebuild_voxel_hash();}
  if(!lost()){net_integrate_player(&players[0],1.f/60,true);prepare_tether_forces();simulate_voxel_pbd_steps(PBD_MAX_STEP_DT,1);rebuild_voxel_hash();handle_pbd_projectile_hits();}
  if(frame%3)continue;
  voxel_render_frame++;drawViewPlayerIndex=-1;weaponFrameSampled=false;
  BeginTextureMode(target);ClearBackground((Color){30,40,50,255});BeginMode3D(camera);DrawPlane((Vector3){0},(Vector2){20,20},(Color){55,65,70,255});DrawVoxels(camera);draw_players();EndMode3D();
  DrawText(falling?"FALLING SLAB: IMPACT STILL KILLS":"STANDING ON ACTIVATED PLATFORM",14,12,20,RAYWHITE);
  DrawText(lost()?"DEAD":TextFormat("Matter: %.0f",players[0].matter),14,42,22,lost()?RED:GREEN);EndTextureMode();
  Image image=LoadImageFromTexture(target.texture);ImageFlipVertical(&image);assert(ExportImage(image,TextFormat("%s/%03d.png",folder,frame/3)));UnloadImage(image);
 }
 assert(falling?lost():!lost());UnloadRenderTexture(target);
}
int main(int argc,char **argv){assert(parse_physics_arguments(argc,argv));SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);InitWindow(640,360,"Activated platform contact reproduction");init_pbd_thread_pool();assert(initialize_physics_backend());
 if(getenv("PLATFORM_SHORT")){testRate=getenv("PLATFORM_RATE")?atoi(getenv("PLATFORM_RATE")):60;scenario(false,3);}
 else if(getenv("PLATFORM_CAPTURE")){capture_demo(false);capture_demo(true);}
 else {
  const int rates[]={30,60,120,144};
  for(int rate=0;rate<4;rate++){testRate=rates[rate];for(int exposed=0;exposed<2;exposed++){testMatter=exposed?0:100;for(int mode=0;mode<2;mode++)for(int kind=0;kind<4;kind++)scenario(mode,kind);}}
  testMatter=100;falling_slab(false);falling_slab(true);sideways();geometry_checks();
 }
 character_renderer_shutdown();weapon_renderer_shutdown();shutdown_world_visuals();
 clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();puts("Activated platform reproduction run complete");return 0;}
