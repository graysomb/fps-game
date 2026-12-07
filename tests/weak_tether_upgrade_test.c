#define TETHER_GRAPPLE_LAN
#include "tether_grapple_test.c"
static int target(float x,float z){int id=addVoxel(x,BASE_EYE_HEIGHT,z,false,true,GRAY,0);assert(id>=0);rebuild_voxel_hash();return id;}
static void targeting(void){
 VoxelHit hit;Ray ray={{0,BASE_EYE_HEIGHT,0},{0,0,-1}};
 fixture();int a=target(.5f,-5);assert(weak_tether_assist(0,ray,&hit)&&hit.id==a);assert(hit.normal.x<-.5f);
 voxels[a].sleeping=true;assert(weak_tether_assist(0,ray,&hit)&&voxels[a].sleeping);start_tether(0);assert(players[0].tetherHolding&&players[0].tetherVoxel==a);
 fixture();a=target(.5f,-5);players[0].goldTetherCharged=true;start_tether(0);assert(!players[0].tetherHolding);
 players[0].matter=0;start_tether(0);assert(!players[0].tetherHolding);
 fixture();a=target(.5f,-5);int b=target(0,-6);start_tether(0);assert(players[0].tetherVoxel==b);
 fixture();a=target(.5f,-5);b=target(.5f,-3);assert(weak_tether_assist(0,ray,&hit)&&hit.id==b);
 fixture();target(2,-5);assert(!weak_tether_assist(0,ray,&hit));
 fixture();target(.5f,-9);assert(!weak_tether_assist(0,ray,&hit));
 fixture();a=target(.5f,-5);voxels[a].isBullet=true;assert(!weak_tether_assist(0,ray,&hit));
 voxels[a].isBullet=false;tetherTag[a]=2;assert(!weak_tether_assist(0,ray,&hit));tetherTag[a]=0;
 // Cover along the assisted ray must win, even when it cannot be grabbed.
 b=target(.5f,-3);voxels[b].vgs_active=false;rebuild_voxel_hash();
 // Use an ineligible bullet as solid first-ray cover; it is not a fallback target.
 voxels[b].vgs_active=true;voxels[b].isBullet=true;rebuild_voxel_hash();
 // A static wall is itself a valid direct target, never the hidden candidate.
 uint64_t hidden=voxels[a].identity;
 add_static_box_at_grid(-2,2,0,5,-5,-5,GRAY);init_static_hash();rebuild_voxel_hash();start_tether(0);
 assert(!players[0].tetherHolding || players[0].tetherVoxelIdentity!=hidden);
 fixture();worldPeriodic=true;players[0].pos.z=-39;ray.position=players[0].pos;
 a=target(.5f,37);assert(weak_tether_assist(0,ray,&hit)&&hit.id==a);
 puts("Near miss, exact priority, closest, exclusions, occlusion, upgrade fallback and periodic acquisition PASS");
}
static void strength(void){
 Vector3 error={0,0,-10},zero={0};
 Vector3 old=weak_tether_impulse_tuned(error,zero,0,.01f,false),now=weak_tether_impulse_tuned(error,zero,0,.01f,true);
 assert(fabsf(v_length(now)/v_length(old)-2)<.001f);
 assert(fabsf(v_length(now)/TETHER_GRAPPLE_PLAYER_MASS/.01f-60)<.01f);
 old=weak_tether_impulse_tuned(error,zero,.125f,.01f,false);now=weak_tether_impulse_tuned(error,zero,.125f,.01f,true);
 assert(fabsf(v_length(now)/v_length(old)-2)<.001f);
 assert(fabsf(v_length(now)*.125f/.01f-120)<.01f);
 float voxelSpeed[2];
 for(int upgraded=0;upgraded<2;upgraded++){
  fixture();players[0].goldTetherCharged=upgraded!=0;
  players[0].matter=0;
  int voxel=anchor((Vector3){0,BASE_EYE_HEIGHT,-5},false);
  assert(!players[0].goldTetherHolding);
  prepare_tether_forces();simulate_voxel_pbd_steps(1.f/60,1);
  assert(voxels[voxel].vel.z>0);
  voxelSpeed[upgraded]=voxels[voxel].vel.z;
 }
 assert(fabsf(voxelSpeed[0]/voxelSpeed[1]-2)<.04f);
 now=weak_tether_impulse_tuned(error,(Vector3){0,0,-23},0,.1f,true);
 assert(fabsf(v_length(now)/TETHER_GRAPPLE_PLAYER_MASS-1)<.001f);
 old=weak_tether_impulse_tuned(error,(Vector3){0,0,-12},0,.01f,false);assert(v_length(old)==0);
 fixture();players[1].pos=(Vector3){0,1,-6};players[0].actorGrappleTarget=2;actor_grapple_pull(1,.01f);assert(fabsf(players[1].vel.z-24)<.001f);
 players[1].vel=zero;players[0].goldTetherCharged=true;actor_grapple_pull(1,.01f);assert(fabsf(players[1].vel.z-12)<.001f);
 puts("60 m/s2 anchored acceleration, 24 m/s closing, 2x light voxel pull and unchanged upgraded actor pull PASS");
}
static void benchmark(void){
 fixture();for(int x=0;x<64;x++)for(int z=0;z<64;z++)assert(addVoxel(10+x*.5f,1,10+z*.5f,false,true,GRAY,0)>=0);
 rebuild_voxel_hash();
 VoxelHit hit;Ray ray={{0,1,0},{0,0,-1}};double begin=GetTime();
 for(int i=0;i<100;i++)weak_tether_assist(0,ray,&hit);
 printf("4096-cell acquisition average %.3f ms\n",(GetTime()-begin)*10);
}
static void capture(void){
 fixture();character_renderer_init();weapon_renderer_init();MakeDirectory("artifacts/weak-tether");
 RenderTexture2D rt=LoadRenderTexture(960,540);
 for(int frame=0;frame<180;frame++){
   float t=frame/60.f;
   if(frame==0)for(int i=0;i<2;i++){players[i].pos=(Vector3){i?2:-2,1,0};players[i].vel=(Vector3){0};}
   for(int i=0;i<2;i++){
     Vector3 anchorPos={i?2:-2,1,-8},hold=v_add(players[i].pos,(Vector3){0,0,-1.5f});
     Vector3 impulse=weak_tether_impulse_tuned(v_sub(anchorPos,hold),players[i].vel,0,1.f/60,i==1);
     players[i].vel=v_add(players[i].vel,v_mul(impulse,1/TETHER_GRAPPLE_PLAYER_MASS));
     players[i].pos=v_add(players[i].pos,v_mul(players[i].vel,1.f/60));
   }
   if(frame%3)continue;
   Camera3D cam={{9,10,9},{0,0,-4},{0,1,0},45,CAMERA_PERSPECTIVE};
   BeginTextureMode(rt);ClearBackground((Color){200,210,220,255});BeginMode3D(cam);
   DrawPlane((Vector3){0},(Vector2){20,25},(Color){100,115,115,255});
   for(int i=0;i<2;i++){
     Vector3 anchorPos={i?2:-2,1,-8};DrawCube(anchorPos,1,2,1,GRAY);DrawCubeWires(anchorPos,1,2,1,DARKGRAY);
     CharacterPose pose=character_pose(players[i].pos,0,0,0,true,false,i?SKYBLUE:ORANGE,t);
     character_draw(pose,false);character_draw_idle_arms(pose);character_draw_visor(pose);
     DrawCylinderEx(players[i].pos,anchorPos,.025f,.025f,6,i?SKYBLUE:ORANGE);
   }
   EndMode3D();DrawText("ANCHOR PULL: OLD (orange) / NEW (blue)",20,16,23,DARKGRAY);
   DrawText(TextFormat("Old %.1f m/s    New %.1f m/s",v_length(players[0].vel),v_length(players[1].vel)),20,48,20,DARKGRAY);
   EndTextureMode();Image im=LoadImageFromTexture(rt.texture);ImageFlipVertical(&im);ExportImage(im,TextFormat("artifacts/weak-tether/pull-%03d.png",frame/3));UnloadImage(im);
 }
 fixture();int id=target(.5f,-5);Camera3D cam={{0,1,0},{0,1,-6},{0,1,0},60,CAMERA_PERSPECTIVE};
 for(int frame=0;frame<60;frame++){
   if(frame==20)start_tether(0);
   BeginTextureMode(rt);ClearBackground((Color){30,40,50,255});BeginMode3D(cam);DrawPlane((Vector3){0},(Vector2){20,20},GRAY);
   DrawCube(voxels[id].pos,.5f,.5f,.5f,SKYBLUE);DrawCubeWires(voxels[id].pos,.5f,.5f,.5f,DARKBLUE);
   if(players[0].tetherHolding)DrawCylinderEx((Vector3){.25f,.8f,-.3f},voxels[id].pos,.02f,.02f,6,SKYBLUE);
   EndMode3D();DrawLine(470,270,490,270,WHITE);DrawLine(480,260,480,280,WHITE);
   DrawText(players[0].tetherHolding?"NEAR MISS: WEAK TETHER ACQUIRED":"CROSSHAIR MISSES THE CUBE",20,16,24,WHITE);
   EndTextureMode();Image im=LoadImageFromTexture(rt.texture);ImageFlipVertical(&im);ExportImage(im,TextFormat("artifacts/weak-tether/assist-%03d.png",frame));UnloadImage(im);
 }
 UnloadRenderTexture(rt);character_renderer_shutdown();weapon_renderer_shutdown();
}
int main(int argc,char **argv){
 assert(parse_physics_arguments(argc,argv));SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
 InitWindow(640,360,"Weak tether");init_pbd_thread_pool();assert(initialize_physics_backend());
 if(getenv("TETHER_CAPTURE"))capture();else {targeting();strength();}if(getenv("TETHER_BENCH"))benchmark();
 clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();return 0;
}
