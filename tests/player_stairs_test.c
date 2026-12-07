/* Run with --physics=cpu-mt / --physics=gpu. STAIRS_CAPTURE=1 produces
 * deterministic PNG sequences under artifacts/stairs; STAIRS_BENCH=1 measures
 * four-player collision work with 4096 debris cells (compile with -O2).
 * The default suite checks walking, jumps, exclusions and presentation resets. */
#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
bool ffTestReviveHeld[4];
static void fixture(void){
 clear_world_voxels();init_static_hash();memset(players,0,sizeof(players));
 activePlayers=multiplayerActivePlayers=1;gameMode=GAME_MODE_DEATHMATCH;gameState=GAME_STATE_PLAYING;
 netTransport.role=NET_ROLE_OFFLINE;worldPeriodic=false;worldFloorHalfSize=40;
 playerInput[0]=INPUT_TYPE_KEYBOARD;combatantLife[0]=LIFE_ALIVE;
 players[0]=(Player){.pos={-.6f,1,.25f},.matter=100,.matterMax=100,.onGround=true,.tetherVoxel=-1};
}
static void blocks(int height,int length){
 for(int x=0;x<length;x++)for(int y=0;y<height;y++)for(int z=-2;z<=2;z++)assert(add_static_voxel_at_grid(x,y,z,GRAY,0)>=0);
 rebuild_static_hash_if_dirty();rebuild_voxel_hash();
}
static void run(int rate,float seconds,float speed){
 for(int f=0;f<(int)(rate*seconds);f++){players[0].vel.x=speed;net_integrate_player(&players[0],1.f/rate,true);assert(isfinite(players[0].pos.y));}
}
static void stairs(int rate,bool dynamic){
 fixture();blocks(1,8);
 if(dynamic){assert(activate_static_voxel_for_tether(table_get_static_only(0,0,0),-1,ACTIVATION_TETHER_BELIEF));rebuild_voxel_hash();}
 run(rate,.8f,2);assert(players[0].pos.x>.9f);assert(fabsf(players[0].pos.y-1.5f)<.001f);assert(players[0].onGround);
 run(rate,.8f,-2);assert(players[0].pos.x<-.5f);assert(fabsf(players[0].pos.y-1)<.001f);assert(players[0].onGround);
 fixture();blocks(2,8);run(rate,.8f,2);assert(players[0].pos.x<=-.389f);assert(fabsf(players[0].pos.y-1)<.001f);
 fixture();blocks(1,8);for(int x=-2;x<4;x++)for(int z=-2;z<=2;z++)add_static_voxel_at_grid(x,3,z,GRAY,0);
 rebuild_static_hash_if_dirty();rebuild_voxel_hash();run(rate,.8f,2);assert(players[0].pos.x<=-.389f);assert(players[0].pos.y<1.01f);
 fixture();blocks(1,8);players[0].pos.x=-.39f;players[0].onGround=false;players[0].vel=(Vector3){2,JUMP_SPEED,0};
 float highest=1;for(int f=0;f<rate;f++){net_integrate_player(&players[0],1.f/rate,true);highest=fmaxf(highest,players[0].pos.y);}
 assert(players[0].pos.x>.5f);assert(highest>1.5f && highest<1+JUMP_SPEED*JUMP_SPEED/(2*GRAVITY)+.02f);
 printf("Stairs/descents/tall walls/headroom/jump rate=%d dynamic=%d PASS\n",rate,dynamic);
}
static void repeated(int rate){
 fixture();for(int x=0;x<12;x++)for(int y=0;y<=x/3;y++)for(int z=-2;z<=2;z++)add_static_voxel_at_grid(x,y,z,GRAY,0);
 rebuild_static_hash_if_dirty();rebuild_voxel_hash();run(rate,2.7f,2);assert(players[0].pos.y>=3);assert(players[0].onGround);
 run(rate,2.7f,-2);assert(players[0].pos.y==1);assert(players[0].onGround);
 fixture();blocks(1,8);players[0].pos=(Vector3){1,1.5f,.25f};players[0].vel=(Vector3){0};players[0].onGround=true;
 // Removing support is a fall, not stair assistance.
 clear_world_voxels();run(rate,.05f,0);assert(!players[0].onGround);assert(players[0].pos.y>1.4f);
 puts("Repeated stairs and unsupported drops PASS");
}
static void diagonal(void){
 fixture();blocks(1,8);players[0].pos.z=-.6f;
 for(int f=0;f<60;f++){players[0].vel=(Vector3){2,0,2};net_integrate_player(&players[0],1.f/60,true);}
 assert(players[0].pos.x>1 && players[0].pos.z>1 && players[0].onGround);
 fixture();worldPeriodic=true;worldFloorHalfSize=4;
 for(int x=-8;x<-4;x++)for(int z=-2;z<=2;z++)add_static_voxel_at_grid(x,0,z,GRAY,0);
 rebuild_static_hash_if_dirty();rebuild_voxel_hash();players[0].pos.x=3.4f;run(60,.6f,2);
 assert(players[0].pos.x<0 && fabsf(players[0].pos.y-1.5f)<.001f);puts("Diagonal and periodic stairs PASS");
}
static void presentation(void){
 fixture();sample_player_step(0,1);players[0].pos.x+=.1f;players[0].pos.y+=.5f;sample_player_step(0,1.01f);
 assert(playerStepVisual[0].offset<-.4f && playerStepVisual[0].offset>=-.5f);
 for(int f=1;f<=20;f++)sample_player_step(0,1.01f+f*.01f);assert(fabsf(playerStepVisual[0].offset)<1e-5f);
 players[0].pos.y-=.5f;players[0].pos.x+=.1f;sample_player_step(0,1.22f);assert(playerStepVisual[0].offset>.4f);
 players[0].pos.x+=10;sample_player_step(0,1.23f);assert(playerStepVisual[0].offset==0);puts("Presentation blend and relocation reset PASS");
}

static void moving_support(void){
 fixture();blocks(1,8);assert(activate_static_voxel_for_tether(table_get_static_only(0,0,0),-1,ACTIVATION_TETHER_BELIEF));
 for(int frame=0;frame<60;frame++){
   for(int v=0;v<voxel_count;v++){translate_voxel_particles(&voxels[v],(Vector3){.001f,0,0});voxels[v].pos.x+=.001f;voxels[v].sleeping=frame<20;}
   rebuild_voxel_hash();players[0].vel.x=2;net_integrate_player(&players[0],1.f/60,true);handle_pbd_projectile_hits();
   assert(players[0].matter==100 && players[0].respawn_timer==0);
 }
 assert(players[0].pos.y>1.49f && players[0].onGround);
 fixture();blocks(1,8);players[0].meleeKnockbackActive=true;players[0].vel.x=2;
 net_integrate_player(&players[0],.2f,true);assert(players[0].pos.y==1);
 puts("Moving/sleeping supports and knockback exclusion PASS");
}
static void fracture_debris(int id){
 Voxel *cell=&voxels[id];
 for(int n=0;n<8;n++){
  Particle *particle=cell->particles[n];
  Vector3 strained=v_sub(particle->pos,cell->pos);
  strained.x*=2+STRAIN_BREAK_THRESHOLD;
  particle->predicted_pos=v_add(cell->pos,strained);
 }
 evaluate_voxel_fracture(cell);
 assert(!cell->vgs_active);
}
static void fractured_debris(void){
 fixture();
 int debris=addVoxel(.25f,.75f,.25f,false,true,GRAY,0);
 assert(debris>=0);
 rebuild_voxel_hash();
 Player *p=&players[0];
 run(60,.45f,2);
 assert(p->pos.x<0 && p->onGround);

 p->pos=(Vector3){.25f,BASE_EYE_HEIGHT+1.05f,.25f};
 p->vel=(Vector3){0,-4,0};p->onGround=false;
 net_integrate_player(p,1.f/30,true);
 assert(p->onGround && fabsf(p->pos.y-(BASE_EYE_HEIGHT+1))<.001f);
 assert(playerSupport[0].identity==voxels[debris].identity);

 int neighbor=addVoxel(.25f,.93f,.25f,false,true,GRAY,0);
 assert(neighbor>=0);
 fracture_debris(neighbor);
 float supportedY=p->pos.y;
 settle_player_supports();
 assert(fabsf(p->pos.y-supportedY)<.001f);

 fracture_debris(debris);
 translate_voxel_particles(&voxels[debris],(Vector3){0,.12f,0});
 settle_player_supports();
 assert(fabsf(p->pos.y-supportedY)<.001f);
 run(60,.3f,0);
 assert(!p->onGround && p->pos.y<supportedY-.1f);

 p->pos=(Vector3){-.6f,BASE_EYE_HEIGHT,.25f};
 p->vel=(Vector3){0};p->onGround=true;
 run(60,.6f,2);
 assert(p->pos.x>.5f && p->onGround);
 puts("Fractured debris cannot block, support, or lift players");
}
static void benchmark(void){
 fixture();blocks(1,8);activePlayers=4;
 for(int i=1;i<4;i++){players[i]=players[0];playerInput[i]=INPUT_TYPE_KEYBOARD;combatantLife[i]=LIFE_ALIVE;}
 for(int z=0;z<64;z++)for(int x=0;x<64;x++)assert(addVoxel(10+x*.5f,10,10+z*.5f,false,true,GRAY,-1)>=0);
 rebuild_voxel_hash();
 double queryStart=GetTime();for(int n=0;n<960;n++){human_begin_query(&players[0],0,1.f/60);humanQueryActive=false;}
 printf("Query only: %.3f ms/frame\n",(GetTime()-queryStart)*1000/240);
 double start=GetTime();
 for(int f=0;f<240;f++)for(int i=0;i<4;i++){
   players[i].pos=(Vector3){-.4f,1,.25f};players[i].onGround=true;players[i].vel=(Vector3){2,0,0};
   net_integrate_player(&players[i],1.f/60,true);
 }
 printf("Four players, 4096 debris cells, repeated step probes: %.3f ms/frame\n",(GetTime()-start)*1000/240);
}
static void capture(void){
 assert(character_renderer_init());assert(weapon_renderer_init());MakeDirectory("artifacts/stairs");
 RenderTexture2D rt=LoadRenderTexture(960,540);
 const char *names[]={"stairs-up-down","stairs-jump","stairs-first-person","stairs-four-views"};
 for(int scene=0;scene<4;scene++){
   fixture();memset(characterAnimations,0,sizeof(characterAnimations));memset(characterSampleTime,0,sizeof(characterSampleTime));eq_reset_all();
   for(int x=0;x<12;x++)for(int y=0;y<=x/3;y++)for(int z=-3;z<3;z++)add_static_voxel_at_grid(x,y,z,(Color){110,130,150,255},0);
   if(scene==1){clear_world_voxels();blocks(1,8);players[0].pos.x=-.39f;}
   rebuild_static_hash_if_dirty();rebuild_voxel_hash();players[0].yaw=-90;
   for(int frame=0;frame<300;frame++){
     float now=1+frame/60.f;
     if(scene==1){
       if(frame==30){players[0].vel=(Vector3){2,JUMP_SPEED,0};players[0].onGround=false;}
       if(frame>130)players[0].vel.x=0;
     }else{players[0].vel.x=frame<145?2:-2;players[0].yaw=frame<145?-90:90;}
     net_integrate_player(&players[0],1.f/60,true);sample_character(0,now);
     weaponFrameTime=now;weaponFrameSampled=true;weaponKindSamples[0]=WEAPON_STANDARD;
     weaponMeleeSamples[0]=player_weapon_melee_sample(&players[0],now);voxel_render_frame++;
     if(frame%3)continue;
     BeginTextureMode(rt);ClearBackground((Color){205,215,225,255});
     int views=scene==3?4:1;
     for(int view=0;view<views;view++){
       int w=views==4?480:960,h=views==4?270:540,x=(view%2)*w,y=(view/2)*h;
       BeginScissorMode(x,y,w,h);rlViewport(x,views==4?540-y-h:0,w,h);
       float px=players[0].pos.x;
       Vector3 eye=players[0].pos;eye.y+=playerStepVisual[0].offset;
       Camera3D cam={{px-3,3.8f,5},{px,1.1f,0},{0,1,0},48,CAMERA_PERSPECTIVE};
       if(scene==2 || (scene==3 && view%2==1)){cam.position=eye;cam.target=v_add(eye,player_forward(&players[0]));cam.fovy=60;}
       BeginMode3D(cam);DrawPlane((Vector3){0,-.005f,0},(Vector2){40,40},(Color){165,178,165,255});
       for(int v=0;v<voxel_count;v++){DrawCubeV(voxels[v].pos,(Vector3){.5f,.5f,.5f},voxels[v].color);DrawCubeWiresV(voxels[v].pos,(Vector3){.5f,.5f,.5f},(Color){65,80,95,255});}
       if(scene==2 || (scene==3 && view%2==1)){
         draw_player_weapon(0,cam.position,true,WEAPON_COLOR);character_draw_paws(player_weapon_pose(0,true),SKYBLUE,false);
       }else{character_draw(characterSamples[0],false);character_draw_idle_arms(characterSamples[0]);character_draw_visor(characterSamples[0]);}
       EndMode3D();EndScissorMode();
     }
     rlViewport(0,0,960,540);DrawText(names[scene],18,14,24,DARKGRAY);DrawText(players[0].onGround?"GROUNDED":"JUMP / FALL",18,44,18,DARKGRAY);
     EndTextureMode();Image im=LoadImageFromTexture(rt.texture);ImageFlipVertical(&im);assert(ExportImage(im,TextFormat("artifacts/stairs/%s-%03d.png",names[scene],frame/3)));UnloadImage(im);
   }
 }
 UnloadRenderTexture(rt);character_renderer_shutdown();weapon_renderer_shutdown();
}
int main(int argc,char **argv){
 assert(parse_physics_arguments(argc,argv));SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
 InitWindow(640,360,"Player stairs");init_pbd_thread_pool();assert(initialize_physics_backend());
 if(getenv("STAIRS_CAPTURE")){capture();clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();return 0;}
 if(getenv("STAIRS_BENCH")){benchmark();clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();return 0;}
 int rates[]={30,60,120,144};for(int i=0;i<4;i++){stairs(rates[i],false);stairs(rates[i],true);repeated(rates[i]);}
 diagonal();presentation();moving_support();fractured_debris();clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();puts("Player stairs passed");return 0;
}
