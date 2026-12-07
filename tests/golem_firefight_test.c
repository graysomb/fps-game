#define TOWER_PREVIEW
#include "builder_towers_test.c"
static void setup(void){
 enemyLab=false;gameState=GAME_STATE_PLAYING;gameMode=GAME_MODE_FIREFIGHT;firefightFoundry=true;firefightPractice=false;firefightHumans=1;activePlayers=MAX_COMBATANTS;firefightEndless=false;ResetGame();start_firefight_wave(12);
 players[0].invuln_timer=10000;update_firefight_logic(3);
 assert(goActive&&goCombatEnabled&&!goCombatDead);assert(firefightEnemiesSpawned==1);assert(ffRemaining[ENEMY_TYPE_FOUNDRY]==0);
 assert(players[4].enemyType==ENEMY_TYPE_STANDARD&&go_combat_actor(4));
 assert(goCount>0 && go_move_clear(goFight.position));
}
int main(int argc,char **argv){
 assert(parse_physics_arguments(argc,argv));SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);InitWindow(640,360,"Firefight golem regression");init_pbd_thread_pool();assert(initialize_physics_backend());
 setup();Vector3 initial=goFight.position;
 /* Start the ranged attack while the target is still outside melee range. */
 goArsenal.rocketTimer=0;
 players[0].pos=v_add(initial,(Vector3){initial.x>0?-9:9,1,0});
 for(int f=0;f<1800;f++){go_combat_prepare(1.f/60);golem_physics_tick(1.f/60);go_combat_commit(1.f/60);}
 fprintf(stderr,"Golem cells=%d bullets=%d rockets=%d movement=%.2f\n",goCount,goArsenal.bullets,goArsenal.rockets,Vector3Distance(initial,goFight.position));
 assert(goArsenal.bullets>0&&goArsenal.rockets>0);
 int remaining=firefightWaveEnemiesRemaining,kills=players[0].kills;
 float attackProgress=0,movement=0;
 for(int phase=0;phase<3;phase++){
  assert(goFight.health==goCoreMax&&goFight.shield==goShieldMax);
  // Movement and attack preparation both advance farther in the same tick.
  const float dt=.1f;
  players[0].pos=v_add(goFight.position,(Vector3){0,1,36});
  goFight.target=0;
  goFight.state=GC_IDLE;
  goFight.routeTimer=1;
  goFight.waypoint=v_add(goFight.position,(Vector3){0,0,.5f});
  Vector3 before=goFight.position;
  go_combat_prepare(dt);
  float distance=Vector3Distance(before,goFight.position);
  assert(distance>movement);movement=distance;
  goFight.state=GC_WINDUP;goFight.attack=0;goFight.elapsed=0;
  go_combat_prepare(dt);
  assert(goFight.progress>attackProgress);attackProgress=goFight.progress;

  // Neither default rifle hits nor Glob can take health through the core.
  aiProjectileDamage=true;
  apply_matter_damage(MAX_PLAYERS,0,1000);
  aiProjectileDamage=false;
  eq_damage(0,MAX_PLAYERS,1000,false,DEATH_GLOB,players[0].pos);
  assert(goFight.shield==0&&goFight.health==goCoreMax&&!goCombatDead);

  // Saturated player grenade slots leave room for the Golem's own well.
  for(int n=0;n<EX_GOLEM_FIELD;n++)ex_start_gravity_field(n,n,(Vector3){0,30,0});
  Vector3 core=go_core_position();
  eq_damage(0,MAX_PLAYERS,1000,true,DEATH_RAIL,players[0].pos);
  assert(goCombatDead && Vector3Distance(exFields[EX_GOLEM_FIELD].pos,core)<.001f);
  uint32_t well=exFields[EX_GOLEM_FIELD].id;
  assert(well && exFields[EX_GOLEM_FIELD].owner==MAX_PLAYERS && exFields[0].owner==0);
  go_combat_damage_from(1000,false,0);
  assert(exFields[EX_GOLEM_FIELD].id==well);
  ex_tick(4.99f);go_combat_prepare(dt);
  assert(goCombatDead&&exFields[EX_GOLEM_FIELD].id==well);
  assert(players[0].kills==kills&&firefightWaveEnemiesRemaining==remaining);
  ex_tick(.02f);go_combat_prepare(dt);
  assert(!exFields[EX_GOLEM_FIELD].id);
  if(phase<2){
   assert(!goCombatDead && goActive && players[MAX_PLAYERS].respawn_timer==0);
   assert(fabsf(goFight.position.x-core.x)<.001f&&fabsf(goFight.position.z-core.z)<.001f);
   assert(players[0].kills==kills&&firefightWaveEnemiesRemaining==remaining);
  }
 }
 assert(goCombatDead&&players[0].kills==kills+1&&firefightWaveEnemiesRemaining==remaining-1);
 go_combat_prepare(.1f);assert(players[0].kills==kills+1&&firefightWaveEnemiesRemaining==remaining-1);
 for(int f=0;f<100 && firefightWaveState==FIREFIGHT_STATE_ACTIVE;f++){
  update_firefight_logic(1);
  assert(go_combat_actor(4)&&players[4].respawn_timer>0);
  for(int i=5;i<activePlayers;i++)if(players[i].respawn_timer<=0){players[i].invuln_timer=0;players[i].isExposed=true;kill_player(i,0,true,false);}
 }
 assert(firefightWaveState==FIREFIGHT_STATE_VICTORY&&firefightWaveEnemiesRemaining==0);
 setup();
 eq_damage(0,MAX_PLAYERS,1000,true,DEATH_RAIL,players[0].pos);
 assert(exFields[EX_GOLEM_FIELD].id);
 start_firefight_wave(1);assert(!goActive&&!goCombatEnabled&&!exFields[EX_GOLEM_FIELD].id);for(int v=0;v<voxel_count;v++)assert(!voxels[v].golemOwned);
 enemy_cleanup(true);clear_world_voxels();shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();puts("Firefight Golem gravity wells, three phases, attack tempo, kill credit and reset passed");return 0;
}
