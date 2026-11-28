#include "raylib.h"
#ifdef __APPLE__
#include <OpenGL/gl3.h>
#define MACOS_GAMEPAD_IMPLEMENTATION
#endif
static bool testInput,focus=true,kd[512],kp[512],pads[4],pd[4][32],pp[4][32];static float axes[4][8];
static bool tkd(int k){return testInput?kd[k]:IsKeyDown(k);}static bool tkp(int k){return testInput?kp[k]:IsKeyPressed(k);}static bool ta(int d){return testInput?pads[d]:IsGamepadAvailable(d);}static bool tpd(int d,int b){return testInput?pd[d][b]:IsGamepadButtonDown(d,b);}static bool tpp(int d,int b){return testInput?pp[d][b]:IsGamepadButtonPressed(d,b);}static float tax(int d,int a){return testInput?axes[d][a]:GetGamepadAxisMovement(d,a);}static bool tf(void){return testInput?focus:IsWindowFocused();}
#define IsKeyDown tkd
#define IsKeyPressed tkp
#define IsGamepadAvailable ta
#define IsGamepadButtonDown tpd
#define IsGamepadButtonPressed tpp
#define GetGamepadAxisMovement tax
#define IsWindowFocused tf
#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
bool ffTestReviveHeld[4];
static void base(void){ce_shutdown();ce=(typeof(ce)){0};clear_world_voxels();clear_pickups();worldFloorHalfSize=40;worldPeriodic=true;netTransport.role=NET_ROLE_OFFLINE;gameState=GAME_STATE_CREATIVE;gameMode=GAME_MODE_DEATHMATCH;creativeModeActive=true;enemyLab=false;activePlayers=multiplayerActivePlayers=1;for(int i=0;i<4;i++){players[i]=(Player){.pos={0,5,0},.matter=100,.matterMax=100};playerInput[i]=multiplayerPlayerInput[i]=INPUT_TYPE_KEYBOARD;localSeats[i].sensitivity=1;}cmDocument=cm_new();ce_defaults(cmDocument);ce.active=true;ce.seats=1;for(int i=0;i<4;i++)ceSeats[i]=(CeSeat){.brush={3,3,3},.distance=8};ce_history();}
static void files(void){base();CmMap *m=cmDocument;assert(cm_reserve(m,4));ce_add_cell(m,0,0,0,ORANGE,0,false,1,CM_REMOVE|CM_TRIGGER);ce_property(&ceSeats[0],6,-1);assert(!strcmp(ce_item_name(&ceSeats[0]),"Structural"));ce_add_cell(m,0,1,0,BLUE,ceSeats[0].material,true,1,CM_BODY);ce_add_cell(m,3,0,3,RED,1,false,0,0);m->trapCount=1;m->seeds[0]=123;for(int i=0;i<PICKUP_TYPE_COUNT;i++)m->supplies[m->pickupCount++]=(Pickup){.type=i,.pos={i-10,1,10},.active=true};m->ducks[m->duckCount++]=(Vector3){20,0,20};assert(cm_validate(m));assert(cm_write(m,"artifacts/creative-roundtrip.map"));CmMap *r=cm_read("artifacts/creative-roundtrip.map");assert(r&&r->count==3&&r->pickupCount==PICKUP_TYPE_COUNT&&r->cells[1].reinforced&&r->cells[1].material==VOXEL_TYPE_STRUCTURAL&&r->trapCount==1&&r->duckCount==1);assert(cm_apply(r,true));assert(foundryTrapCount==1&&foundryTraps[0].explicitCells);assert(foundry_trap_trigger(&foundryTraps[0],0,0,0));assert(!foundry_trap_contains(&foundryTraps[0],0,0,0));assert(foundry_trap_contains(&foundryTraps[0],0,1,0));
 foundry_trap_release(0);
 int released=0;
 for(int n=voxel_count-1;n>=0;n--)if(voxels[n].foundryTrapId){
  assert(voxels[n].type==VOXEL_TYPE_STRUCTURAL);
  remove_voxel_index(n);
  released++;
 }
 assert(released==1);
 recycleFrameCounter+=RECYCLE_STATIC_RESTORE_DELAY+1;
 for(int frame=0;frame<120&&recycleQueueCount;frame++){++recycleFrameCounter;regeneration_step(1.f/60);}
 int restored=table_get_static_only(0,1,0);
 assert(restored>=0&&voxels[restored].type==VOXEL_TYPE_STRUCTURAL);
 cm_free(r);
 FILE *f=fopen("artifacts/creative-bad.map","w");fputs("FPSMAP2\nNAME Bad\nWORLD 80 1\nVOXELS 100\n",f);fclose(f);assert(!cm_read("artifacts/creative-bad.map"));assert(cmDocument==m&&voxel_count==3);assert(!cm_write(m,"artifacts/missing-directory/map.map"));f=fopen("artifacts/creative-legacy.map","w");fputs("FPSMAP1\nVOXELS 1\n0 0 0 1 2 3 255 0\nPICKUPS 0\n",f);fclose(f);r=cm_read("artifacts/creative-legacy.map");assert(r&&r->width==40&&!r->periodic&&r->count==1);cm_free(r);puts("Map serialization, legacy import, malformed input and trap metadata: PASS");}
static void bedrock(void)
{
    base();
    assert(cm_reserve(cmDocument,2));
    CeSeat *seat = &ceSeats[0];
    ce_property(seat,6,-1);
    ce_property(seat,6,-1);
    assert(!strcmp(ce_item_name(seat),"Bedrock"));
    ce_add_cell(cmDocument,0,4,0,GRAY,seat->material,false,0,0);
    ce_add_cell(cmDocument,1,4,0,BLUE,VOXEL_TYPE_SOLID,false,0,0);
    assert(cm_write(cmDocument,"artifacts/creative-bedrock.map"));
    CmMap *loaded = cm_read("artifacts/creative-bedrock.map");
    assert(loaded && cm_apply(loaded,true));
    int fixed = table_get_static_only(0,4,0);
    assert(fixed>=0 && voxels[fixed].type==VOXEL_TYPE_BEDROCK);
    assert(!ce_release_structure(fixed));
    players[0].matter = 0;
    assert(!melee_hit_voxels(&players[0],(Vector3){.25f,2.25f,-1},(Vector3){0,0,1},2));
    assert(players[0].matter==0);
    assert(activate_all_static_voxels(0));
    assert(table_get_static_only(0,4,0)>=0 && table_get_static_only(1,4,0)<0);
    assert(!activate_all_static_voxels(0));
    cm_free(loaded);
    puts("Bedrock placement, reload, resisted harvest and selective bulk activation: PASS");
}
static void editing(void){base();
 ce_property(&ceSeats[0],0,-1);
 assert(ce_edit(0,false));ce_commit();assert(cmDocument->count==27&&voxel_count==27);
 for(int n=0;n<27;n++)assert(cmDocument->cells[n].material==VOXEL_TYPE_STRUCTURAL&&voxels[n].type==VOXEL_TYPE_STRUCTURAL);
 ce_undo(1,false);assert(cmDocument->count==0&&voxel_count==0);ce_undo(2,true);assert(cmDocument->count==27);CmMap *r=cm_clone(cmDocument);r->width=256;assert(cm_validate(r));cm_free(r);int old=cmDocument->count;assert(cm_reserve(cmDocument,old+1));ce_add_cell(cmDocument,100,0,0,WHITE,0,false,0,0);cmDocument->width=256;assert(cm_validate(cmDocument));r=cm_clone(cmDocument);r->width=40;assert(!cm_validate(r));assert(cmDocument->width==256);cm_free(r);puts("Editing, shared undo/redo, size and bounds: PASS");}
static void templates(void){base();ce.dirty=false;ce_action(11);assert(cmDocument->count>1000);if(!cm_validate(cmDocument))fprintf(stderr,"Foundry: %s\n",cmError);assert(cm_validate(cmDocument));if(!ce_ready(cmDocument,ce.seats,true))fprintf(stderr,"Foundry ready: %s\n",ce.notice);assert(ce_ready(cmDocument,ce.seats,true));assert(cm_write(cmDocument,"artifacts/creative-foundry.map"));printf("Foundry: %d cells, %d traps\n",cmDocument->count,cmDocument->trapCount);ce.dirty=false;ce_action(12);if(!cm_validate(cmDocument))fprintf(stderr,"Crosscut: %s\n",cmError);assert(cm_validate(cmDocument));if(!ce_ready(cmDocument,ce.seats,true))fprintf(stderr,"Crosscut ready: %s\n",ce.notice);assert(ce_ready(cmDocument,ce.seats,true));printf("Crosscut: %d cells, %d traps\n",cmDocument->count,cmDocument->trapCount);}
static void gameplay(void){base();ce_play(2);assert(cmTesting&&gameState==GAME_STATE_PLAYING&&cmRuntime&&useCustomMap);assert(activePlayers==MAX_COMBATANTS);Vector3 p;assert(cm_spawn(CM_ENTRANCE,0,&p,NULL));assert(ff_spawn_position(4,&p));add_static_voxel_at_grid(1,0,1,RED,0);ce_return();assert(!cmTesting&&voxel_count==0&&cmDocument->count==0&&activePlayers==1);puts("Firefight test and exact editor restoration: PASS");}
static void custom_trap(void){base();CeSeat *s=&ceSeats[0];s->tool=5;s->item=5;assert(ce_edit(0,false));assert(cmDocument->trapCount==1);assert(cm_validate(cmDocument));ce_commit();int orange=0;for(int n=0;n<cmDocument->count;n++)orange+=(cmDocument->cells[n].flags&CM_REMOVE)!=0;assert(orange>1);assert(cm_apply(cmDocument,false));int trigger=-1;for(int n=0;n<voxel_count;n++)if(foundry_trap_trigger(&foundryTraps[0],voxels[n].gx,voxels[n].gy,voxels[n].gz)){trigger=n;break;}assert(trigger>=0);assert(foundry_trap_hit(trigger,0,false));foundry_trap_release(0);assert(foundryTraps[0].active);for(int n=0;n<cmDocument->count;n++){CmCell *c=&cmDocument->cells[n];if(c->flags&CM_REMOVE)assert(table_get_static_only(c->x,c->y,c->z)<0);}puts("Custom branching trap activation: PASS");}
static void physics_button(void){
 base();
 players[0].pos=(Vector3){.25f,5.25f,0};
 assert(cm_reserve(cmDocument,4));
 ce_add_cell(cmDocument,0,10,-8,BLUE,0,true,0,0);
 ce_add_cell(cmDocument,1,10,-8,BLUE,0,false,0,0);
 ce_add_cell(cmDocument,3,10,-8,WHITE,0,false,0,0);
 ce_refresh();
 ct_defaults(&ctLibrary);ctReady=true;testInput=true;
 ct_frame(.016f);ct_frame(.016f);
 kd[KEY_V]=true;ct_frame(.016f);ce_update(.016f);
 assert(ce.physicsPreview && table_get_static_only(0,10,-8)<0 && table_get_static_only(1,10,-8)<0);
 assert(table_get_static_only(3,10,-8)>=0);
 kd[KEY_V]=false;ct_frame(.016f);
 for(int n=0;n<30;n++)ce_update(PBD_MAX_STEP_DT);
 for(int n=0;n<voxel_count;n++)if(voxels[n].simulate)assert(voxels[n].pos.y<5);
 kd[KEY_V]=true;ct_frame(.016f);ce_update(.016f);
 assert(!ce.physicsPreview && table_get_static_only(0,10,-8)>=0 && voxel_count==3);
 assert(!ce.dirty && ce.historyCount==1 && cmDocument->count==3);
 kd[KEY_V]=false;ct_frame(.016f);testInput=false;
 players[0].pitch=80;
 ce_toggle_physics(0);assert(!ce.physicsPreview);
 puts("Creative physics button, falling structure, independent neighbor and reset: PASS");
}
static void object_moves(void){base();CeSeat *s=&ceSeats[0];s->tool=1;assert(ce_edit(0,false));assert(cmDocument->pickupCount==1);Vector3 before=cmDocument->supplies[0].pos;s->objectKind=1;s->objectIndex=0;s->distance=12;s->previewValid=false;assert(ce_edit(0,false));assert(cmDocument->pickupCount==1&&Vector3Distance(before,cmDocument->supplies[0].pos)>2);s->tool=4;s->item=CM_PLAYER;s->objectKind=2;s->objectIndex=0;s->yaw=90;int count=cmDocument->spawnCount;assert(ce_edit(0,false));assert(cmDocument->spawnCount==count&&cmDocument->spawns[0].yaw==90);s->tool=6;s->objectKind=0;assert(ce_edit(0,false));s->objectKind=3;s->objectIndex=0;s->distance=16;s->previewValid=false;assert(ce_edit(0,false));assert(cmDocument->duckCount==1);for(int n=0;n<140;n++)ce_commit();assert(ce.historyCount==128&&ce.bytes<=64u*1024u*1024u);puts("Move authored objects and bounded history: PASS");}
static void controls(void){base();testInput=true;ct_defaults(&ctLibrary);ctReady=true;ctMenuOpen=false;pads[3]=true;playerInput[0]=multiplayerPlayerInput[0]=INPUT_TYPE_GAMEPAD;localSeats[0].device=3;
 for(int d=0;d<4;d++){axes[d][GAMEPAD_AXIS_LEFT_TRIGGER]=axes[d][GAMEPAD_AXIS_RIGHT_TRIGGER]=-1;}ct_frame(.016f);ct_frame(.016f);
 pd[3][GAMEPAD_BUTTON_RIGHT_FACE_UP]=true;ct_frame(.016f);ce_update(.016f);assert(ceSeats[0].panel==1);pd[3][GAMEPAD_BUTTON_RIGHT_FACE_UP]=false;ct_frame(.016f);axes[3][GAMEPAD_AXIS_RIGHT_TRIGGER]=1;ct_frame(.016f);ce_update(.016f);assert(cmDocument->count==0);axes[3][GAMEPAD_AXIS_RIGHT_TRIGGER]=-1;ct_frame(.016f);
 pd[3][GAMEPAD_BUTTON_RIGHT_FACE_UP]=true;ct_frame(.016f);ce_update(.016f);pd[3][GAMEPAD_BUTTON_RIGHT_FACE_UP]=false;ct_frame(.016f);assert(!ceSeats[0].panel);
 axes[3][GAMEPAD_AXIS_RIGHT_TRIGGER]=1;ct_frame(.016f);ce_update(.016f);assert(cmDocument->count==27);axes[3][GAMEPAD_AXIS_RIGHT_TRIGGER]=-1;ct_frame(.016f);ce_update(.016f);assert(ce.historyCount==2);
 pd[3][GAMEPAD_BUTTON_LEFT_TRIGGER_1]=true;ct_frame(.016f);ce_update(.016f);pd[3][GAMEPAD_BUTTON_LEFT_TRIGGER_1]=false;ct_frame(.016f);assert(cmDocument->count==0);pd[3][GAMEPAD_BUTTON_RIGHT_TRIGGER_1]=true;ct_frame(.016f);ce_update(.016f);pd[3][GAMEPAD_BUTTON_RIGHT_TRIGGER_1]=false;ct_frame(.016f);assert(cmDocument->count==27);
 pads[1]=true;pp[1][GAMEPAD_BUTTON_MIDDLE_RIGHT]=true;ce_update(.016f);memset(pp,0,sizeof(pp));assert(activePlayers==2&&seat_device(1)==1);
 focus=false;axes[3][GAMEPAD_AXIS_RIGHT_TRIGGER]=1;ct_frame(.016f);ce_update(.016f);assert(!ceSeats[0].stroke);focus=true;memset(pd,0,sizeof(pd));testInput=false;puts("Assigned controller, menu capture, undo/redo, join, focus loss: PASS");}
static void file_menu(void){base();testInput=true;memset(pads,0,sizeof(pads));memset(kd,0,sizeof(kd));memset(kp,0,sizeof(kp));couchMenuDevice=-1;MakeDirectory("maps");char name[64],path[160];int seed=GetRandomValue(100000,999999);do{snprintf(name,sizeof(name),"__creative_test_%d",seed++);snprintf(path,sizeof(path),"maps/%s.map",name);}while(FileExists(path));ce.menu=2;ce_text(1,name);kp[KEY_ENTER]=true;assert(ce_frame());assert(FileExists(path)&&!ce.typing&&!strcmp(cmDocument->name,name));assert(!strcmp(ce.history[0]->name,name));remove(path);kp[KEY_ENTER]=false;ce.dirty=true;CmMap *before=cmDocument;ce_action(10);assert(ce.menu==6);ce.row=2;kp[KEY_ENTER]=true;ce_frame();assert(cmDocument==before&&ce.menu==2);kp[KEY_ENTER]=false;testInput=false;puts("Save As menu and unsaved cancellation: PASS");}
static void check_landmark_size(const CmMap *map, int kind)
{
    // Occupied width, height and depth of the original landmarks in 0.5 m cells.
    static const int original[][3] = {
        {11,6,11}, {41,13,5}, {9,15,9}, {11,13,11}, {11,12,11},
        {9,9,13}, {35,9,5}, {9,18,9}, {7,11,3}, {11,13,11}
    };
    int lo[3] = {512,512,512}, hi[3] = {-512,-512,-512};
    for (int i = 0; i < map->count; ++i) {
        const CmCell *c = &map->cells[i];
        if (kind == 1) {
            // A 6 m clear span and four 3.5 m approach spans pass under the whole deck.
            int a = c->x <= 0 ? -c->x : c->x - 1;
            if (a < 6) assert(c->y >= 5);
            if (abs(a - 16) < 4 || abs(a - 26) < 4) assert(c->y >= 3);
        }
        int xyz[] = {c->x,c->y,c->z};
        for (int j = 0; j < 3; ++j) {
            if (xyz[j] < lo[j]) lo[j] = xyz[j];
            if (xyz[j] > hi[j]) hi[j] = xyz[j];
        }
    }
    for (int j = 0; j < 3; ++j) assert(hi[j] - lo[j] + 1 == 2 * original[kind][j]);
}

static void walk_bridge_routes(void)
{
    Player *p = &players[0];
    float start = p->pos.z;
    bool passed_under_center = false;
    ct_frame(PBD_MAX_STEP_DT);
    kd[KEY_W] = true;
    for (int frame = 0; frame < 600 && p->pos.z < 4.0f; ++frame) {
        ct_frame(PBD_MAX_STEP_DT);
        HandleKeyboardInput(0, PBD_MAX_STEP_DT);
        net_integrate_player(p, PBD_MAX_STEP_DT, true);
        assert(fabsf(p->pos.x - 0.25f) < 0.25f);
        assert(p->onGround && fabsf(p->pos.y - BASE_EYE_HEIGHT) < 0.01f);
        if (fabsf(p->pos.z) < 0.25f) passed_under_center = true;
    }
    kd[KEY_W] = false;
    assert(start < -3.0f && passed_under_center && p->pos.z >= 4.0f);
    printf("Bridge central arch, walking forward from spawn: z %.2f to %.2f m\n", start, p->pos.z);

    // Walk the other route lengthwise. Jump on the approach and back up for a run-up if blocked.
    p->pos = (Vector3){-22.75f, BASE_EYE_HEIGHT, 0.25f};
    p->yaw = -90.0f;
    p->vel = (Vector3){0};
    bool landed_on_deck = false, backing_up = false;
    float turn_at = 0, jump_from = -22.45f;
    int jumps = 0;
    for (int frame = 0; frame < 2400 && p->pos.x < 23.25f; ++frame) {
        float before = p->pos.x;
        if (backing_up && before <= turn_at) backing_up = false;
        bool jump = !backing_up && p->onGround && before >= jump_from &&
                    before < -6.0f && !kd[KEY_SPACE];
        kd[KEY_W] = !backing_up;
        kd[KEY_S] = backing_up;
        kd[KEY_SPACE] = jump;
        if (jump) ++jumps;
        ct_frame(PBD_MAX_STEP_DT);
        HandleKeyboardInput(0, PBD_MAX_STEP_DT);
        net_integrate_player(p, PBD_MAX_STEP_DT, true);
        if (!backing_up && !jump && p->onGround && p->pos.x == before && before < -6.0f) {
            backing_up = true;
            turn_at = before - 0.75f;
            jump_from = turn_at + 0.1f;
        }
        if (fabsf(p->pos.x) < 3.0f && p->onGround &&
            fabsf(p->pos.y - BASE_EYE_HEIGHT - 7.0f) < 0.05f) landed_on_deck = true;
    }
    kd[KEY_W] = kd[KEY_S] = kd[KEY_SPACE] = false;
    assert(landed_on_deck && p->pos.x >= 23.25f);
    printf("Bridge deck, walking and jumping from the bank: %.2f m, %d jumps\n",
           p->pos.x + 22.75f, jumps);
}

static void landmark_tours(void){
 base();
 testInput=true;
 memset(pads,0,sizeof(pads));
 memset(kd,0,sizeof(kd));
 memset(kp,0,sizeof(kp));
 gameState=GAME_STATE_MENU;
 couchSelection=0;
 kp[KEY_UP]=kp[KEY_ENTER]=true;
 assert(couch_frame()&&gameState==GAME_STATE_CREATIVE);
 kp[KEY_UP]=kp[KEY_ENTER]=false;
 CmMap *original=cmDocument;
 ce.dirty=true;
 kp[KEY_DOWN]=true;
 assert(ce_frame());
 assert(ce_frame());
 kp[KEY_DOWN]=false;
 kp[KEY_ENTER]=true;
 assert(ce_frame()&&ce.menu==CE_LANDMARK_MENU);
 for(int kind=0;kind<LANDMARK_COUNT;kind++){
  kp[KEY_DOWN]=kind>0;
  assert(ce_frame()&&gameState==GAME_STATE_PLAYING&&ce.testing);
  assert(cmDocument==original&&cmRuntime&&!strcmp(cmRuntime->name,landmarkNames[kind]));
  assert(cmRuntime->count>0&&voxel_count==cmRuntime->count);
  check_landmark_size(cmRuntime,kind);
  assert(players[0].pos.z<0&&player_forward(&players[0]).z>.99f);
  assert(!player_aabb_hits_world_ex(players[0].pos,PLAYER_SIZE*.5f,0));
  kp[KEY_DOWN]=kp[KEY_ENTER]=false;
  if (kind == 1) walk_bridge_routes();
  ct_frame(1.f/60);
  kd[KEY_F10]=true;
  ct_frame(1.f/60);
  ce_frame();
  assert(gameState==GAME_STATE_CREATIVE&&ce.menu==CE_LANDMARK_MENU);
  assert(cmDocument==original&&ce.dirty&&ce.row==kind);
  kd[KEY_F10]=false;
  ct_frame(1.f/60);
  kp[KEY_ENTER]=true;
 }
 kp[KEY_ENTER]=false;
 testInput=false;
 puts("All ten landmark menu launches, grounded spawns and F10 returns: PASS");
}
static void spillway_walk_frame(void)
{
    ct_frame(PBD_MAX_STEP_DT);
    HandleKeyboardInput(0,PBD_MAX_STEP_DT);
    net_integrate_player(&players[0],PBD_MAX_STEP_DT,true);
    spillway_update_current();
}

static void walk_spillway(void)
{
    Player *p = &players[0];
    int lives = firefightTeamLives;
    for (int crossing = 0; crossing < 2; ++crossing) {
        float floor = crossing ? 4.0f : 10.0f;
        p->pos = (Vector3){-18,floor + BASE_EYE_HEIGHT,crossing ? 15 : -5};
        p->yaw = -90;
        p->vel = (Vector3){0};
        kd[KEY_W] = false;
        ct_frame(PBD_MAX_STEP_DT);
        kd[KEY_W] = true;
        for (int tick = 0; tick < 900 && p->pos.x < 20; ++tick) {
            spillway_walk_frame();
            assert(fabsf(p->pos.y - floor - BASE_EYE_HEIGHT) < 0.1f);
        }
        assert(p->pos.x >= 20 && combatantLife[0] == LIFE_ALIVE);
        if (crossing == 0) {
            p->yaw = 180;
            for (int tick = 0; tick < 900 && p->pos.z < 15; ++tick)
                spillway_walk_frame();
            assert(p->pos.z >= 15 && fabsf(p->pos.y - 4 - BASE_EYE_HEIGHT) < 0.1f);
        }
    }
    p->pos = (Vector3){0,10 + BASE_EYE_HEIGHT,-5};
    p->yaw = 180;
    p->vel = (Vector3){0};
    for (int tick = 0; tick < 600 && combatantLife[0] == LIFE_ALIVE; ++tick)
        spillway_walk_frame();
    kd[KEY_W] = false;
    assert(combatantLife[0] == LIFE_WAITING && firefightTeamLives == lives - 1);
    for (int tick = 0; tick < 6000 && combatantLife[0] == LIFE_WAITING; ++tick) {
        ff_update_coop(PBD_MAX_STEP_DT);
        spillway_update_current();
    }
    assert(combatantLife[0] == LIFE_ALIVE && fabsf(p->pos.x) >= 12 && firefightTeamLives == lives - 1);
    puts("Spillway upper and lower crossings, east stairs, fall through crest gap and co-op respawn: PASS");
}

static void spillway_enemy_crossings(void)
{
    const int slot = MAX_PLAYERS;
    const int entrances[] = {1,3,2,3};
    for (int route = 0; route < 4; ++route) {
        int group = entrances[route];
        Vector3 start, goal;
        assert(cm_spawn(CM_ENTRANCE,group,&start,NULL));
        if (route < 2) assert(cm_spawn(CM_ENTRANCE,group-1,&goal,NULL));
        else assert(cm_spawn(CM_PLAYER,0,&goal,NULL));
        init_firefight_bot_entity(slot,ENEMY_TYPE_STANDARD,INPUT_TYPE_BOT_MEDIUM);
        Player *p = &players[slot];
        p->pos = start;
        if (route >= 2) {
            aiCombat[slot].target = 0;
            aiCombat[slot].known = goal;
        }
        for (int tick = 0; tick < 1600; ++tick) {
            Vector3 delta = world_delta(goal,p->pos);
            if (hypotf(delta.x,delta.z) < 3.0f && fabsf(delta.y) < 1) break;
            if (route >= 2) delta.y = 0;  // Riflemen steer toward their remembered target in X/Z.
            bot_apply_move(p,&botStates[slot],delta,MOVE_SPEED,0.02f);
            net_integrate_player(p,0.02f,true);
            assert(p->pos.y > 3.0f);
        }
        assert(hypotf(p->pos.x-goal.x,p->pos.z-goal.z) < 3.0f && fabsf(p->pos.y-goal.y) < 1);
    }
    puts("Spillway rifleman pursuit across both decks and from the lower entrances to spawn: PASS");
}

static void seven_arches_firefight(void)
{
    base();
    creativeModeActive = ce.active = false;
    testInput = true;
    gameState = GAME_STATE_MENU;
    couchSelection = 0;
    kp[KEY_ENTER] = true;
    assert(couch_frame() && couchFirefightMenu);
    couchSelection = 1;
    assert(couch_frame() && couchLobby);
    kp[KEY_ENTER] = false;
    kp[KEY_TAB] = true;
    assert(couch_frame() && ce.lobby);
    kp[KEY_TAB] = false;
    kp[KEY_DOWN] = kp[KEY_ENTER] = true;
    assert(ce_frame() && !ce.lobby && useCustomMap && !strcmp(cmSelectedPath,SEVEN_ARCHES_MAP));
    kp[KEY_DOWN] = kp[KEY_ENTER] = false;
    kp[KEY_K] = true;
    assert(couch_frame() && multiplayerActivePlayers == 2);
    kp[KEY_K] = false;
    for (int d = 0; d < 2; ++d) {
        pads[d] = pp[d][GAMEPAD_BUTTON_MIDDLE_RIGHT] = true;
        assert(couch_frame() && multiplayerActivePlayers == 3 + d);
        pp[d][GAMEPAD_BUTTON_MIDDLE_RIGHT] = false;
    }
    kp[KEY_ENTER] = kp[KEY_RIGHT_SHIFT] = true;
    pp[0][GAMEPAD_BUTTON_RIGHT_FACE_DOWN] = pp[1][GAMEPAD_BUTTON_RIGHT_FACE_DOWN] = true;
    assert(couch_frame() && gameState == GAME_STATE_PLAYING && firefightHumans == 4);
    kp[KEY_ENTER] = false;
    assert(!strcmp(cmRuntime->name,"The Spillway") && !cmRuntime->periodic);
    assert(firefightWave == 1 && fpCheckpoint.valid);
    const int frame[][3] = {
        {9,20,55},  // Dam outlet pier
        {0,18,-16}, // Crest arch rib
        {0,6,28},   // Service bridge girder
        {18,3,30}   // Service bridge pile
    };
    for (size_t i=0;i<sizeof(frame)/sizeof(frame[0]);++i) {
        int id=table_get_static_only(frame[i][0],frame[i][1],frame[i][2]);
        assert(id>=0 && voxels[id].type==VOXEL_TYPE_BEDROCK);
    }
    int railing=table_get_static_only(21,9,26);
    assert(railing>=0 && voxels[railing].type==VOXEL_TYPE_SOLID);
    walk_spillway();
    for (int i = 0; i < 4; ++i) {
        Vector3 marker, position;
        ffEntrance = i;
        assert(cm_spawn(CM_ENTRANCE,i,&marker,NULL) && ff_spawn_position(MAX_PLAYERS,&position));
        assert(Vector3Distance(position,marker) < 1.0f);
    }
    update_firefight_logic(3.0f);
    assert(firefightEnemiesSpawned > 0);
    for (int tick = 0; tick < 400 && firefightWaveState == FIREFIGHT_STATE_ACTIVE; ++tick) {
        update_firefight_logic(0.5f);
        for (int i = MAX_PLAYERS; i < MAX_COMBATANTS; ++i)
            if (players[i].respawn_timer <= 0) kill_player(i,0,true,false);
    }
    assert(firefightWaveState == FIREFIGHT_STATE_LOOT);
    update_firefight_logic(FF_LOOT_SECONDS + 1.0f);
    assert(firefightWaveState == FIREFIGHT_STATE_INTERMISSION);
    Vector3 marker;
    assert(cm_spawn(CM_CAMP,0,&marker,NULL) && camp.active && Vector3Distance(camp.pos,marker) < 0.15f);
    camp_end();
    start_firefight_wave(12);
    update_firefight_logic(3.0f);
    assert(cm_spawn(CM_BOSS,0,&marker,NULL) && goActive && goCombatEnabled);
    assert(Vector3Distance(goFight.position,marker) < 0.15f);
    if (getenv("FPS_FIREFIGHT_SAVE") && getenv("FPS_FIREFIGHT_SAVE")[0]) {
        cmSelectedPath[0] = 0;
        useCustomMap = false;
        assert(fp_save_continue() && firefightWave == 12 && useCustomMap);
        assert(!strcmp(cmRuntime->name,"The Spillway") && !strcmp(cmSelectedPath,SEVEN_ARCHES_MAP));
    }
    puts("Spillway lobby, four entrances, wave spawn, camp and boss: PASS");
    ResetGame();
    spillway_enemy_crossings();

    // Wake the side landing, then traverse both routes in the damaged map.
    int girder=table_get_static_only(0,6,22);
    assert(girder>=0 && activate_static_voxel_for_tether(girder,0,ACTIVATION_TETHER_BELIEF));
    assert(amr_reconcile_body_registry());
    int coarse_frame_nodes=0;
    for (int i=0;i<vgsHierarchy.node_count;++i) {
        VgsHierarchyNode *node=&vgsHierarchy.nodes[i];
        if (node->material_mask==VGS_MATERIAL_STRUCTURAL &&
            vgs_node_constraints_enabled(node) && !vgs_node_has_active_children(node))
            ++coarse_frame_nodes;
    }
    assert(coarse_frame_nodes>0);
    assert(activate_static_voxel_for_tether(table_get_static_only(21,9,26),0,ACTIVATION_TETHER_BELIEF));
    enemy_blast_terrain((EnemyCharge){.owner=0,.pos={2.75f,10.25f,-8.75f}});
    walk_spillway();
    puts("Spillway crossings after landing and rail activation and a crest blast: PASS");
}

static void sandbox(void){base();ce_play(0);assert(cmTesting&&ce.sandbox&&enemyLab&&ce.menu==7);int count=cmDocument->count;enemy_lab_spawn(4,ENEMY_TYPE_SWARMER,(Vector3){0,1,-6});assert(players[4].respawn_timer==0);ce_return();assert(!cmTesting&&!enemyLab&&cmDocument->count==count);puts("Sandbox enemy preview and restoration: PASS");}
static bool lanJoined,lanOkay;
static void lan_receive(NetTransport *t,int peer,uint8_t channel,const uint8_t *data,size_t len,void *user){NetReader r;NetPacketHeader h;net_reader_init(&r,data,len);if(!net_read_header(&r,&h))return;net_on_receive(t,peer,channel,data,len,user);if(t->role==NET_ROLE_HOST&&h.type==NET_MSG_HELLO&&netPeerPlayerMask[peer]){lanJoined=true;net_host_start_match();}if(t->role==NET_ROLE_CLIENT&&netWorldReady){lanOkay=useCustomMap&&FLOOR_SIZE==128&&cmRuntime&&cmRuntime->spawnCount==8&&cmRuntime->duckCount==1&&foundryTrapCount==1&&foundryTraps[0].originalCount==2&&foundryTraps[0].original[1].type==VOXEL_TYPE_STRUCTURAL&&table_get_static_only(0,1,0)>=0&&voxels[table_get_static_only(0,1,0)].type==VOXEL_TYPE_STRUCTURAL;}}
static int lan(bool host){base();gameMode=GAME_MODE_DEATHMATCH;creativeModeActive=false;ce.active=false;currentWorldType=WORLD_TYPE_TEST;assert(net_transport_global_init());if(host){cmDocument->width=256;assert(cm_reserve(cmDocument,2));ce_add_cell(cmDocument,0,0,0,ORANGE,0,false,1,CM_REMOVE|CM_TRIGGER);ce_add_cell(cmDocument,0,1,0,BLUE,VOXEL_TYPE_STRUCTURAL,true,1,CM_BODY);cmDocument->trapCount=1;cmDocument->ducks[cmDocument->duckCount++]=(Vector3){30,0,30};assert(cm_write(cmDocument,"artifacts/creative-lan.map"));strcpy(cmSelectedPath,"artifacts/creative-lan.map");useCustomMap=true;assert(net_transport_host(&netTransport,27957));net_set_host_local_players(1);netLobbyStarted=false;gameState=GAME_STATE_LOBBY;}else{cmSelectedPath[0]=0;netRequestedLocalPlayers=1;net_prepare_client_local_players(1);assert(net_transport_connect(&netTransport,"127.0.0.1",27957));}
 double start=GetTime();while(GetTime()-start<12){net_transport_pump(&netTransport,lan_receive,net_on_connect,NULL);if(!host&&!netTransport.connected)net_send_hello();if(!host&&lanOkay)break;WaitTime(.01);}assert(host?lanJoined:lanOkay);puts(host?"Custom map LAN host: PASS":"Custom map LAN client without map file: PASS");net_transport_shutdown(&netTransport);return 0;}
static void scenes(void){base();weaponRenderingReady=weapon_renderer_init();character_renderer_init();voxel_ca_init();voxel_ca_update(1);ce.dirty=false;ce_action(11);RenderTexture2D screens[4]={0};int rp=0,rw=0,rh=0;
 for(int scenario=0;scenario<2;scenario++){if(scenario){cmDocument->width=256;assert(cm_validate(cmDocument));ce_refresh();}activePlayers=multiplayerActivePlayers=ce.seats=4;for(int i=0;i<4;i++){players[i].pos=(Vector3){(i-1.5f)*8,6,22};players[i].yaw=0;players[i].pitch=-12;ceSeats[i].panel=i==0?2:0;ceSeats[i].tool=i==0?1:0;ceSeats[i].item=2;}
 double times[90];for(int f=0;f<100;f++){double start=GetTime();ce_thumbnails();render_gameplay_view(screens,&rp,&rw,&rh,true);glFinish();if(f>=10)times[f-10]=(GetTime()-start)*1000;}for(int a=0;a<90;a++)for(int b=a+1;b<90;b++)if(times[b]<times[a]){double t=times[a];times[a]=times[b];times[b]=t;}printf("Editor %dm four-view: median %.3f ms, p95 %.3f ms\n",(int)cmDocument->width,times[45],times[85]);TakeScreenshot(scenario?"artifacts/creative-256-scene.png":"artifacts/creative-foundry-scene.png");assert(activePlayers==4);}
 for(int i=0;i<rp;i++)UnloadRenderTexture(screens[i]);character_renderer_shutdown();weapon_renderer_shutdown();shutdown_world_visuals();}
static void captures(void){base();ceSeats[0].panel=1;for(int size=0;size<2;size++){int w=size?640:1280,h=size?360:720;RenderTexture2D rt=LoadRenderTexture(w,h);BeginTextureMode(rt);ClearBackground(DARKGRAY);ce_hud(0,w,h);EndTextureMode();Image im=LoadImageFromTexture(rt.texture);ImageFlipVertical(&im);ExportImage(im,size?"artifacts/creative-four-player.png":"artifacts/creative-full.png");UnloadImage(im);UnloadRenderTexture(rt);}}
int main(int argc,char **argv){SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);InitWindow(1280,720,"Creative tests");MakeDirectory("artifacts");if(argc>1){if(!strcmp(argv[1],"seven-arches")){seven_arches_firefight();CloseWindow();return 0;}if(!strcmp(argv[1],"bench")){scenes();ce_shutdown();CloseWindow();return 0;}return lan(!strcmp(argv[1],"host"));}landmark_tours();physics_button();files();bedrock();editing();templates();gameplay();custom_trap();object_moves();controls();file_menu();sandbox();captures();ce_shutdown();clear_world_voxels();CloseWindow();puts("Creative regression tests passed");return 0;}
