#define FIREFIGHT_TESTING
#include "raylib.h"
/* Exercise the actual couch shell with deterministic virtual devices. */
static bool testKeys[512],testPads[4],testButtons[4][32];
static float testAxes[4][8];
static bool test_key_pressed(int key) {return key>=0&&key<512&&testKeys[key];}
static bool test_pad_available(int pad) {return pad>=0&&pad<4&&testPads[pad];}
static bool test_button_pressed(int pad,int button) {return test_pad_available(pad)&&button>=0&&button<32&&testButtons[pad][button];}
static float test_pad_axis(int pad,int axis) {return test_pad_available(pad)&&axis>=0&&axis<8?testAxes[pad][axis]:0;}
#define IsKeyPressed test_key_pressed
#define IsGamepadAvailable test_pad_available
#define IsGamepadButtonPressed test_button_pressed
#define GetGamepadAxisMovement test_pad_axis
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
bool ffTestReviveHeld[4];
static int compare_ms(const void *a,const void *b) {
    double x=*(const double*)a,y=*(const double*)b;return (x>y)-(x<y);
}

static void test_down(int i) {
    players[i].invuln_timer=0;
    players[i].isExposed=true;
    kill_player(i,4,false,false);
    assert(combatantLife[i]==LIFE_DOWNED);
}

static void capture_arena(const char *path) {
    RenderTexture2D mapShot=LoadRenderTexture(1000,1000);
    Camera3D mapCamera={.position={FLOOR_SIZE*1.45f,FLOOR_SIZE*1.85f,FLOOR_SIZE*1.45f},.target={0,0,0},.up={0,1,0},.fovy=48,.projection=CAMERA_PERSPECTIVE};
    BeginTextureMode(mapShot);ClearBackground((Color){30,35,43,255});BeginMode3D(mapCamera);
    DrawPlane((Vector3){0,0,0},(Vector2){FLOOR_SIZE*2,FLOOR_SIZE*2},(Color){74,77,72,255});
    for(int v=0;v<voxel_count;v++) DrawCube(voxels[v].pos,VOXEL_SIZE,VOXEL_SIZE,VOXEL_SIZE,voxels[v].color);
    EndMode3D();EndTextureMode();
    Image mapImage=LoadImageFromTexture(mapShot.texture);ImageFlipVertical(&mapImage);
    ExportImage(mapImage,path);UnloadImage(mapImage);UnloadRenderTexture(mapShot);
}

static void lobby_input_frame(void) {
    assert(ce_frame() || couch_frame());
    memset(testKeys,0,sizeof(testKeys));
    memset(testButtons,0,sizeof(testButtons));
    memset(testAxes,0,sizeof(testAxes));
}

static void lobby_key(int key) {
    testKeys[key]=true;
    lobby_input_frame();
}

static void lobby_pad(int device, int button) {
    testButtons[device][button]=true;
    lobby_input_frame();
}

static void test_firefight_lobby_navigation(void) {
    memset(testPads,0,sizeof(testPads));
    gameMode=GAME_MODE_FIREFIGHT;
    gameState=GAME_STATE_MENU;
    firefightFoundry=true;
    couch_firefight_options();
    couchSelection=1;
    lobby_key(KEY_ENTER);
    assert(couchLobby && couchSelection==FF_LOBBY_READY && !couchReady[0]);

    bool endless=firefightEndless, checkpoints=firefightCheckpoints;
    lobby_key(KEY_RIGHT);
    assert(firefightEndless==endless);
    lobby_key(KEY_DOWN);
    assert(couchSelection==FF_LOBBY_BACK);
    lobby_key(KEY_DOWN);
    assert(couchSelection==FF_LOBBY_MODE);
    lobby_key(KEY_UP);
    assert(couchSelection==FF_LOBBY_BACK);
    lobby_key(KEY_UP);
    assert(couchSelection==FF_LOBBY_READY);
    lobby_key(KEY_DOWN);
    lobby_key(KEY_DOWN);
    lobby_key(KEY_ENTER);
    assert(firefightEndless!=endless && gameState==GAME_STATE_MENU);
    lobby_key(KEY_LEFT);
    assert(firefightEndless==endless);

    lobby_key(KEY_DOWN);
    assert(couchSelection==FF_LOBBY_MAP);
    lobby_key(KEY_ENTER);
    assert(ce.lobby && couchLobby && !couchReady[0]);
    lobby_key(KEY_ESCAPE);
    assert(!ce.menu && couchLobby && couchSelection==FF_LOBBY_MAP);
    lobby_key(KEY_DOWN);
    lobby_key(KEY_RIGHT);
    assert(couchSelection==FF_LOBBY_CHECKPOINTS && firefightCheckpoints!=checkpoints);
    lobby_key(KEY_ENTER);
    assert(firefightCheckpoints==checkpoints);
    lobby_key(KEY_C);
    assert(firefightCheckpoints!=checkpoints);
    lobby_key(KEY_C);
    assert(firefightCheckpoints==checkpoints);
    lobby_key(KEY_TAB);
    assert(ce.lobby && couchSelection==FF_LOBBY_MAP);
    lobby_key(KEY_ESCAPE);

    NetTransport occupied={0};
    assert(net_transport_host(&occupied,0) && occupied.host->address.port);
    uint16_t requestedPort=netRequestedPort;
    netRequestedPort=occupied.host->address.port;
    lobby_key(KEY_H);
    assert(couchLobby && couchSelection==FF_LOBBY_HOST && netTransport.role==NET_ROLE_OFFLINE);
    assert(couchFirefightHostError && netTransport.last_error[0]);
    net_transport_shutdown(&occupied);
    lobby_key(KEY_ENTER);
    assert(!couchLobby && gameState==GAME_STATE_LOBBY && netTransport.role==NET_ROLE_HOST);
    net_transport_shutdown(&netTransport);
    netRequestedRole=NET_ROLE_OFFLINE;
    netRequestedPort=requestedPort;

    gameState=GAME_STATE_MENU;
    couch_firefight_options();
    couchSelection=1;
    lobby_key(KEY_ENTER);
    lobby_key(KEY_DOWN);
    lobby_key(KEY_ENTER);
    assert(couchFirefightMenu && !couchLobby && couchSelection==1);
    lobby_key(KEY_ENTER);
    lobby_key(KEY_ESCAPE);
    assert(couchFirefightMenu && !couchLobby && couchSelection==1);
    lobby_key(KEY_ENTER);
    lobby_key(KEY_ENTER);
    assert(!couchLobby && gameState==GAME_STATE_PLAYING && firefightHumans==1);

    gameState=GAME_STATE_MENU;
    couch_firefight_options();
    couchSelection=1;
    lobby_key(KEY_ENTER);
    lobby_key(KEY_K);
    assert(multiplayerActivePlayers==2 && multiplayerPlayerInput[1]==INPUT_TYPE_KEYBOARD);

    testPads[1]=true;
    lobby_key(KEY_UP);
    assert(couchSelection==FF_LOBBY_READY && multiplayerPlayerInput[0]==INPUT_TYPE_KEYBOARD);
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_DOWN);
    assert(!couchReady[0] && !couchReady[1]);
    lobby_pad(1,GAMEPAD_BUTTON_MIDDLE_RIGHT);
    assert(multiplayerActivePlayers==3 && seat_device(2)==1);
    testPads[3]=true;
    lobby_pad(3,GAMEPAD_BUTTON_MIDDLE_RIGHT);
    assert(multiplayerActivePlayers==4);
    lobby_pad(3,GAMEPAD_BUTTON_RIGHT_FACE_RIGHT);
    assert(multiplayerActivePlayers==3 && couchLobby);

    testAxes[1][GAMEPAD_AXIS_LEFT_Y]=-0.8f;
    lobby_input_frame();
    assert(couchSelection==FF_LOBBY_HOST);
    lobby_pad(1,GAMEPAD_BUTTON_LEFT_FACE_DOWN);
    assert(couchSelection==FF_LOBBY_READY);
    lobby_key(KEY_TAB);
    assert(!ce.menu);
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_UP);
    assert(ce.lobby && couchSelection==FF_LOBBY_MAP);
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_RIGHT);
    assert(!ce.menu && couchLobby && couchSelection==FF_LOBBY_MAP);
    lobby_pad(1,GAMEPAD_BUTTON_LEFT_FACE_UP);
    lobby_pad(1,GAMEPAD_BUTTON_LEFT_FACE_UP);
    lobby_pad(1,GAMEPAD_BUTTON_LEFT_FACE_UP);
    assert(couchSelection==FF_LOBBY_READY);

    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_DOWN);
    assert(!couchReady[0] && !couchReady[1] && couchReady[2]);
    lobby_key(KEY_ENTER);
    assert(couchReady[0] && !couchReady[1] && couchReady[2]);
    testKeys[KEY_RIGHT_SHIFT]=true;
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_LEFT);
    assert(firefightCheckpoints!=checkpoints && gameState==GAME_STATE_MENU);
    assert(!couchReady[0] && !couchReady[1] && !couchReady[2]);

    lobby_key(KEY_ENTER);
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_DOWN);
    testPads[1]=testPads[3]=false;
    lobby_key(KEY_RIGHT_SHIFT);
    assert(couchLobby && couchMenuDevice==-1 && couchReady[0] && couchReady[1] && !couchReady[2]);
    lobby_key(KEY_DOWN);
    assert(couchSelection==FF_LOBBY_BACK);
    lobby_key(KEY_UP);
    testPads[1]=true;
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_DOWN);
    assert(!couchLobby && gameState==GAME_STATE_PLAYING && firefightHumans==3);

    gameState=GAME_STATE_MENU;
    couch_firefight_options();
    couchSelection=1;
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_DOWN);
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_RIGHT);
    assert(couchFirefightMenu && !couchLobby && couchSelection==1);

    for (int i=0; i<4; ++i) testPads[i]=true;
    lobby_pad(1,GAMEPAD_BUTTON_RIGHT_FACE_DOWN);
    assert(couchLobby && couchSelection==FF_LOBBY_READY && seat_device(0)==1);
    for (int i=0; i<4; ++i) testButtons[i][GAMEPAD_BUTTON_MIDDLE_RIGHT]=true;
    lobby_input_frame();
    assert(multiplayerActivePlayers==4);
    for (int i=0; i<4; ++i) testButtons[i][GAMEPAD_BUTTON_RIGHT_FACE_DOWN]=true;
    lobby_input_frame();
    assert(!couchLobby && gameState==GAME_STATE_PLAYING && firefightHumans==4);
    puts("Firefight lobby navigation, hosting, and solo, mixed, and four-controller starts passed");
}

static void test_firefight_campaign(void) {
    gameMode=GAME_MODE_FIREFIGHT;firefightFoundry=true;
    multiplayerActivePlayers=4;firefightPractice=false;
    ResetGame();gameState=GAME_STATE_PLAYING;
    assert(activePlayers==MAX_COMBATANTS && firefightHumans==4);
    assert(FLOOR_SIZE==40);
    /* Opening waves must actually spawn swarmers, not just label them easier. */
    update_firefight_logic(2.1f);
    for(int i=4;i<MAX_COMBATANTS;i++) if(players[i].respawn_timer<=0) assert(players[i].enemyType==ENEMY_TYPE_SWARMER);
    ResetGame();
    for(int i=0;i<4;i++) assert(combatantLife[i]==LIFE_ALIVE);
    for(int i=4;i<MAX_COMBATANTS;i++) assert(players[i].respawn_timer>0);
    start_firefight_wave(5);
    for(int n=0;n<30;n++)update_firefight_logic(2.1f);
    int alive=0,giants=0;
    for(int i=4;i<MAX_COMBATANTS;i++) if(players[i].respawn_timer<=0) {alive++;giants+=players[i].enemyType==ENEMY_TYPE_GOLIATH;}
    /* Carrier substitutions preserve totals and the existing two-specialist cap;
       one more reinforcement now waits until a specialist dies. */
    assert(alive==11 && giants==0);
    /* A real full-capacity combatant solver dispatch catches GPU uniform/tether bounds. */
    simulate_voxel_pbd_steps(1.0f/120,2);
    players[0].pos=(Vector3){0,4,0};players[1].pos=(Vector3){1,4,0};
    test_down(1);assert(firefightTeamLives==3);
    ffTestReviveHeld[0]=true;players[0].last_damage_time=-1000;
    ff_update_coop(1);assert(reviveProgress[1]>0);
    ffTestReviveHeld[0]=false;ff_update_coop(.1f);assert(reviveProgress[1]==0);
    players[0].matter=0;ffTestReviveHeld[0]=true;ff_update_coop(.1f);assert(reviveProgress[1]>0);
    players[0].matter=100;players[0].pos.x=10;ff_update_coop(.1f);assert(reviveProgress[1]==0);
    players[0].pos.x=0;players[0].last_damage_time=(float)GetTime();ff_update_coop(.1f);assert(reviveProgress[1]==0);
    players[0].last_damage_time=-1000;
    ffTestReviveHeld[0]=true;
    ff_update_coop(3.1f);
    assert(combatantLife[1]==LIFE_ALIVE && players[1].matter==35);
    assert(players[0].matter==100 && reviveCount[0]==1);
    ffTestReviveHeld[0]=false;
    test_down(1);int deaths=players[1].deaths;
    ff_update_coop(300);assert(combatantLife[1]==LIFE_DOWNED && firefightTeamLives==3 && players[1].deaths==deaths);
    players[0].pos=v_add(players[1].death_pos,(Vector3){1,0,0});players[0].last_damage_time=-1000;
    ffTestReviveHeld[0]=true;ff_update_coop(3.1f);ffTestReviveHeld[0]=false;
    assert(combatantLife[1]==LIFE_ALIVE);
    // A complete wipe still resolves deaths against the existing shared lives.
    for(int i=0;i<4;i++)test_down(i);
    ff_update_coop(.1f);assert(firefightTeamLives==0 && combatantLife[3]==LIFE_SPECTATING);
    for(int i=0;i<3;i++)assert(combatantLife[i]==LIFE_WAITING);
    ff_update_coop(5.1f);assert(combatantLife[1]==LIFE_ALIVE);
    test_down(1);ff_update_coop(300);assert(combatantLife[1]==LIFE_DOWNED);
    firefightWave=2;personalRanks[2][UPGRADE_SPEED]=1;ff_wave_complete();
    assert(combatantLife[1]==LIFE_ALIVE && players[1].matter==MATTER_MAX_DEFAULT);
    assert(firefightTeamLives==1 && personalRanks[2][UPGRADE_SPEED]==1);
    update_firefight_logic(FF_LOOT_SECONDS);
    for(int i=0;i<4;i++){prepChoices[i]=i%3;prepReady[i]=true;}
    update_firefight_logic(5.1f);assert(firefightWave==3 && ff_rank(0,UPGRADE_HARVEST)==1 && ff_capacity(1)==110 && players[1].matter==110 && ff_rank(2,UPGRADE_SPEED)==2);
    assert(ff_harvest_amount(0)==15 && ff_harvest_amount(4)==MATTER_MELEE_HARVEST);
    firefightWave=FF_WAVE_COUNT;firefightEndless=false;ff_wave_complete();assert(firefightWaveState==FIREFIGHT_STATE_VICTORY);
    firefightEndless=true;ff_wave_complete();assert(firefightWaveState==FIREFIGHT_STATE_LOOT);
    /* Four views render without indexing enemy slots as cameras. */
    RenderTexture2D screens[4]={0};int count=0,w=0,h=0;
    gameState=GAME_STATE_PLAYING;
    render_gameplay_view(screens,&count,&w,&h,false);
    assert(count==4);
    Image view=LoadImageFromTexture(screens[0].texture);
    ImageFlipVertical(&view);
    ExportImage(view,"artifacts/firefight-quarter-view.png");UnloadImage(view);
    for(int humans=1;humans<=4;humans++) {
        firefightHumans=humans;
        render_gameplay_view(screens,&count,&w,&h,false);assert(count==humans);
    }
    firefightHumans=4;
    /* Compare identical four-view scenes with zero/four animated decoys. */
    start_firefight_wave(1);
    for(int pass=0;pass<2;pass++){
        if(pass)for(int seat=0;seat<4;seat++){players[seat].respawn_timer=0;combatantLife[seat]=LIFE_ALIVE;assert(hologram_deploy(seat));}
        double begin=GetTime();
        for(int frame=0;frame<30;frame++){hologram_tick(1.f/60);render_gameplay_view(screens,&count,&w,&h,false);}
        fprintf(stderr,"Four-view render with %d decoys: %.3f ms/frame\n",pass*4,1000*(GetTime()-begin)/30);
        if(pass){Image capture=LoadImageFromTexture(screens[0].texture);ImageFlipVertical(&capture);ExportImage(capture,"artifacts/four-player-hologram.png");UnloadImage(capture);}
    }
    memset(holograms,0,sizeof(holograms));
    /* Refill the arena and measure actual simulation plus four-view rendering. */
    start_firefight_wave(5);
    for(int n=0;n<30;n++)update_firefight_logic(2.1f);
    double samples[30];
    for(int n=0;n<35;n++) {
        double before=GetTime();
        simulate_voxel_pbd_steps(1.0f/120,2);
        render_gameplay_view(screens,&count,&w,&h,false);
        if(n>=5)samples[n-5]=(GetTime()-before)*1000;
    }
    qsort(samples,30,sizeof(double),compare_ms);
    printf("Four-view firefight (%s): p50 %.2f ms, p95 %.2f ms\n",physics_backend_name(physicsBackend.active),samples[15],samples[28]);
    for(int i=0;i<count;i++)UnloadRenderTexture(screens[i]);
    /* Team wipe with no reserves must terminate, not leave downed bodies forever. */
    firefightWaveState=FIREFIGHT_STATE_ACTIVE;firefightTeamLives=0;
    for(int i=0;i<4;i++)test_down(i);
    ff_update_coop(.1f);assert(firefightWaveState==FIREFIGHT_STATE_DEFEAT);
    /* Solo uses reserves directly and cannot wait for an impossible revive. */
    multiplayerActivePlayers=1;firefightEndless=false;ResetGame();gameState=GAME_STATE_PLAYING;
    players[0].invuln_timer=0;kill_player(0,4,false,false);
    assert(combatantLife[0]==LIFE_WAITING && firefightTeamLives==2);
    ff_update_coop(5.1f);assert(combatantLife[0]==LIFE_ALIVE);
    firefightPractice=true;ResetGame();gameState=GAME_STATE_PLAYING;
    practiceStep=1;update_firefight_logic(2.1f);assert(firefightEnemiesSpawned==1);
    players[4].invuln_timer=0;apply_matter_damage(4,0,100);assert(practiceStep==2);
    kill_player(4,0,true,false);assert(practiceStep==3);
    update_firefight_logic(2.1f);players[4].invuln_timer=0;
    apply_matter_damage(4,0,100);kill_player(4,0,true,true);
    assert(practiceStep==4 && firefightWaveState==FIREFIGHT_STATE_VICTORY);
    firefightPractice=false;
    /* Controller-only menu -> four-seat lobby -> game -> disconnect pause -> rematch. */
    gameState=GAME_STATE_MENU;couchSelection=0;couchLobby=false;
    for(int i=0;i<4;i++)testPads[i]=true;
    multiplayerPlayerInput[0]=INPUT_TYPE_KEYBOARD;
    couch_frame();assert(couchMenuDevice==0 && multiplayerPlayerInput[0]==INPUT_TYPE_KEYBOARD);
    testPads[0]=false;couch_frame();assert(couchMenuDevice==1);
    memset(testPads,0,sizeof(testPads));couch_frame();assert(couchMenuDevice==-1);
    for(int i=0;i<4;i++)testPads[i]=true;
    couch_frame();assert(couchMenuDevice==0);
    testButtons[0][GAMEPAD_BUTTON_RIGHT_FACE_DOWN]=true;couch_frame();memset(testButtons,0,sizeof(testButtons));
    assert(couchFirefightMenu && !couchLobby && couchSelection==1);
    testButtons[0][GAMEPAD_BUTTON_RIGHT_FACE_DOWN]=true;couch_frame();memset(testButtons,0,sizeof(testButtons));
    assert(couchLobby && multiplayerActivePlayers==1 && couchSelection==FF_LOBBY_READY);
    for(int i=1;i<4;i++)testButtons[i][GAMEPAD_BUTTON_MIDDLE_RIGHT]=true;
    couch_frame();memset(testButtons,0,sizeof(testButtons));assert(multiplayerActivePlayers==4);
    for(int i=0;i<4;i++)testButtons[i][GAMEPAD_BUTTON_RIGHT_FACE_DOWN]=true;
    couch_frame();memset(testButtons,0,sizeof(testButtons));assert(gameState==GAME_STATE_PLAYING);
    testPads[2]=false;couch_frame();assert(gameState==GAME_STATE_PAUSED);
    testPads[2]=true;testButtons[0][GAMEPAD_BUTTON_RIGHT_FACE_DOWN]=true;
    couch_frame();memset(testButtons,0,sizeof(testButtons));assert(gameState==GAME_STATE_PLAYING);
    gameState=GAME_STATE_GAMEOVER;couchSelection=0;
    testButtons[0][GAMEPAD_BUTTON_RIGHT_FACE_DOWN]=true;couch_frame();memset(testButtons,0,sizeof(testButtons));
    assert(gameState==GAME_STATE_PLAYING && multiplayerActivePlayers==4 && firefightWave==1);
    /* Consume all authored queues through the real death handler. */
    multiplayerActivePlayers=1;ResetGame();gameState=GAME_STATE_PLAYING;
    for(int wave=1;wave<=FF_WAVE_COUNT;wave++) {
        int watchdog=200;
        while(firefightWaveState==FIREFIGHT_STATE_ACTIVE && watchdog-->0) {
            update_firefight_logic(2.1f);
            for(int i=4;i<MAX_COMBATANTS;i++) if(players[i].respawn_timer<=0) {
                if(players[i].enemyType==ENEMY_TYPE_FOUNDRY){enemySpecial[i].lostMask=15;apply_matter_damage(i,0,9999);continue;}
                kill_player(i,0,true,true);
            }
        }
        assert(watchdog>0 && firefightWaveEnemiesRemaining==0);
        if(wave<FF_WAVE_COUNT) {
            assert(firefightWaveState==FIREFIGHT_STATE_LOOT);
            update_firefight_logic(FF_LOOT_SECONDS);
            assert(firefightWaveState==FIREFIGHT_STATE_INTERMISSION);
            prepReady[0]=true;update_firefight_logic(5.1f);
            assert(firefightWave==wave+1);
        }
    }
    assert(firefightWaveState==FIREFIGHT_STATE_VICTORY);
    assert(physicsBackend.requested==PHYSICS_BACKEND_CPU_MT || physics_backend_is_gpu(physicsBackend.active));
    gameMode=GAME_MODE_DEATHMATCH;multiplayerActivePlayers=2;ResetGame();assert(activePlayers==2);
    currentWorldType=WORLD_TYPE_CROSSCUT;useCustomMap=false;
    for(int seats=2;seats<=4;seats++) {
        multiplayerActivePlayers=seats;ResetGame();
        assert(activePlayers==seats);int goldCount=0;for(int k=0;k<MAX_PICKUPS;k++)goldCount+=pickups[k].active && pickups[k].type==PICKUP_GOLD_TETHER;assert(goldCount==1);
        for(int i=0;i<seats;i++) {
            assert(spawn_position_clear_ex(players[i].pos,spawn_clear_half(i),2,i));
            for(int j=0;j<i;j++) assert(is_view_occluded_by_voxels(players[i].pos,players[j].pos));
        }
    }
    int originalCount=voxel_count;
    assert(FLOOR_SIZE==32 && originalCount<MAX_VOXELS);
    /* Cutting one isolated slab's feet must activate its debris locally. */
    remove_static_voxels_in_region_recycle(-5,4,0,3,8,8);
    assert(activate_static_voxels_near_region(-5,4,0,3,8,8,0));
    bool slabDynamic=false;
    for(int v=0;v<voxel_count;v++) if(voxels[v].simulate && fabsf(voxels[v].pos.x)<2.6f && voxels[v].pos.z>=3 && voxels[v].pos.z<6) slabDynamic=true;
    assert(slabDynamic);ResetGame();
    for(int phase=0;phase<2;phase++) {
        if(phase) {
            for(int v=voxel_count-1;v>=0;v--) if(fabsf(voxels[v].pos.x)<13.5f && fabsf(voxels[v].pos.z)<13.5f) remove_voxel_index(v);
            init_static_hash();rebuild_all_voxel_surfaces();meshDirty=true;
        }
        RenderTexture2D views[MAX_PLAYERS]={0};int viewCount=0,vw=0,vh=0;
        double timings[30];
        for(int n=0;n<35;n++) {
            double start=GetTime();simulate_voxel_pbd_steps(1.0f/120,2);
            render_gameplay_view(views,&viewCount,&vw,&vh,false);
            if(n>=5)timings[n-5]=(GetTime()-start)*1000;
        }
        qsort(timings,30,sizeof(double),compare_ms);
        printf("Crosscut four-view %s (%s): p50 %.2f ms, p95 %.2f ms\n",phase?"crossing removed":"intact",physics_backend_name(physicsBackend.active),timings[15],timings[28]);
        if(!phase) {
            Image eye=LoadImageFromTexture(views[0].texture);ImageFlipVertical(&eye);
            ExportImage(eye,"artifacts/crosscut-player-view.png");UnloadImage(eye);
        }
        for(int i=0;i<viewCount;i++)UnloadRenderTexture(views[i]);
    }
    ResetGame();
    capture_arena("artifacts/crosscut-overview.png");
    /* Remove the crossing and verify all authored ground supplies/spawns survive. */
    for(int v=voxel_count-1;v>=0;v--) if(fabsf(voxels[v].pos.x)<13.5f && fabsf(voxels[v].pos.z)<13.5f) remove_voxel_index(v);
    init_static_hash();
    for(int i=0;i<4;i++) {
        Vector3 p=pick_player_spawn(i);
        assert(spawn_position_clear_ex(p,spawn_clear_half(i),3,i));
    }
    ResetGame();assert(voxel_count==originalCount && currentWorldType==WORLD_TYPE_CROSSCUT);
    gameState=GAME_STATE_MENU;couchLobby=true;
    testButtons[0][GAMEPAD_BUTTON_LEFT_FACE_RIGHT]=true;couch_frame();memset(testButtons,0,sizeof(testButtons));
    assert(currentWorldType==WORLD_TYPE_GREEK_TEMPLE && !couchReady[0]);
    testButtons[0][GAMEPAD_BUTTON_LEFT_FACE_LEFT]=true;couch_frame();memset(testButtons,0,sizeof(testButtons));
    assert(currentWorldType==WORLD_TYPE_CROSSCUT);
    currentWorldType=WORLD_TYPE_TEST;ResetGame();assert(FLOOR_SIZE==20);
    gameMode=GAME_MODE_FIREFIGHT;firefightFoundry=true;ResetGame();assert(FLOOR_SIZE==40);
    capture_arena("artifacts/foundry-overview.png");
    /* The real lab controls must reset fixtures without consuming couch seats. */
    memset(testPads,0,sizeof(testPads));testPads[2]=true;couchMenuDevice=-1;
    multiplayerPlayerInput[0]=INPUT_TYPE_KEYBOARD;localSeats[0].device=0;
    gameState=GAME_STATE_MENU;couchLobby=false;couchSelection=5;
    testButtons[2][GAMEPAD_BUTTON_RIGHT_FACE_DOWN]=true;couch_frame();memset(testButtons,0,sizeof(testButtons));
    assert(enemyLab && playerInput[0]==INPUT_TYPE_GAMEPAD && multiplayerPlayerInput[0]==INPUT_TYPE_GAMEPAD && seat_device(0)==2);
    testAxes[2][GAMEPAD_AXIS_RIGHT_X]=1;HandleGamepadInput(0,.1f);assert(players[0].yaw_vel!=0);memset(testAxes,0,sizeof(testAxes));
    testButtons[2][GAMEPAD_BUTTON_LEFT_FACE_RIGHT]=true;enemy_lab_controls();memset(testButtons,0,sizeof(testButtons));
    assert(enemyLabCase==ENEMY_TYPE_SHIELDBEARER && seat_device(0)==2);
    testButtons[2][GAMEPAD_BUTTON_RIGHT_FACE_LEFT]=true;enemy_lab_controls();memset(testButtons,0,sizeof(testButtons));assert(enemyLabPaused);
    testButtons[2][GAMEPAD_BUTTON_RIGHT_TRIGGER_1]=true;enemy_lab_controls();memset(testButtons,0,sizeof(testButtons));assert(enemyLabStep);
    testButtons[2][GAMEPAD_BUTTON_RIGHT_FACE_UP]=true;enemy_lab_controls();memset(testButtons,0,sizeof(testButtons));
    assert(enemySpecial[4].equipmentCount==SHIELD_COLUMNS*SHIELD_ROWS && playerInput[0]==INPUT_TYPE_GAMEPAD && seat_device(0)==2);
    testButtons[2][GAMEPAD_BUTTON_MIDDLE_LEFT]=true;enemy_lab_controls();memset(testButtons,0,sizeof(testButtons));assert(!enemyLabGod);
    enemy_lab_exit();memset(testPads,0,sizeof(testPads));enemy_lab_start(ENEMY_TYPE_SCRAPPER);
    assert(playerInput[0]==INPUT_TYPE_KEYBOARD && multiplayerPlayerInput[0]==INPUT_TYPE_KEYBOARD);
    testKeys[KEY_F3]=true;enemy_lab_controls();memset(testKeys,0,sizeof(testKeys));
    assert(enemyLabCase==ENEMY_TYPE_SHIELDBEARER && multiplayerActivePlayers==1);
    testKeys[KEY_F5]=true;enemy_lab_controls();memset(testKeys,0,sizeof(testKeys));assert(enemyLabPaused);
    testKeys[KEY_F6]=true;enemy_lab_controls();memset(testKeys,0,sizeof(testKeys));assert(enemyLabStep);
    testKeys[KEY_F4]=true;enemy_lab_controls();memset(testKeys,0,sizeof(testKeys));assert(enemySpecial[4].equipmentCount==SHIELD_COLUMNS*SHIELD_ROWS);
    enemyLabGod=false;players[0].invuln_timer=0;firefightTeamLives=0;kill_player(0,4,false,false);assert(players[0].respawn_timer==3);
    enemyLabPaused=false;enemy_tick(3.1f);assert(players[0].respawn_timer==0);
    enemy_lab_exit();assert(!enemyLab && firefightFoundry);
    puts("Crosscut: 2/3/4 seats, screened spawns, destruction fallback, rematch passed");
}

int main(int argc,char **argv) {
    bool lobbyOnly=argc==2 && strcmp(argv[1],"--lobby")==0;
    if(!lobbyOnly && !parse_physics_arguments(argc,argv))return 2;
    SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(1920,1080,"Firefight integration");
    assert(IsWindowReady());
    init_pbd_thread_pool();assert(initialize_physics_backend());
    if(!lobbyOnly)test_firefight_campaign();
    test_firefight_lobby_navigation();
    shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();
    if(!lobbyOnly)puts("Firefight integration passed");
    return 0;
}
