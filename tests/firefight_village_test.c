#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main

bool ffTestReviveHeld[4];
static const char *savePath="artifacts/firefight-village-test.sav";

static void fresh_run(void) {
    gameMode=GAME_MODE_FIREFIGHT;
    gameState=GAME_STATE_MENU;
    firefightPractice=enemyLab=equipmentLab=useCustomMap=false;
    firefightFoundry=firefightCheckpoints=true;
    firefightEndless=false;
    currentWorldType=WORLD_TYPE_CROSSCUT;
    multiplayerActivePlayers=1;
    fp_start_new_game();
    gameState=GAME_STATE_PLAYING;
    assert(village_enabled() && villageBroken==0);
}

static Ray prop_shot(int id) {
    const VillageProp *prop=&villageProps[villagePlacements[id].kind];
    float yaw=villagePlacements[id].yaw*DEG2RAD;
    Vector3 dir={sinf(yaw),0,cosf(yaw)};
    Vector3 from=v_add(village_position(id),(Vector3){0,prop->size.y*(villagePlacements[id].kind==VILLAGE_DOOR?.64f:villagePlacements[id].kind==VILLAGE_BREAD_STALL?.975f:(villagePlacements[id].kind==VILLAGE_WORKBENCH || villagePlacements[id].kind==VILLAGE_CHAIR)?.4f:.92f),0});
    from=v_sub(from,v_mul(dir,prop->size.z*.5f+.025f));
    return (Ray){from,dir};
}

static void check_placement(void) {
    ducks_tick(.016f);
    for(int id=0;id<VILLAGE_INSTANCES;id++){
        const VillageProp *prop=&villageProps[villagePlacements[id].kind];
        BoundingBox box=village_bounds(id,villagePlacements[id].position,0);
        for(int x=(int)floorf(box.min.x/VOXEL_SIZE);x<=(int)floorf(box.max.x/VOXEL_SIZE);x++)
        for(int z=(int)floorf(box.min.z/VOXEL_SIZE);z<=(int)floorf(box.max.z/VOXEL_SIZE);z++)
        for(int y=(int)floorf(box.min.y/VOXEL_SIZE);y<=(int)floorf(box.max.y/VOXEL_SIZE);y++){
            if(table_get(x,y,z)>=0)fprintf(stderr,"Prop intersects terrain: %s at %d %d %d\n",prop->name,x,y,z);
            assert(table_get(x,y,z)<0);
        }
        for(int bounded=0;bounded<=1;bounded++)for(int d=0;d<MAP_DUCKS;d++){
            float edge=worldFloorHalfSize-(bounded?DUCK_ROUTE_RADIUS+2:1);
            Vector3 home=crosscut_rotate((Vector3){edge,0,worldFloorHalfSize*.4f},d);
            for(int step=0;step<64;step++){
                float angle=2*PI*step/64;
                Vector3 at=v_add(home,(Vector3){DUCK_ROUTE_RADIUS*cosf(angle),0,DUCK_ROUTE_RADIUS*sinf(angle)});
                assert(!CheckCollisionBoxes(box,duck_bounds(world_image(at,villagePlacements[id].position),0)));
            }
        }
        for(int player=0;player<firefightHumans;player++)
            assert(!CheckCollisionBoxes(box,combatant_bounds_at(player,players[player].pos,.5f)));
        for(int n=0;n<MAX_PICKUPS;n++)
            if(pickups[n].active && v_length(world_delta(villagePlacements[id].position,pickups[n].pos))<=2){
                fprintf(stderr,"Prop %d overlaps pickup at %.2f %.2f %.2f\n",id,pickups[n].pos.x,pickups[n].pos.y,pickups[n].pos.z);
                assert(false);
            }
    }
}

static void check_table_settings(void) {
    for(int item=0;item<VILLAGE_INSTANCES;item++){
        int support=villagePlacements[item].support;
        if(support<0)continue;
        assert(support<item || item<VILLAGE_COUNT);
        Vector3 base=village_position(support),placed=village_position(item);
        BoundingBox footprint=village_bounds(support,base,0);
        assert(placed.x>=footprint.min.x && placed.x<=footprint.max.x);
        assert(placed.z>=footprint.min.z && placed.z<=footprint.max.z);
        assert(placed.y>base.y);
        village_break(support);
        Vector3 fallen=village_position(item);
        assert(fallen.x==placed.x && fallen.z==placed.z && fabsf(fallen.y-base.y)<.01f);
        village_reset();
    }
}

static void hits_and_restore(void) {
    fresh_run();
    check_placement();
    check_table_settings();
    unsigned voxelsBefore=voxel_count;
    int score=firefightScore;
    Ray beneath=prop_shot(VILLAGE_CLOTHESLINE);
    beneath.position.y=.9f;
    assert(!map_props_ray(beneath,3.3f,0,-1,false));
    players[0].pos=v_add(villagePlacements[VILLAGE_PLANTER].position,(Vector3){0,1,0});
    ducks_tick(.016f);village_tick(.016f);
    assert(villageBroken==0);
    for(int id=0;id<VILLAGE_INSTANCES;id++){
        villageBroken=VILLAGE_ALL^(UINT64_C(1)<<id);
        Ray ray=prop_shot(id);
        assert(map_props_ray(ray,.08f,0,-1,false));
        assert(villageBroken&(UINT64_C(1)<<id));
        uint64_t after=villageBroken;
        map_props_ray(ray,.08f,0,-1,false);
        assert(villageBroken==after);
    }
    assert(voxel_count==voxelsBefore && firefightScore==score);
    village_tick(120);
    assert(villageBroken==VILLAGE_ALL && villageBurst[VILLAGE_DOOR]==0);
    start_firefight_wave(2);
    assert(villageBroken==(VILLAGE_ALL&~VILLAGE_STEW_BIT));
    assert(fp_retry());fp_restore();
    assert(villageBroken==(VILLAGE_ALL&~VILLAGE_STEW_BIT));
    fresh_run();
    assert(map_props_ray(prop_shot(VILLAGE_DOOR),.08f,0,-1,false));
    assert(map_props_ray(prop_shot(VILLAGE_INSTANCES-1),.08f,0,-1,false));
    village_flush_save();
    village_reset();
    assert(fp_save_continue() && villageBroken==((UINT64_C(1)<<VILLAGE_DOOR)|(UINT64_C(1)<<(VILLAGE_INSTANCES-1))));
    assert(villageBurst[VILLAGE_DOOR]==0);

    /* Older builds had no prop state. Restore a valid v3 header from the empty item save. */
    FpSavedRun saved;FfItem *items;
    assert(fp_save_read(&saved,&items));free(items);
    saved.version=4;saved.size=offsetof(FpSavedRun,villageBrokenHigh);saved.count=0;
    uint32_t oldHash=fp_save_hash(2166136261u,&saved,saved.size);
    FILE *previous=fopen(savePath,"wb");
    assert(previous && fwrite("FPSFFSV1",1,8,previous)==8 && fwrite(&oldHash,4,1,previous)==1);
    assert(fwrite(&saved,saved.size,1,previous)==1 && fclose(previous)==0);
    assert(fp_save_continue() && villageBroken==(UINT64_C(1)<<VILLAGE_DOOR));
    saved.version=3;saved.size=offsetof(FpSavedRun,villageBroken);saved.count=0;
    uint32_t hash=fp_save_hash(2166136261u,&saved,saved.size);
    FILE *legacy=fopen(savePath,"wb");
    assert(legacy && fwrite("FPSFFSV1",1,8,legacy)==8 && fwrite(&hash,4,1,legacy)==1);
    assert(fwrite(&saved,saved.size,1,legacy)==1 && fclose(legacy)==0);
    assert(fp_save_continue() && villageBroken==0);
    assert(firefightFoundry && !firefightEndless);
    puts("Props: clear placements, one-hit removal, no touch damage, run/retry/save persistence, v3 migration passed");
}

static void cover_and_debris(void) {
    fresh_run();clear_world_voxels();init_static_hash();
    Ray shot=prop_shot(VILLAGE_WHEEL);
    shot.position.z-=2.6f;
    Vector3 pos=v_add(shot.position,(Vector3){0,-1.1f,0});
    add_static_box_at_grid(-46,-43,0,5,-56,-56,GRAY);init_static_hash();
    assert(!map_props_ray(shot,3.3f,0,-1,false));
    map_props_blast(pos,3.3f);
    assert(villageBroken==0);
    assert(map_props_ray(shot,3.3f,0,-1,true));
    village_reset();
    clear_world_voxels();init_static_hash();
    map_props_blast(pos,3.3f);
    assert(villageBroken&(UINT64_C(1)<<VILLAGE_WHEEL));
    village_reset();
    map_props_segment(shot.position,v_add(shot.position,v_mul(shot.direction,3.2f)),.08f,-1);
    assert(villageBroken==(UINT64_C(1)<<VILLAGE_WHEEL));
    village_reset();
    shot.position.z+=2*worldFloorHalfSize;
    assert(map_props_ray(shot,3.3f,0,-1,false));
    assert(villageBroken==(UINT64_C(1)<<VILLAGE_WHEEL));

    village_reset();
    netTransport.role=NET_ROLE_CLIENT;
    assert(!map_props_ray(shot,3.3f,0,-1,false) && villageBroken==0);
    netTransport.role=NET_ROLE_OFFLINE;
    useCustomMap=true;
    assert(!map_props_ray(shot,3.3f,0,-1,false) && villageBroken==0);
    useCustomMap=false;
    firefightEndless=true;
    assert(map_props_ray(shot,3.3f,0,-1,false));
    puts("Props: cover, penetration, blasts, moving debris, periodic images and map gating passed");
}

static int fur_puffs(void){
    int count=0;
    for(int n=0;n<CLARITY_EFFECTS;n++)if(clarityEffects[n].id && clarityEffects[n].kind==CLARITY_FUR)count++;
    return count;
}


static void lan(bool host) {
    assert(net_transport_global_init());
    const uint64_t initial=UINT64_C(1)<<VILLAGE_DOOR, both=initial|(UINT64_C(1)<<(VILLAGE_INSTANCES-1));
    if(host){
        assert(net_transport_host(&netTransport,27987));
        net_set_host_local_players(1);
        fresh_run();netLobbyStarted=true;civilian_tick(.016f);civilian_kill(0);
        assert(map_props_ray(prop_shot(VILLAGE_DOOR),.08f,0,-1,false));
    }else{
        netRequestedLocalPlayers=1;
        net_prepare_client_local_players(1);
        assert(net_transport_connect(&netTransport,"127.0.0.1",27987));
    }
    double begin=GetTime(),retriedAt=-1;
    bool sawInitial=false,sawBreak=false,sawRetry=false,sawRestock=false,didRetry=false;
    uint32_t firstGeneration=0;
    while(GetTime()-begin<20){
        net_transport_pump(&netTransport,net_on_receive,net_on_connect,NULL);
        if(host && netTransport.peers[1].welcomed){
            if(!didRetry && netLastProcessedInput[1]>=1 && villageBroken==initial){
                assert(map_props_ray(prop_shot(VILLAGE_INSTANCES-1),.08f,0,-1,false));
                civilian_kill(1);
            }
            if(netLastProcessedInput[1]>=2 && !didRetry){
                fp_restore();didRetry=true;retriedAt=GetTime();
                assert(villageBroken==both);
            }
            if(didRetry && netLastProcessedInput[1]>=3 && !camp.active){
                firefightWaveState=FIREFIGHT_STATE_LOOT;
                update_firefight_logic(FF_LOOT_SECONDS);
                assert(camp.active && villageBroken==initial);
            }
            net_host_tick();
            if(didRetry && camp.active && GetTime()-retriedAt>2)break;
        }else if(!host && netWorldReady && villageRemoteReady){
            uint32_t acknowledge=0;
            if(!sawInitial && villageBroken==initial){
                assert(civiliansReady && civilianDeaths==1 && civilian_alive(1) && fur_puffs()==0);
                sawInitial=true;firstGeneration=fpGeneration;acknowledge=1;
                assert(villageBurst[VILLAGE_DOOR]==0);
            }
            if(!sawBreak && villageBroken==both && fur_puffs()==1 && villageBurst[VILLAGE_INSTANCES-1]>0){
                assert(civilianDeaths==3 && civilian_alive(2));
                sawBreak=true;acknowledge=2;
            }
            if(!sawRetry && villageBroken==both && fpGeneration>firstGeneration){
                sawRetry=true;
                assert(villageBurst[VILLAGE_INSTANCES-1]==0);
                acknowledge=3;
            }
            if(sawRetry && villageBroken==initial && camp.active){
                assert(firefightWaveState==FIREFIGHT_STATE_INTERMISSION && villageBurst[VILLAGE_STEW_INSTANCE]==0);
                assert(civilianDeaths==3 && civilian_alive(2));
                sawRestock=true;break;
            }
            if(acknowledge){
                uint8_t packet[128];NetWriter writer;
                net_writer_init(&writer,packet,sizeof(packet));
                net_write_header(&writer,NET_MSG_INPUT,0,netTransport.session_id,0);
                net_write_u8(&writer,netLocalPlayerSlots[0]);
                net_write_input(&writer,&(NetInputCommand){.sequence=acknowledge});
                net_transport_send(&netTransport,0,FPS_NET_CHANNEL_INPUT,packet,writer.length,true);
            }
        }
        WaitTime(.01);
    }
    if(host)assert(didRetry && camp.active);
    else{
        if(!sawInitial || !sawBreak || !sawRetry)
            fprintf(stderr,"Village LAN state: initial=%d live=%d retry=%d world=%d props=%d mask=%llu generation=%u/%u\n",
                    sawInitial,sawBreak,sawRetry,netWorldReady,villageRemoteReady,(unsigned long long)villageBroken,fpGeneration,firstGeneration);
        assert(sawInitial && sawBreak && sawRetry && sawRestock);
    }
    net_transport_shutdown(&netTransport);net_transport_global_shutdown();
    puts(host?"Village LAN host passed":"Village LAN client: late join, live break, retry and stew restock passed");
}

static void enemy_melee_props(void) {
    fresh_run();
    int slot=MAX_PLAYERS;
    activePlayers=slot+1;
    Vector3 planter=village_position(VILLAGE_PLANTER);
    uint64_t broken=UINT64_C(1)<<VILLAGE_PLANTER;
    const EnemyType types[]={ENEMY_TYPE_STANDARD,ENEMY_TYPE_SWARMER,ENEMY_TYPE_GOLIATH,
        ENEMY_TYPE_SCRAPPER,ENEMY_TYPE_SHIELDBEARER,ENEMY_TYPE_ANCHOR,ENEMY_TYPE_LOBBER,
        ENEMY_TYPE_SAPPER,ENEMY_TYPE_BUILDER,ENEMY_TYPE_FOUNDRY};
    for(size_t n=0;n<sizeof(types)/sizeof(*types);n++){
        village_reset();
        init_firefight_bot_entity(slot,types[n],INPUT_TYPE_BOT_MEDIUM);
        Player *p=&players[slot];
        p->pos=v_add(planter,(Vector3){0,.7f,.65f});
        update_enemy_contact_damage(.016f);
        if(types[n]==ENEMY_TYPE_STANDARD){
            assert(p->meleeSwingActive && !villageBroken);
            p->meleeSwingStartTime=(float)GetTime()-MELEE_REACH_PEAK_NORM*MELEE_ANIM_DURATION_SECONDS;
            update_melee_swings();
        }
        if(types[n]==ENEMY_TYPE_FOUNDRY){
            assert(!villageBroken && enemySpecial[slot].windup>0);
            enemy_update(slot,1.3f);
            assert(villageBroken&broken);
            continue;
        }
        bool capable=types[n]!=ENEMY_TYPE_SAPPER && types[n]!=ENEMY_TYPE_BUILDER;
        assert(villageBroken==(capable?broken:0));
        update_enemy_contact_damage(.016f);
        assert(villageBroken==(capable?broken:0));
    }
    village_reset();
    init_firefight_bot_entity(slot,ENEMY_TYPE_SHIELDBEARER,INPUT_TYPE_BOT_MEDIUM);
    players[slot].pos=v_add(planter,(Vector3){0,.7f,-1.6f});
    villageBroken=VILLAGE_ALL^broken;
    add_static_box_at_grid(30,33,0,4,16,16,GRAY);init_static_hash();
    update_enemy_contact_damage(.016f);
    assert(!(villageBroken&broken));
    clear_world_voxels();init_static_hash();
    netTransport.role=NET_ROLE_CLIENT;
    update_enemy_contact_damage(.016f);
    assert(!(villageBroken&broken));
    netTransport.role=NET_ROLE_OFFLINE;
    update_enemy_contact_damage(.016f);
    assert(villageBroken&broken);
    puts("Enemy melee: proximity, attack timing, cover, authority and enemy roles passed");
}

static void player_death_puff(void){
    fresh_run();
    firefightHumans=2;combatantLife[1]=LIFE_ALIVE;
    players[0].invuln_timer=0;
    kill_player(0,-1,false,false);
    assert(combatantLife[0]==LIFE_DOWNED && fur_puffs()==0);
    ff_update_coop(.016f);
    assert(fur_puffs()==0);
    combatantLife[1]=LIFE_UNUSED;
    ff_update_coop(.016f);
    assert(fur_puffs()==1);
    clarity_tick(.81f);
    assert(fur_puffs()==0);
    gameMode=GAME_MODE_DEATHMATCH;
    playerInput[1]=INPUT_TYPE_BOT_EASY;players[1].respawn_timer=0;
    kill_player(1,-1,false,false);
    assert(fur_puffs()==1);
}
static void civilian_survival(void){
    fresh_run();
    storyIntroPending=true;civilian_tick(.016f);
    assert(civiliansReady && !civilianDeaths);
    Vector3 home=civilians[0].body.pos;
    civilian_tick(.05f);
    assert(civilians[0].body.pos.x==home.x && civilians[0].body.pos.z==home.z);
    storyIntroPending=false;story.openingBannerPending=false;
    for(int i=0;i<12;i++)civilian_tick(.016f);
    assert(Vector3Distance(home,civilians[0].body.pos)>.15f);
    int slot=MAX_PLAYERS;activePlayers=slot+1;
    init_firefight_bot_entity(slot,ENEMY_TYPE_SWARMER,INPUT_TYPE_BOT_EASY);
    Vector3 at=civilians[0].body.pos;
    players[0].pos=(Vector3){0,BASE_EYE_HEIGHT,0};
    players[slot].pos=v_add(at,(Vector3){0,0,2});
    players[slot].yaw=0;players[slot].pitch=0;ai_tick(slot,.05f);
    assert(aiCombat[slot].target==CIVILIAN_FIRST);
    players[slot].pos=at;
    int kills=firefightKillsTotal,lives=firefightTeamLives;
    update_enemy_contact_damage(.016f);
    assert(!civilian_alive(0) && combatantLife[slot]==LIFE_ALIVE && players[slot].respawn_timer<=0);
    assert(fur_puffs()==1);civilian_kill(0);assert(fur_puffs()==1);
    assert(!ai_hostile(slot,CIVILIAN_FIRST) && kills==firefightKillsTotal && lives==firefightTeamLives);
    at=civilians[1].body.pos;
    assert(map_props_ray((Ray){at,{0,0,1}},1,0,-1,false));
    assert(!civilian_alive(1));
    start_firefight_wave(2);assert(fp_retry());fp_restore();civilian_tick(.016f);
    assert(civilianDeaths==3);
    village_flush_save();assert(fp_save_continue());civilian_tick(.016f);
    assert(civilianDeaths==3 && civilian_alive(2));
    fresh_run();civilian_tick(.016f);assert(!civilianDeaths);
    puts("Civilian mice: flight, enemy sight, one-hit kills, swarmer survival and permanent deaths passed");
}

static void map_pin(int x,int y,int number,Color color) {
    DrawCircle(x,y,17,(Color){15,21,27,255});
    DrawCircle(x,y,14,color);
    const char *text=TextFormat("%d",number);
    DrawText(text,x-MeasureText(text,18)/2,y-9,18,(Color){15,21,27,255});
}

static void overhead(const char *path) {
    fresh_run();
    check_placement();
    const int size=950,left=44,top=124,width=1746,height=1126;
    const Color ink={17,24,31,255},panel={23,33,42,255},paper={225,230,220,255};
    const Color gold={240,183,108,255},quiet={156,175,181,255},border={57,73,82,255};
    Camera3D camera={{0,72,0},{0,0,0},{0,0,-1},84,CAMERA_ORTHOGRAPHIC};
    RenderTexture2D map=LoadRenderTexture(size,size), page=LoadRenderTexture(width,height);
    assert(map.id && page.id);
    worldPeriodic=false; /* Render the canonical tile once without gameplay draw-distance culling. */
    SetTextureFilter(map.texture,TEXTURE_FILTER_BILINEAR);
    BeginTextureMode(map);ClearBackground((Color){31,43,46,255});BeginMode3D(camera);
    DrawPlane((Vector3){0,-.025f,0},(Vector2){80,80},(Color){51,67,68,255});
    DrawVoxels(camera);village_draw();camp_draw(camera,false);
    EndMode3D();EndTextureMode();
    bool boundsMatch=true;
    for(int id=0;id<VILLAGE_COUNT;id++){
        if(id==VILLAGE_STEW)continue;
        assert(villageModels[id].meshes[0].triangleCount>0);
        BoundingBox rendered=GetMeshBoundingBox(villageModels[id].meshes[0]);
        BoundingBox target=village_bounds(id,(Vector3){0},.035f);
        if(rendered.min.x<target.min.x || rendered.min.z<target.min.z ||
           rendered.max.x>target.max.x || rendered.max.z>target.max.z || rendered.max.y>target.max.y){
            fprintf(stderr,"Model exceeds hit bounds: %s (%g %g %g) to (%g %g %g)\n",
                    villageProps[id].name,rendered.min.x,rendered.min.y,rendered.min.z,
                    rendered.max.x,rendered.max.y,rendered.max.z);
            boundsMatch=false;
        }
    }
    assert(boundsMatch);

    BeginTextureMode(page);ClearBackground(ink);
    DrawText("FIREFIGHT",left,25,19,gold);
    DrawText("Foundry Holdout",left,52,44,paper);
    const int sidebar=left+size+24, columnWidth=350;
    DrawText("MOUSE VILLAGE PROPS",sidebar,66,25,paper);
    DrawTextureRec(map.texture,(Rectangle){0,0,size,-size},(Vector2){left,top},WHITE);
    DrawRectangleLines(left,top,size,size,border);
    DrawRectangle(sidebar,top,2*columnWidth+8,size,panel);
    DrawText("FRESH RUN / 12 VILLAGE SCENES",sidebar+28,top+28,17,quiet);
    DrawLine(sidebar+28,top+64,width-47,top+64,border);

    const int anchors[]={VILLAGE_DOOR,VILLAGE_WORKBENCH,VILLAGE_BREAD_STALL,VILLAGE_BOOKSHELF,VILLAGE_TABLE,30,34,38,42,46,50,54};
    const char *places[]={"Foundry homes","Garden and workshop","Shelter market","Power and reading room","Platform supper","Laundry court","Tool exchange","West bakehouse","North gate desk","Tea garden","Timber yard","Lantern guesthouse"};
    const char *contents[]={"Door, porch, window, awning, vines, lantern, firewood","Planter, workbench, tools, produce and laundry","Bread stall, balance scale, loaves, scrap and crates","Handwheel, cable, bookshelf, chair and open book","Stew pot, table, stools, rug, lanterns, cups and spoons","Clothesline, wash water and a vine-covered window","Sheltered repair counter with scale, scrap and tools","Bakery door, cooling loaves and stacked firewood","Gatehouse door, ledger desk, chair and lantern","Vine screen, two cushioned seats and a tea service","Woodpile, lift wheel, cable and shipping crates","A lit porch, a rug on the doorstep and a flower box"};
    for(int n=0;n<12;n++){
        Vector2 pin=GetWorldToScreenEx(villagePlacements[anchors[n]].position,camera,size,size);
        map_pin(left+pin.x,top+pin.y,n+1,gold);
        int y=top+96+n*62;
        map_pin(sidebar+48,y,n+1,gold);
        DrawText(places[n],sidebar+78,y-12,22,paper);
        DrawText(contents[n],sidebar+78,y+13,16,quiet);
    }
    int nx=left+size/2,ny=top+60;
    DrawRectangle(nx-30,top+17,60,73,ink);
    DrawText("N",nx-6,top+24,18,paper);
    DrawTriangle((Vector2){nx,ny-14},(Vector2){nx-9,ny+2},(Vector2){nx+9,ny+2},gold);
    DrawRectangle(nx-2,ny,4,20,gold);
    DrawLine(sidebar+28,top+837,width-47,top+837,border);
    DrawText("One hit breaks a prop.",sidebar+28,top+864,19,paper);
    DrawText("Only the stew returns between waves.",sidebar+28,top+894,18,quiet);
    EndTextureMode();
    Image image=LoadImageFromTexture(page.texture);
    ImageFlipVertical(&image);assert(ExportImage(image,path));UnloadImage(image);
    UnloadRenderTexture(page);UnloadRenderTexture(map);
}

int main(int argc,char **argv) {
    SetTraceLogLevel(LOG_WARNING);
    SetConfigFlags(FLAG_WINDOW_HIDDEN);InitWindow(960,960,"Foundry village verification");
    assert(MakeDirectory("artifacts")==0);
#ifdef _WIN32
    assert(_putenv_s("FPS_FIREFIGHT_SAVE",savePath)==0);
#else
    assert(setenv("FPS_FIREFIGHT_SAVE",savePath,1)==0);
#endif
    init_pbd_thread_pool();assert(initialize_physics_backend());
    const char *role=getenv("FPS_VILLAGE_LAN");
    if(role)lan(strcmp(role,"host")==0);
    else{
        hits_and_restore();cover_and_debris();enemy_melee_props();civilian_survival();player_death_puff();
        if(argc>1)overhead(argv[1]);
        remove(savePath);
    }
    fp_shutdown();clear_world_voxels();shutdown_world_visuals();
    shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();
    return 0;
}
