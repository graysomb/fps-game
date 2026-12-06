/* Firefight orchestration; included after enemy initialization. */
static int ffRemaining[FF_TYPE_COUNT], ffSpawnOrdinal;
static float ffSpawnTimer, ffCleanupTimer;
static const float ffPostNarrationDelay = 1.0f;
static int ffEntrance, ffEntrancePosition[2];
static float ff_build_cost(int i){(void)i;return MATTER_BUILD_COST;}
static int ff_upgrade_choice(int i,int choice,int direction){
    for(int n=0;n<3;n++){choice=(choice+direction+3)%3;if(personalRanks[i][choice]<8)return choice;}
    return -1;
}
static const char *ff_upgrade_label(int i,int n){
    if(n<0)return "All upgrades maxed";
    const char *names[]={"Harvest","Total Matter","Speed"};
    const char *effects[]={"+5 per harvest","+10 capacity and Matter","+5% movement"};
    return TextFormat("%s Lv%u/8  %s",names[n],personalRanks[i][n],effects[n]);
}
static void ff_grant_wave_upgrades(void){
    for(int i=0;i<firefightHumans;i++){
        if(combatantLife[i]==LIFE_UNUSED)continue;
        int n=prepChoices[i];
        if(n<0 || n>=3 || personalRanks[i][n]>=8)n=ff_upgrade_choice(i,2,1);
        if(n<0)continue;
        personalRanks[i][n]++;
        if(n==UPGRADE_CAPACITY){players[i].matterMax=ff_capacity(i);add_player_matter(&players[i],10);}
    }
}

static EnemyType pick_firefight_enemy_type(int wave, int spawn_index) {
    (void)wave; (void)spawn_index;
    for(int t=0;t<FF_TYPE_COUNT;t++) if(ffRemaining[t]>0) return (EnemyType)t;
    return ENEMY_TYPE_STANDARD;
}

static void ff_restore_human(int i, float matter) {
    ex_clear_status(i);
    equipment[i].shieldDelay=eqShieldDelay;equipment[i].shieldRegenerating=false;
    Player *p=&players[i];
    if(netTransport.role==NET_ROLE_HOST&&!netPlayerPresent[i]){combatantLife[i]=LIFE_UNUSED;p->respawn_timer=9999;return;}
    if(combatantLife[i]!=LIFE_DOWNED && !fp_active()) grenadeInventory[i]=1;
    p->pos=pick_player_spawn(i); p->death_pos=p->pos;
    p->vel=(Vector3){0}; p->matter=matter; p->matterMax=ff_capacity(i);
    p->isExposed=false; p->respawn_timer=0; p->invuln_timer=2;
    p->last_damage_time=(float)GetTime();
    p->tetherHolding=p->goldTetherHolding=false; p->tetherVoxel=-1;
    p->meleeSwingActive=p->meleeSwingHitApplied=false;
    p->meleeKnockbackActive=false; p->onGround=false;
    p->grappleAirborne=false;p->actorGrappleTarget=0;
    combatantLife[i]=LIFE_ALIVE;
    reviveProgress[i]=0; reviveOwner[i]=-1;
}

static void ff_resolve_death(int i) {
    fp_death(i,players[i].death_pos);
    ex_reset_player(i);
    eq_reset(i);
    players[i].goldTetherCharged=false;grenadeInventory[i]=fp_active()?0:1;
    if(enemyLab) {combatantLife[i]=LIFE_WAITING;players[i].respawn_timer=3;return;}
    if(firefightPractice) { ff_restore_human(i,ff_capacity(i)); return; }
    if(firefightTeamLives>0) {
        firefightTeamLives--; combatantLife[i]=LIFE_WAITING;
        players[i].respawn_timer=PLAYER_RESPAWN_TIME;
    } else {
        combatantLife[i]=LIFE_SPECTATING; players[i].respawn_timer=9999;
    }
    reviveOwner[i]=-1; reviveProgress[i]=0;
}

static bool ff_revive_held(int i) {
    if(netTransport.role==NET_ROLE_HOST && !net_player_is_local(i))return (netPendingInput[i].held&NET_INPUT_REVIVE)!=0;
#ifdef FIREFIGHT_TESTING
    extern bool ffTestReviveHeld[4];
    return ffTestReviveHeld[i];
#else
    return ct_down(ct_seat(i),CT_REVIVE) || aimStates[i].revive;
#endif
}

static bool ff_between_waves(void) {
    return firefightWaveState==FIREFIGHT_STATE_LOOT || firefightWaveState==FIREFIGHT_STATE_INTERMISSION;
}

static void ff_restore_casualties(void) {
    for(int i=0;i<firefightHumans;i++) {
        if(combatantLife[i]==LIFE_DOWNED || combatantLife[i]==LIFE_WAITING || combatantLife[i]==LIFE_SPECTATING) {
            ff_restore_human(i,ff_capacity(i));
            deathNotices[i].until=0;
        }
    }
}

static void ff_update_coop(float dt) {
    if(netTransport.role==NET_ROLE_CLIENT)return;
    bool alive=false, pending=false;
    for(int i=0;i<firefightHumans;i++) {
        if(combatantLife[i]==LIFE_WAITING) {
            players[i].respawn_timer-=dt;
            if(players[i].respawn_timer<=0) ff_restore_human(i,ff_capacity(i));
        }
        if(combatantLife[i]==LIFE_DOWNED) {
            float look=0;
            int seat=ct_seat(i);if(seat>=0)look=-ct_look_axes(seat).x;
            players[i].death_yaw+=look*90*dt;
            int rescuer=-1;
            for(int j=0;j<firefightHumans;j++) {
                if(j==i || combatantLife[j]!=LIFE_ALIVE || !ff_revive_held(j)) continue;
                Vector3 delta=world_delta(players[i].death_pos,players[j].pos);
                float distance=v_length(delta);
                if(distance>2.0f || (float)GetTime()-players[j].last_damage_time<dt*1.5f) continue;
                if(distance>0.05f && first_voxel_hit((Ray){players[j].pos,v_mul(delta,1.0f/distance)},distance,-1)>=0) continue;
                /* One rescuer cannot progress two bodies. */
                bool busy=false;
                for(int k=0;k<i;k++) if(combatantLife[k]==LIFE_DOWNED && reviveOwner[k]==j) busy=true;
                if(!busy) { rescuer=j; break; }
            }
            if(rescuer<0 || reviveOwner[i]!=rescuer) reviveProgress[i]=0;
            reviveOwner[i]=rescuer;
            if(rescuer>=0) {
                reviveProgress[i]+=dt;
                if(reviveProgress[i]>=FF_REVIVE_SECONDS) {
                    Vector3 position=players[i].death_pos;
                    reviveComplete[i]=.6f;
                    deathNotices[i].until=0;
                    reviveCount[rescuer]++;
                    ff_restore_human(i,FF_REVIVE_MATTER);
                    players[i].pos=position;
                    play_sfx(SFX_SHIELD);
                }
            }
        }
        alive |= combatantLife[i]==LIFE_ALIVE;
        pending |= combatantLife[i]==LIFE_WAITING;
    }
    if(!alive && !pending && !ff_between_waves()) {
        for(int i=0;i<firefightHumans;i++) if(combatantLife[i]==LIFE_DOWNED) {
            clarity_fur(players[i].death_pos,-1,true);
            players[i].deaths++; ff_resolve_death(i);
            pending |= combatantLife[i]==LIFE_WAITING;
        }
        if(!pending && !fp_retry()) { firefightWaveState=FIREFIGHT_STATE_DEFEAT; gameState=GAME_STATE_GAMEOVER; fp_save_clear(); }
    }
}

static void ff_clear_enemy_roster(void) {
    enemy_cleanup(true);
    for(int i=MAX_PLAYERS;i<MAX_COMBATANTS;i++) {
        if(goliathStates[i].count>0) explode_goliath_armor(i);
        players[i].respawn_timer=9999; combatantLife[i]=LIFE_UNUSED;
    }
}

static void start_firefight_wave(int wave_number) {
    memset(narratorChains,0,sizeof narratorChains);
    if(!fpRestoring && wave_number!=firefightWave && firefightWaveState!=FIREFIGHT_STATE_INTERMISSION)village_restock_stew();
    if(ff_between_waves()) ff_restore_casualties();
    camp_end();
    ff_clear_enemy_roster();
    firefightWave=wave_number<1?1:wave_number;
    firefightRound=1;
    intenseMusicWanted=firefightWave>=5;
    if(story_enabled() && netTransport.role!=NET_ROLE_CLIENT && !fpRestoring)storyOpeningWave=firefightWave;
    firefightWaveState=FIREFIGHT_STATE_ACTIVE;
    firefightWaveBannerTimer=storyIntroPending && story_enabled() && firefightWave==1 ? 0 : 3.5f;
    firefightWaveEnemiesTotal=0; firefightEnemiesSpawned=0;
    for(int t=0;t<FF_TYPE_COUNT;t++) {
        ffRemaining[t]=firefightPractice ? (t==0?1:0) : ff_round_count(firefightWave,1,fp_team_size(),t);
        firefightWaveEnemiesTotal+=ffRemaining[t];
    }
    fp_prepare_wave(firefightWave);
    firefightWaveEnemiesTotal=0;
    for(int t=0;t<FF_TYPE_COUNT;t++)firefightWaveEnemiesTotal+=ffRemaining[t];
    firefightWaveEnemiesRemaining=firefightWaveEnemiesTotal;
    ffSpawnOrdinal=0; ffSpawnTimer=2; ffCleanupTimer=0; ffEntrance=(firefightWave-1)%2;
    ffEntrancePosition[0]=ffEntrancePosition[1]=0;
    fp_capture();
}

static void reset_firefight_match(void) {
    firefightScore=firefightKillsTotal=0; firefightTeamLives=3;
    firefightIntermissionTimer=0; memset(personalRanks,0,sizeof(personalRanks));
    memset(reviveCount,0,sizeof(reviveCount));
    for(int i=0;i<MAX_COMBATANTS;i++) goliathStates[i].count=0;
    for(int i=0;i<firefightHumans;i++){if(fp_active())grenadeInventory[i]=0;ff_restore_human(i,ff_capacity(i));}
    practiceStep=0;
    if(firefightPractice) {
        players[0].pos=(Vector3){0,BASE_EYE_HEIGHT+2,1.5f};
        players[0].yaw=0;players[0].pitch=0;
    }
    fp_cache_place();
    storyIntroPending=!fpRestoring;
    start_firefight_wave(1);
}

static void ff_wave_complete(void) {
    if(enemyLab) return;
    story_round_end(firefightWave,firefightRound);
    if(!firefightPractice && firefightRound<ff_rounds(firefightWave)) {
        firefightRound++;
        intenseMusicWanted=firefightWave>=5;
        story_round_start(firefightWave,firefightRound);
        memset(ffRemaining,0,sizeof(ffRemaining));
        firefightWaveEnemiesTotal=0;
        for(int t=0;t<FF_TYPE_COUNT;t++){
            ffRemaining[t]=ff_round_count(firefightWave,firefightRound,fp_team_size(),t);
            firefightWaveEnemiesTotal+=ffRemaining[t];
        }
        fp_prepare_round(firefightWave,firefightRound);
        firefightWaveEnemiesTotal=0;
        for(int t=0;t<FF_TYPE_COUNT;t++)firefightWaveEnemiesTotal+=ffRemaining[t];
        firefightWaveEnemiesRemaining=firefightWaveEnemiesTotal;
        firefightEnemiesSpawned=0;ffSpawnOrdinal=0;ffCleanupTimer=0;
        ffSpawnTimer=5;firefightWaveBannerTimer=5;
        return;
    }
    intenseMusicWanted=false;
    enemyCleanupPending=true;
    if(firefightPractice) {
        if(practiceStep>=4) { firefightWaveState=FIREFIGHT_STATE_VICTORY; gameState=GAME_STATE_GAMEOVER; }
        else { ffRemaining[0]=1; firefightWaveEnemiesTotal++; firefightWaveEnemiesRemaining=1; ffSpawnTimer=2; }
        return;
    }
    if(!fp_active())for(int i=0;i<firefightHumans;i++)grenadeInventory[i]=grenadeInventory[i]<1?1:grenadeInventory[i];
    if(firefightFoundry && !firefightPractice && !useCustomMap) enemy_stock_scrap(false);
    if(firefightFoundry && !firefightPractice && !fp_active()) {
        for(int p=0;p<MAX_PICKUPS;p++)if(pickups[p].type==PICKUP_GOLD_TETHER || pickups[p].type==PICKUP_DYNAMIC_SHOT || pickups[p].type==PICKUP_GRENADE) {
            pickups[p].active=true;pickups[p].respawnTimer=0;
        }
    }
    if(!firefightEndless && firefightWave>=FF_WAVE_COUNT) {
        firefightWaveState=FIREFIGHT_STATE_VICTORY; gameState=GAME_STATE_GAMEOVER; fp_save_clear(); return;
    }
    firefightWaveState=FIREFIGHT_STATE_LOOT;
    firefightWaveBannerTimer=0; firefightIntermissionTimer=FF_LOOT_SECONDS;
    if(firefightWave%2==0) firefightTeamLives++;
    for(int i=0;i<firefightHumans;i++) {
        Vector3 position=players[i].pos,velocity=players[i].vel;
        bool present=combatantLife[i]==LIFE_ALIVE || combatantLife[i]==LIFE_DOWNED;
        ff_restore_human(i,ff_capacity(i));
        if(present){players[i].pos=players[i].death_pos=position;players[i].vel=velocity;}
        prepChoices[i]=ff_upgrade_choice(i,2,1); prepReady[i]=false; prepMenuOpen[i]=false;
    }
    camp_end();
}

static bool ff_spawn_position(int slot, Vector3 *out) {
    if(useCustomMap&&cmRuntime){
        bool present[32]={0};int groups[32],count=0;
        for(int n=0;n<cmRuntime->spawnCount;n++)if(cmRuntime->spawns[n].kind==CM_ENTRANCE)present[cmRuntime->spawns[n].group]=true;
        for(int n=0;n<32;n++)if(present[n])groups[count++]=n;
        for(int attempt=0;attempt<count;attempt++){int group=groups[(ffEntrance+attempt)%count];for(int n=0;n<cmRuntime->spawnCount;n++){CmSpawn *s=&cmRuntime->spawns[(n+ffSpawnOrdinal)%cmRuntime->spawnCount];if(s->kind!=CM_ENTRANCE||s->group!=group)continue;Vector3 p=nudge_spawn_clear(s->pos,spawn_clear_half(slot),4,slot);if(spawn_position_clear_ex(p,spawn_clear_half(slot),4,slot)){*out=p;return true;}}}return false;
    }
    if(firefightPractice) { *out=(Vector3){0,BASE_EYE_HEIGHT+2,-1}; return true; }
    if(!firefightFoundry && !firefightPractice) { *out=pick_player_spawn(slot); return spawn_position_clear_ex(*out,spawn_clear_half(slot),4,slot); }
    for(int entrance=0;entrance<2;entrance++) {
        int index=(ffEntrance+entrance)%2;
        int side=index ? 1 : -1;
        for(int n=0;n<5;n++) {
            int position=(ffEntrancePosition[index]+n)%5;
            Vector3 pos={(float)side*36.0f,BASE_EYE_HEIGHT, (float)(position-2)*3.0f};
            pos=nudge_spawn_clear(pos,spawn_clear_half(slot),4.0f,slot);
            if(spawn_position_clear_ex(pos,spawn_clear_half(slot),4.0f,slot)) {
                *out=pos;
                ffEntrancePosition[index]=(position+1)%5;
                ffEntrance=index; /* Keep the rest of this pack at the chosen entrance. */
                return true;
            }
        }
    }
    return false;
}

static void update_firefight_logic(float dt) {
    camp_update(dt);
    if(enemyLab) return;
    if(firefightWaveState==FIREFIGHT_STATE_RESTART)return;
    enemy_tick(dt);
    if(firefightWaveState==FIREFIGHT_STATE_VICTORY || firefightWaveState==FIREFIGHT_STATE_DEFEAT) return;
    if(firefightWaveBannerTimer>0) firefightWaveBannerTimer-=dt;
    ff_update_coop(dt);
    if(gameState==GAME_STATE_GAMEOVER || firefightWaveState==FIREFIGHT_STATE_RESTART) return;
    if(firefightWaveState==FIREFIGHT_STATE_LOOT) {
        firefightIntermissionTimer=fmaxf(0,firefightIntermissionTimer-dt);
        bool ready=true;
        for(int i=0;i<firefightHumans;i++) {
            if(combatantLife[i]==LIFE_UNUSED)continue;
            if(netTransport.role!=NET_ROLE_HOST || net_player_is_local(i)) {
                bool pad=playerInput[i]==INPUT_TYPE_GAMEPAD;
                if(!debugConsoleOpen && ct_actor_pressed(i,CT_READY))prepReady[i]=!prepReady[i];
            }
            ready &= prepReady[i];
        }
        if(firefightIntermissionTimer<=0 || ready){
            ff_restore_casualties();
            firefightWaveState=FIREFIGHT_STATE_INTERMISSION;
            firefightIntermissionTimer=FF_PREP_SECONDS;
            for(int i=0;i<firefightHumans;i++){prepReady[i]=false;prepMenuOpen[i]=true;}
            village_restock_stew();
            camp_begin();
        }
        return;
    }
    if(firefightWaveState==FIREFIGHT_STATE_INTERMISSION) {
        firefightIntermissionTimer-=dt;
        bool ready=true;
        for(int i=0;i<firefightHumans;i++) {
            if(combatantLife[i]==LIFE_UNUSED)continue;
            if(netTransport.role==NET_ROLE_HOST && !net_player_is_local(i)){ready &= prepReady[i];continue;}
            bool pad=playerInput[i]==INPUT_TYPE_GAMEPAD; int d=seat_device(i);
            if(ct_actor_pressed(i,CT_PREP_MENU)) prepMenuOpen[i]=!prepMenuOpen[i];
            if(!prepMenuOpen[i]) {ready &= prepReady[i];continue;}
            bool left=ct_actor_pressed(i,CT_PREP_LEFT);
            bool right=ct_actor_pressed(i,CT_PREP_RIGHT);
            if(left || right) { prepChoices[i]=ff_upgrade_choice(i,prepChoices[i],left?-1:1); prepReady[i]=false; }
            if(ct_actor_pressed(i,CT_READY)) prepReady[i]=!prepReady[i];
            ready &= prepReady[i];
        }
        if(firefightIntermissionTimer<=0 || (ready && firefightIntermissionTimer<=FF_PREP_SECONDS-FF_PREP_MIN_SECONDS)) {
            ff_grant_wave_upgrades();
            start_firefight_wave(firefightWave+1);
        }
        return;
    }
    if(firefightPractice && practiceStep==0) return;
    ffCleanupTimer+=dt;
    ffSpawnTimer-=dt;
    if(firefightEnemiesSpawned==0 && story_enabled() && story_busy())
        ffSpawnTimer=fmaxf(ffSpawnTimer,ffPostNarrationDelay);
    if(ffSpawnTimer>0) return;
    int living=0,goliaths=0,specialists=0,slot=-1;
    for(int i=MAX_PLAYERS;i<MAX_COMBATANTS;i++) {
        if(players[i].respawn_timer<=0) { living++; if(enemy_is_special(i)) specialists++; if(players[i].enemyType==ENEMY_TYPE_GOLIATH) goliaths++; }
        else if(slot<0 && !go_combat_actor(i)) slot=i;
    }
    int waveCap=ff_wave_cap(firefightWave,fp_team_size());
    if(slot<0 || living>=waveCap) return;
    if(fp_spawn_pair(living,waveCap))return;
    int type=-1;
    for(int n=0;n<FF_TYPE_COUNT;n++) { int t=(ffSpawnOrdinal+n)%FF_TYPE_COUNT;
        if(t==ENEMY_TYPE_STANDARD && fp_pair_pending())continue;
        int specialistCap=(firefightWave-1)%FF_WAVE_COUNT>=3?2:1;
        if(ffRemaining[t]>0 && (t!=2 || goliaths<2) && (t<3 || specialists<specialistCap)) {type=t;break;} }
    if(ffRemaining[ENEMY_TYPE_FOUNDRY]>0)type=ENEMY_TYPE_FOUNDRY;
    if(type<0) return;
    int pack=type==ENEMY_TYPE_SWARMER?3:1, spawned=0;
    for(int n=0;n<pack && ffRemaining[type]>0 && living<waveCap;n++) {
        slot=-1;
        for(int i=MAX_PLAYERS;i<MAX_COMBATANTS;i++) if(players[i].respawn_timer>0 && !go_combat_actor(i)) {slot=i;break;}
        if(slot<0) break;
        if(type==ENEMY_TYPE_FOUNDRY){
            if(players[MAX_PLAYERS].respawn_timer<=0)break;
            float edge=fminf(36,FLOOR_SIZE-4);
            Vector3 origin={(ffEntrance?1.f:-1.f)*edge,.04f,0};
            bool clear=false;
            for(int n=0;n<10;n++){
                Vector3 candidate={(ffEntrance?1.f:-1.f)*(edge-(n/5)*4),.04f,(float)((n%5)-2)*3};
                if(go_move_clear(candidate)){origin=candidate;clear=true;break;}
            }
            float yaw=ffEntrance?90:-90;Vector3 authored;if(cm_spawn(CM_BOSS,0,&authored,&yaw)){origin=authored;clear=go_move_clear(origin);}
            if(!clear)break;
            if(!golem_physics_start_at(origin,yaw))break;
            init_firefight_bot_entity(MAX_PLAYERS,ENEMY_TYPE_STANDARD,INPUT_TYPE_BOT_MEDIUM);
            go_combat_start();clarity_spawn(MAX_PLAYERS);
            ffRemaining[type]--;firefightEnemiesSpawned++;ffSpawnOrdinal++;living++;spawned++;
            continue;
        }
        players[slot].enemyType=(EnemyType)type;
        Vector3 position;
        if(!ff_spawn_position(slot,&position)) break;
        int level=ff_ai_level(firefightWave,type);
        init_firefight_bot_entity(slot,(EnemyType)type,level==0?INPUT_TYPE_BOT_EASY:level==1?INPUT_TYPE_BOT_MEDIUM:INPUT_TYPE_BOT_HARD);
        /* Attached armor follows its owner in the normal gameplay update. */
        players[slot].pos=position;
        players[slot].death_pos=position;
        clarity_spawn(slot);
        fp_spawn(slot,type);
        ffRemaining[type]--; firefightEnemiesSpawned++; ffSpawnOrdinal++; living++; spawned++;
    }
    if(spawned) ffEntrance=useCustomMap?(ffEntrance+1)%32:1-ffEntrance;
    ffSpawnTimer=firefightWave==1?0.5f:firefightWave==2?4:2;
}
