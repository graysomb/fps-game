static bool village_enabled(void) {
    return gameMode==GAME_MODE_FIREFIGHT && firefightFoundry && !useCustomMap &&
        !firefightPractice && !enemyLab && !equipmentLab && !creativeModeActive;
}

static BoundingBox village_bounds(int id, Vector3 position, float pad) {
    Vector3 size=villageProps[villagePlacements[id].kind].size;
    if(villagePlacements[id].yaw==90 || villagePlacements[id].yaw==270)size=(Vector3){size.z,size.y,size.x};
    return (BoundingBox){
        v_add(position,(Vector3){-size.x*.5f-pad,-pad,-size.z*.5f-pad}),
        v_add(position,(Vector3){size.x*.5f+pad,size.y+pad,size.z*.5f+pad})
    };
}

static void village_reset(void) {
    civilianDeaths=0;civiliansReady=false;
    villageBroken=0;
    memset(villageSwingTarget,0,sizeof(villageSwingTarget));
    villageSaveDirty=villageRemoteReady=false;
    memset(villageBurst,0,sizeof(villageBurst));
}

#define VILLAGE_BURST_SECONDS 1.2f
/* Loose items follow their supporting furniture when it disappears. */
static Vector3 village_position(int id) {
    if(id==VILLAGE_STEW_INSTANCE && camp.active)return camp.pos;
    Vector3 at=villagePlacements[id].position;
    int support=villagePlacements[id].support;
    if(support>=0 && (villageBroken&(UINT64_C(1)<<support)))at.y=villagePlacements[support].position.y;
    /* The supper setting sits on the four-voxel-high central platform. */
    if(villagePlacements[id].position.y>=2){
        int x=(int)floorf(at.x/VOXEL_SIZE),z=(int)floorf(at.z/VOXEL_SIZE);
        int height=4;
        while(height>0 && table_get(x,height-1,z)<0)height--;
        at.y-=(4-height)*VOXEL_SIZE;
    }
    return at;
}

static void village_restock_stew(void) {
    if(!village_enabled() || netTransport.role==NET_ROLE_CLIENT || !(villageBroken&VILLAGE_STEW_BIT))return;
    villageBroken&=~VILLAGE_STEW_BIT;
    villageBurst[VILLAGE_STEW_INSTANCE]=0;
    villageSaveDirty=netTransport.role==NET_ROLE_OFFLINE;
}

static void village_break(int id) {
    villageBroken|=UINT64_C(1)<<id;
    villageBurst[id]=VILLAGE_BURST_SECONDS;
    villageSaveDirty=netTransport.role==NET_ROLE_OFFLINE;
}

/* Test the near face so wide props can be struck at either end. */
static float village_melee_distance(int slot,int id,float reach) {
    Vector3 origin=players[slot].pos;
    Vector3 at=world_image(village_position(id),origin);
    BoundingBox box=village_bounds(id,at,0);
    Vector3 delta=v_sub(Vector3Clamp(origin,box.min,box.max),origin);
    float d2=v_dot(delta,delta);
    if(d2>reach*reach)return FLT_MAX;
    float distance=sqrtf(d2);
    VoxelHit hit;
    if(distance>.001f && first_voxel_hit_filtered_owner((Ray){origin,v_mul(delta,1/distance)},
            distance-.001f,-1,false,slot,&hit,NULL,0,slot,false))return FLT_MAX;
    return distance;
}

static void village_stomp(int slot) {
    if(!village_enabled() || gameState!=GAME_STATE_PLAYING || netTransport.role==NET_ROLE_CLIENT)return;
    for(int id=0;id<VILLAGE_INSTANCES;id++)
        if(!(villageBroken&(UINT64_C(1)<<id)) && village_melee_distance(slot,id,3)<=3)village_break(id);
}

static bool village_finish_swing(int slot) {
    int id=villageSwingTarget[slot]-1;
    if(id<0)return false;
    villageSwingTarget[slot]=0;
    if(netTransport.role!=NET_ROLE_CLIENT && village_enabled() && gameState==GAME_STATE_PLAYING &&
       !(villageBroken&(UINT64_C(1)<<id)) && village_melee_distance(slot,id,MELEE_RANGE)<=MELEE_RANGE){
        village_break(id);
        play_sfx_at(SFX_MELEE,players[slot].pos,slot,1,1);
    }
    return true;
}

static void village_enemy_melee(void) {
    if(gameState!=GAME_STATE_PLAYING || !village_enabled() || villageBroken==VILLAGE_ALL)return;
    for(int slot=MAX_PLAYERS;slot<activePlayers;slot++){
        Player *p=&players[slot];
        if(combatantLife[slot]!=LIFE_ALIVE || p->respawn_timer>0 || p->meleeSwingActive || go_combat_actor(slot))continue;
        EnemyType type=p->enemyType;
        float reach;
        switch(type){
            case ENEMY_TYPE_STANDARD:
                if(GetTime()-p->last_melee_time<fmaxf(MELEE_COOLDOWN_SECONDS,MELEE_ANIM_DURATION_SECONDS))continue;
                reach=MELEE_RANGE;
                break;
            case ENEMY_TYPE_SWARMER: case ENEMY_TYPE_GOLIATH:
                if(p->contactDamageTimer>0)continue;
                reach=type==ENEMY_TYPE_SWARMER?.75f:1.6f;
                break;
            case ENEMY_TYPE_SHIELDBEARER: case ENEMY_TYPE_SCRAPPER:
            case ENEMY_TYPE_ANCHOR: case ENEMY_TYPE_LOBBER:
                if(enemySpecial[slot].melee>0 || enemySpecial[slot].windup>0)continue;
                reach=type==ENEMY_TYPE_SHIELDBEARER?2.2f:1.4f;
                break;
            case ENEMY_TYPE_FOUNDRY:
                if(enemySpecial[slot].stompCooldown>0 || enemySpecial[slot].windup>0)continue;
                reach=3;
                break;
            default:continue;
        }
        int nearest=-1;
        for(int id=0;id<VILLAGE_INSTANCES;id++){
            if(villageBroken&(UINT64_C(1)<<id))continue;
            float distance=village_melee_distance(slot,id,reach);
            if(distance<=reach){nearest=id;reach=distance;}
        }
        if(nearest<0)continue;
        if(type==ENEMY_TYPE_STANDARD){
            Vector3 to=world_delta(village_position(nearest),p->pos);
            dir_to_yaw_pitch(to,&p->yaw,&p->pitch);
            perform_melee(slot);
            if(p->meleeSwingActive)villageSwingTarget[slot]=nearest+1;
        }else if(type==ENEMY_TYPE_FOUNDRY){
            enemy_begin_stomp(slot);
        }else{
            village_break(nearest);
            play_sfx_at(SFX_MELEE,p->pos,slot,1,type==ENEMY_TYPE_GOLIATH?.65f:1);
            if(type==ENEMY_TYPE_SWARMER || type==ENEMY_TYPE_GOLIATH)
                p->contactDamageTimer=type==ENEMY_TYPE_SWARMER?.5f:.8f;
            else enemySpecial[slot].melee=1.5f;
        }
    }
}

static void village_receive(uint64_t broken, bool newGeneration) {
    if(newGeneration || !villageRemoteReady) {
        memset(villageBurst,0,sizeof(villageBurst));
        villageBroken=broken;
    }else{
        uint64_t fresh=broken&~villageBroken;
        for(int id=0;id<VILLAGE_INSTANCES;id++)
            if(fresh&(UINT64_C(1)<<id))villageBurst[id]=VILLAGE_BURST_SECONDS;
        if(!(broken&VILLAGE_STEW_BIT))villageBurst[VILLAGE_STEW_INSTANCE]=0;
        villageBroken=(villageBroken&~VILLAGE_STEW_BIT)|broken;
    }
    villageRemoteReady=true;
}

static void village_tick(float dt) {
    if(!village_enabled())return;
    for(int id=0;id<VILLAGE_INSTANCES;id++)villageBurst[id]=fmaxf(0,villageBurst[id]-dt);
}
