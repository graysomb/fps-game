static bool village_enabled(void) {
    return gameMode==GAME_MODE_FIREFIGHT && firefightFoundry && !useCustomMap &&
        !firefightPractice && !enemyLab && !equipmentLab && !creativeModeActive;
}

static BoundingBox village_bounds(int id, Vector3 position, float pad) {
    Vector3 size=villageProps[id].size;
    return (BoundingBox){
        v_add(position,(Vector3){-size.x*.5f-pad,-pad,-size.z*.5f-pad}),
        v_add(position,(Vector3){size.x*.5f+pad,size.y+pad,size.z*.5f+pad})
    };
}

static void village_reset(void) {
    villageBroken=0;
    villageSaveDirty=villageRemoteReady=false;
    memset(villageBurst,0,sizeof(villageBurst));
}

#define VILLAGE_BURST_SECONDS 1.2f
static void village_break(int id) {
    villageBroken|=1u<<id;
    villageBurst[id]=VILLAGE_BURST_SECONDS;
    villageSaveDirty=netTransport.role==NET_ROLE_OFFLINE;
}

static void village_receive(uint32_t broken, bool newGeneration) {
    if(newGeneration || !villageRemoteReady) {
        memset(villageBurst,0,sizeof(villageBurst));
        villageBroken=broken;
    }else{
        uint32_t fresh=broken&~villageBroken;
        for(int id=0;id<VILLAGE_COUNT;id++)
            if(fresh&(1u<<id))villageBurst[id]=VILLAGE_BURST_SECONDS;
        villageBroken|=broken;
    }
    villageRemoteReady=true;
}

static void village_tick(float dt) {
    if(!village_enabled())return;
    for(int id=0;id<VILLAGE_COUNT;id++)villageBurst[id]=fmaxf(0,villageBurst[id]-dt);
}
