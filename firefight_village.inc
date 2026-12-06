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
    villageBroken=0;
    villageSaveDirty=villageRemoteReady=false;
    memset(villageBurst,0,sizeof(villageBurst));
}

#define VILLAGE_BURST_SECONDS 1.2f
/* Loose items follow their supporting furniture when it disappears. */
static Vector3 village_position(int id) {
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

static void village_break(int id) {
    villageBroken|=UINT64_C(1)<<id;
    villageBurst[id]=VILLAGE_BURST_SECONDS;
    villageSaveDirty=netTransport.role==NET_ROLE_OFFLINE;
}

static void village_receive(uint64_t broken, bool newGeneration) {
    if(newGeneration || !villageRemoteReady) {
        memset(villageBurst,0,sizeof(villageBurst));
        villageBroken=broken;
    }else{
        uint64_t fresh=broken&~villageBroken;
        for(int id=0;id<VILLAGE_INSTANCES;id++)
            if(fresh&(UINT64_C(1)<<id))villageBurst[id]=VILLAGE_BURST_SECONDS;
        villageBroken|=broken;
    }
    villageRemoteReady=true;
}

static void village_tick(float dt) {
    if(!village_enabled())return;
    for(int id=0;id<VILLAGE_INSTANCES;id++)villageBurst[id]=fmaxf(0,villageBurst[id]-dt);
}
