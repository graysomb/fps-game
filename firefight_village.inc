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
/* Loose items follow their supporting furniture when it disappears. */
static Vector3 village_position(int id) {
    Vector3 at=villageProps[id].position;
    int support=-1;
    switch(id){
        case VILLAGE_BOOK: support=VILLAGE_CHAIR;break;
        case VILLAGE_SCALE: case VILLAGE_BREAD: case VILLAGE_BARTER_SCRAP: support=VILLAGE_BREAD_STALL;break;
        case VILLAGE_MALLET: support=VILLAGE_WORKBENCH;break;
        case VILLAGE_CUPS: case VILLAGE_SPOONS: support=VILLAGE_TABLE;break;
    }
    if(support>=0 && (villageBroken&(1u<<support)))at.y=villageProps[support].position.y;
    /* The supper setting sits on the four-voxel-high central platform. */
    if(villageProps[id].position.y>=2){
        int x=(int)floorf(at.x/VOXEL_SIZE),z=(int)floorf(at.z/VOXEL_SIZE);
        int height=4;
        while(height>0 && table_get(x,height-1,z)<0)height--;
        at.y-=(4-height)*VOXEL_SIZE;
    }
    return at;
}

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
