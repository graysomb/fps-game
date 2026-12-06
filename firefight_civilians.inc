/* Civilian target IDs follow the player decoys and never consume enemy roster slots. */
static bool civilian_alive(int id){
    return civiliansReady && fp_active() && !(civilianDeaths&(1u<<id));
}
static void civilian_kill(int id){
    if(netTransport.role==NET_ROLE_CLIENT || !civilian_alive(id))return;
    civilianDeaths|=1u<<id;
    clarity_fur(civilians[id].body.pos,-1,false);
    villageSaveDirty=netTransport.role==NET_ROLE_OFFLINE;
}
static BoundingBox civilian_bounds(int id,Vector3 origin){
    return combatant_bounds_at(0,world_image(civilians[id].body.pos,origin),PLAYER_SIZE*.5f);
}
static void civilian_spawn(void){
    static const Vector2 homes[CIVILIAN_COUNT]={{16,11},{-20,-4},{-18,-29},{-4,20},{20,-29},{23,29}};
    for(int n=0;n<CIVILIAN_COUNT;n++){
        Civilian *c=&civilians[n];*c=(Civilian){0};
        float angle=n*2*PI/CIVILIAN_COUNT;
        Vector3 at=firefightFoundry && !useCustomMap?(Vector3){homes[n].x,0,homes[n].y}:
            world_wrap(v_add(players[0].pos,(Vector3){5*cosf(angle),0,5*sinf(angle)}));
        float ground=0;camp_ground(at,&ground);at.y=ground+BASE_EYE_HEIGHT+.04f;
        c->body.pos=nudge_spawn_clear(at,.25f,.5f,0);
        c->body.yaw=n*137.f;c->body.onGround=true;
    }
    civiliansReady=true;
}
static void civilian_tick(float dt){
    if(!fp_active() || gameState!=GAME_STATE_PLAYING)return;
    bool client=netTransport.role==NET_ROLE_CLIENT;
    if(!civiliansReady){if(client)return;civilian_spawn();}
    dt=clampf(dt,0,.1f);
    bool fleeing=firefightWaveState==FIREFIGHT_STATE_ACTIVE && !storyIntroPending && !story.openingBannerPending;
    for(int n=0;n<CIVILIAN_COUNT;n++)if(civilian_alive(n)){
        Civilian *c=&civilians[n];Player *p=&c->body;
        if(client){
            p->pos=world_wrap(v_add(p->pos,v_mul(world_delta(c->remote,p->pos),1-expf(-18*dt))));
            continue;
        }
        if(fleeing){
            c->turn-=dt;
            if(c->turn<=0){
                float nearest=14*14;Vector3 away={0};
                for(int j=MAX_PLAYERS;j<activePlayers;j++)if(combatantLife[j]==LIFE_ALIVE && players[j].respawn_timer<=0){
                    Vector3 d=world_delta(p->pos,players[j].pos);d.y=0;float d2=v_dot(d,d);
                    if(d2<nearest){nearest=d2;away=d;}
                }
                if(nearest<14*14)p->yaw=atan2f(-away.x,-away.z)*RAD2DEG+GetRandomValue(-35,35);
                else p->yaw+=GetRandomValue(-85,85);
                c->turn=GetRandomValue(7,18)*.1f;
            }
            Vector3 dir=player_forward(p);
            p->vel.x=dir.x*MOVE_SPEED*.85f;p->vel.z=dir.z*MOVE_SPEED*.85f;
        }else{p->vel.x=p->vel.z=0;c->turn=0;}
        p->vel.y-=GRAVITY*dt;
        human_begin_query(p,0,dt);
        bool hit=human_body_sweep(p,0,0,p->vel.x*dt);
        hit|=human_body_sweep(p,0,2,p->vel.z*dt);
        if(hit){p->yaw+=100+GetRandomValue(0,80);c->turn=.5f;}
        human_body_sweep(p,0,1,p->vel.y*dt);
        humanQueryActive=false;
        p->onGround=p->vel.y==0;p->pos=world_wrap(p->pos);
        if(!worldPeriodic){
            float limit=FLOOR_SIZE-.5f;
            if(fabsf(p->pos.x)>limit || fabsf(p->pos.z)>limit){p->yaw+=180;c->turn=.8f;}
            p->pos.x=clampf(p->pos.x,-limit,limit);p->pos.z=clampf(p->pos.z,-limit,limit);
        }
    }
}
static void civilian_draw(void){
    static const Color coats[CIVILIAN_COUNT]={{165,96,62,255},{117,144,96,255},{178,146,77,255},{103,146,151,255},{150,106,135,255},{123,111,89,255}};
    for(int n=0;n<CIVILIAN_COUNT;n++)if(civilian_alive(n)){
        Player *p=&civilians[n].body;if(!periodic_visible(p->pos,3))continue;
        float speed=sqrtf(p->vel.x*p->vel.x+p->vel.z*p->vel.z);
        CharacterPose pose=character_pose(p->pos,p->yaw,0,speed,p->onGround,false,coats[n],(float)GetTime()+n);
        character_draw(pose,false);character_draw_idle_arms(pose);character_draw_visor(pose);
    }
}
