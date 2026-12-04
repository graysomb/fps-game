enum VsWinPhase { VSWIN_NONE,VSWIN_SPRAY,VSWIN_RESULTS };
enum { VSWIN_MAX_CELLS=120 };
static const float vswinDuration=10.f;
static struct VersusCelebration {
    enum VsWinPhase phase;
    uint32_t serial,lastTick;
    int winner,count,selection,score[4],kills[4],deaths[4];
    Color colors[4];
    float elapsed,simulation,accumulator,yaw,pitch,emit;
    unsigned emitted;
    bool staged,savedPeriodic;
    float savedExtent;
    FluidRenderMode savedFluidMode;
    uint64_t cells[VSWIN_MAX_CELLS];
    float birth[VSWIN_MAX_CELLS];
    int cursor,peakParticles;
    Vector3 spots[4];
    float wet[4];
} vswin;
static uint32_t vswinSerial,vswinRetiredSerial,vswinRetiredSession;
static bool vswin_active(void){return vswin.phase!=VSWIN_NONE;}
static bool vswin_live(void){return vswin.phase==VSWIN_SPRAY;}
static int vswin_mouse_winner(void){
    return vswin_live() && (netTransport.role==NET_ROLE_OFFLINE || net_player_is_local(vswin.winner))?vswin.winner:-1;
}
static void vswin_reset(void){
    if(vswin_active()&&netTransport.role==NET_ROLE_CLIENT){vswinRetiredSerial=vswin.serial;vswinRetiredSession=netTransport.session_id;}
    if(vswin.staged){
        clear_all_chunks();clear_world_voxels();
        worldPeriodic=vswin.savedPeriodic;worldFloorHalfSize=vswin.savedExtent;fluidRenderMode=vswin.savedFluidMode;
    }
    memset(&vswin,0,sizeof(vswin));
}
static void vswin_layout(void){
    int loser=0;static const Vector3 below[3]={{-2.1f,BASE_EYE_HEIGHT,2.1f},{0,BASE_EYE_HEIGHT,3.2f},{2.1f,BASE_EYE_HEIGHT,2.1f}};
    for(int i=0;i<vswin.count;i++)vswin.spots[i]=i==vswin.winner?(Vector3){0,BASE_EYE_HEIGHT+1,-1.25f}:below[loser++];
    if(vswin.count==2)for(int i=0;i<2;i++)if(i!=vswin.winner)vswin.spots[i]=(Vector3){0,BASE_EYE_HEIGHT,2.5f};
    if(vswin.count==3){loser=0;for(int i=0;i<3;i++)if(i!=vswin.winner)vswin.spots[i]=(Vector3){loser++?1.5f:-1.5f,BASE_EYE_HEIGHT,2.5f};}
}
static void vswin_stage(void){
    vswin.savedPeriodic=worldPeriodic;vswin.savedExtent=worldFloorHalfSize;vswin.savedFluidMode=fluidRenderMode;
    clear_all_chunks();clear_world_voxels();clear_pickups();
    worldPeriodic=false;worldFloorHalfSize=20;vswin.staged=true;
    vswin_layout();ctMenuOpen=false;
    add_static_box_at_grid(-3,2,0,1,-6,-1,(Color){92,103,115,255});
    /* Static torso/head proxies receive fluid while the render rats react in place. */
    for(int i=0;i<vswin.count;i++)if(i!=vswin.winner){
        Vector3 at=vswin.spots[i];
        for(int y=0;y<2;y++)for(int x=-1;x<=0;x++)
            add_static_voxel_at_grid((int)floorf(at.x/VOXEL_SIZE)+x,y,(int)floorf(at.z/VOXEL_SIZE),GRAY,0);
    }
    init_static_hash();rebuild_voxel_hash();
    for(int i=0;i<MAX_PLAYERS;i++){aim_cancel(i);aimStates[i].blend=0;players[i].actorGrappleTarget=0;players[i].tetherHolding=false;players[i].drainTarget=0;}
    memset(ctVelocity,0,sizeof(ctVelocity));memset(ctSmooth,0,sizeof(ctSmooth));
    InitInstancing();character_renderer_init();
}
static void vswin_start(int winner){
    if(vswin_active() || gameMode!=GAME_MODE_DEATHMATCH)return;
    vswin.phase=VSWIN_SPRAY;vswin.serial=++vswinSerial;vswin.count=clampi(activePlayers,1,4);vswin.winner=clampi(winner,0,vswin.count-1);
    vswin.yaw=180;vswin.pitch=12;
    for(int i=0;i<vswin.count;i++){vswin.colors[i]=player_palette_color(i);vswin.score[i]=player_points(&players[i]);vswin.kills[i]=players[i].kills;vswin.deaths[i]=players[i].deaths;}
    gameState=GAME_STATE_GAMEOVER;winnerId=vswin.winner+1;
    vswin_stage();
}
static Vector3 vswin_direction(void){
    float yaw=vswin.yaw*DEG2RAD,pitch=vswin.pitch*DEG2RAD;
    return (Vector3){-sinf(yaw)*cosf(pitch),sinf(pitch),-cosf(yaw)*cosf(pitch)};
}
static Vector3 vswin_bottle_base(void){
    return v_add(vswin.spots[vswin.winner],(Vector3){.08f,-.25f,.27f});
}
static Vector3 vswin_muzzle(void){return v_add(vswin_bottle_base(),v_mul(vswin_direction(),.85f));}
static void vswin_set_aim(float yaw,float pitch){
    if(!isfinite(yaw)||!isfinite(pitch))return;
    vswin.yaw=180+clampf(remainderf(yaw-180,360),-65,65);vswin.pitch=clampf(pitch,-18,42);
}
static void vswin_emit(void){
    int slot=vswin.cursor++%VSWIN_MAX_CELLS;
    int old=find_voxel_by_identity(vswin.cells[slot]);if(old>=0)remove_voxel_index(old);
    Vector3 forward=vswin_direction(),at=vswin_muzzle();
    float phase=vswin.emitted*2.39996323f;
    at.x+=cosf(phase)*.025f;at.y+=sinf(phase)*.025f;
    int id=add_fluid_cell(at.x,at.y,at.z,WHITE);if(id<0)return;
    Vector3 velocity=v_mul(forward,6.5f);
    for(int k=0;k<8;k++){
        Particle *p=voxels[id].particles[k];
        p->vel=v_add(velocity,(Vector3){cosf(phase+k)*.20f,sinf(phase+k*.7f)*.16f,cosf(phase+k*.3f)*.12f});
    }
    voxels[id].vel=velocity;
    vswin.cells[slot]=voxels[id].identity;vswin.birth[slot]=vswin.simulation;++vswin.emitted;
}
static void vswin_tick(float dt){
    if(!vswin_live() || !isfinite(dt) || dt<=0)return;
    float remaining=vswinDuration-vswin.elapsed;
    vswin.elapsed=fminf(vswinDuration,vswin.elapsed+dt);
    vswin.accumulator+=fminf(fminf(dt,remaining),.1f);
    int steps=0;
    while(vswin.accumulator>=1.f/60 && steps++<6){
        vswin.accumulator-=1.f/60;vswin.simulation+=1.f/60;vswin.emit+=1.f/60;
        while(vswin.emit>=1.f/40){vswin.emit-=1.f/40;vswin_emit();}
        for(int i=0;i<VSWIN_MAX_CELLS;i++)if(vswin.cells[i]&&vswin.simulation-vswin.birth[i]>2.7f){
            int id=find_voxel_by_identity(vswin.cells[i]);if(id>=0)remove_voxel_index(id);vswin.cells[i]=0;
        }
        bool single=physics_force_single_cpu;physics_force_single_cpu=true;
        rebuild_particle_collision_metadata();
        simulate_voxel_pbd_cpu_steps(1.f/(60*PBD_SUBSTEPS),PBD_SUBSTEPS);
        physics_force_single_cpu=single;
        for(int p=0;p<fluid_particle_count;p++)if(fluid_particles[p]->active){
            Vector3 at=fluid_particles[p]->pos;
            for(int i=0;i<vswin.count;i++)if(i!=vswin.winner && Vector3DistanceSqr(at,v_add(vswin.spots[i],(Vector3){0,-.35f,0}))<1.0f)vswin.wet[i]=1;
        }
        if(fluid_particle_count>vswin.peakParticles)vswin.peakParticles=fluid_particle_count;
    }
    if(vswin.elapsed>=vswinDuration){vswin.phase=VSWIN_RESULTS;vswin.accumulator=0;mouse_sync();}
}
static void vswin_send(void){
    uint8_t packet[256];NetWriter w;net_writer_init(&w,packet,sizeof(packet));
    net_write_header(&w,NET_MSG_VERSUS_CELEBRATION,0,netTransport.session_id,netServerTick);
    net_write_u32(&w,vswin.serial);net_write_u8(&w,vswin.phase);net_write_u8(&w,vswin.winner);net_write_u8(&w,vswin.count);
    net_write_f32(&w,vswin.elapsed);net_write_f32(&w,vswin.yaw);net_write_f32(&w,vswin.pitch);
    for(int i=0;i<vswin.count;i++){
        net_write_u32(&w,vswin.score[i]);net_write_u32(&w,vswin.kills[i]);net_write_u32(&w,vswin.deaths[i]);
        net_write_u8(&w,vswin.colors[i].r);net_write_u8(&w,vswin.colors[i].g);net_write_u8(&w,vswin.colors[i].b);
    }
    net_transport_broadcast(&netTransport,FPS_NET_CHANNEL_CONTROL,packet,w.length,true);
}
static void vswin_host_tick(void){
    for(int i=0;i<MAX_PLAYERS;i++)netHasPendingInput[i]=false;
    if(netServerTick%3==0)vswin_send();
}
static bool vswin_receive(NetTransport *transport,int peer,const NetPacketHeader *header,NetReader *r){
    if((vswin_active() || header->type==NET_MSG_VERSUS_AIM || header->type==NET_MSG_VERSUS_CELEBRATION) && header->session_id!=transport->session_id)return true;
    if(header->type==NET_MSG_VERSUS_AIM){
        if(transport->role!=NET_ROLE_HOST || !vswin_live() || peer<1 || peer>=MAX_PLAYERS)return true;
        uint32_t serial=net_read_u32(r);int slot=net_read_u8(r);float yaw=net_read_f32(r),pitch=net_read_f32(r);
        if(!r->failed && serial==vswin.serial && slot==vswin.winner && (netPeerPlayerMask[peer]&(1u<<slot)))vswin_set_aim(yaw,pitch);
        return true;
    }
    if(header->type==NET_MSG_VERSUS_CELEBRATION){
        if(transport->role!=NET_ROLE_CLIENT || header->session_id!=transport->session_id)return true;
        struct VersusCelebration next={0};
        next.serial=net_read_u32(r);if(vswinRetiredSession==transport->session_id&&next.serial<=vswinRetiredSerial)return true;next.phase=net_read_u8(r);next.winner=net_read_u8(r);next.count=net_read_u8(r);
        next.elapsed=net_read_f32(r);next.yaw=net_read_f32(r);next.pitch=net_read_f32(r);
        if(r->failed || next.phase<VSWIN_SPRAY || next.phase>VSWIN_RESULTS || next.count<1 || next.count>4 || next.winner>=next.count ||
           !isfinite(next.elapsed)||next.elapsed<0||next.elapsed>10 || !isfinite(next.yaw)||!isfinite(next.pitch))return true;
        for(int i=0;i<next.count;i++){
            next.score[i]=net_read_u32(r);next.kills[i]=net_read_u32(r);next.deaths[i]=net_read_u32(r);
            next.colors[i]=(Color){net_read_u8(r),net_read_u8(r),net_read_u8(r),255};
        }
        if(r->failed || (vswin_active() && (next.serial<vswin.serial || header->server_tick<vswin.lastTick)))return true;
        if(!vswin_active()||next.serial!=vswin.serial){vswin_reset();vswin=next;gameMode=GAME_MODE_DEATHMATCH;gameState=GAME_STATE_GAMEOVER;winnerId=next.winner+1;vswin_stage();}
        vswin.phase=next.phase;vswin.elapsed=fmaxf(vswin.elapsed,next.elapsed);vswin.lastTick=header->server_tick;
        if(!net_player_is_local(vswin.winner))vswin_set_aim(next.yaw,next.pitch);
        return true;
    }
    if(vswin_active()){
        if(transport->role==NET_ROLE_CLIENT && (header->type==NET_MSG_START || header->type==NET_MSG_WORLD_BEGIN) && header->server_tick>=vswin.lastTick){vswin_reset();gameState=GAME_STATE_LOBBY;return false;}
        return true;
    }
    return false;
}
static void vswin_input(float dt){
    if(!vswin_live())return;
    int winner=vswin.winner;
    if(netTransport.role!=NET_ROLE_CLIENT && is_player_bot(winner)){vswin_set_aim(180+sinf(vswin.elapsed*1.2f)*35,12+sinf(vswin.elapsed*1.8f)*5);return;}
    if(netTransport.role!=NET_ROLE_OFFLINE && !net_player_is_local(winner))return;
    int seat=ct_seat(winner);if(seat<0 || seat>=4 || ctMenuOpen || !IsWindowFocused())return;
    Player aim=players[winner];aim.yaw=vswin.yaw;aim.pitch=vswin.pitch;
    ct_look(seat,winner,&aim,fminf(dt,.1f),false);vswin_set_aim(aim.yaw,aim.pitch);
    if(netTransport.role==NET_ROLE_CLIENT){
        uint8_t packet[40];NetWriter w;net_writer_init(&w,packet,sizeof(packet));
        net_write_header(&w,NET_MSG_VERSUS_AIM,0,netTransport.session_id,netServerTick);
        net_write_u32(&w,vswin.serial);net_write_u8(&w,winner);net_write_f32(&w,vswin.yaw);net_write_f32(&w,vswin.pitch);
        net_transport_send(&netTransport,0,FPS_NET_CHANNEL_INPUT,packet,w.length,false);
    }
}
static void vswin_cube(Vector3 at,Vector3 size,Color color){
    DrawCubeV(at,size,color);DrawCubeWiresV(at,size,ColorBrightness(color,-.35f));
}
static void vswin_bottle(void){
    Vector3 direction=vswin_direction(),base=vswin_bottle_base();
    Vector3 shoulder=v_add(base,v_mul(direction,.48f)),neck=v_add(base,v_mul(direction,.62f)),mouth=vswin_muzzle();
    DrawCylinderEx(base,shoulder,.16f,.16f,10,(Color){28,75,43,255});
    DrawCylinderEx(shoulder,neck,.16f,.065f,10,(Color){37,95,49,255});
    DrawCylinderEx(neck,mouth,.066f,.055f,10,GOLD);
    DrawCylinderEx(v_add(base,v_mul(direction,.16f)),v_add(base,v_mul(direction,.34f)),.163f,.163f,10,(Color){208,175,91,255});
    DrawSphereEx(mouth,.065f,4,6,RAYWHITE);
}
static void vswin_draw(void){
    int w=GetScreenWidth(),h=GetScreenHeight();float scale=fminf(w/1280.f,h/720.f);
    Camera3D camera={{6.3f,4.25f,8},{0,1.2f,.5f},{0,1,0},43,CAMERA_PERSPECTIVE};
    periodicAspect=(float)w/h;nightSkyTime=vswin.elapsed;
    ClearBackground((Color){25,34,47,255});
    bool periodic=worldPeriodic;worldPeriodic=true;periodic_skyline(camera);worldPeriodic=periodic;
    BeginMode3D(camera);
    DrawPlane((Vector3){0,-.01f,0},(Vector2){70,70},(Color){62,72,83,255});
    for(int x=-8;x<8;x++)for(int z=-6;z<9;z++)DrawCubeWires((Vector3){x+.5f,0,z+.5f},1,.015f,1,(Color){77,87,97,255});
    for(int side=-1;side<=1;side+=2)for(int n=0;n<4;n++){
        float height=2+(n%3)*.8f;
        vswin_cube((Vector3){side*(5+n*.9f),height*.5f,-3-n*2},(Vector3){1.8f,height,1.6f},(Color){68,82,96,255});
        vswin_cube((Vector3){side*(5+n*.9f),height-.3f,-2.18f-n*2},(Vector3){1.35f,.08f,.03f},(Color){70,181,202,255});
    }
    for(int x=-3;x<3;x++)for(int z=-6;z<0;z++)for(int y=0;y<2;y++)
        vswin_cube((Vector3){(x+.5f)*.5f,(y+.5f)*.5f,(z+.5f)*.5f},(Vector3){.5f,.5f,.5f},(Color){115,124,137,255});
    vswin_cube((Vector3){0,.5f,.01f},(Vector3){1.2f,.4f,.035f},vswin.colors[vswin.winner]);
    for(int i=0;i<vswin.count;i++){
        bool winner=i==vswin.winner;float t=vswin.elapsed;
        CharacterPose pose=character_pose(vswin.spots[i],winner?vswin.yaw:180+(i-1)*12,winner?vswin.pitch:-12,0,true,false,vswin.colors[i],t);
        pose.breath+=winner?sinf(t*5)*.012f:-vswin.wet[i]*(.03f+.015f*sinf(t*7+i));
        character_draw(pose,false);
        Matrix body=character_body_transform(pose);
        for(int side=-1;side<=1;side+=2){
            Vector3 shoulder=Vector3Transform((Vector3){side*.17f,.11f,0},body),hand;
            if(winner)hand=v_add(vswin_bottle_base(),v_add(v_mul(vswin_direction(),side>0?.15f:.48f),(Vector3){side*.08f,-.03f,0}));
            else hand=v_add(vswin.spots[i],(Vector3){side*.27f,-.02f+sin(t*5+i+side)*.035f,.10f});
            character_draw_arm(shoulder,hand,pose.gear);
        }
        if(vswin.wet[i]>.1f && !winner)for(int d=0;d<5;d++)DrawSphereEx(v_add(vswin.spots[i],(Vector3){-.22f+d*.11f,.04f+sin(d*2)*.04f,.1f}),.045f,3,5,WHITE);
        character_draw_visor(pose);
    }
    vswin_bottle();
    if(ensure_fluid_instance_capacity(fluid_particle_count)){
        int count=0;
        for(int i=0;i<fluid_particle_count;i++){
            Particle *p=fluid_particles[i];if(!p->active||!v_isfinite(p->pos))continue;
            float size=p->pos.y<.22f?.22f:.46f;Matrix m=MatrixScale(size,size,size);m.m12=p->pos.x;m.m13=p->pos.y;m.m14=p->pos.z;
            fluidInstanceTransforms[count++]=m;
        }
        float white=1;int surface=0;
        SetShaderValue(fluidShader,GetShaderLocation(fluidShader,"celebrationWhite"),&white,SHADER_UNIFORM_FLOAT);
        SetShaderValue(fluidShader,fluidSurfaceModeLocation,&surface,SHADER_UNIFORM_INT);
        SetShaderValue(fluidShader,fluidShader.locs[SHADER_LOC_VECTOR_VIEW],&camera.position,SHADER_UNIFORM_VEC3);
        if(count)DrawMeshInstanced(sphereMesh,fluidMaterial,fluidInstanceTransforms,count);
        white=0;SetShaderValue(fluidShader,GetShaderLocation(fluidShader,"celebrationWhite"),&white,SHADER_UNIFORM_FLOAT);
    }
    EndMode3D();
    int big=(int)(66*scale),small=(int)(26*scale);if(big<28)big=28;if(small<14)small=14;
    DrawText("VICTORY",(w-MeasureText("VICTORY",big))/2,(int)(22*scale),big,GOLD);
    const char *winner=TextFormat("PLAYER %d WINS",vswin.winner+1);
    DrawText(winner,(w-MeasureText(winner,small))/2,(int)(98*scale),small,vswin.colors[vswin.winner]);
    if(vswin_live()){
        const char *hint=TextFormat("Winner: aim the champagne!   %.1f",fmaxf(0,10-vswin.elapsed));
        DrawText(hint,(w-MeasureText(hint,small))/2,h-(int)(48*scale),small,RAYWHITE);
    }else{
        int fs=(int)(20*scale);if(fs<14)fs=14;
        DrawRectangle(0,h-(int)(170*scale),w,(int)(170*scale),(Color){12,20,29,220});
        for(int i=0;i<vswin.count;i++){
            const char *row=TextFormat("P%d   %d points   %d kills   %d deaths",i+1,vswin.score[i],vswin.kills[i],vswin.deaths[i]);
            DrawText(row,(w-MeasureText(row,fs))/2,h-(int)((155-i*25)*scale),fs,vswin.colors[i]);
        }
        const char *hint=netTransport.role==NET_ROLE_CLIENT?"Waiting for host to restart   |   B / Esc: Main menu":
            (couch_menu_device()>=0?"A: Play again    B: Main menu":"R / Enter: Play again    M / Esc: Main menu");
        DrawText(hint,(w-MeasureText(hint,fs))/2,h-(int)(28*scale),fs,GOLD);
    }
}
static void vswin_leave(void){
    vswin_reset();
    if(netTransport.role!=NET_ROLE_OFFLINE){net_transport_shutdown(&netTransport);netRequestedRole=NET_ROLE_OFFLINE;netLobbyStarted=false;}
    gameState=GAME_STATE_MENU;couchLobby=false;mouse_sync();
}
static bool vswin_frame(float dt){
    if(!vswin_active())return false;
    if(gameMode!=GAME_MODE_DEATHMATCH || gameState!=GAME_STATE_GAMEOVER){vswin_reset();gameState=GAME_STATE_LOBBY;return false;}
    if(netTransport.role==NET_ROLE_CLIENT && !netTransport.connected){vswin_leave();return false;}
    vswin_input(dt);vswin_tick(dt);
    BeginDrawing();vswin_draw();EndDrawing();
    if(vswin.phase==VSWIN_RESULTS){
        if(couch_back() || (couch_menu_device()<0&&IsKeyPressed(KEY_M))){vswin_leave();return true;}
        if(netTransport.role!=NET_ROLE_CLIENT && (couch_confirm() || (couch_menu_device()<0&&IsKeyPressed(KEY_R)))){
            if(netTransport.role==NET_ROLE_HOST){netLobbyStarted=false;net_host_start_match();}
            else{ResetGame();gameState=GAME_STATE_PLAYING;}
            mouse_sync();
        }
    }
    return true;
}
