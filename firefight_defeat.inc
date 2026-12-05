/* Local presentation only. The replicated match remains in DEFEAT throughout. */
enum FfLossPhase { FFLOSS_NONE, FFLOSS_MOVIE, FFLOSS_RESULTS };
static struct {
    enum FfLossPhase phase;
    uint32_t generation;
    double elapsed;
    int humans,wave,score,kills,selection,lastTyped;
    int playerKills[4],physicsKills[4],revives[4];
    Color colors[4];
    Vector2 offset[4];
    float yaw[4],speed[4],travel[4];
    uint32_t motionSequence[4];
    char deaths[4][128];
    RenderTexture2D ratImages[4];
    Shader shader;
    int progressLoc,fadeLoc,seedLoc;
    Sound tick;
} ffloss;
static float ffloss_ramp(double time,double start,double end){return (float)fmin(1,fmax(0,(time-start)/(end-start)));}
static void ffloss_release(void){
    for(int i=0;i<4;i++){
        if(ffloss.ratImages[i].id)UnloadRenderTexture(ffloss.ratImages[i]);
        ffloss.ratImages[i]=(RenderTexture2D){0};
    }
    if(ffloss.shader.id&&ffloss.shader.id!=rlGetShaderIdDefault())UnloadShader(ffloss.shader);
    ffloss.shader=(Shader){0};
    if(IsSoundValid(ffloss.tick))UnloadSound(ffloss.tick);ffloss.tick=(Sound){0};
}
static void ffloss_reset(void){ffloss_release();memset(&ffloss,0,sizeof(ffloss));ffloss.generation=fpGeneration;}
static bool ffloss_eligible(void){
    return gameMode==GAME_MODE_FIREFIGHT&&gameState==GAME_STATE_GAMEOVER&&
        firefightWaveState==FIREFIGHT_STATE_DEFEAT&&!enemyLab&&!firefightPractice;
}
static bool ffloss_live(void){return ffloss_eligible()&&ffloss.phase!=FFLOSS_RESULTS;}
static bool ffloss_movable(void){return ffloss_live()&&ffloss.elapsed<3.2;}
static CharacterPose ffloss_pose(int i,Vector3 position,float flatten){
    CharacterPose p=character_pose(position,0,0,0,true,false,ffloss.colors[i],0);
    p.yaw=ffloss.yaw[i]*(1-flatten);
    p.stride=sinf(ffloss.travel[i]*18)*fminf(1,ffloss.speed[i]/2)*(1-flatten);
    p.breath=0;p.flatten=flatten;return p;
}
static void ffloss_send_motion(int i){
    if(netTransport.role==NET_ROLE_OFFLINE)return;
    uint8_t packet[64];NetWriter w;net_writer_init(&w,packet,sizeof(packet));
    net_write_header(&w,NET_MSG_FIREFIGHT_DEFEAT_MOVE,0,netTransport.session_id,netServerTick);
    net_write_u32(&w,ffloss.generation);net_write_u8(&w,i);net_write_u32(&w,ffloss.motionSequence[i]);
    net_write_f32(&w,ffloss.offset[i].x);net_write_f32(&w,ffloss.offset[i].y);
    net_write_f32(&w,ffloss.yaw[i]);net_write_f32(&w,ffloss.speed[i]);net_write_f32(&w,ffloss.travel[i]);
    if(netTransport.role==NET_ROLE_CLIENT)net_transport_send(&netTransport,0,FPS_NET_CHANNEL_CONTROL,packet,w.length,true);
    else net_transport_broadcast(&netTransport,FPS_NET_CHANNEL_CONTROL,packet,w.length,true);
}
static bool ffloss_receive(NetTransport *transport,int peer,const NetPacketHeader *header,NetReader *r){
    if(header->type!=NET_MSG_FIREFIGHT_DEFEAT_MOVE)return false;
    if(header->session_id!=transport->session_id||!ffloss_movable()||ffloss.phase!=FFLOSS_MOVIE)return true;
    uint32_t generation=net_read_u32(r);int i=net_read_u8(r);uint32_t sequence=net_read_u32(r);
    Vector2 offset={net_read_f32(r),net_read_f32(r)};
    float yaw=net_read_f32(r),speed=net_read_f32(r),travel=net_read_f32(r);
    if(r->failed||generation!=ffloss.generation||i>=ffloss.humans||sequence<=ffloss.motionSequence[i]||
       !isfinite(offset.x)||!isfinite(offset.y)||Vector2Length(offset)>1.001f||
       !isfinite(yaw)||fabsf(yaw)>180||!isfinite(speed)||speed<0||speed>2.01f||!isfinite(travel)||travel<0||travel>6.5f)return true;
    if(transport->role==NET_ROLE_HOST){if(peer<1||peer>=MAX_PLAYERS||!(netPeerPlayerMask[peer]&(1u<<i)))return true;}
    else if(transport->role!=NET_ROLE_CLIENT||net_player_is_local(i))return true;
    ffloss.motionSequence[i]=sequence;ffloss.offset[i]=offset;ffloss.yaw[i]=yaw;ffloss.speed[i]=speed;ffloss.travel[i]=travel;
    if(transport->role==NET_ROLE_HOST)ffloss_send_motion(i);
    return true;
}
static void ffloss_move(int i,Vector2 input,float dt){
    if(!ffloss_movable()||!isfinite(dt)||dt<=0)return;
    float remaining=(float)fmin(dt,3.2-ffloss.elapsed);
    if(Vector2Length(input)>1)input=Vector2Normalize(input);
    Vector2 direction={input.x*.936329f-input.y*.351123f,input.x*.351123f+input.y*.936329f};
    // Integrate the final slowing squish in small steps, even after a long frame.
    float time=0;Vector2 previous=ffloss.offset[i];
    while(time<remaining){
        float step=fminf(1.f/120,remaining-time);
        float speed=2*(1-ffloss_ramp(ffloss.elapsed+time+step*.5,2,3.2));
        Vector2 next=Vector2Add(ffloss.offset[i],Vector2Scale(direction,speed*step));
        if(Vector2Length(next)>1)next=Vector2Normalize(next);
        ffloss.travel[i]+=Vector2Distance(next,ffloss.offset[i]);ffloss.offset[i]=next;time+=step;
    }
    float oldSpeed=ffloss.speed[i];ffloss.speed[i]=Vector2Distance(previous,ffloss.offset[i])/remaining;
    if(ffloss.speed[i]>.001f)ffloss.yaw[i]=atan2f(-direction.x,-direction.y)*RAD2DEG;
    if(ffloss.elapsed+dt>=3.2)ffloss.speed[i]=0;
    if(Vector2Distance(previous,ffloss.offset[i])>.00001f||oldSpeed!=ffloss.speed[i]){++ffloss.motionSequence[i];ffloss_send_motion(i);}
}
static void ffloss_input(float dt){
    for(int i=0;i<ffloss.humans;i++){
        if(netTransport.role!=NET_ROLE_OFFLINE&&!net_player_is_local(i))continue;
        int seat=ct_seat(i);if(seat>=0&&seat<4)ffloss_move(i,ct_move_axes(seat),dt);
    }
}
static void ffloss_rat(CharacterPose p){character_draw(p,false);character_draw_idle_arms(p);character_draw_visor(p);}
static bool ffloss_images(void){
    if(!character_renderer_init())return false;
    ffloss.shader=LoadShader(NULL,"shaders/firefight_erase.frag");
    if(!ffloss.shader.id||ffloss.shader.id==rlGetShaderIdDefault())return false;
    ffloss.progressLoc=GetShaderLocation(ffloss.shader,"progress");
    ffloss.fadeLoc=GetShaderLocation(ffloss.shader,"fade");
    ffloss.seedLoc=GetShaderLocation(ffloss.shader,"seed");
    if(ffloss.progressLoc<0||ffloss.fadeLoc<0||ffloss.seedLoc<0)return false;
    unsigned output=rlGetActiveFramebuffer();
    Camera3D top={{0,6,.55f},{0,0,.55f},{0,0,-1},3.4f,CAMERA_ORTHOGRAPHIC};
    for(int i=0;i<ffloss.humans;i++){
        ffloss.ratImages[i]=LoadRenderTexture(512,512);
        if(!ffloss.ratImages[i].id){rlEnableFramebuffer(output);rlViewport(0,0,GetRenderWidth(),GetRenderHeight());return false;}
        SetTextureFilter(ffloss.ratImages[i].texture,TEXTURE_FILTER_BILINEAR);
        BeginTextureMode(ffloss.ratImages[i]);ClearBackground(BLANK);BeginMode3D(top);
        ffloss_rat(ffloss_pose(i,(Vector3){0,1,0},1));
        EndMode3D();EndTextureMode();
    }
    rlEnableFramebuffer(output);rlViewport(0,0,GetRenderWidth(),GetRenderHeight());return true;
}
static void ffloss_start(void){
    ffloss.humans=clampi(firefightHumans,1,4);ffloss.wave=firefightWave;
    ffloss.score=firefightScore;ffloss.kills=firefightKillsTotal;
    for(int i=0;i<ffloss.humans;i++){
        ffloss.colors[i]=player_palette_color(i);ffloss.playerKills[i]=players[i].kills;
        ffloss.physicsKills[i]=players[i].debrisKills;ffloss.revives[i]=reviveCount[i];
        if(deathNotices[i].until>0)snprintf(ffloss.deaths[i],sizeof(ffloss.deaths[i]),"%s",combat_ui_death_text(i));
    }
    if(IsAudioDeviceReady()){
        short samples[441];
        for(int j=0;j<441;j++)samples[j]=(short)(1800*sinf(j*1.7f)*expf(-j/55.f));
        ffloss.tick=LoadSoundFromWave((Wave){441,22050,16,1,samples});
    }
    ffloss.phase=FFLOSS_MOVIE;
    if(!ffloss_images()){ffloss_release();ffloss.phase=FFLOSS_RESULTS;}
}
static Vector3 ffloss_spot(int i){
    Vector3 base=ffloss.humans<=2?(Vector3){(i-(ffloss.humans-1)*.5f)*2.5f,1,0}:
        (Vector3){(i%2-.5f)*2.9f,1,(i/2-.5f)*2.6f};
    return Vector3Add(base,(Vector3){ffloss.offset[i].x,0,ffloss.offset[i].y});
}
static void ffloss_image(int i,Vector3 spot,float alpha){
    float progress=ffloss_ramp(ffloss.elapsed,4.8,8.6),fade=ffloss_ramp(ffloss.elapsed,8.6,9.6),seed=23.0f+i*17;
    if(fade>=1)return;
    SetShaderValue(ffloss.shader,ffloss.progressLoc,&progress,SHADER_UNIFORM_FLOAT);
    SetShaderValue(ffloss.shader,ffloss.fadeLoc,&fade,SHADER_UNIFORM_FLOAT);
    SetShaderValue(ffloss.shader,ffloss.seedLoc,&seed,SHADER_UNIFORM_FLOAT);
    BeginShaderMode(ffloss.shader);rlSetTexture(ffloss.ratImages[i].texture.id);
    rlBegin(RL_QUADS);rlColor4ub(255,255,255,(unsigned char)(255*alpha));rlNormal3f(0,1,0);
    float x=spot.x,z=spot.z+.55f,y=.06f;
    rlTexCoord2f(0,1);rlVertex3f(x-1.7f,y,z-1.7f);
    rlTexCoord2f(0,0);rlVertex3f(x-1.7f,y,z+1.7f);
    rlTexCoord2f(1,0);rlVertex3f(x+1.7f,y,z+1.7f);
    rlTexCoord2f(1,1);rlVertex3f(x+1.7f,y,z-1.7f);
    rlEnd();rlSetTexture(0);EndShaderMode();
}
static void ffloss_console(void){
    int w=GetScreenWidth(),h=GetScreenHeight();float s=fminf(w/1280.f,h/720.f);
    int x=(int)(30*s),y=(int)(24*s),width=w-2*x,height=(int)(213*s),fs=(int)(19*s);if(fs<10)fs=10;
    float open=ffloss_ramp(ffloss.elapsed,0,.6);
    DrawRectangle(x,y,width,(int)(height*open),(Color){6,12,17,235});
    if(open<1)return;
    DrawRectangle(x,y,width,3,(Color){215,76,65,255});
    DrawText("FOUNDRY RECOVERY CONSOLE  /  SQUAD TERMINATED",x+(int)(14*s),y+(int)(14*s),fs,(Color){227,112,97,255});
    char command[256],targets[80]="",batch[256];
    for(int i=0;i<ffloss.humans;i++){char device[20];snprintf(device,sizeof(device),"%s/dev/rat%d",i?",":"",i+1);strcat(targets,device);}
    snprintf(command,sizeof(command),"$ flatten --targets=%s",targets);
    const char *options="  --axis=y --project=ground --preserve=identity";
    int chars=(int)(ffloss_ramp(ffloss.elapsed,.6,2)*(strlen(command)+strlen(options)));
    DrawText(TextSubtext(command,0,clampi(chars,0,(int)strlen(command))),x+(int)(14*s),y+(int)(42*s),fs,RAYWHITE);
    DrawText(TextSubtext(options,0,clampi(chars-(int)strlen(command),0,(int)strlen(options))),x+(int)(14*s),y+(int)(67*s),fs,RAYWHITE);
    snprintf(batch,sizeof(batch),"$ for rat in /dev/rat{1..%d}; do",ffloss.humans);
    const char *write="    dd if=/dev/zero of=\"$rat\" bs=64K status=progress &";
    const char *wait="  done; wait  # parallel zero-fill";
    int typed=(int)(ffloss_ramp(ffloss.elapsed,3.2,4.8)*(strlen(batch)+strlen(write)+strlen(wait)));
    DrawText(TextSubtext(batch,0,clampi(typed,0,(int)strlen(batch))),x+(int)(14*s),y+(int)(98*s),fs,(Color){126,211,195,255});
    DrawText(TextSubtext(write,0,clampi(typed-(int)strlen(batch),0,(int)strlen(write))),x+(int)(14*s),y+(int)(123*s),fs,(Color){126,211,195,255});
    DrawText(TextSubtext(wait,0,clampi(typed-(int)strlen(batch)-(int)strlen(write),0,(int)strlen(wait))),x+(int)(14*s),y+(int)(148*s),fs,(Color){126,211,195,255});
    float progress=ffloss_ramp(ffloss.elapsed,4.8,8.6);
    const char *status=ffloss.elapsed>=9.6?"NO BACKUP FOUND":ffloss.elapsed>=4.8?TextFormat("ZERO-FILL  %03d%%  |  %d devices",(int)(100*progress),ffloss.humans):"_";
    DrawText(status,x+(int)(14*s),y+(int)(178*s),fs,ffloss.elapsed>=9.6?ORANGE:GRAY);
    int total=chars+typed;
    if(total/6!=ffloss.lastTyped/6 && sfxEnabled && IsSoundValid(ffloss.tick))PlaySound(ffloss.tick);
    ffloss.lastTyped=total;
}
static void ffloss_draw(void){
    int w=GetScreenWidth(),h=GetScreenHeight();
    Camera3D camera={{3.6f,6.8f,-8.4f},{0,1.1f,.6f},{0,1,0},46,CAMERA_PERSPECTIVE};
    ClearBackground((Color){26,36,48,255});
    float oldAspect=periodicAspect,oldTime=nightSkyTime;bool periodic=worldPeriodic;
    periodicAspect=(float)w/h;nightSkyTime=(float)ffloss.elapsed;worldPeriodic=true;periodic_skyline(camera);
    periodicAspect=oldAspect;nightSkyTime=oldTime;worldPeriodic=periodic;
    BeginMode3D(camera);
    DrawPlane((Vector3){0,-.015f,0},(Vector2){60,60},(Color){125,139,145,255});
    for(int x=-8;x<=8;x++)DrawLine3D((Vector3){x,0,-7},(Vector3){x,0,10},(Color){100,116,126,255});
    for(int z=-7;z<=10;z++)DrawLine3D((Vector3){-8,0,z},(Vector3){8,0,z},(Color){100,116,126,255});
    for(int side=-1;side<=1;side+=2)for(int n=0;n<5;n++){
        Vector3 p={side*(6+n*.6f),1.5f+n*.3f,2+n*2};
        DrawCubeV(p,(Vector3){1.6f,p.y*2,1.4f},(Color){53,70,83,255});
        DrawCubeV((Vector3){p.x,p.y*2-.3f,p.z-.71f},(Vector3){1.2f,.06f,.02f},(Color){61,172,185,255});
    }
    float flatten=ffloss_ramp(ffloss.elapsed,2,3.2);flatten=flatten*flatten*(3-2*flatten);
    for(int i=0;i<ffloss.humans;i++){
        Vector3 spot=ffloss_spot(i);
        if(ffloss.elapsed<3.2){
            DrawCylinder((Vector3){spot.x,.007f,spot.z},.43f,.43f,.003f,24,Fade((Color){56,65,72,255},1-flatten));
            ffloss_rat(ffloss_pose(i,spot,flatten));
        }
        if(ffloss.elapsed>=3.08)ffloss_image(i,spot,ffloss_ramp(ffloss.elapsed,3.08,3.2));
    }
    EndMode3D();ffloss_console();
}
static void ffloss_leave(void){
    ffloss_reset();
    if(netTransport.role!=NET_ROLE_OFFLINE){net_transport_shutdown(&netTransport);netRequestedRole=NET_ROLE_OFFLINE;netLobbyStarted=false;}
    gameState=GAME_STATE_MENU;couchLobby=couchAdvanced=false;
}
static void ffloss_results(void){
    int w=GetScreenWidth(),h=GetScreenHeight();float s=fminf(w/1280.f,h/720.f);int fs=(int)(24*s);if(fs<13)fs=13;
    ClearBackground((Color){15,18,26,255});DrawRectangle(0,0,w,8,(Color){235,75,65,255});
    DrawText("FIREFIGHT DEFEAT",(int)(40*s),(int)(35*s),(int)(44*s),(Color){235,75,65,255});
    DrawText("TEAM WIPED - No teammates or reserves remaining.",(int)(40*s),(int)(102*s),fs,RAYWHITE);
    DrawText(TextFormat("Wave %d  |  Score %d  |  Enemies defeated %d",ffloss.wave,ffloss.score,ffloss.kills),(int)(40*s),(int)(148*s),fs,GOLD);
    for(int i=0;i<ffloss.humans;i++){
        int y=(int)((210+i*65)*s);
        DrawText(TextFormat("P%d   %d kills   %d physics kills   %d revives",i+1,ffloss.playerKills[i],ffloss.physicsKills[i],ffloss.revives[i]),(int)(40*s),y,fs,ffloss.colors[i]);
        if(ffloss.deaths[i][0])DrawText(TextFormat("Last hit: %s",ffloss.deaths[i]),(int)(40*s),y+(int)(27*s),fs-2,LIGHTGRAY);
    }
    const char *labels[]={netTransport.role==NET_ROLE_CLIENT?"Waiting for host to retry":"Retry Firefight","Main menu"};
    for(int i=0;i<2;i++)DrawText(TextFormat("%s %s",i==ffloss.selection?">":" ",labels[i]),(int)(40*s),h-(int)((115-i*38)*s),fs,i==ffloss.selection?GOLD:RAYWHITE);
    DrawText(couch_menu_device()>=0?"D-pad: select    A: confirm    B: menu":"Up/down: select    Enter / R: retry    Escape / M: menu",(int)(40*s),h-(int)(30*s),fs-3,LIGHTGRAY);
}
static bool ffloss_frame(float dt){
    if(ffloss.generation!=fpGeneration)ffloss_reset();
    if(!ffloss_eligible()){if(ffloss.phase!=FFLOSS_NONE)ffloss_reset();return false;}
    if(netTransport.role==NET_ROLE_CLIENT&&!netTransport.connected){ffloss_leave();return false;}
    if(ffloss.phase==FFLOSS_NONE)ffloss_start();
    if(ffloss.phase==FFLOSS_MOVIE){
        ffloss_input(dt);
        if(isfinite(dt)&&dt>0)ffloss.elapsed=fmin(10,ffloss.elapsed+dt);
        BeginDrawing();ffloss_draw();EndDrawing();
        if(ffloss.elapsed>=10){ffloss_release();ffloss.phase=FFLOSS_RESULTS;}
        return true;
    }
    couchNavDelay-=clampf(dt,0,.25f);ffloss.selection=(ffloss.selection+couch_axis(false)+2)%2;
    bool back=couch_back()||IsKeyPressed(KEY_M),confirm=couch_confirm(),retry=IsKeyPressed(KEY_R);
    BeginDrawing();ffloss_results();EndDrawing();
    if(back||(confirm&&ffloss.selection==1)){ffloss_leave();return true;}
    if((retry||(confirm&&ffloss.selection==0))&&netTransport.role!=NET_ROLE_CLIENT){
        if(netTransport.role==NET_ROLE_HOST){ResetGame();gameState=GAME_STATE_PLAYING;fp_network_reset();}
        else couch_launch();
    }
    return true;
}
