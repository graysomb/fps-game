static RenderTexture2D clarityShowcase;
static Model clarityShowcaseCube;
static Shader clarityShowcaseShader;
static bool clarityShowcaseReady;
static void clarity_menu_cube(Vector3 pos,float x,float y,float z,Color color) {
    DrawModelEx(clarityShowcaseCube,pos,(Vector3){0,1,0},0,(Vector3){x,y,z},color);
    DrawCubeWires(pos,x,y,z,(Color){(unsigned char)(color.r*.45f),(unsigned char)(color.g*.45f),(unsigned char)(color.b*.45f),color.a});
}
static int clarityShowcaseEntry;
static float clarityShowcaseTimer;
static void clarity_menu_shutdown(void) {
    feedback_shutdown();
    swarmer_renderer_shutdown();
    rifleman_renderer_shutdown();
    if(clarityShowcaseReady) {
        UnloadModel(clarityShowcaseCube);
        if(clarityShowcaseShader.id && clarityShowcaseShader.id!=rlGetShaderIdDefault())UnloadShader(clarityShowcaseShader);
        clarityShowcaseReady=false;
    }
    if(clarityShowcase.id){UnloadRenderTexture(clarityShowcase);clarityShowcase=(RenderTexture2D){0};}
}
static void clarity_menu_render(int type,float yaw,float now) {
    if(!clarityShowcase.id)clarityShowcase=LoadRenderTexture(720,720);
    if(!clarityShowcaseReady){
        clarityShowcaseCube=LoadModelFromMesh(GenMeshCube(1,1,1));
        weapon_renderer_init();
        clarityShowcaseShader=LoadShader("shaders/menu_preview.vert","shaders/menu_preview.frag");
        if(clarityShowcaseShader.id && clarityShowcaseShader.id!=rlGetShaderIdDefault())
            clarityShowcaseCube.materials[0].shader=clarityShowcaseShader;
        clarityShowcaseReady=true;
    }
    BeginTextureMode(clarityShowcase);ClearBackground((Color){12,23,32,255});
    Camera3D cam={{2.21f,1.62f,-2.63f},{0,.79f,0},{0,1,0},37,CAMERA_PERSPECTIVE};
    if(type<0) cam=(Camera3D){{3,2,3},{0,.7f,0},{0,1,0},38,CAMERA_PERSPECTIVE};
    if(type==ENEMY_TYPE_SWARMER) cam=(Camera3D){{2.8f,1.34f,-2.45f},{0,.5f,0},{0,1,0},37,CAMERA_PERSPECTIVE};
    if(type==ENEMY_TYPE_GOLIATH || type==ENEMY_TYPE_SHIELDBEARER)
        cam=(Camera3D){{3.6f,2.6f,-4.1f},{0,1,0},{0,1,0},36,CAMERA_PERSPECTIVE};
    if(type==ENEMY_TYPE_FOUNDRY) cam=(Camera3D){{4.5f,3.3f,-4.9f},{0,1.2f,0},{0,1,0},43,CAMERA_PERSPECTIVE};
    if(type==ENEMY_TYPE_LOBBER || type==ENEMY_TYPE_ANCHOR)
        cam=(Camera3D){{2.8f,2.1f,-3.2f},{0,1.15f,0},{0,1,0},39,CAMERA_PERSPECTIVE};
    BeginMode3D(cam);
    DrawCylinder((Vector3){0,-.1f,0},1.5f,1.5f,.15f,24,DARKGRAY);
    DrawCircle3D((Vector3){0,.02f,0},1.4f,(Vector3){1,0,0},90,SKYBLUE);
    if(type<0) {
        CharacterPose pose=character_pose((Vector3){0,BASE_EYE_HEIGHT,0},yaw,0,0,true,false,SKYBLUE,now);
        character_draw(pose,false);
        character_draw_idle_arms(pose);
        character_draw_visor(pose);
    } else if(type==ENEMY_TYPE_SWARMER) {
        const float scale=3.3f;
        Vector3 origin={0,.05f+scale*SWARMER_SOLE_DEPTH,0};
        swarmer_draw_puddle(origin,.05f,yaw,scale,now,.4f);
        swarmer_robot_draw(origin,yaw,scale,BLANK,false);
    } else {
        Vector3 feet={0,.05f,0};
        Vector3 anchor=Vector3Add(feet,(Vector3){0,BASE_EYE_HEIGHT,0});
        const WeaponPose *held=NULL;
        WeaponPose gun;
        if(type==ENEMY_TYPE_STANDARD) {
            Vector3 up={0,1,0};
            Vector3 forward=Vector3RotateByAxisAngle((Vector3){0,0,-1},up,yaw*DEG2RAD);
            Vector3 right=Vector3CrossProduct(forward,up);
            gun=weapon_pose(WEAPON_STANDARD,anchor,forward,right,up,false,1,NULL,0);
            gun=rifleman_fit_weapon(gun,anchor,right);
            held=&gun;
        }
        enemy_robot_draw(type,0,feet,yaw,0,now,0,held,NULL,BLANK,type==ENEMY_TYPE_FOUNDRY,false);
        if(held) {
            WeaponVisual visual={0};
            weapon_draw(gun,&visual,cam.position,now,false,WEAPON_COLOR);
        }

        rlPushMatrix();
        rlRotatef(yaw,0,1,0);
        if(type==ENEMY_TYPE_GOLIATH) {
            // Show the pilot and the rear portion of its armor together.
            for(int n=0;n<GOLIATH_MAX_ATTACHED;n++) {
                Vector3 offset=goliathArmorOffsets[n];
                if(offset.z<=0) continue;
                clarity_menu_cube(v_add(anchor,offset),.48f,.48f,.48f,(Color){70,80,95,255});
            }
        }
        EnemyEquipment layout[ENEMY_EQUIPMENT_MAX];
        int equipmentCount=enemy_equipment_layout(type,layout);
        if(type==ENEMY_TYPE_SHIELDBEARER){rlDrawRenderBatchActive();rlDisableDepthMask();}
        for(int n=0;n<equipmentCount;n++)
            clarity_menu_cube(v_add(anchor,layout[n].offset),.48f,.48f,.48f,
                type==ENEMY_TYPE_SHIELDBEARER?Fade(SKYBLUE,.35f):type==ENEMY_TYPE_FOUNDRY && layout[n].group<4?ORANGE:enemy_color(type));
        if(type==ENEMY_TYPE_SHIELDBEARER){rlDrawRenderBatchActive();rlEnableDepthMask();}
        rlPopMatrix();
    }
    float scanHeight=type<0?1.4f:type==ENEMY_TYPE_SWARMER?1.15f:type==ENEMY_TYPE_STANDARD?1.5f:2.6f;
    DrawCircle3D((Vector3){0,.1f+scanHeight*(.5f+.5f*sinf(now)),0},1.25f,(Vector3){1,0,0},90,Fade(SKYBLUE,.45f));EndMode3D();EndTextureMode();
}
static void clarity_menu(void) {
    static const int roster[]={-1,ENEMY_TYPE_SWARMER,ENEMY_TYPE_STANDARD,ENEMY_TYPE_GOLIATH,ENEMY_TYPE_SHIELDBEARER,ENEMY_TYPE_SAPPER,ENEMY_TYPE_LOBBER,ENEMY_TYPE_BUILDER,ENEMY_TYPE_ANCHOR,ENEMY_TYPE_FOUNDRY};
    static const char *names[]={"RAT OPERATOR","SWARMER","RIFLEMAN","GOLIATH","SHIELDBEARER","SAPPER","LOBBER","CONSTRUCTOR","ANCHOR","WALKING FOUNDRY"};
    static const char *ability[]={"Build. Break. Survive.","Fast contact attacker.","Keeps pressure with gunfire.","Harvests material to rebuild armor.","Turns its shield toward threats.","Plants timed demolition charges.","Throws large tethered structures.","Builds cover and access ramps.","Heals and braces three nearby allies.","Heavy weapons and support legs."};
    static const char *counter[]={"Use cover and the environment.","Listen for skittering; keep moving.","Break sightlines; close the gap.","Melee or throw debris to strip armor; bullets bounce.","Melee shield sections or flank.","Shoot the charge or leave its radius.","Watch the marker and dodge.","Interrupt construction; harvest cover.","Break the external anchor.","Break two supports, then attack core."};
    if(!clarityShowcase.id)clarityShowcase=LoadRenderTexture(720,720);
    clarityShowcaseTimer+=GetFrameTime();int direction=couch_axis(true);
    if(direction || clarityShowcaseTimer>=10){clarityShowcaseEntry=(clarityShowcaseEntry+(direction?direction:1)+10)%10;clarityShowcaseTimer=0;}
    float yaw=fmodf((float)GetTime()*15,360);int type=roster[clarityShowcaseEntry];
    clarity_menu_render(type,yaw,(float)GetTime());
    int x=GetScreenWidth()/2+12,w=GetScreenWidth()-x-28,y=85,size=(int)fminf(w,GetScreenHeight()-230);
    DrawTexturePro(clarityShowcase.texture,(Rectangle){0,0,720,-720},(Rectangle){x+(w-size)/2,y,size,size},(Vector2){0},0,WHITE);
    DrawText(names[clarityShowcaseEntry],x,y+size+12,22,SKYBLUE);DrawText(ability[clarityShowcaseEntry],x,y+size+43,16,RAYWHITE);DrawText(counter[clarityShowcaseEntry],x,y+size+67,16,LIGHTGRAY);DrawText("Left / Right: browse scans",x,y+size+94,14,GRAY);
}
