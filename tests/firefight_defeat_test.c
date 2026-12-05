#define FIREFIGHT_TESTING
#include "raylib.h"
static int pressed,pad=-1,padPressed;
static bool heldKeys[512];
static float moveAxis;
static bool key_down(int k){return k>=0&&k<512&&heldKeys[k];}
static bool key_press(int k){return k==pressed&&k!=0;}
static bool pad_available(int p){return p==pad&&pad>=0;}
static bool pad_press(int p,int b){return pad_available(p)&&b==padPressed&&b!=0;}
static float pad_axis(int p,int a){return p==pad&&a==GAMEPAD_AXIS_LEFT_Y?moveAxis:0;}
#define IsKeyDown key_down
#define IsWindowFocused() true
#define IsKeyPressed key_press
#define IsGamepadAvailable pad_available
#define IsGamepadButtonPressed pad_press
#define GetGamepadAxisMovement pad_axis
#define main fps_application_main
#include "../fps_ray.c"
#undef main
bool ffTestReviveHeld[4];
static void defeat(int humans){
    ffloss_reset();gameMode=GAME_MODE_FIREFIGHT;gameState=GAME_STATE_GAMEOVER;
    firefightWaveState=FIREFIGHT_STATE_DEFEAT;firefightHumans=humans;
    firefightWave=7;firefightScore=1234;firefightKillsTotal=42;
    firefightPractice=enemyLab=false;
    for(int i=0;i<4;i++){players[i].kills=10+i;players[i].debrisKills=i;reviveCount[i]=2*i;}
}
static void frame(float dt){assert(ffloss_frame(dt));pressed=padPressed=0;}
static void capture(RenderTexture2D target,const char *path,double t){
    ffloss.elapsed=t;BeginTextureMode(target);ffloss_draw();EndTextureMode();
    Image im=LoadImageFromTexture(target.texture);ImageFlipVertical(&im);assert(ExportImage(im,path));UnloadImage(im);
}
int main(void){
    SetLoggingEnabled(false);SetTraceLogLevel(LOG_WARNING);SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(1280,720,"Firefight defeat regression");SetExitKey(KEY_NULL);
    character_renderer_init();weapon_renderer_init();
    clear_all_chunks();clear_world_voxels();add_static_box_at_grid(0,1,0,1,0,1,GRAY);init_static_hash();rebuild_voxel_hash();
    int count=voxel_count;Voxel before=voxels[0];
    defeat(2);frame(0);playerInput[0]=INPUT_TYPE_KEYBOARD;playerInput[1]=INPUT_TYPE_GAMEPAD;
    localSeats[1].device=0;pad=0;ct_frame(0);ct_frame(0);
    Vector3 playerBefore=players[0].pos;
    heldKeys[KEY_W]=heldKeys[KEY_LEFT_CONTROL]=true;moveAxis=-.7f;ct_frame(.25f);
    assert(ct_down(0,CT_FORWARD)&&!ct_down(0,CT_FIRE));frame(.25f);
    assert(Vector2Length(ffloss.offset[0])>.4f&&Vector2Length(ffloss.offset[1])>.2f);
    assert(Vector3Distance(players[0].pos,playerBefore)==0);
    heldKeys[KEY_W]=heldKeys[KEY_LEFT_CONTROL]=false;moveAxis=0;pad=-1;ct_frame(0);
    ffloss.elapsed=3.1;ffloss_move(0,(Vector2){1,1},1);assert(Vector2Length(ffloss.offset[0])<=1.0001f);
    ffloss.elapsed=3.2;Vector2 stopped=ffloss.offset[0];ffloss_move(0,(Vector2){-1,0},1);
    assert(Vector2Distance(stopped,ffloss.offset[0])==0);
    frame(.1f);assert(Vector2Distance(stopped,ffloss.offset[0])==0);
    for(int n=1;n<=4;n++){
        defeat(n);frame(0);assert(ffloss.phase==FFLOSS_MOVIE&&ffloss.humans==n);
        for(int i=0;i<n;i++)assert(ffloss.ratImages[i].id);
        players[0].kills=999;assert(ffloss.playerKills[0]==10);
        pressed=KEY_R;frame(.5f);assert(ffloss.phase==FFLOSS_MOVIE);
        for(int j=0;j<18;j++)frame(.5f);
        assert(ffloss.phase==FFLOSS_MOVIE&&ffloss.elapsed==9.5);
        frame(.5f);assert(ffloss.phase==FFLOSS_RESULTS&&ffloss.elapsed==10);
        for(int i=0;i<4;i++)assert(!ffloss.ratImages[i].id);assert(!ffloss.shader.id);
        frame(.2f);assert(ffloss.elapsed==10);
        assert(voxel_count==count&&memcmp(&before,&voxels[0],sizeof(before))==0);
    }
    defeat(4);frame(0);for(int i=0;i<601;i++)frame(1.f/60);assert(ffloss.phase==FFLOSS_RESULTS);
    netTransport.role=NET_ROLE_CLIENT;netTransport.connected=true;
    pressed=KEY_R;frame(.01f);assert(gameState==GAME_STATE_GAMEOVER);
    pad=0;padPressed=GAMEPAD_BUTTON_RIGHT_FACE_DOWN;frame(.01f);assert(gameState==GAME_STATE_GAMEOVER);
    ++fpGeneration;gameState=GAME_STATE_PLAYING;assert(!ffloss_frame(.01f));assert(ffloss.phase==FFLOSS_NONE);
    defeat(2);frame(.01f);netTransport.connected=false;assert(!ffloss_frame(.01f));assert(gameState==GAME_STATE_MENU&&!ffloss.ratImages[0].id);
    netTransport.role=NET_ROLE_OFFLINE;pad=-1;couchMenuDevice=-1;
    defeat(1);firefightWaveState=FIREFIGHT_STATE_RESTART;assert(!ffloss_frame(.1f));
    firefightWaveState=FIREFIGHT_STATE_DEFEAT;firefightPractice=true;assert(!ffloss_frame(.1f));
    firefightPractice=false;enemyLab=true;assert(!ffloss_frame(.1f));enemyLab=false;
    gameState=GAME_STATE_PLAYING;assert(!ffloss_frame(.1f));
    defeat(1);assert(ChangeDirectory(".build"));frame(0);assert(ChangeDirectory(".."));
    assert(ffloss.phase==FFLOSS_RESULTS&&!ffloss.ratImages[0].id&&!ffloss.shader.id);
    pressed=KEY_DOWN;frame(0);assert(ffloss.selection==1);
    pressed=KEY_ENTER;frame(0);assert(gameState==GAME_STATE_MENU&&ffloss.phase==FFLOSS_NONE);
    defeat(1);frame(10);pad=0;padPressed=GAMEPAD_BUTTON_LEFT_FACE_DOWN;frame(0);assert(ffloss.selection==1);
    padPressed=GAMEPAD_BUTTON_RIGHT_FACE_DOWN;frame(0);assert(gameState==GAME_STATE_MENU&&ffloss.phase==FFLOSS_NONE);
    pad=-1;couchMenuDevice=-1;
    defeat(4);frame(0);
    if(getenv("FFLOSS_CAPTURE")){
        MakeDirectory("artifacts/firefight-defeat");RenderTexture2D target=LoadRenderTexture(1280,720);
        const char *names[]={"standing","flattening","flat","erasing","zeros","empty"};
        double times[]={1.9,2.65,3.2,6.7,8.6,9.85};
        for(int i=0;i<6;i++)capture(target,TextFormat("artifacts/firefight-defeat/%s.png",names[i]),times[i]);
        ffloss.elapsed=0;
        for(int i=0;i<200;i++){
            for(int rat=0;rat<4;rat++)ffloss_move(rat,(Vector2){sinf(i*.13f+rat*1.7f),cosf(i*.13f+rat*1.7f)},.05f);
            capture(target,TextFormat("artifacts/firefight-defeat/frame-%03d.png",i),i*.05);
        }
        ffloss.elapsed=9.9;BeginTextureMode(target);ffloss_draw();EndTextureMode();
        Image empty=LoadImageFromTexture(target.texture);
        int humans=ffloss.humans;ffloss.humans=0;
        BeginTextureMode(target);ffloss_draw();EndTextureMode();
        Image reference=LoadImageFromTexture(target.texture);ffloss.humans=humans;
        ImageFlipVertical(&empty);ImageFlipVertical(&reference);
        for(int y=250;y<720;y++)for(int x=0;x<1280;x++)
            assert(ColorToInt(GetImageColor(empty,x,y))==ColorToInt(GetImageColor(reference,x,y)));
        UnloadImage(empty);UnloadImage(reference);
        UnloadRenderTexture(target);
        SetWindowSize(640,360);target=LoadRenderTexture(640,360);
        capture(target,"artifacts/firefight-defeat/small.png",6.7);UnloadRenderTexture(target);
    }
    defeat(1);frame(10);multiplayerActivePlayers=1;pressed=KEY_R;frame(0);
    assert(gameState==GAME_STATE_PLAYING&&ffloss.phase==FFLOSS_NONE);
    defeat(1);frame(10);pad=0;padPressed=GAMEPAD_BUTTON_RIGHT_FACE_DOWN;frame(0);
    assert(gameState==GAME_STATE_PLAYING&&ffloss.phase==FFLOSS_NONE);
    ffloss_reset();clear_world_voxels();clear_all_chunks();character_renderer_shutdown();weapon_renderer_shutdown();shutdown_world_visuals();CloseWindow();
    puts("Defeat passed: 1-4 rats, real-time duration, frozen world and stats, no skip, cleanup, client authority, disconnect, restart, checkpoint/lab/practice exclusions, shader fallback, keyboard/controller menu and retry.");
    return 0;
}
