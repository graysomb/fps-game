static Model swarmerPuddle;
static Shader swarmerShader;
static int swarmerMotionLoc;

static void swarmer_renderer_init(void) {
    if (swarmerPuddle.meshCount) return;
    Mesh plane={.vertexCount=6,.triangleCount=2};
    const Vector3 vertices[]={
        {-.29f,0,-.42f},{-.29f,0,.54f},{.29f,0,.54f},
        {-.29f,0,-.42f},{.29f,0,.54f},{.29f,0,-.42f}
    };
    plane.vertices=MemAlloc(sizeof(vertices));
    memcpy(plane.vertices,vertices,sizeof(vertices));
    UploadMesh(&plane,false);
    swarmerPuddle=LoadModelFromMesh(plane);

    Shader shader=LoadShader("shaders/swarmer.vert","shaders/swarmer.frag");
    if (!shader.id || shader.id==rlGetShaderIdDefault()) return;
    swarmerShader=shader;
    swarmerMotionLoc=GetShaderLocation(shader,"motion");
    swarmerPuddle.materials[0].shader=shader;
}

static void swarmer_renderer_shutdown(void) {
    if (!swarmerPuddle.meshCount) return;
    UnloadModel(swarmerPuddle);
    if (swarmerShader.id) UnloadShader(swarmerShader);
    swarmerPuddle=(Model){0};
    swarmerShader=(Shader){0};
}

static void swarmer_draw_puddle(Vector3 origin, float ground, float yaw, float scale, float time, float crawl) {
    swarmer_renderer_init();
    if (!swarmerShader.id) return;
    Vector2 motion={time,crawl};
    SetShaderValue(swarmerShader,swarmerMotionLoc,&motion,SHADER_UNIFORM_VEC2);
    DrawModelEx(swarmerPuddle,(Vector3){origin.x,ground+.003f,origin.z},(Vector3){0,1,0},yaw,
                (Vector3){scale,scale,scale},WHITE);
}
