// The horizon is outside the playable gorge and shared by all split-screen views.
static Texture2D spillwayHorizon;
static bool spillwayHorizonLoaded;
static Shader spillwaySkyShader;

static void draw_spillway_scenery(void)
{
    if (!spillwayHorizonLoaded) {
        spillwayHorizon = LoadTexture("assets/spillway/horizon.jpg");
        spillwaySkyShader = LoadShader(NULL,"shaders/spillway_sky.frag");
        if (spillwayHorizon.id) {
            SetTextureFilter(spillwayHorizon, TEXTURE_FILTER_BILINEAR);
            SetTextureWrap(spillwayHorizon, TEXTURE_WRAP_CLAMP);
        }
        spillwayHorizonLoaded = true;
    }

    DrawPlane((Vector3){0,-82.0f,0}, (Vector2){770,770}, (Color){61,72,74,255});
    if (!spillwayHorizon.id) return;
    const int segments = 64;
    const float radius = 375.0f, bottom = -90.0f, top = 300.0f;
    BeginShaderMode(spillwaySkyShader);
    rlSetTexture(spillwayHorizon.id);
    rlBegin(RL_QUADS);
    rlColor4ub(255,255,255,255);
    for (int i = 0; i < segments; ++i) {
        float a = 2*PI*i/segments, b = 2*PI*(i+1)/segments;
        float u = 1.0f - fabsf(2.0f*i/segments - 1.0f);
        float v = 1.0f - fabsf(2.0f*(i+1)/segments - 1.0f);
        float x = radius*cosf(a), z = radius*sinf(a);
        float nx = radius*cosf(b), nz = radius*sinf(b);
        rlTexCoord2f(u,1); rlVertex3f(x,bottom,z);
        rlTexCoord2f(v,1); rlVertex3f(nx,bottom,nz);
        rlTexCoord2f(v,0); rlVertex3f(nx,top,nz);
        rlTexCoord2f(u,0); rlVertex3f(x,top,z);

        rlTexCoord2f(u,0); rlVertex3f(x,top,z);
        rlTexCoord2f(v,0); rlVertex3f(nx,top,nz);
        rlTexCoord2f(u,0); rlVertex3f(0,550,0);
        rlTexCoord2f(v,0); rlVertex3f(0,550,0);
    }
    rlEnd();
    rlSetTexture(0);
    EndShaderMode();
}

static void shutdown_spillway_scenery(void)
{
    if (spillwaySkyShader.id) UnloadShader(spillwaySkyShader);
    spillwaySkyShader = (Shader){0};
    if (spillwayHorizon.id) UnloadTexture(spillwayHorizon);
    spillwayHorizon = (Texture2D){0};
    spillwayHorizonLoaded = false;
}
