static Shader spillwayWaterShader;
static int spillwayWaterTime;

static void spillway_water_shutdown(void)
{
    if(spillwayWaterShader.id) UnloadShader(spillwayWaterShader);
    spillwayWaterShader=(Shader){0};
}

static void spillway_vertex(float x,float y,float z,float u,float v)
{
    rlTexCoord2f(u,v);
    rlVertex3f(x,y,z);
}

static void draw_spillway_water(void)
{
    if(!spillwayWaterShader.id) {
        spillwayWaterShader=LoadShader(NULL,"shaders/spillway_water.frag");
        spillwayWaterTime=GetShaderLocation(spillwayWaterShader,"waterTime");
    }
    float time=(float)fmod(GetTime(),3600.0);
    SetShaderValue(spillwayWaterShader,spillwayWaterTime,&time,SHADER_UNIFORM_FLOAT);
    BeginShaderMode(spillwayWaterShader);
    rlDisableBackfaceCulling();
    rlBegin(RL_QUADS);
    rlColor4ub(44,106,123,255);
    const float downstream=-120,upstream=55;
    spillway_vertex(-12,2.5f,downstream,-12,downstream);
    spillway_vertex(-12,2.5f,upstream,-12,upstream);
    spillway_vertex(12,2.5f,upstream,12,upstream);
    spillway_vertex(12,2.5f,downstream,12,downstream);

    for(int chute=-1;chute<=1;chute++) {
        float x=9.0f*chute,halfWidth=chute==0?2.65f:2.1f;
        // A short headrace rolls over the lip, accelerating into a vertical sheet.
        const Vector2 profile[]={{7.03f,25.3f},{7.03f,24.0f},{6.87f,23.55f},
                                  {6.38f,23.19f},{5.35f,22.93f},{2.48f,22.63f}};
        rlColor4ub(168,211,216,255);
        float distance=0;
        for(int k=1;k<(int)(sizeof(profile)/sizeof(profile[0]));k++) {
            Vector2 a=profile[k-1],b=profile[k];
            float next=distance+hypotf(b.x-a.x,b.y-a.y);
            spillway_vertex(x-halfWidth,a.x,a.y,-1,distance);
            spillway_vertex(x+halfWidth,a.x,a.y,1,distance);
            spillway_vertex(x+halfWidth,b.x,b.y,1,next);
            spillway_vertex(x-halfWidth,b.x,b.y,-1,next);
            distance=next;
        }
        rlColor4ub(230,242,244,255);
        spillway_vertex(x-halfWidth-1,2.51f,21.8f,-1,0);
        spillway_vertex(x+halfWidth+1,2.51f,21.8f,1,0);
        spillway_vertex(x+halfWidth+1,4.3f,22.1f,1,1);
        spillway_vertex(x-halfWidth-1,4.3f,22.1f,-1,1);
    }
    rlEnd();
    rlDrawRenderBatchActive();
    rlEnableBackfaceCulling();
    EndShaderMode();
}
