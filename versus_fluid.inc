static struct {
    RenderTexture2D scene,front,ping,depth,thickness;
    Shader particles,blur,surface;
    Material material;
    int foamCount,liquidCount;
    bool ready;
} vsfluid;
static float vsfluid_foam(float density,float speed){
    float dense=clampf((density/PBF_REST_DENSITY-.35f)/.5f,0,1);
    float moving=clampf((speed-.7f)/3.3f,0,1);
    return fmaxf(1-dense,moving);
}
static void vsfluid_shutdown(void){
    RenderTexture2D *targets[]={&vsfluid.scene,&vsfluid.front,&vsfluid.ping,&vsfluid.depth,&vsfluid.thickness};
    for(int i=0;i<5;i++)if(targets[i]->id)UnloadRenderTexture(*targets[i]);
    Shader *shaders[]={&vsfluid.particles,&vsfluid.blur,&vsfluid.surface};
    for(int i=0;i<3;i++)if(shaders[i]->id&&shaders[i]->id!=rlGetShaderIdDefault())UnloadShader(*shaders[i]);
    if(vsfluid.material.maps)RL_FREE(vsfluid.material.maps);
    memset(&vsfluid,0,sizeof(vsfluid));
}
static RenderTexture2D vsfluid_target(int w,int h){
    RenderTexture2D t=world_render_target(w,h);
    rlUnloadTexture(t.texture.id);
    t.texture=(Texture2D){rlLoadTexture(NULL,w,h,PIXELFORMAT_UNCOMPRESSED_R32G32B32A32,1),w,h,1,PIXELFORMAT_UNCOMPRESSED_R32G32B32A32};
    rlFramebufferAttach(t.id,t.texture.id,RL_ATTACHMENT_COLOR_CHANNEL0,RL_ATTACHMENT_TEXTURE2D,0);
    SetTextureFilter(t.texture,TEXTURE_FILTER_POINT);
    return t;
}
static void vsfluid_init(int w,int h){
    if(vsfluid.scene.texture.width==w&&vsfluid.scene.texture.height==h)return;
    vsfluid_shutdown();
    vsfluid.scene=world_render_target(w,h);vsfluid.front=vsfluid_target(w,h);vsfluid.ping=vsfluid_target(w,h);
    vsfluid.depth=vsfluid_target(w,h);vsfluid.thickness=vsfluid_target(w,h);
    vsfluid.particles=LoadShader("shaders/champagne_depth.vert","shaders/champagne_depth.frag");
    vsfluid.blur=LoadShader(NULL,"shaders/champagne_blur.frag");vsfluid.surface=LoadShader(NULL,"shaders/champagne_surface.frag");
    vsfluid.particles.locs[SHADER_LOC_MATRIX_MODEL]=GetShaderLocationAttrib(vsfluid.particles,"instanceTransform");
    vsfluid.particles.locs[SHADER_LOC_MATRIX_VIEW]=GetShaderLocation(vsfluid.particles,"matView");
    vsfluid.particles.locs[SHADER_LOC_MATRIX_PROJECTION]=GetShaderLocation(vsfluid.particles,"matProjection");
    vsfluid.particles.locs[SHADER_LOC_MAP_DIFFUSE]=GetShaderLocation(vsfluid.particles,"sceneDepth");
    vsfluid.material=LoadMaterialDefault();vsfluid.material.shader=vsfluid.particles;
    vsfluid.material.maps[MATERIAL_MAP_DIFFUSE].texture=vsfluid.scene.depth;
    vsfluid.ready=vsfluid.particles.id!=rlGetShaderIdDefault()&&vsfluid.blur.id!=rlGetShaderIdDefault()&&vsfluid.surface.id!=rlGetShaderIdDefault();
    RenderTexture2D *targets[]={&vsfluid.scene,&vsfluid.front,&vsfluid.ping,&vsfluid.depth,&vsfluid.thickness};
    for(int i=0;i<5;i++)vsfluid.ready&=targets[i]->id&&targets[i]->texture.id&&rlFramebufferComplete(targets[i]->id);
}
static void vsfluid_draw(Camera3D camera,unsigned output,int w,int h){
    if(!vsfluid.ready){
        rlEnableFramebuffer(output);rlViewport(0,0,w,h);periodic_fullscreen(vsfluid.scene.texture,w,h);
        return;
    }
    int count=0;vsfluid.foamCount=vsfluid.liquidCount=0;
    if(ensure_fluid_instance_capacity(fluid_particle_count))for(int i=0;i<fluid_particle_count;i++){
        Particle *p=fluid_particles[i];if(!p->active||!v_isfinite(p->pos))continue;
        float foam=vsfluid_foam(p->pbf_density,v_length(p->vel));
        if(foam>.75f)vsfluid.foamCount++;if(foam<.25f)vsfluid.liquidCount++;
        float radius=p->radius*1.5f;
        Matrix m=MatrixScale(radius/.125f,radius/.125f,radius/.125f);
        m.m3=foam;m.m12=p->pos.x;m.m13=p->pos.y;m.m14=p->pos.z;fluidInstanceTransforms[count++]=m;
    }
    for(int pass=0;pass<2;pass++){
        BeginTextureMode(pass?vsfluid.thickness:vsfluid.front);ClearBackground(BLANK);BeginMode3D(camera);
        SetShaderValue(vsfluid.particles,GetShaderLocation(vsfluid.particles,"thicknessPass"),&pass,SHADER_UNIFORM_INT);
        Vector4 screen={w,h,RL_CULL_DISTANCE_NEAR,RL_CULL_DISTANCE_FAR};
        SetShaderValue(vsfluid.particles,GetShaderLocation(vsfluid.particles,"screen"),&screen,SHADER_UNIFORM_VEC4);
        SetShaderValueTexture(vsfluid.particles,GetShaderLocation(vsfluid.particles,"sceneDepth"),vsfluid.scene.depth);
        if(pass){rlDisableDepthTest();rlDisableDepthMask();BeginBlendMode(BLEND_ADDITIVE);}
        if(count)DrawMeshInstanced(sphereMesh,vsfluid.material,fluidInstanceTransforms,count);
        if(pass){EndBlendMode();rlEnableDepthMask();rlEnableDepthTest();}
        EndMode3D();EndTextureMode();
    }
    for(int pass=0;pass<2;pass++){
        Vector2 axis=pass?(Vector2){0,1.f/h}:(Vector2){1.f/w,0};
        BeginTextureMode(pass?vsfluid.depth:vsfluid.ping);ClearBackground(BLANK);BeginShaderMode(vsfluid.blur);
        SetShaderValue(vsfluid.blur,GetShaderLocation(vsfluid.blur,"axis"),&axis,SHADER_UNIFORM_VEC2);
        periodic_fullscreen(pass?vsfluid.ping.texture:vsfluid.front.texture,w,h);EndShaderMode();EndTextureMode();
    }
    rlEnableFramebuffer(output);rlViewport(0,0,w,h);
    BeginShaderMode(vsfluid.surface);
    SetShaderValueTexture(vsfluid.surface,GetShaderLocation(vsfluid.surface,"fluidDepth"),vsfluid.depth.texture);
    SetShaderValueTexture(vsfluid.surface,GetShaderLocation(vsfluid.surface,"fluidThickness"),vsfluid.thickness.texture);
    SetShaderValueTexture(vsfluid.surface,GetShaderLocation(vsfluid.surface,"sceneDepth"),vsfluid.scene.depth);
    Vector4 settings={(float)w/h,tanf(camera.fovy*DEG2RAD*.5f),RL_CULL_DISTANCE_NEAR,RL_CULL_DISTANCE_FAR};
    SetShaderValue(vsfluid.surface,GetShaderLocation(vsfluid.surface,"settings"),&settings,SHADER_UNIFORM_VEC4);
    periodic_fullscreen(vsfluid.scene.texture,w,h);EndShaderMode();
}
