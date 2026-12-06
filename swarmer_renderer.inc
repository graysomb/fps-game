/* Local -Z faces forward. The main armor stays centered at the combat position. */
enum { SWARMER_GEL, SWARMER_ENAMEL, SWARMER_STEEL, SWARMER_EYE };

typedef struct {
    Vector3 center, size;
    Color color;
    int surface;
} SwarmerPlate;

#define SWARMER_RED   {184, 54, 37, 255}
#define SWARMER_GOLD  {255, 191, 22, 255}
#define SWARMER_IRON  { 57, 51, 53, 255}
static const SwarmerPlate swarmerPlates[] = {
    {{ 0,      .011f, -.174f}, {.235f, .143f, .140f}, SWARMER_RED,   SWARMER_ENAMEL},
    {{ 0,     -.044f, -.212f}, {.201f, .045f, .079f}, SWARMER_IRON,  SWARMER_STEEL},
    {{ 0,      .022f, -.245f}, {.092f, .012f, .004f}, SWARMER_IRON,  SWARMER_STEEL},
    {{ 0,      .081f, -.075f}, {.218f, .054f, .115f}, SWARMER_GOLD,  SWARMER_ENAMEL},
    {{ 0,      .113f, -.008f}, {.237f, .058f, .141f}, SWARMER_GOLD,  SWARMER_ENAMEL},
    {{ 0,      .068f,  .105f}, {.209f, .047f, .094f}, SWARMER_GOLD,  SWARMER_ENAMEL},
    {{ 0,      .020f,  .178f}, {.166f, .042f, .079f}, SWARMER_GOLD,  SWARMER_ENAMEL},
    {{ 0,     -.025f,  .237f}, {.119f, .029f, .070f}, SWARMER_GOLD,  SWARMER_ENAMEL},
    {{ 0,     -.063f,  .289f}, {.078f, .027f, .065f}, SWARMER_RED,   SWARMER_ENAMEL},
};
static const SwarmerPlate swarmerSide[] = {
    {{ .040f,  .006f, -.245f}, {.012f, .020f, .004f}, SWARMER_IRON,  SWARMER_STEEL},
    {{ .093f,  .007f, -.042f}, {.097f, .154f, .118f}, SWARMER_RED,   SWARMER_ENAMEL},
    {{ .126f, -.028f,  .030f}, {.032f, .042f, .037f}, SWARMER_IRON,  SWARMER_STEEL},
    {{ .095f, -.021f,  .087f}, {.074f, .117f, .088f}, SWARMER_RED,   SWARMER_ENAMEL},
    {{ .077f, -.047f,  .167f}, {.061f, .085f, .066f}, SWARMER_RED,   SWARMER_ENAMEL},
    {{ .059f, -.072f,  .225f}, {.047f, .045f, .065f}, SWARMER_RED,   SWARMER_ENAMEL},
    {{ .069f,  .087f, -.169f}, {.061f, .030f, .055f}, SWARMER_IRON,  SWARMER_STEEL},
    {{ .069f,  .126f, -.173f}, {.039f, .073f, .038f}, SWARMER_IRON,  SWARMER_STEEL},
    {{ .077f,  .168f, -.193f}, {.033f, .045f, .053f}, SWARMER_IRON,  SWARMER_STEEL},
    {{ .081f,  .193f, -.224f}, {.058f, .058f, .058f}, {255, 226, 30, 255}, SWARMER_EYE},
};
#undef SWARMER_RED
#undef SWARMER_GOLD
#undef SWARMER_IRON

static Model swarmerModel, swarmerPuddle;
static Shader swarmerShader;
static int swarmerMotionLoc, swarmerStatusLoc;

static void swarmer_vertex(Mesh *mesh, Vector3 position, Vector3 normal, Vector2 uv, Color color, int surface) {
    int i=mesh->vertexCount++;
    memcpy(mesh->vertices+3*i,&position,sizeof(position));
    memcpy(mesh->normals+3*i,&normal,sizeof(normal));
    // Encode the surface in the integer part and keep face UV in the fraction.
    mesh->texcoords[2*i]=(float)surface+.25f*uv.x;
    mesh->texcoords[2*i+1]=uv.y;
    memcpy(mesh->colors+4*i,&color,sizeof(color));
}

static void swarmer_plate(Mesh *mesh, SwarmerPlate plate) {
    const Vector3 normals[]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    const Vector2 corner[]={{0,0},{1,0},{1,1},{0,1}};
    const int triangles[]={0,1,2,0,2,3};
    for (int face=0; face<6; ++face) {
        Vector3 n=normals[face];
        Vector3 u=n.y!=0 ? (Vector3){1,0,0} : (Vector3){0,1,0};
        Vector3 v=Vector3CrossProduct(n,u);
        for (int k=0; k<6; ++k) {
            Vector2 uv=corner[triangles[k]];
            Vector3 unit=Vector3Add(Vector3Scale(n,.5f),Vector3Add(Vector3Scale(u,uv.x-.5f),Vector3Scale(v,uv.y-.5f)));
            Vector3 position=Vector3Add(plate.center,Vector3Multiply(unit,plate.size));
            swarmer_vertex(mesh,position,n,uv,plate.color,plate.surface);
        }
    }
}

static Mesh swarmer_mesh(int vertices) {
    Mesh mesh={0};
    mesh.vertices=MemAlloc(vertices*3*sizeof(float));
    mesh.normals=MemAlloc(vertices*3*sizeof(float));
    mesh.texcoords=MemAlloc(vertices*2*sizeof(float));
    mesh.colors=MemAlloc(vertices*4*sizeof(unsigned char));
    return mesh;
}

static void swarmer_renderer_init(void) {
    if (swarmerModel.meshCount) return;
    const int plates=sizeof(swarmerPlates)/sizeof(swarmerPlates[0]);
    const int sidePlates=sizeof(swarmerSide)/sizeof(swarmerSide[0]);
    Mesh mesh=swarmer_mesh(36*(plates+2*sidePlates));
    for (int i=0; i<plates; ++i) swarmer_plate(&mesh,swarmerPlates[i]);
    for (int i=0; i<sidePlates; ++i) {
        SwarmerPlate plate=swarmerSide[i];
        swarmer_plate(&mesh,plate);
        plate.center.x=-plate.center.x;
        swarmer_plate(&mesh,plate);
    }
    mesh.triangleCount=mesh.vertexCount/3;
    UploadMesh(&mesh,false);
    swarmerModel=LoadModelFromMesh(mesh);
    Shader shader=LoadShader("shaders/swarmer.vert","shaders/swarmer.frag");
    if (!shader.id || shader.id==rlGetShaderIdDefault()) return;
    swarmerShader=shader;
    swarmerMotionLoc=GetShaderLocation(shader,"motion");
    swarmerStatusLoc=GetShaderLocation(shader,"statusTint");
    swarmerModel.materials[0].shader=shader;

    Mesh plane=swarmer_mesh(6);
    const Vector3 corner[]={{-.29f,0,-.42f},{-.29f,0,.54f},{.29f,0,.54f},{.29f,0,-.42f}};
    const int triangles[]={0,1,2,0,2,3};
    for (int i=0; i<6; ++i) swarmer_vertex(&plane,corner[triangles[i]],(Vector3){0,1,0},(Vector2){0,0},WHITE,SWARMER_GEL);
    plane.triangleCount=2;
    UploadMesh(&plane,false);
    swarmerPuddle=LoadModelFromMesh(plane);
    swarmerPuddle.materials[0].shader=shader;
}

static void swarmer_renderer_shutdown(void) {
    if (!swarmerModel.meshCount) return;
    UnloadModel(swarmerModel);
    if (swarmerPuddle.meshCount) UnloadModel(swarmerPuddle);
    if (swarmerShader.id) UnloadShader(swarmerShader);
    swarmerModel=(Model){0};
    swarmerPuddle=(Model){0};
    swarmerShader=(Shader){0};
}

static void swarmer_draw(Vector3 position, float ground, float yaw, float scale, float time, float crawl, Color status) {
    swarmer_renderer_init();
    Vector3 axis={0,1,0}, size={scale,scale,scale};
    if (swarmerShader.id) {
        Vector2 motion={time,crawl};
        Vector4 tint=ColorNormalize(status);
        SetShaderValue(swarmerShader,swarmerMotionLoc,&motion,SHADER_UNIFORM_VEC2);
        SetShaderValue(swarmerShader,swarmerStatusLoc,&tint,SHADER_UNIFORM_VEC4);
        DrawModelEx(swarmerPuddle,(Vector3){position.x,ground+.003f,position.z},axis,yaw,size,WHITE);
    }
    DrawModelEx(swarmerModel,position,axis,yaw,size,WHITE);
}
