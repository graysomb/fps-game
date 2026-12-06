/* Local -Z is forward. The rig is authored from the soles up. */
enum { RIFLE_TORSO, RIFLE_HEAD, RIFLE_LEG, RIFLE_LINK, RIFLE_CLAW, RIFLE_PARTS };
enum { RIFLE_PAINT, RIFLE_VISOR, RIFLE_OPTIC };
enum { RIFLE_CARAPACE, RIFLE_BELLY, RIFLE_HELMET };
static const Color rifleRed={220,35,34,255}, rifleBlue={22,71,213,255}, rifleYellow={255,196,24,255};
static const Color rifleSteel={148,166,177,255}, rifleDark={12,31,48,255}, rifleCyan={19,206,247,255};

typedef struct { float y, z, width, depth; } RiflemanRing;
typedef struct {
    Vector3 position, normal;
    Color color;
    float surface;
} RiflemanVertex;
typedef struct {
    RiflemanVertex vertices[3072];
    int count;
} RiflemanMeshBuilder;

static Model riflemanParts[RIFLE_PARTS];
static Shader riflemanShader;
static int riflemanTintLoc, riflemanEmissionLoc;

static bool rifleman_actor(int slot) {
    return gameMode==GAME_MODE_FIREFIGHT && slot>=MAX_PLAYERS && slot<MAX_COMBATANTS &&
           players[slot].enemyType==ENEMY_TYPE_STANDARD;
}

static void rifleman_triangle(RiflemanMeshBuilder *mesh, Vector3 a, Vector3 b, Vector3 c, Color color, int surface) {
    Vector3 cross=Vector3CrossProduct(Vector3Subtract(b,a),Vector3Subtract(c,a));
    if (Vector3LengthSqr(cross)<1e-12f) return;
    Vector3 n=Vector3Normalize(cross);
    if (surface==RIFLE_PAINT) {
        float facet=.9f+.023f*((mesh->count/3*13)%7);
        color=ColorBrightness(color,facet-1);
    }
    mesh->vertices[mesh->count++]=(RiflemanVertex){a,n,color,(float)surface};
    mesh->vertices[mesh->count++]=(RiflemanVertex){b,n,color,(float)surface};
    mesh->vertices[mesh->count++]=(RiflemanVertex){c,n,color,(float)surface};
}

static Vector3 rifleman_ring_point(RiflemanRing r, float angle) {
    return (Vector3){r.width*cosf(angle),r.y,r.z+r.depth*sinf(angle)};
}

static void rifleman_armor(RiflemanMeshBuilder *mesh, const RiflemanRing *rings, int count, int panelStyle) {
    const int sides=10;
    float step=2*PI/sides;
    bool shell=panelStyle==RIFLE_CARAPACE;
    for (int row=0;row<count-1;++row) for (int side=0;side<sides;++side) {
        float angle=step*side;
        float next=angle+step;
        Vector3 a=rifleman_ring_point(rings[row],angle), b=rifleman_ring_point(rings[row],next);
        Vector3 c=rifleman_ring_point(rings[row+1],next+step*.5f), d=rifleman_ring_point(rings[row+1],angle+step*.5f);
        if (row%2==1) {
            a=rifleman_ring_point(rings[row],angle+step*.5f);
            b=rifleman_ring_point(rings[row],next+step*.5f);
            c=rifleman_ring_point(rings[row+1],next);
            d=rifleman_ring_point(rings[row+1],angle);
        }
        bool belly=panelStyle==RIFLE_BELLY && sinf(angle+step*.75f)<-.46f && row<4;
        Color first=shell?((row+side)%3==0?rifleRed:rifleBlue):belly?rifleYellow:rifleRed;
        Color second=shell && (row+side)%3==1?rifleRed:first;
        rifleman_triangle(mesh,a,d,c,first,RIFLE_PAINT);
        rifleman_triangle(mesh,a,c,b,second,RIFLE_PAINT);
    }
}

/* Low-sided, tapered hardware between two points. */
static void rifleman_segment(RiflemanMeshBuilder *mesh, Vector3 a, Vector3 b, Vector2 start, Vector2 end,
                             int sides, Color color, int surface) {
    Vector3 axis=Vector3Normalize(Vector3Subtract(b,a));
    Vector3 reference=fabsf(axis.y)>.95f?(Vector3){0,0,1}:(Vector3){0,1,0};
    Vector3 u=Vector3Normalize(Vector3CrossProduct(reference,axis));
    Vector3 v=Vector3CrossProduct(axis,u);
    for (int side=0;side<sides;++side) {
        float lo=2*PI*side/sides, hi=2*PI*(side+1)/sides;
        Vector3 p=Vector3Add(Vector3Scale(u,cosf(lo)*start.x),Vector3Scale(v,sinf(lo)*start.y));
        Vector3 q=Vector3Add(Vector3Scale(u,cosf(hi)*start.x),Vector3Scale(v,sinf(hi)*start.y));
        Vector3 r=Vector3Add(Vector3Scale(u,cosf(hi)*end.x),Vector3Scale(v,sinf(hi)*end.y));
        Vector3 s=Vector3Add(Vector3Scale(u,cosf(lo)*end.x),Vector3Scale(v,sinf(lo)*end.y));
        p=Vector3Add(a,p);q=Vector3Add(a,q);r=Vector3Add(b,r);s=Vector3Add(b,s);
        rifleman_triangle(mesh,p,q,r,color,surface);
        rifleman_triangle(mesh,p,r,s,color,surface);
        rifleman_triangle(mesh,a,q,p,color,surface);
        rifleman_triangle(mesh,b,s,r,color,surface);
    }
}

static Model rifleman_finish_mesh(RiflemanMeshBuilder *builder) {
    Mesh mesh={.vertexCount=builder->count,.triangleCount=builder->count/3};
    mesh.vertices=MemAlloc(mesh.vertexCount*3*sizeof(float));
    mesh.normals=MemAlloc(mesh.vertexCount*3*sizeof(float));
    mesh.texcoords=MemAlloc(mesh.vertexCount*2*sizeof(float));
    mesh.colors=MemAlloc(mesh.vertexCount*4);
    for (int i=0;i<mesh.vertexCount;++i) {
        RiflemanVertex *source=&builder->vertices[i];
        memcpy(mesh.vertices+3*i,&source->position,sizeof(Vector3));
        memcpy(mesh.normals+3*i,&source->normal,sizeof(Vector3));
        memcpy(mesh.colors+4*i,&source->color,sizeof(Color));
        mesh.texcoords[2*i]=source->surface;
        mesh.texcoords[2*i+1]=0;
    }
    UploadMesh(&mesh,false);
    builder->count=0;
    return LoadModelFromMesh(mesh);
}

static void rifleman_build_head(RiflemanMeshBuilder *mesh) {
    const RiflemanRing helmet[]={
        {.88f,-.05f,0,0},{.91f,-.10f,.154f,.143f},{1.01f,-.12f,.213f,.178f},
        {1.10f,-.10f,.175f,.154f},{1.175f,-.075f,.098f,.091f},{1.195f,-.068f,0,0}
    };
    rifleman_armor(mesh,helmet,sizeof(helmet)/sizeof(*helmet),RIFLE_HELMET);

    const Vector3 hook[]={{0,1.021f,-.245f},{0,1.007f,-.328f},{0,.968f,-.422f},
                          {0,.900f,-.507f},{0,.800f,-.550f},{0,.758f,-.555f}};
    const Vector2 radius[]={{.109f,.087f},{.083f,.065f},{.063f,.052f},{.047f,.041f},{.033f,.030f},{.020f,.019f}};
    for (int n=0;n<5;++n) rifleman_segment(mesh,hook[n],hook[n+1],radius[n],radius[n+1],6,n==4?rifleBlue:rifleRed,RIFLE_PAINT);

    rifleman_segment(mesh,(Vector3){0,1.063f,-.243f},(Vector3){0,1.063f,-.309f},
                     (Vector2){.178f,.060f},(Vector2){.164f,.050f},8,rifleCyan,RIFLE_VISOR);
    for (int side=-1;side<=1;side+=2) {
        float x=(float)side;
        rifleman_segment(mesh,(Vector3){x*.084f,1.067f,-.309f},(Vector3){x*.084f,1.067f,-.322f},
                         (Vector2){.038f,.034f},(Vector2){.032f,.029f},6,rifleDark,RIFLE_PAINT);
        Vector3 temple={x*.163f,1.044f,-.137f};
        Vector3 mount={x*.224f,1.044f,-.150f};
        Vector3 lens={x*.234f,1.044f,-.153f};
        rifleman_segment(mesh,temple,mount,(Vector2){.082f,.081f},(Vector2){.066f,.068f},8,rifleSteel,RIFLE_PAINT);
        rifleman_segment(mesh,mount,lens,(Vector2){.034f,.034f},(Vector2){.025f,.025f},6,rifleCyan,RIFLE_OPTIC);

        // Wide-spaced antennae stack blue, yellow and red like the reference.
        Vector3 antenna[]={{x*.106f,1.145f,-.077f},{x*.155f,1.273f,-.056f},
                           {x*.222f,1.386f,-.054f},{x*.302f,1.450f,-.020f},
                           {x*.351f,1.481f,-.010f}};
        rifleman_segment(mesh,antenna[0],antenna[1],(Vector2){.024f,.023f},(Vector2){.023f,.021f},5,rifleBlue,RIFLE_PAINT);
        rifleman_segment(mesh,antenna[1],antenna[2],(Vector2){.025f,.024f},(Vector2){.035f,.030f},5,rifleYellow,RIFLE_PAINT);
        rifleman_segment(mesh,antenna[2],antenna[3],(Vector2){.035f,.031f},(Vector2){.046f,.037f},5,rifleRed,RIFLE_PAINT);
        rifleman_segment(mesh,antenna[3],antenna[4],(Vector2){.046f,.037f},(Vector2){.012f,.013f},5,rifleRed,RIFLE_PAINT);
    }
}

static void rifleman_renderer_init(void) {
    if (riflemanParts[RIFLE_TORSO].meshCount) return;
    RiflemanMeshBuilder mesh={0};
    const RiflemanRing cover[]={
        {.327f,.148f,0,0},{.397f,.157f,.186f,.157f},{.542f,.173f,.311f,.225f},
        {.724f,.175f,.333f,.227f},{.899f,.147f,.278f,.195f},{1.024f,.091f,.163f,.122f},{1.059f,.070f,0,0}
    };
    const RiflemanRing torso[]={
        {.319f,.005f,0,0},{.360f,.006f,.153f,.149f},{.496f,.004f,.250f,.207f},
        {.663f,-.013f,.244f,.222f},{.806f,-.018f,.208f,.179f},{.933f,-.021f,.151f,.131f},{.978f,-.029f,0,0}
    };
    rifleman_armor(&mesh,cover,sizeof(cover)/sizeof(*cover),RIFLE_CARAPACE);
    rifleman_armor(&mesh,torso,sizeof(torso)/sizeof(*torso),RIFLE_BELLY);
    riflemanParts[RIFLE_TORSO]=rifleman_finish_mesh(&mesh);

    rifleman_build_head(&mesh);
    riflemanParts[RIFLE_HEAD]=rifleman_finish_mesh(&mesh);

    rifleman_segment(&mesh,(Vector3){0,.465f,.039f},(Vector3){0,.270f,-.060f},
                     (Vector2){.112f,.105f},(Vector2){.096f,.085f},6,rifleRed,RIFLE_PAINT);
    rifleman_segment(&mesh,(Vector3){0,.281f,-.050f},(Vector3){0,.087f,.027f},
                     (Vector2){.081f,.077f},(Vector2){.049f,.048f},6,rifleRed,RIFLE_PAINT);
    rifleman_segment(&mesh,(Vector3){0,.057f,.070f},(Vector3){0,.057f,-.067f},
                     (Vector2){.060f,.059f},(Vector2){.084f,.057f},8,rifleBlue,RIFLE_PAINT);
    rifleman_segment(&mesh,(Vector3){0,.057f,-.067f},(Vector3){0,.057f,-.166f},
                     (Vector2){.084f,.057f},(Vector2){.078f,.045f},8,rifleYellow,RIFLE_PAINT);
    riflemanParts[RIFLE_LEG]=rifleman_finish_mesh(&mesh);

    rifleman_segment(&mesh,(Vector3){0,0,0},(Vector3){0,1,0},(Vector2){1,.83f},(Vector2){.71f,.66f},6,WHITE,RIFLE_PAINT);
    riflemanParts[RIFLE_LINK]=rifleman_finish_mesh(&mesh);

    rifleman_segment(&mesh,(Vector3){0,.019f,.029f},(Vector3){0,-.004f,-.022f},
                     (Vector2){.041f,.036f},(Vector2){.043f,.028f},6,rifleYellow,RIFLE_PAINT);
    for (int claw=-1;claw<=1;claw+=2) {
        rifleman_segment(&mesh,(Vector3){claw*.021f,.005f,-.015f},(Vector3){claw*.022f,-.043f,-.043f},
                         (Vector2){.018f,.016f},(Vector2){.006f,.006f},5,rifleYellow,RIFLE_PAINT);
    }
    riflemanParts[RIFLE_CLAW]=rifleman_finish_mesh(&mesh);

    Shader shader=LoadShader("shaders/rifleman.vert","shaders/rifleman.frag");
    if (!shader.id || shader.id==rlGetShaderIdDefault()) return;
    riflemanShader=shader;
    riflemanTintLoc=GetShaderLocation(shader,"statusTint");
    riflemanEmissionLoc=GetShaderLocation(shader,"emissionOnly");
    for (int i=0;i<RIFLE_PARTS;++i) riflemanParts[i].materials[0].shader=shader;
}

static void rifleman_renderer_shutdown(void) {
    if (!riflemanParts[RIFLE_TORSO].meshCount) return;
    for (int i=0;i<RIFLE_PARTS;++i) UnloadModel(riflemanParts[i]);
    if (riflemanShader.id) UnloadShader(riflemanShader);
    memset(riflemanParts,0,sizeof(riflemanParts));
    riflemanShader=(Shader){0};
}

static WeaponPose rifleman_fit_weapon(WeaponPose weapon,Vector3 anchor,Vector3 right) {
    const float scale=.49f;
    Vector3 offset=Vector3Add(Vector3Scale(right,-.065f),(Vector3){0,-.10f,0});
    Vector3 fixed=Vector3Add(Vector3Scale(anchor,1-scale),offset);
    Matrix fit=MatrixMultiply(MatrixScale(scale,scale,scale),MatrixTranslate(fixed.x,fixed.y,fixed.z));
    weapon.transform=MatrixMultiply(weapon.transform,fit);
    weapon.muzzle=Vector3Transform(weapon.muzzle,fit);
    weapon.grip_heel=Vector3Transform(weapon.grip_heel,fit);
    return weapon;
}

static void rifleman_part(int id, Matrix transform, Color tint) {
    Model *part=&riflemanParts[id];
    part->transform=transform;
    DrawModel(*part,(Vector3){0},1,tint);
}

static void rifleman_link(Vector3 a, Vector3 b, float width, Color tint) {
    Vector3 span=Vector3Subtract(b,a);
    float length=Vector3Length(span);
    if (length<.001f) return;
    Quaternion bend=QuaternionFromVector3ToVector3((Vector3){0,1,0},Vector3Scale(span,1/length));
    Matrix link=MatrixMultiply(MatrixScale(width,length,width),QuaternionToMatrix(bend));
    rifleman_part(RIFLE_LINK,MatrixMultiply(link,MatrixTranslate(a.x,a.y,a.z)),tint);
}

static void rifleman_draw(Vector3 feet, float yaw, float pitch, float now, float movement,
                          const WeaponPose *weapon, Color status, bool emission) {
    rifleman_renderer_init();
    if (emission && !riflemanShader.id) return;
    if (riflemanShader.id) {
        Vector4 tint=ColorNormalize(status);
        int mask=emission;
        SetShaderValue(riflemanShader,riflemanTintLoc,&tint,SHADER_UNIFORM_VEC4);
        SetShaderValue(riflemanShader,riflemanEmissionLoc,&mask,SHADER_UNIFORM_INT);
    }
    float gait=now*15;
    float bob=.019f*movement*fabsf(sinf(gait));
    Matrix facing=MatrixRotateY(yaw*DEG2RAD);
    Matrix floor=MatrixMultiply(facing,MatrixTranslate(feet.x,feet.y,feet.z));
    Matrix body=MatrixMultiply(MatrixTranslate(0,bob,0),floor);
    const Vector3 neck={0,.979f,-.082f};
    Matrix head=MatrixMultiply(MatrixTranslate(-neck.x,-neck.y,-neck.z),MatrixRotateX(Clamp(pitch*.5f,-15,15)*DEG2RAD));
    head=MatrixMultiply(head,MatrixTranslate(neck.x,neck.y,neck.z));
    rifleman_part(RIFLE_HEAD,MatrixMultiply(head,body),WHITE);
    if (emission) return;

    rifleman_part(RIFLE_TORSO,body,WHITE);
    for (int side=-1;side<=1;side+=2) {
        float stride=side*movement*sinf(gait);
        float stepUp=fmaxf(0,side*movement*cosf(gait))*.067f;
        Matrix leg=MatrixMultiply(MatrixTranslate(side*.151f,stepUp,stride*.128f),floor);
        rifleman_part(RIFLE_LEG,leg,WHITE);

        Vector3 shoulder=Vector3Transform((Vector3){side*.208f,.782f,-.033f},body);
        Vector3 elbow=Vector3Transform((Vector3){side*.251f,.659f,-.121f},body);
        Vector3 hand=Vector3Transform((Vector3){side*.212f,.659f,-.261f},body);
        if (weapon) {
            Vector3 grip=side>0?(Vector3){0,-.877f,.391f}:(Vector3){-.31f,-.38f,-.34f};
            if (weapon->kind==WEAPON_SWORD) grip=(Vector3){side*.085f,0,side>0?.43f:.62f};
            hand=Vector3Transform(grip,weapon->transform);
            elbow=Vector3Lerp(elbow,Vector3Lerp(shoulder,hand,.49f),.46f);
        }
        rifleman_link(shoulder,elbow,.067f,rifleRed);
        rifleman_link(elbow,hand,.053f,rifleBlue);
        rifleman_part(RIFLE_CLAW,MatrixMultiply(facing,MatrixTranslate(hand.x,hand.y,hand.z)),WHITE);
    }
}
