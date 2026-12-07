typedef struct { Color colors[4]; } EnemyRobotPalette;

/* Enamel, shell, trim and optics, in the same order as the mesh paint channels. */
static const EnemyRobotPalette enemyRobotPalette[ENEMY_TYPE_COUNT]={
    [ENEMY_TYPE_STANDARD]     ={{{239,240,233,255},{52,60,69,255},{170,186,195,255},{19,206,247,255}}},
    [ENEMY_TYPE_SWARMER]      ={{{214,70,25,255},{113,46,36,255},{244,149,38,255},{255,221,33,255}}},
    [ENEMY_TYPE_GOLIATH]      ={{{72,79,101,255},{44,53,73,255},{239,163,69,255},{255,198,86,255}}},
    [ENEMY_TYPE_SCRAPPER]     ={{{163,82,55,255},{100,62,53,255},{226,157,80,255},{255,208,126,255}}},
    [ENEMY_TYPE_SHIELDBEARER] ={{{24,91,175,255},{36,73,139,255},{158,232,253,255},{83,227,255,255}}},
    [ENEMY_TYPE_SAPPER]       ={{{218,96,31,255},{79,48,37,255},{250,154,70,255},{255,111,54,255}}},
    [ENEMY_TYPE_LOBBER]       ={{{116,68,185,255},{64,49,127,255},{241,187,48,255},{255,221,111,255}}},
    [ENEMY_TYPE_BUILDER]      ={{{213,152,38,255},{76,64,42,255},{255,217,78,255},{253,221,137,255}}},
    [ENEMY_TYPE_ANCHOR]       ={{{27,144,123,255},{37,93,107,255},{178,231,213,255},{94,255,213,255}}},
    [ENEMY_TYPE_FOUNDRY]      ={{{156,63,30,255},{67,50,53,255},{215,132,57,255},{255,148,47,255}}},
};

/* Carrier pickups describe the spawned loadout, including across LAN. */
static const Color enemyRobotWeaponAccent[]={
    [PICKUP_GLOB]        ={123,234,71,255},
    [PICKUP_GLOCK]       ={91,158,250,255},
    [PICKUP_GRENADE]     ={255,92,54,255},
    [PICKUP_ADHESIVE]    ={187,235,50,255},
    [PICKUP_SHOTGUN]     ={255,143,47,255},
    [PICKUP_IGLOO]       ={173,244,255,255},
    [PICKUP_CUTTER]      ={252,235,120,255},
    [PICKUP_DMR]         ={71,217,194,255},
    [PICKUP_DYNAMIC_SHOT]={255,202,42,255},
    [PICKUP_SWORD]       ={252,81,147,255},
    [PICKUP_BLACK_HOLE]  ={199,115,255,255},
    [PICKUP_GOLD_TETHER] ={255,221,111,255},
    [PICKUP_RAILGUN]     ={102,200,255,255},
    [PICKUP_ROCKET]      ={253,65,70,255},
    [PICKUP_REINFORCED]  ={255,217,78,255},
    [PICKUP_SHIELD_REGEN]={83,227,255,255},
};

static EnemyRobotPalette enemy_robot_palette(EnemyType type,int pickup) {
    EnemyRobotPalette palette=enemyRobotPalette[type];
    if (pickup<=0 || pickup>=(int)(sizeof(enemyRobotWeaponAccent)/sizeof(*enemyRobotWeaponAccent))) return palette;
    Color accent=enemyRobotWeaponAccent[pickup];
    if (!accent.a) return palette;
    palette.colors[2]=accent;
    palette.colors[3]=accent;
    if (type==ENEMY_TYPE_STANDARD) {
        palette.colors[0]=ColorBrightness(accent,-.36f);
        palette.colors[1]=ColorBrightness(accent,-.70f);
    } else {
        palette.colors[1]=ColorLerp(palette.colors[1],accent,.38f);
    }
    return palette;
}

static Matrix enemy_robot_shape(EnemyType type) {
    switch (type) {
        case ENEMY_TYPE_SAPPER: return MatrixScale(.89f,.96f,1.09f);
        case ENEMY_TYPE_LOBBER: return MatrixScale(1.06f,1.12f,1.04f);
        case ENEMY_TYPE_BUILDER: return MatrixScale(1.10f,.96f,1);
        case ENEMY_TYPE_ANCHOR: return MatrixScale(.91f,1.15f,1);
        case ENEMY_TYPE_FOUNDRY: return MatrixScale(1.75f,1.46f,1.55f);
        default: return MatrixIdentity();
    }
}

static Model enemyRobotKits[ENEMY_TYPE_COUNT],enemyRobotReactor;

static void enemy_robot_build_kits(RiflemanMeshBuilder *mesh) {
    const Color gunmetal={48,56,65,255}, steel={117,137,154,255}, smoke={31,30,39,255};
    // Scrapper's salvage hauler: paired bins and a lifting jaw above them.
    rifleman_box(mesh,(Vector3){0,.64f,.388f},(Vector3){.43f,.40f,.24f},rifleBlue,RIFLE_PAINT);
    for (int side=-1;side<=1;side+=2) {
        rifleman_box(mesh,(Vector3){side*.183f,.74f,.49f},(Vector3){.18f,.24f,.13f},rifleYellow,RIFLE_PAINT);
        rifleman_segment(mesh,(Vector3){side*.108f,.77f,.49f},(Vector3){side*.157f,1.17f,.40f},
                         (Vector2){.078f,.082f},(Vector2){.059f,.060f},5,steel,RIFLE_PAINT);
        rifleman_box(mesh,(Vector3){side*.123f,1.167f,.32f},(Vector3){.072f,.074f,.18f},rifleYellow,RIFLE_PAINT);
    }
    enemyRobotKits[ENEMY_TYPE_SCRAPPER]=rifleman_finish_mesh(mesh);

    // Shieldbearer: lighter chair with pale armor and forward-facing shield emitters.
    rifleman_segment(mesh,(Vector3){0,.272f,.02f},(Vector3){0,.535f,.02f},
                     (Vector2){.237f,.280f},(Vector2){.320f,.345f},8,rifleBlue,RIFLE_PAINT);
    rifleman_box(mesh,(Vector3){0,.681f,.080f},(Vector3){.357f,.124f,.413f},gunmetal,RIFLE_PAINT);
    rifleman_segment(mesh,(Vector3){0,.591f,.253f},(Vector3){0,1.265f,.321f},
                     (Vector2){.231f,.120f},(Vector2){.175f,.079f},8,rifleRed,RIFLE_PAINT);
    rifleman_box(mesh,(Vector3){0,.957f,.224f},(Vector3){.275f,.428f,.081f},rifleBlue,RIFLE_PAINT);
    rifleman_segment(mesh,(Vector3){0,.646f,-.258f},(Vector3){0,.655f,-.354f},
                     (Vector2){.189f,.048f},(Vector2){.132f,.037f},6,rifleYellow,RIFLE_PAINT);
    for (int side=-1;side<=1;side+=2) {
        float x=side*.303f;
        rifleman_segment(mesh,(Vector3){x,.193f,.088f},(Vector3){x,.483f,.088f},
                         (Vector2){.098f,.129f},(Vector2){.139f,.146f},6,rifleRed,RIFLE_PAINT);
        rifleman_segment(mesh,(Vector3){x,.146f,.088f},(Vector3){x,.220f,.088f},
                         (Vector2){.088f,.102f},(Vector2){.091f,.126f},8,rifleCyan,RIFLE_OPTIC);
        rifleman_segment(mesh,(Vector3){x,.817f,.156f},(Vector3){x,.866f,-.278f},
                         (Vector2){.084f,.083f},(Vector2){.123f,.108f},6,rifleYellow,RIFLE_PAINT);
        rifleman_segment(mesh,(Vector3){x,.866f,-.279f},(Vector3){x,.868f,-.371f},
                         (Vector2){.113f,.097f},(Vector2){.078f,.062f},6,rifleRed,RIFLE_PAINT);
        rifleman_segment(mesh,(Vector3){x,.868f,-.372f},(Vector3){x,.868f,-.401f},
                         (Vector2){.065f,.050f},(Vector2){.049f,.039f},6,rifleCyan,RIFLE_OPTIC);
    }
    enemyRobotKits[ENEMY_TYPE_SHIELDBEARER]=rifleman_finish_mesh(mesh);

    rifleman_box(mesh,(Vector3){0,.775f,.360f},(Vector3){.47f,.49f,.22f},gunmetal,RIFLE_PAINT);
    for (int cell=-1;cell<=1;++cell) {
        float x=cell*.142f;
        rifleman_segment(mesh,(Vector3){x,.595f,.453f},(Vector3){x,1.00f,.453f},
                         (Vector2){.077f,.081f},(Vector2){.065f,.073f},6,rifleRed,RIFLE_PAINT);
        rifleman_segment(mesh,(Vector3){x,.783f,.453f},(Vector3){x,.842f,.453f},
                         (Vector2){.080f,.084f},(Vector2){.078f,.083f},6,rifleYellow,RIFLE_PAINT);
        rifleman_box(mesh,(Vector3){x,1.01f,.454f},(Vector3){.060f,.035f,.061f},rifleCyan,RIFLE_OPTIC);
    }
    enemyRobotKits[ENEMY_TYPE_SAPPER]=rifleman_finish_mesh(mesh);

    for (int side=-1;side<=1;side+=2) {
        // Gold tether cable runs through open-ended reels on either side.
        float x=side*.335f;
        rifleman_segment(mesh,(Vector3){x,.58f,.191f},(Vector3){x,.947f,.192f},
                         (Vector2){.112f,.127f},(Vector2){.100f,.120f},8,rifleYellow,RIFLE_PAINT);
        for (int rim=0;rim<2;++rim) {
            float y=.57f+rim*.362f;
            rifleman_segment(mesh,(Vector3){x,y,.192f},(Vector3){x,y+.055f,.192f},
                             (Vector2){.143f,.156f},(Vector2){.143f,.156f},8,rifleBlue,RIFLE_PAINT);
        }
        rifleman_box(mesh,(Vector3){x,.993f,.191f},(Vector3){.094f,.069f,.088f},rifleCyan,RIFLE_OPTIC);
    }
    enemyRobotKits[ENEMY_TYPE_LOBBER]=rifleman_finish_mesh(mesh);

    // Constructor's hard hat sits below the antennae and above the optics.
    rifleman_segment(mesh,(Vector3){0,1.134f,-.093f},(Vector3){0,1.186f,-.084f},
                     (Vector2){.234f,.254f},(Vector2){.205f,.217f},8,rifleYellow,RIFLE_PAINT);
    rifleman_segment(mesh,(Vector3){0,1.175f,-.079f},(Vector3){0,1.261f,-.073f},
                     (Vector2){.174f,.184f},(Vector2){.113f,.128f},8,rifleRed,RIFLE_PAINT);
    for (int side=-1;side<=1;side+=2)
        rifleman_box(mesh,(Vector3){side*.220f,.53f,.013f},(Vector3){.100f,.158f,.236f},rifleYellow,RIFLE_PAINT);
    enemyRobotKits[ENEMY_TYPE_BUILDER]=rifleman_finish_mesh(mesh);

    // Anchor relay socket. The tall destructible mast is equipment geometry.
    rifleman_box(mesh,(Vector3){0,.89f,.334f},(Vector3){.40f,.39f,.23f},rifleBlue,RIFLE_PAINT);
    for (int side=-1;side<=1;side+=2) {
        float x=side*.220f;
        rifleman_segment(mesh,(Vector3){x,.839f,.351f},(Vector3){x,1.167f,.403f},
                         (Vector2){.080f,.083f},(Vector2){.053f,.047f},6,rifleYellow,RIFLE_PAINT);
        rifleman_segment(mesh,(Vector3){x,1.161f,.401f},(Vector3){x,1.212f,.413f},
                         (Vector2){.047f,.045f},(Vector2){.035f,.030f},6,rifleCyan,RIFLE_OPTIC);
    }
    enemyRobotKits[ENEMY_TYPE_ANCHOR]=rifleman_finish_mesh(mesh);

    rifleman_segment(mesh,(Vector3){0,.626f,-.208f},(Vector3){0,.626f,-.284f},
                     (Vector2){.145f,.139f},(Vector2){.126f,.117f},8,gunmetal,RIFLE_PAINT);
    for (int side=-1;side<=1;side+=2) {
        rifleman_box(mesh,(Vector3){side*.247f,.717f,.168f},(Vector3){.170f,.231f,.310f},rifleRed,RIFLE_PAINT);
        rifleman_box(mesh,(Vector3){side*.311f,.712f,.099f},(Vector3){.056f,.112f,.229f},rifleYellow,RIFLE_PAINT);
    }
    enemyRobotKits[ENEMY_TYPE_FOUNDRY]=rifleman_finish_mesh(mesh);
    rifleman_segment(mesh,(Vector3){0,.626f,-.282f},(Vector3){0,.626f,-.307f},
                     (Vector2){.085f,.080f},(Vector2){.070f,.070f},8,rifleCyan,RIFLE_OPTIC);
    enemyRobotReactor=rifleman_finish_mesh(mesh);

    // Goliath's pilot sits inside a chair with twin downward thrusters.
    rifleman_segment(mesh,(Vector3){0,.235f,.006f},(Vector3){0,.398f,.012f},
                     (Vector2){.282f,.326f},(Vector2){.382f,.382f},8,gunmetal,RIFLE_PAINT);
    rifleman_segment(mesh,(Vector3){0,.398f,.012f},(Vector3){0,.535f,.013f},
                     (Vector2){.382f,.382f},(Vector2){.324f,.331f},8,rifleRed,RIFLE_PAINT);
    rifleman_box(mesh,(Vector3){0,.689f,.096f},(Vector3){.402f,.110f,.381f},rifleBlue,RIFLE_PAINT);
    rifleman_segment(mesh,(Vector3){0,.521f,.267f},(Vector3){0,1.265f,.340f},
                     (Vector2){.288f,.124f},(Vector2){.232f,.090f},8,rifleRed,RIFLE_PAINT);
    rifleman_box(mesh,(Vector3){0,.968f,.240f},(Vector3){.308f,.47f,.082f},smoke,RIFLE_PAINT);
    rifleman_box(mesh,(Vector3){0,.601f,-.328f},(Vector3){.368f,.106f,.125f},steel,RIFLE_PAINT);
    for (int side=-1;side<=1;side+=2) {
        float x=side*.28f;
        rifleman_segment(mesh,(Vector3){x,.191f,.105f},(Vector3){x,.555f,.105f},
                         (Vector2){.141f,.153f},(Vector2){.131f,.144f},8,rifleBlue,RIFLE_PAINT);
        rifleman_segment(mesh,(Vector3){x,.153f,.105f},(Vector3){x,.252f,.105f},
                         (Vector2){.107f,.117f},(Vector2){.115f,.130f},8,rifleCyan,RIFLE_OPTIC);
        rifleman_box(mesh,(Vector3){x,.839f,-.095f},(Vector3){.113f,.093f,.333f},gunmetal,RIFLE_PAINT);
        rifleman_box(mesh,(Vector3){x,.885f,-.228f},(Vector3){.076f,.050f,.085f},rifleYellow,RIFLE_PAINT);
        rifleman_box(mesh,(Vector3){x*.42f,.646f,-.34f},(Vector3){.091f,.023f,.072f},rifleCyan,RIFLE_OPTIC);
    }
    enemyRobotKits[ENEMY_TYPE_GOLIATH]=rifleman_finish_mesh(mesh);
}
