/* Use the epilogue's geometry builders without starting its renderer or loading its shell. */
static Model villageModels[VILLAGE_COUNT];
static bool villageModelsReady;

static void village_box(TownMesh *mesh,Vector3 position,Vector3 size,Color color) {
    town_box(mesh,position,size,color,NULL);
}

static void village_round_panel(TownMesh *mesh,bool door) {
    const Color stone={151,143,119,255}, darkWood={73,46,29,255};
    float y=door?1.04f:1.13f,r=door?.80f:.55f;
    if(door){
        village_box(mesh,(Vector3){0,.13f,.04f},(Vector3){1.85f,.26f,.44f},stone);
        for(int k=-4;k<=4;k++){
            float x=k*.17f;
            float height=2*sqrtf(r*r-powf(fabsf(x)+.08f,2));
            village_box(mesh,(Vector3){x,y,0},(Vector3){.165f,height,.13f},
                        k%2?(Color){117,79,43,255}:(Color){130,87,50,255});
        }
        for(int k=-1;k<=1;k+=2)
            village_box(mesh,(Vector3){-.45f,y+k*.30f,-.09f},(Vector3){.39f,.075f,.05f},(Color){51,57,59,255});
        town_ring(mesh,(Vector3){.42f,y,-.16f},.075f,.02f,townGold);
    }else{
        village_box(mesh,(Vector3){0,.14f,.04f},(Vector3){1.60f,.28f,.46f},stone);
        village_box(mesh,(Vector3){0,.77f,.09f},(Vector3){1.41f,1.48f,.23f},(Color){130,109,85,255});
        town_disc(mesh,(Vector3){0,y,-.065f},r,.09f,(Color){238,168,83,255});
        village_box(mesh,(Vector3){0,y,-.12f},(Vector3){2*r,.06f,.07f},darkWood);
        village_box(mesh,(Vector3){0,y,-.12f},(Vector3){.06f,2*r,.07f},darkWood);
        village_box(mesh,(Vector3){0,y-r-.07f,-.03f},(Vector3){1.48f,.11f,.4f},townWood);
    }
    town_ring(mesh,(Vector3){0,y,.005f},r+.09f,.08f,stone);
    town_ring(mesh,(Vector3){0,y,-.09f},r+.015f,.038f,darkWood);
}

static void village_workbench(TownMesh *mesh) {
    village_box(mesh,(Vector3){0,.73f,0},(Vector3){1.87f,.13f,.85f},townWood);
    village_box(mesh,(Vector3){0,1.22f,.35f},(Vector3){1.68f,.92f,.1f},(Color){116,81,50,255});
    for(int x=-1;x<=1;x+=2)for(int z=-1;z<=1;z+=2)
        village_box(mesh,(Vector3){x*.76f,.35f,z*.30f},(Vector3){.14f,.7f,.14f},townWood);
    for(int k=0;k<4;k++){
        float x=-.65f+.24f*k;
        Color steel={142,157,154,255};
        town_tube(mesh,(Vector3){x,1.07f,.265f},(Vector3){x,1.54f,.265f},.022f,.024f,steel);
        village_box(mesh,(Vector3){x,1.52f,.265f},(Vector3){k%2?.16f:.10f,.06f,.08f},steel);
    }
    village_box(mesh,(Vector3){.52f,.94f,-.02f},(Vector3){.49f,.29f,.39f},(Color){94,125,131,255});
    town_ring(mesh,(Vector3){.52f,.94f,-.23f},.083f,.025f,(Color){58,69,68,255});
}

static void village_awning(TownMesh *mesh) {
    for(int x=-1;x<=1;x+=2)for(int z=-1;z<=1;z+=2){
        float height=z>0?2.22f:1.91f;
        village_box(mesh,(Vector3){x*1.05f,height*.5f,z*.54f},(Vector3){.124f,height,.124f},townWood);
    }
    for(int k=0;k<10;k++){
        float x=-1.16f+.232f*k;
        Vector3 a={x,2.23f,.70f},b={x+.232f,2.23f,.70f},c={x+.232f,1.92f,-.70f},d={x,1.92f,-.70f};
        Color cloth=k%2?(Color){193,153,106,255}:(Color){148,96,62,255};
        town_tri(mesh,a,b,c,cloth);town_tri(mesh,a,c,d,cloth);
        town_tri(mesh,c,b,a,cloth);town_tri(mesh,d,c,a,cloth);
        village_box(mesh,(Vector3){x+.116f,1.875f,-.68f},(Vector3){.231f,.09f,.04f},cloth);
    }
}

static void village_feast(TownMesh *mesh) {
    village_box(mesh,(Vector3){0,.59f,0},(Vector3){1.61f,.12f,.86f},townWood);
    village_box(mesh,(Vector3){0,.658f,0},(Vector3){.34f,.016f,.85f},(Color){76,119,118,255});
    for(int x=-1;x<=1;x+=2)for(int z=-1;z<=1;z+=2)
        village_box(mesh,(Vector3){x*.64f,.28f,z*.30f},(Vector3){.11f,.56f,.11f},townWood);
    for(int k=-1;k<=1;k++){
        Vector3 foot={k*.42f,.66f,k%2?-.16f:.13f},rim=foot;rim.y+=.10f;
        town_tube(mesh,foot,rim,.07f,.12f,(Color){177,146,98,255});
    }
}

static const Color villageSteel={122,147,151,255}, villageCream={220,198,157,255};
static const Color villageTeal={91,140,138,255}, villageIron={59,72,75,255};

static void village_wheel(TownMesh *mesh) {
    Vector3 hub={0,.97f,-.14f};
    village_box(mesh,(Vector3){0,.07f,0},(Vector3){.65f,.14f,.60f},villageIron);
    village_box(mesh,(Vector3){0,.50f,.12f},(Vector3){.24f,.85f,.25f},villageSteel);
    town_ring(mesh,hub,.43f,.054f,villageCream);
    for(int n=0;n<6;n++){
        float a=n*PI/3;
        town_tube(mesh,hub,v_add(hub,(Vector3){.42f*cosf(a),.42f*sinf(a),0}),.027f,.027f,villageSteel);
    }
    town_tube(mesh,(Vector3){.43f,.97f,-.14f},(Vector3){.43f,.97f,-.29f},.043f,.043f,townWood);
}

static void village_cable(TownMesh *mesh) {
    Vector3 a={-1.84f,.075f,0};
    for(int n=1;n<=16;n++){
        float t=n/16.f;
        Vector3 b={-1.84f+3.68f*t,.075f,.32f*sinf(3*PI*t)};
        town_tube(mesh,a,b,.036f,.036f,villageIron);
        a=b;
    }
    for(int side=-1;side<=1;side+=2)
        village_box(mesh,(Vector3){side*1.84f,.068f,0},(Vector3){.28f,.135f,.22f},villageSteel);
}

static void village_bookshelf(TownMesh *mesh) {
    village_box(mesh,(Vector3){0,1,.28f},(Vector3){1.72f,2,.08f},townWood);
    for(int side=-1;side<=1;side+=2)
        village_box(mesh,(Vector3){side*.82f,1,0},(Vector3){.13f,2,.64f},townWood);
    for(int row=0;row<4;row++){
        float y=.14f+row*.473f;
        village_box(mesh,(Vector3){0,y,0},(Vector3){1.67f,.083f,.62f},townWood);
        for(int n=0;n<7;n++){
            float height=.25f+(n%4)*.046f;
            Color book=(n%3==0)?villageTeal:(n%3==1)?villageCream:(Color){151,86,66,255};
            village_box(mesh,(Vector3){-.65f+n*.192f,y+.0415f+height*.5f,-.04f},
                        (Vector3){.132f,height,.43f},book);
        }
    }
    village_box(mesh,(Vector3){0,1.95f,0},(Vector3){1.78f,.10f,.66f},townWood);
}

static void village_chair(TownMesh *mesh) {
    for(int x=-1;x<=1;x+=2)for(int z=-1;z<=1;z+=2){
        float h=z>0?1.07f:.50f;
        village_box(mesh,(Vector3){x*.33f,h*.5f,z*.34f},(Vector3){.12f,h,.12f},townWood);
    }
    village_box(mesh,(Vector3){0,.51f,0},(Vector3){.79f,.12f,.78f},townWood);
    village_box(mesh,(Vector3){0,.60f,-.05f},(Vector3){.66f,.073f,.56f},villageTeal);
    for(int n=0;n<2;n++)
        village_box(mesh,(Vector3){0,.8f+n*.18f,.34f},(Vector3){.67f,.10f,.085f},townWood);
}

static void village_book(TownMesh *mesh) {
    village_box(mesh,(Vector3){0,.021f,0},(Vector3){.51f,.042f,.35f},townWood);
    for(int side=-1;side<=1;side+=2){
        village_box(mesh,(Vector3){side*.122f,.059f,0},(Vector3){.235f,.045f,.318f},villageCream);
        for(int n=0;n<5;n++)
            village_box(mesh,(Vector3){side*.132f,.082f,-.104f+n*.048f},(Vector3){.13f,.004f,.006f},villageIron);
    }
}

static void village_porch(TownMesh *mesh) {
    for(int n=0;n<10;n++)
        village_box(mesh,(Vector3){-1.25f+n*.277f,.11f,0},(Vector3){.265f,.20f,2},townWood);
    for(int side=-1;side<=1;side+=2){
        float x=side*1.30f;
        for(int n=0;n<4;n++)
            village_box(mesh,(Vector3){x,.475f,-.88f+n*.58f},(Vector3){.105f,.55f,.105f},townWood);
        village_box(mesh,(Vector3){x,.79f,0},(Vector3){.15f,.11f,1.99f},townWood);
    }
}

static void village_firewood(TownMesh *mesh) {
    for(int row=0;row<3;row++)for(int n=0;n<4-row;n++){
        Vector3 a={(n-(3-row)*.5f)*.312f,.127f+row*.22f,-.37f};
        Vector3 b=a;b.z=.37f;
        town_tube(mesh,a,b,.125f,.12f,townWood);
        b=a;b.z-=.016f;
        town_tube(mesh,a,b,.088f,.088f,(Color){178,130,78,255});
    }
}

static void village_vines(TownMesh *mesh) {
    for(int side=-1;side<=1;side+=2)
        village_box(mesh,(Vector3){side*.72f,1,0},(Vector3){.093f,2,.22f},townWood);
    village_box(mesh,(Vector3){0,1.97f,0},(Vector3){1.60f,.119f,.18f},townWood);
    for(int n=0;n<5;n++){
        float x=(n-2)*.273f;
        Vector3 p={x,1.94f,-.09f};
        for(int k=1;k<=8;k++){
            Vector3 q={x+.075f*sinf(k+n),1.94f-k*(.11f+.017f*n),-.09f};
            town_tube(mesh,p,q,.018f,.014f,townLeaf);
            town_plant(mesh,q,n*13+k,.55f,false);
            p=q;
        }
    }
}

static void village_hanging_line(TownMesh *parts,bool lanterns) {
    TownMesh *mesh=&parts[T_WOOD];
    float half=lanterns?1.8f:1.55f,height=lanterns?1.95f:2.1f;
    for(int side=-1;side<=1;side+=2){
        village_box(mesh,(Vector3){side*half,.06f,0},(Vector3){.20f,.12f,.55f},townWood);
        village_box(mesh,(Vector3){side*half,height*.5f,0},(Vector3){.11f,height,.11f},townWood);
    }
    Vector3 p={-half,height,0};
    for(int n=1;n<=12;n++){
        float t=n/12.f;
        Vector3 q={-half+2*half*t,height-.24f*sinf(t*PI),0};
        town_tube(mesh,p,q,.013f,.013f,villageIron);
        if(n>=2 && n<=10 && n%2==0){
            if(lanterns)town_lantern(parts,v_add(q,(Vector3){0,-.28f,0}));
            else village_box(mesh,v_add(q,(Vector3){0,-.305f,0}),(Vector3){.38f,.60f,.028f},
                             n%4?villageCream:villageTeal);
        }
        p=q;
    }
}

static void village_loaf(TownMesh *mesh,Vector3 at,float scale) {
    town_bush(mesh,at,v_mul((Vector3){.40f,.22f,.51f},scale),(Color){203,143,64,255});
    for(int n=-1;n<=1;n++)
        village_box(mesh,v_add(at,v_mul((Vector3){n*.078f,.075f,n*-.04f},scale)),
                    v_mul((Vector3){.04f,.026f,.095f},scale),villageCream);
}

static void village_bread_stall(TownMesh *mesh) {
    for(int x=-1;x<=1;x+=2)for(int z=-1;z<=1;z+=2)
        village_box(mesh,(Vector3){x*1.13f,1.15f,z*.55f},(Vector3){.11f,2.30f,.11f},townWood);
    village_box(mesh,(Vector3){0,.91f,0},(Vector3){2.55f,.14f,1.34f},townWood);
    village_box(mesh,(Vector3){0,.48f,.28f},(Vector3){2.38f,.7f,.11f},townWood);
    for(int n=0;n<10;n++)
        village_box(mesh,(Vector3){-1.171f+n*.26f,2.34f,0},(Vector3){.26f,.09f,1.65f},
                    n%2?villageTeal:villageCream);
    for(int n=-2;n<=2;n++)village_loaf(mesh,(Vector3){n*.44f,1.09f,-.17f},1);
}

static void village_scale(TownMesh *mesh) {
    village_box(mesh,(Vector3){0,.055f,0},(Vector3){.43f,.11f,.51f},townWood);
    town_tube(mesh,(Vector3){0,.11f,0},(Vector3){0,.78f,0},.045f,.042f,villageSteel);
    town_tube(mesh,(Vector3){-.42f,.75f,0},(Vector3){.42f,.75f,0},.023f,.023f,villageSteel);
    for(int side=-1;side<=1;side+=2){
        Vector3 pan={side*.39f,.40f,0},top={side*.40f,.75f,0};
        for(int k=0;k<3;k++){
            float angle=k*2*PI/3;
            town_tube(mesh,top,v_add(pan,(Vector3){.147f*cosf(angle),.03f,.147f*sinf(angle)}),.008f,.008f,villageCream);
        }
        town_tube(mesh,pan,v_add(pan,(Vector3){0,.04f,0}),.13f,.156f,villageCream);
    }
}

static void village_watering_can(TownMesh *mesh) {
    town_tube(mesh,(Vector3){-.07f,.025f,0},(Vector3){-.07f,.29f,0},.17f,.18f,villageTeal);
    town_tube(mesh,(Vector3){-.07f,.29f,0},(Vector3){-.07f,.31f,0},.095f,.095f,villageIron);
    town_tube(mesh,(Vector3){.06f,.12f,0},(Vector3){.36f,.31f,0},.053f,.028f,villageTeal);
    town_tube(mesh,(Vector3){.36f,.31f,0},(Vector3){.39f,.33f,0},.061f,.065f,villageSteel);
    town_tube(mesh,(Vector3){-.23f,.08f,0},(Vector3){-.37f,.14f,0},.028f,.028f,villageSteel);
    town_tube(mesh,(Vector3){-.37f,.14f,0},(Vector3){-.37f,.31f,0},.028f,.028f,villageSteel);
    town_tube(mesh,(Vector3){-.37f,.31f,0},(Vector3){-.16f,.28f,0},.028f,.028f,villageSteel);
}

static void village_produce_tray(TownMesh *mesh) {
    village_box(mesh,(Vector3){0,.046f,0},(Vector3){1.02f,.09f,.76f},townWood);
    for(int side=-1;side<=1;side+=2){
        village_box(mesh,(Vector3){side*.488f,.12f,0},(Vector3){.071f,.15f,.76f},townWood);
        village_box(mesh,(Vector3){0,.12f,side*.35f},(Vector3){1.02f,.15f,.071f},townWood);
    }
    for(int n=0;n<6;n++){
        Color produce=n%2?(Color){190,102,52,255}:(Color){106,146,62,255};
        town_bush(mesh,(Vector3){(n%3-1)*.28f,.207f,n<3?-.14f:.14f},
                  (Vector3){.25f,.19f,.23f},produce);
    }
}

static void village_stools(TownMesh *mesh) {
    for(int side=-1;side<=1;side+=2){
        float center=side*.50f;
        for(int x=-1;x<=1;x+=2)for(int z=-1;z<=1;z+=2)
            village_box(mesh,(Vector3){center+x*.24f,.246f,z*.24f},(Vector3){.09f,.49f,.09f},townWood);
        village_box(mesh,(Vector3){center,.51f,0},(Vector3){.72f,.09f,.69f},townWood);
        village_box(mesh,(Vector3){center,.598f,0},(Vector3){.66f,.086f,.65f},side>0?villageTeal:(Color){141,86,65,255});
    }
}

static void village_small_prop(TownMesh *mesh,int id) {
    switch(id){
        case VILLAGE_BREAD:
            village_loaf(mesh,(Vector3){-.25f,.118f,0},1);
            village_loaf(mesh,(Vector3){.25f,.106f,-.02f},.92f);
            break;
        case VILLAGE_BARTER_SCRAP:
            village_box(mesh,(Vector3){-.08f,.08f,.05f},(Vector3){.39f,.152f,.32f},villageSteel);
            village_box(mesh,(Vector3){.125f,.22f,-.11f},(Vector3){.34f,.23f,.34f},villageIron);
            village_box(mesh,(Vector3){-.19f,.15f,.14f},(Vector3){.15f,.19f,.29f},villageCream);
            break;
        case VILLAGE_MALLET:
            town_tube(mesh,(Vector3){-.40f,.062f,0},(Vector3){.26f,.062f,0},.049f,.047f,townWood);
            village_box(mesh,(Vector3){.26f,.10f,0},(Vector3){.246f,.193f,.30f},villageSteel);
            break;
        case VILLAGE_PATH:
            for(int n=0;n<5;n++){
                float z=n%2?.10f:-.10f;
                village_box(mesh,(Vector3){(n-2)*.62f,.069f,z},(Vector3){.59f,.135f,.66f},
                            n%2?(Color){121,140,132,255}:(Color){152,154,135,255});
            }
            break;
        case VILLAGE_RUG:
            village_box(mesh,(Vector3){0,.021f,0},(Vector3){2.24f,.04f,1.56f},villageTeal);
            for(int n=-2;n<=2;n++)
                village_box(mesh,(Vector3){n*.40f,.044f,0},(Vector3){.052f,.006f,1.52f},villageCream);
            break;
        case VILLAGE_CUPS:
            for(int n=-1;n<=1;n++){
                Vector3 foot={n*.27f,.02f,n%2?-.04f:.035f},lip=foot;lip.y=.245f;
                town_tube(mesh,foot,lip,.076f,.10f,villageCream);
                town_tube(mesh,lip,v_add(lip,(Vector3){0,.004f,0}),.075f,.075f,(Color){111,78,49,255});
            }
            break;
        case VILLAGE_SPOONS:
            for(int n=-1;n<=1;n++){
                float z=n*.157f,d=n%2?.065f:-.06f;
                town_tube(mesh,(Vector3){-.325f+d,.042f,z},(Vector3){.12f+d,.051f,z},.025f,.020f,villageSteel);
                town_bush(mesh,(Vector3){.208f+d,.051f,z},(Vector3){.21f,.069f,.134f},villageCream);
            }
            break;
    }
}

static void village_visuals_init(void) {
    if(villageModelsReady)return;
    for(int id=0;id<VILLAGE_COUNT;id++){
        TownMesh parts[T_COUNT]={0};
        TownMesh *mesh=&parts[T_WOOD];
        switch(id){
            case VILLAGE_DOOR: village_round_panel(mesh,true); break;
            case VILLAGE_WINDOW: village_round_panel(mesh,false); break;
            case VILLAGE_PLANTER:
                village_box(mesh,(Vector3){0,.13f,0},(Vector3){1.5f,.25f,.66f},townWood);
                village_box(mesh,(Vector3){0,.258f,0},(Vector3){1.34f,.025f,.53f},(Color){61,44,31,255});
                for(int k=0;k<5;k++)town_plant(mesh,(Vector3){(k-2)*.26f,.27f,0},k,.87f,true);
                break;
            case VILLAGE_LANTERN:
                village_box(mesh,(Vector3){0,.07f,0},(Vector3){.51f,.14f,.52f},(Color){135,129,110,255});
                village_box(mesh,(Vector3){0,.82f,.14f},(Vector3){.095f,1.56f,.095f},townWood);
                village_box(mesh,(Vector3){0,1.59f,0},(Vector3){.082f,.071f,.36f},townWood);
                town_lantern(parts,(Vector3){0,1.32f,-.09f});
                break;
            case VILLAGE_CRATES:
                town_crate(parts,(Vector3){0,.44f,0},1.06f);
                town_crate(parts,(Vector3){-.12f,1.11f,-.03f},.67f);
                break;
            case VILLAGE_WORKBENCH: village_workbench(mesh); break;
            case VILLAGE_AWNING: village_awning(mesh); break;
            case VILLAGE_TABLE: village_feast(mesh); break;
            case VILLAGE_WHEEL: village_wheel(mesh); break;
            case VILLAGE_CABLE: village_cable(mesh); break;
            case VILLAGE_BOOKSHELF: village_bookshelf(mesh); break;
            case VILLAGE_CHAIR: village_chair(mesh); break;
            case VILLAGE_BOOK: village_book(mesh); break;
            case VILLAGE_PORCH: village_porch(mesh); break;
            case VILLAGE_FIREWOOD: village_firewood(mesh); break;
            case VILLAGE_VINES: village_vines(mesh); break;
            case VILLAGE_LANTERN_STRING: village_hanging_line(parts,true); break;
            case VILLAGE_CLOTHESLINE: village_hanging_line(parts,false); break;
            case VILLAGE_BREAD_STALL: village_bread_stall(mesh); break;
            case VILLAGE_SCALE: village_scale(mesh); break;
            case VILLAGE_WATERING_CAN: village_watering_can(mesh); break;
            case VILLAGE_PRODUCE_TRAY: village_produce_tray(mesh); break;
            case VILLAGE_STOOLS: village_stools(mesh); break;
            default: village_small_prop(mesh,id); break;
        }
        for(int m=0;m<T_COUNT;m++)if(m!=T_WOOD){
            TownMesh *part=&parts[m];
            for(int i=0;i<part->count;i+=3){
                Vector3 v[3];
                Color color;
                memcpy(v,&part->v[i*3],sizeof(v));
                memcpy(&color,&part->c[i*4],sizeof(color));
                town_tri(mesh,v[0],v[1],v[2],color);
            }
            free(part->v);free(part->n);free(part->c);
        }
        villageModels[id]=town_mesh_upload(mesh);
    }
    villageModelsReady=true;
}

static void village_visuals_shutdown(void) {
    if(!villageModelsReady)return;
    for(int id=0;id<VILLAGE_COUNT;id++)UnloadModel(villageModels[id]);
    villageModelsReady=false;
}

static void village_draw_burst(int id) {
    const VillageProp *prop=&villageProps[id];
    float age=VILLAGE_BURST_SECONDS-villageBurst[id];
    for(int i=0;i<18;i++){
        float angle=i*2.39996f+id*.63f;
        float hop=.7f+(i%5)*.16f;
        Vector3 at=prop->position;
        at.x+=cosf(angle)*age*hop*1.5f;
        at.z+=sinf(angle)*age*hop*1.5f;
        at.y=fmaxf(.04f,prop->size.y*(.3f+(i%4)*.16f)+age*(hop-age*2.6f));
        float size=(.09f+(i%3)*.02f)*villageBurst[id]/VILLAGE_BURST_SECONDS;
        Vector3 tip=v_add(at,(Vector3){cosf(angle+age*8)*size,size,sinf(angle+age*8)*size});
        Vector3 side=v_add(at,(Vector3){-sinf(angle)*size,-size*.4f,cosf(angle)*size});
        Color color=prop->fragments[i%2];
        DrawTriangle3D(at,tip,side,color);
        DrawTriangle3D(at,side,tip,color);
    }
}

static void village_draw(void) {
    if(!village_enabled() || (netTransport.role==NET_ROLE_CLIENT && !villageRemoteReady))return;
    village_visuals_init();
    for(int id=0;id<VILLAGE_COUNT;id++){
        const VillageProp *prop=&villageProps[id];
        if(!periodic_visible(prop->position,3))continue;
        if(!(villageBroken&(1u<<id)))
            DrawModelEx(villageModels[id],prop->position,(Vector3){0,1,0},prop->yaw,(Vector3){1,1,1},WHITE);
        else if(villageBurst[id]>0)village_draw_burst(id);
    }
}
