/* A half-metre masonry and bedrock field. Later courses can cut or replace
   earlier ones, including the rooms cut into the two abutments. */
enum { SW_RADIUS=72, SW_WIDTH=SW_RADIUS*2, SW_HEIGHT=80 };
enum {
    SW_AIR, SW_ROCK, SW_SHALE, SW_LICHEN, SW_ASHLAR, SW_COPING,
    SW_DARK, SW_METAL, SW_PATINA, SW_BRASS, SW_WOOD, SW_CANVAS,
    SW_LIGHT, SW_WINDOW, SW_DRIP, SW_MOSS, SW_FRAME, SW_VAULT=128
};
typedef unsigned char SpillwayField[SW_HEIGHT][SW_WIDTH][SW_WIDTH];

static void sw_put(SpillwayField *f,int x,int y,int z,int mat)
{
    if (abs(x) < SW_RADIUS && abs(z) < SW_RADIUS && y >= 0 && y < SW_HEIGHT)
        (*f)[y][z+SW_RADIUS][x+SW_RADIUS] = mat;
}

static void sw_box(SpillwayField *f,int x0,int x1,int y0,int y1,int z0,int z1,int mat)
{
    for (int y=y0;y<=y1;y++)
        for (int z=z0;z<=z1;z++)
            for (int x=x0;x<=x1;x++) sw_put(f,x,y,z,mat);
}

static void sw_banks(SpillwayField *f)
{
    for (int z=-71;z<=71;z++) {
        int top=20-clampi((z+1)/2,0,12);
        for (int x=-71;x<=71;x++) {
            int a=abs(x);
            float seam=2.2f*sinf(z*.091f+x*.044f)+1.6f*sinf(z*.18f-x*.11f);
            int rim=31+(int)seam;
            int crown=top-clampi((a-48)*2/3,0,top);
            if (a>49) {
                float ridge=0.6f+0.28f*sinf(z*.079f+x*.05f)+0.12f*sinf(z*.22f);
                int shoulder=10+(int)((a-50)*ridge);
                crown=crown>shoulder ? crown : shoulder;
            }
            if (z < -56) crown-=clampi((-56-z)/2,0,6);
            /* The west muster court fits the four cache gates. Its end
               terraces merge back into the natural escarpment. */
            if (x<0 && z>=-50 && z<=-10) {
                int approach=clampi(z<-41 ? z+50 : -10-z,0,8);
                if (a>=31-approach && a<=51+approach) crown=20;
                if (rim>31-approach) rim=31-approach;
            }
            for (int y=0;y<crown;y++) {
                int cliff=rim-(top-y)/4+(int)(1.5f*sinf(y*.67f+z*.12f));
                if (a < cliff) continue;
                int band=(y+(z+72)/15+(int)seam+80)%8;
                int paint=band<2 ? SW_SHALE : SW_ROCK;
                if (y==crown-1) paint=a>=36 && a<=49 ? SW_ASHLAR :
                    (sinf(x*.24f+z*.21f)+sinf(z*.39f)>.35f ? SW_LICHEN : SW_SHALE);
                sw_put(f,x,y,z,paint);
            }
        }
    }
}

/* The inclined dam face is continuous across both cliffs. Arched outlets
   widen towards the tailrace; the jambs continue down as battered piers. */
static void sw_dam(SpillwayField *f)
{
    for (int x=-71;x<=71;x++) {
        int bay=(x+81)%18-9, d=abs(bay);
        int crown=clampi(51+(abs(x)-25)/9,50,57);
        int spring=17, arch=spring+(int)sqrtf(fmaxf(0,49-d*d))*2;
        for (int y=0;y<=crown;y++) {
            int front=50+y/7+abs(x)/31;
            int depth=5+(crown-y)/9;
            for (int z=front;z<front+depth;z++) {
                if (abs(x)<63 && d<7 && y<arch) continue;
                if (x>12 && x<53 && y>=37 && y<48 &&
                    (x+72)%6>=2 && (x+72)%6<=4 && y<48-abs((x+72)%6-3)) continue;
                int mat=(y>=crown-1 || (y>=arch && y<=arch+2 && d<=7)) ? SW_COPING : SW_ASHLAR;
                if ((y==crown-4 || y==13) && z==front) mat=SW_DARK;
                if (d>=8 && y<crown-4 && z==front) mat=SW_DRIP;
                /* Continuous uprights and arch rings behind the dressed face. */
                if (abs(x)<63 && z>front && z<=front+4 &&
                    (d>=7 || (y>=arch && y<arch+4))) mat=SW_FRAME;
                sw_put(f,x,y,z,mat);
            }
            if (d>=7 && y<crown-4)
                sw_box(f,x,x,y,y,front-1-(crown-y)/10,front,SW_ASHLAR);
        }
        sw_box(f,x,x,crown+1,crown+1,55+abs(x)/31,62+abs(x)/31,SW_COPING);
        if (abs(x)%13<5) sw_box(f,x,x,crown+2,crown+3,56+abs(x)/31,57+abs(x)/31,SW_ASHLAR);
    }
    for (int bay=-1;bay<=1;bay++) {
        int x=18*bay;
        sw_box(f,x-5,x+5,12,13,48,62,SW_PATINA);
        sw_box(f,x-6,x-6,12,15,48,62,SW_COPING);
        sw_box(f,x+6,x+6,12,15,48,62,SW_COPING);
    }
}

/* The crest arches taper into a masonry roadway above the service bridge. */
static void sw_crossings(SpillwayField *f)
{
    for (int x=-38;x<=38;x++) {
        int d=abs((x+50)%20-10);
        int opening=4+(int)sqrtf(fmaxf(0,81-d*d))*1.4f;
        for (int y=0;y<18;y++) {
            if (d<9 && y<opening) continue;
            int batter=(18-y)/5;
            sw_box(f,x,x,y,y,-16-batter,-4+batter,
                   d<9 && y<=opening+1 ? SW_COPING : SW_ASHLAR);
        }
        sw_box(f,x,x,18,19,-18,-2,SW_COPING);
        sw_box(f,x,x,19,19,-17,-3,SW_ASHLAR);
        /* Twin ribs follow the masonry arch up into the deck. */
        for (int z=-16;z<=-4;z+=8)
            sw_box(f,x,x,d<9 ? opening : 0,19,z,z+3,SW_FRAME);
        for (int z=-18;abs(x)<28 && z<=-2;z+=16) {
            if (z==-18 || abs(x)>3) sw_put(f,x,20,z,SW_DARK);
            if (abs(x)>3 && x%9==0) sw_box(f,x,x+1,20,22,z,z,SW_COPING);
        }
        // The through deck bridges both expansion joints. The side landing can release.
        if (x==-8 || x==9) {
            sw_box(f,x,x,6,7,27,33,SW_METAL);
            continue;
        }
        if (x>-8 && x<9) {
            // A broad riverbed pier doubles as the maintenance landing.
            sw_box(f,x,x,0,7,18,25,SW_FRAME);
            sw_box(f,x,x,0,7,27,38,SW_FRAME);
            continue;
        }
        sw_box(f,x,x,6,7,27,33,SW_METAL);
        if (x%7==0) sw_box(f,x,x,5,6,26,34,SW_DARK);
        sw_box(f,x,x,4,7,27,28,SW_FRAME);
        sw_box(f,x,x,4,7,32,33,SW_FRAME);
        for (int z=26;z<=34;z+=8) {
            if (x%7==0) sw_box(f,x,x,7,9,z,z,SW_BRASS);
            sw_put(f,x,9,z,SW_METAL);
        }
        if (abs(abs(x)-18)<=1) sw_box(f,x,x,0,5,27,33,SW_FRAME);
    }
}

/* Adapt the sculptors' original profiles to the dimensions of the dam:
   the guardian is a relief on the western bastion; the east needle rises
   out of the terraced machine house. */
static int sw_landmark_material(int p)
{
    static const unsigned char stone[]={
        SW_AIR,SW_DARK,SW_ASHLAR,SW_COPING,SW_COPING,SW_DARK,SW_DRIP,
        SW_WINDOW,SW_METAL,SW_BRASS,SW_COPING,SW_WOOD,SW_CANVAS,
        SW_PATINA,SW_PATINA,SW_ASHLAR,SW_DRIP,SW_ASHLAR
    };
    return stone[p];
}

static void sw_bastions(SpillwayField *f)
{
    for (int y=0;y<57;y++) {
        int taper=y/8;
        int west=-55;
        sw_box(f,west-12+taper,west+12-taper,y,y,5+taper/2,23,SW_ROCK);
        for (int x=-15;x<=15;x++)
            for (int z=-6;z<=7;z++) {
                int paint=landmark_paint(8,x/2,y*2/5,z/2);
                if (paint) sw_put(f,west+x,y+5,3+z,sw_landmark_material(paint));
            }
    }
    /* Recut the helmet and face at full resolution: the brow shades recessed
       eyes, with a projecting nasal ridge, cheek guards and a split collar. */
    for (int y=41;y<=63;y++) {
        int h=y-41, radius=h<3 ? 4+h : h<17 ? 7 : 7-(h-16)/2;
        for (int x=-radius;x<=radius;x++) {
            int a=abs(x), face=-3+a*a/11;
            int mat=h>=16 ? SW_SHALE : SW_ASHLAR;
            if (h>=12 && h<=15) {
                face-=2-a/4;
                if (h==12 && a>=2 && a<=5) { face+=2; mat=SW_DARK; }
            }
            if (h>=6 && h<=13 && a<=1) face-=3;
            if (h>=4 && h<=6 && a<=3) face+=1;
            if (a>=5 && h<10) { face-=1; mat=SW_COPING; }
            sw_box(f,-55+x,-55+x,y,y,face,10,mat);
        }
    }
    int east=55;
    for (int y=0;y<=34;y++) {
        int r=18-y/3;
        for (int x=-r;x<=r;x++)
            for (int z=-r;z<=r;z++) {
                if (abs(x)+abs(z)>r+r/2) continue;
                if (y<24 && y>12 && abs(z)<=4 && x<0) continue;
                int mat=y%6==5 ? SW_COPING : SW_ASHLAR;
                if (abs(x)+abs(z)==r+r/2) mat=SW_PATINA;
                sw_put(f,east+x,y,z+3,mat);
            }
    }
    sw_box(f,42,59,19,19,-14,-6,SW_COPING);
    sw_box(f,39,58,20,26,-14,-6,SW_AIR);
    sw_box(f,59,59,20,27,-14,-6,SW_DARK);
    sw_box(f,47,59,26,27,-12,-8,SW_ASHLAR);
    sw_box(f,58,58,22,24,-12,-8,SW_WINDOW);
    /* Split the crown into two raked stone fins. A narrow verdigris seam
       leads up each face from the retaining courses below. */
    for (int h=0;h<41;h++) {
        for (int side=-1;side<=1;side+=2) {
            int height=side<0 ? 35 : 41;
            if (h>=height) continue;
            int half=(height-h+5)/9;
            int cx=east+side*(4-h/15);
            for (int x=-half;x<=half;x++) {
                int reach=half+2-abs(x)/2;
                for (int z=-reach;z<=reach;z++) {
                    int paint=(x==0 && z==-reach) ? SW_PATINA : SW_ASHLAR;
                    if (x==side*half) paint=SW_COPING;
                    sw_put(f,cx+x,34+h,3+z+h/12,paint);
                }
            }
        }
    }
    /* The round valve housing breaks through the front of the main wall.
       The crown remains embedded behind the arch ring. */
    for (int y=0;y<21;y++)
        for (int x=-12;x<=12;x++)
            for (int z=-11;z<=2;z++) {
                int p=landmark_paint(4,x,y,z);
                if (p) sw_put(f,x+8,y+29,z+57,sw_landmark_material(p));
            }
}

/* Rooms open directly onto a balcony cut into the cliff. Warm windows,
   canvas hoods and timber framing share the surrounding masonry. */
static void sw_gallery(SpillwayField *f)
{
    for (int z=-27;z<=32;z++) {
        int bay=(z+30)%11;
        if (z>=-2) {
            sw_box(f,-34,-27,7,7,z,z,SW_ASHLAR);
            sw_box(f,-34,-27,8,12,z,z,SW_AIR);
            if (z<24) {
                if (bay==0) sw_box(f,-27,-27,8,9,z,z,SW_COPING);
                sw_put(f,-27,9,z,SW_METAL);
            }
            continue;
        }
        sw_box(f,-43,-27,7,7,z,z,SW_ASHLAR);
        sw_box(f,-42,-27,8,13,z,z,SW_AIR);
        sw_box(f,-43,-43,8,13,z,z,SW_DARK);
        sw_box(f,-42,-32,14,15,z,z,SW_ASHLAR);
        if (bay<2) sw_box(f,-41,-33,8,13,z,z,SW_ASHLAR);
        if (bay==2 || bay==9) sw_box(f,-35,-35,8,13,z,z,SW_WOOD);
        if (bay>=3 && bay<=8) {
            sw_put(f,-42,11,z,SW_LIGHT);
            sw_box(f,-35,-32,13,13,z,z,SW_WOOD);
            sw_box(f,-32,-30,12,12,z,z,SW_CANVAS);
        }
        if (bay==0) sw_box(f,-27,-27,8,9,z,z,SW_COPING);
        sw_put(f,-27,9,z,SW_METAL);
        if (z%7==0) sw_box(f,-33,-28,6,6,z,z,SW_DARK);
    }
}

/* Excavate the buried mass into drainage vaults, retaining two courses
   on exposed faces and spaced piers inside. SW_VAULT stays nonzero during
   the pass so later tests see the original solid field. */
static void sw_drainage_vaults(SpillwayField *f)
{
    for (int y=0;y<SW_HEIGHT-2;y++) {
        for (int z=-69;z<70;z++) for (int x=-69;x<70;x++) {
            if (abs(x)%16==0 && (z+80)%18<=2) continue;
            int i=x+SW_RADIUS,k=z+SW_RADIUS;
            if (!(*f)[y][k][i] || (*f)[y][k][i]==SW_FRAME) continue;
            bool buried=(*f)[y+1][k][i] && (*f)[y+2][k][i] &&
                        (y<2 || (*f)[y-2][k][i]) &&
                        (*f)[y][k][i-2] && (*f)[y][k][i+2] &&
                        (*f)[y][k-2][i] && (*f)[y][k+2][i] &&
                        (*f)[y][k][i-1] && (*f)[y][k][i+1] &&
                        (*f)[y][k-1][i] && (*f)[y][k+1][i] &&
                        (!y || (*f)[y-1][k][i]);
            if (buried) (*f)[y][k][i]=SW_VAULT;
        }
    }
}

/* Seepage runs down from coping joints and around the splash band of the
   outlets. Only weather the first occupied course on the sloping face. */
static void sw_weathering(SpillwayField *f)
{
    for (int x=-68;x<=68;x++) {
        int crown=clampi(51+(abs(x)-25)/9,50,57);
        int bay=abs((x+81)%18-9);
        int spring=17+(int)sqrtf(fmaxf(0,49-bay*bay))*2;
        float joint=sinf(x*.53f)+.72f*sinf(x*.21f+.8f);
        int run=(int)(9+7*joint);
        for (int y=8;y<crown;y++) {
            int underCap=crown-y;
            int underArch=spring+6-y;
            bool wet=underCap<run && joint>-.45f;
            bool spray=underArch>0 && underArch<6 && sinf(x*.41f+y*.21f)>.1f;
            if (!wet && !spray) continue;
            int front=50+y/7+abs(x)/31;
            for (int z=front-7;z<=front;z++) {
                unsigned char *cell=&(*f)[y][z+SW_RADIUS][x+SW_RADIUS];
                if (!*cell) continue;
                if (*cell==SW_ASHLAR || *cell==SW_DRIP || *cell==SW_COPING) {
                    *cell=(spray || (joint>.68f && underCap<run/2)) ? SW_LICHEN : SW_DRIP;
                    if (joint>1.1f && (underCap<4 || underArch==2)) {
                        sw_put(f,x,y,z-1,SW_MOSS);
                        if (x%4==0) sw_put(f,x,y-1,z-1,SW_LICHEN);
                    }
                }
                break;
            }
        }
    }
    for (int z=-26;z<=20;z++) {
        int stem=abs((z+31)%17-5);
        if (stem>2) continue;
        sw_put(f,-26,7,z,SW_MOSS);
        int length=stem==0 ? 5 : 3-stem;
        for (int y=7-length;y<7;y++)
            sw_put(f,-26,y,z+(y<=3),y%4==0 ? SW_MOSS : SW_LICHEN);
    }
}

static Color sw_color(int mat,int x,int y,int z)
{
    static const Color colors[]={
        {0},{87,87,81,255},{103,102,88,255},{100,104,65,255},
        {162,153,129,255},{196,181,145,255},{79,79,71,255},
        {105,113,109,255},{72,134,128,255},{181,145,87,255},
        {103,72,51,255},{184,119,66,255},{255,185,86,255},
        {71,109,111,255},{125,119,100,255},{120,126,74,255},{88,107,109,255}
    };
    Color c=colors[mat];
    unsigned int block=(unsigned)((x+80+(y%4)*2)/4)*73856093u ^
                       (unsigned)(y/2)*19349663u ^ (unsigned)((z+80)/4)*83492791u;
    int grain=(int)(block%15)-7;
    c.r=clampi(c.r+grain,0,255); c.g=clampi(c.g+grain,0,255); c.b=clampi(c.b+grain,0,255);
    return c;
}

/* Keep the traversable stonework and load paths fixed. Trim, equipment,
   parapets and the expansion-jointed side landing can still release. */
static int sw_voxel_material(int x,int y,int z,int paint)
{
    if (x>=-7 && x<=8 && z>=18 && z<=25 && y<=7 && paint==SW_FRAME)
        return VOXEL_TYPE_STRUCTURAL;
    if (paint==SW_FRAME || paint==SW_ROCK || paint==SW_SHALE ||
        paint==SW_ASHLAR || paint==SW_LICHEN ||
        (y<=7 && z>=27 && z<=33) ||
        (y<=19 && z>=-18 && z<=-2) ||
        (paint==SW_COPING && abs(x)>=27 && y<=20))
        return VOXEL_TYPE_BEDROCK;
    return VOXEL_TYPE_SOLID;
}

static CmMap *seven_arches_map(void)
{
    CmMap *m=cm_new();
    SpillwayField *field=calloc(1,sizeof(*field));
    if (!m || !field) goto fail;
    strcpy(m->name,"The Spillway");
    m->width=72;
    m->periodic=false;
    m->spillway=true;
    sw_banks(field);
    sw_dam(field);
    sw_bastions(field);
    for (int side=-1;side<=1;side+=2) {
        int left=side<0 ? -47 : 32;
        int right=side<0 ? -32 : 47;
        sw_box(field,left,right,18,19,-31,-4,SW_ASHLAR);
        sw_box(field,left,right,20,32,-31,-4,SW_AIR);
    }
    sw_crossings(field);
    sw_gallery(field);
    sw_weathering(field);
    sw_drainage_vaults(field);
    for (int x=-71;x<=71;x++)
        for (int y=0;y<SW_HEIGHT;y++)
            for (int z=-71;z<=71;z++) {
                int mat=(*field)[y][z+SW_RADIUS][x+SW_RADIUS];
                if (mat==SW_AIR || mat==SW_VAULT) continue;
                if (!landmark_add_cell(m,x,y,z,sw_color(mat,x,y,z))) goto fail;
                m->cells[m->count-1].material=sw_voxel_material(x,y,z,mat);
            }
    for (int i=0;i<4;i++)
        m->spawns[m->spawnCount++]=(CmSpawn){{-21+2*(i%2),11,-13+3*(i/2)},-126,CM_PLAYER,0};
    m->spawns[m->spawnCount++]=(CmSpawn){{20,10,-11},0,CM_CAMP,0};
    m->spawns[m->spawnCount++]=(CmSpawn){{20,10.04f,-20},0,CM_BOSS,0};
    const Vector3 entrances[]={{-20,11,-27},{20,11,-26},{-20,5,24},{20,5,24}};
    for (int i=0;i<4;i++) m->spawns[m->spawnCount++]=(CmSpawn){entrances[i],0,CM_ENTRANCE,i};
    const Pickup supplies[]={
        {.pos={-19,11,-5},.type=PICKUP_AMMO}, {.pos={20,11,-15},.type=PICKUP_HEALTH},
        {.pos={-16,5,5},.type=PICKUP_HEALTH}, {.pos={0,5,15},.type=PICKUP_GRENADE},
        {.pos={22,5,19},.type=PICKUP_AMMO}, {.pos={5,11,-5},.type=PICKUP_GRENADE}
    };
    memcpy(m->supplies,supplies,sizeof(supplies));
    m->pickupCount=sizeof(supplies)/sizeof(supplies[0]);
    if (!cm_validate(m)) goto fail;
    free(field);
    return m;
fail:
    free(field);
    cm_free(m);
    return NULL;
}

/* Both decks join the bank paths at x = +/-20 m. Keep pursuits on the
   crossing until the actor reaches the other bank, even past midspan. */
static Vector3 spillway_crossing_target(Vector3 from,Vector3 target)
{
    if (!useCustomMap || !cmRuntime || !cmRuntime->spillway) return target;
    float crossingZ=from.y>7 ? -5 : 15;
    if (from.x*target.x>=0 && (fabsf(from.x)>=19 || fabsf(from.z-crossingZ)>2))
        return target;
    if (fabsf(from.z-crossingZ)>.8f && fabsf(from.x)>14)
        return (Vector3){copysignf(20,from.x),from.y,crossingZ};
    if (fabsf(target.x)<19 && fabsf(target.z-crossingZ)<1) return target;
    return (Vector3){copysignf(20,target.x),from.y,crossingZ};
}
