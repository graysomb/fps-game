/* Array order is the permanent save/LAN ID and the number on the overhead map. */
enum VillagePropId {
    VILLAGE_DOOR, VILLAGE_PLANTER, VILLAGE_LANTERN, VILLAGE_CRATES,
    VILLAGE_WORKBENCH, VILLAGE_AWNING, VILLAGE_WINDOW, VILLAGE_TABLE,
    VILLAGE_WHEEL, VILLAGE_CABLE, VILLAGE_BOOKSHELF, VILLAGE_CHAIR, VILLAGE_BOOK,
    VILLAGE_PORCH, VILLAGE_FIREWOOD, VILLAGE_VINES, VILLAGE_LANTERN_STRING,
    VILLAGE_BREAD_STALL, VILLAGE_SCALE, VILLAGE_BREAD, VILLAGE_BARTER_SCRAP,
    VILLAGE_WATERING_CAN, VILLAGE_PRODUCE_TRAY, VILLAGE_MALLET, VILLAGE_CLOTHESLINE,
    VILLAGE_PATH, VILLAGE_STOOLS, VILLAGE_RUG, VILLAGE_CUPS, VILLAGE_SPOONS,
    VILLAGE_STEW, VILLAGE_COUNT
};
typedef struct { const char *name; Vector3 size; Color fragments[2]; } VillageProp;
typedef struct { int kind; Vector3 position; float yaw; int support; } VillagePlacement;

static const VillageProp villageProps[VILLAGE_COUNT]={
    {"Round timber door",{1.95f,2.1f,.46f},{{135,90,48,255},{153,144,117,255}}},
    {"Flower planter",{1.5f,.74f,.67f},{{100,129,63,255},{224,158,98,255}}},
    {"Amber lantern",{.52f,1.85f,.52f},{{231,172,76,255},{83,89,80,255}}},
    {"Slatted crates",{1.15f,1.49f,.96f},{{144,100,55,255},{92,59,37,255}}},
    {"Salvage workbench",{1.95f,1.72f,.9f},{{123,80,48,255},{142,168,167,255}}},
    {"Striped awning",{2.35f,2.28f,1.4f},{{169,111,73,255},{221,183,133,255}}},
    {"Round amber window",{1.65f,1.86f,.54f},{{230,165,81,255},{146,138,112,255}}},
    {"Feast table",{1.63f,.666f,.89f},{{129,87,54,255},{178,150,101,255}}},
    {"Hand-crank wheel",{1.04f,1.53f,.65f},{{207,183,129,255},{138,158,157,255}}},
    {"Trailing power cable",{4.0f,.16f,.86f},{{87,99,101,255},{157,145,97,255}}},
    {"Bookshelf",{1.8f,2.02f,.67f},{{141,95,56,255},{223,201,156,255}}},
    {"Reading chair",{.91f,1.12f,.92f},{{125,86,51,255},{92,132,126,255}}},
    {"Open book",{.53f,.12f,.36f},{{220,207,169,255},{112,71,44,255}}},
    {"Plank porch",{2.8f,.88f,2.05f},{{148,104,66,255},{101,67,44,255}}},
    {"Stacked firewood",{1.39f,.80f,.87f},{{118,78,44,255},{182,138,85,255}}},
    {"Hanging vines",{1.62f,2.15f,.53f},{{79,126,56,255},{146,100,59,255}}},
    {"String of lanterns",{3.8f,2.03f,.71f},{{245,180,81,255},{70,80,82,255}}},
    {"Striped bread stall",{2.62f,2.42f,1.66f},{{220,201,164,255},{93,142,133,255}}},
    {"Two-pan balance scale",{1.16f,.87f,.65f},{{154,175,177,255},{191,154,96,255}}},
    {"Bread loaves",{.98f,.26f,.55f},{{201,136,61,255},{234,189,102,255}}},
    {"Barter scrap",{.59f,.35f,.58f},{{127,149,156,255},{158,117,78,255}}},
    {"Watering can",{.84f,.44f,.49f},{{116,164,160,255},{79,110,118,255}}},
    {"Produce tray",{1.09f,.33f,.80f},{{198,110,51,255},{114,149,72,255}}},
    {"Mallet",{.83f,.20f,.31f},{{138,92,51,255},{144,165,169,255}}},
    {"Clothesline",{3.3f,2.17f,.63f},{{139,172,174,255},{225,199,156,255}}},
    {"Stepping-stone path",{3.1f,.14f,.91f},{{135,149,143,255},{173,175,150,255}}},
    {"Cushioned stools",{1.80f,.65f,.71f},{{130,90,57,255},{80,127,128,255}}},
    {"Striped rug",{2.25f,.055f,1.60f},{{83,131,133,255},{191,156,110,255}}},
    {"Cups",{.81f,.27f,.39f},{{179,152,106,255},{227,191,113,255}}},
    {"Spoons",{.80f,.12f,.53f},{{162,181,179,255},{200,165,112,255}}},
    {"Camp stew",{.94f,.47f,.94f},{{70,73,77,255},{176,91,22,255}}},
};

/* Placement index is the permanent save and LAN ID. */
static const VillagePlacement villagePlacements[]={
    {VILLAGE_DOOR,{-2.55,0,29.72},0,-1},
    {VILLAGE_PLANTER,{16,0,9.1},0,-1},
    {VILLAGE_LANTERN,{-4.15,0,28.55},0,-1},
    {VILLAGE_CRATES,{-23.5,0,-1.8},0,-1},
    {VILLAGE_WORKBENCH,{12.5,0,11.7},0,-1},
    {VILLAGE_AWNING,{-2.55,0,28.71},0,-1},
    {VILLAGE_WINDOW,{1.1,0,29.69},0,-1},
    {VILLAGE_TABLE,{3.9,2.05,1.6},0,-1},
    {VILLAGE_WHEEL,{-22,0,-26.3},0,-1},
    {VILLAGE_CABLE,{-19.65,0,-26.6},0,-1},
    {VILLAGE_BOOKSHELF,{-18,0,-26.1},0,-1},
    {VILLAGE_CHAIR,{-17.8,0,-27.55},0,-1},
    {VILLAGE_BOOK,{-17.8,0.64,-27.6},0,VILLAGE_CHAIR},
    {VILLAGE_PORCH,{-2.55,0,28.52},0,-1},
    {VILLAGE_FIREWOOD,{2.45,0,29.41},0,-1},
    {VILLAGE_VINES,{3.66,0,29.68},0,-1},
    {VILLAGE_LANTERN_STRING,{4,2,3.5},0,-1},
    {VILLAGE_BREAD_STALL,{-21,0,-1.8},0,-1},
    {VILLAGE_SCALE,{-21.55,0.985,-1.89},0,VILLAGE_BREAD_STALL},
    {VILLAGE_BREAD,{-20.49,0.985,-1.95},0,VILLAGE_BREAD_STALL},
    {VILLAGE_BARTER_SCRAP,{-21.08,0.985,-1.4},0,VILLAGE_BREAD_STALL},
    {VILLAGE_WATERING_CAN,{15,0,9.35},0,-1},
    {VILLAGE_PRODUCE_TRAY,{14.55,0,10.6},0,-1},
    {VILLAGE_MALLET,{12,0.8,11.5},0,VILLAGE_WORKBENCH},
    {VILLAGE_CLOTHESLINE,{16,0,7.9},0,-1},
    {VILLAGE_PATH,{-2.6,0,26.95},0,-1},
    {VILLAGE_STOOLS,{3.9,2.05,0.6},0,-1},
    {VILLAGE_RUG,{3.9,2,1.43},0,-1},
    {VILLAGE_CUPS,{3.67,2.72,1.67},0,VILLAGE_TABLE},
    {VILLAGE_SPOONS,{4.37,2.72,1.49},0,VILLAGE_TABLE},
    /* Laundry court */
    {VILLAGE_WINDOW,{22,0,-26},0,-1},
    {VILLAGE_CLOTHESLINE,{21,0,-27.4},0,-1},
    {VILLAGE_WATERING_CAN,{22.9,0,-27.4},0,-1},
    {VILLAGE_VINES,{23.8,0,-26},0,-1},
    /* Tool exchange */
    {VILLAGE_WORKBENCH,{21,0,1.6},0,-1},
    {VILLAGE_SCALE,{20.65,0.8,1.47},0,34},
    {VILLAGE_MALLET,{21.56,0.8,1.45},0,34},
    {VILLAGE_BARTER_SCRAP,{22.4,0,1.5},0,-1},
    /* West bakehouse */
    {VILLAGE_DOOR,{-30.22,0,-0.2},270,-1},
    {VILLAGE_TABLE,{-29.65,0,2.54},270,-1},
    {VILLAGE_BREAD,{-29.65,0.67,2.54},270,39},
    {VILLAGE_FIREWOOD,{-29.98,0,-2.38},270,-1},
    /* North gate desk */
    {VILLAGE_TABLE,{2.8,0,-28.07},180,-1},
    {VILLAGE_BOOK,{2.53,0.67,-28.12},180,42},
    {VILLAGE_CHAIR,{2.83,0,-26.98},180,-1},
    {VILLAGE_LANTERN,{-3.65,0,-28.38},180,-1},
    /* Tea garden */
    {VILLAGE_TABLE,{-3.6,0,22},0,-1},
    {VILLAGE_CUPS,{-3.6,0.67,22},0,46},
    {VILLAGE_STOOLS,{-3.7,0,20.9},0,-1},
    {VILLAGE_VINES,{-3.6,0,22.8},0,-1},
    /* Timber yard */
    {VILLAGE_WHEEL,{-22,0,26.35},180,-1},
    {VILLAGE_CABLE,{-19.7,0,26.65},0,-1},
    {VILLAGE_FIREWOOD,{-24,0,26.7},180,-1},
    {VILLAGE_CRATES,{-25.2,0,27.05},180,-1},
    /* Lantern guesthouse */
    {VILLAGE_DOOR,{31.22,0,-1.4},90,-1},
    {VILLAGE_PORCH,{29.97,0,-1.4},90,-1},
    {VILLAGE_RUG,{29.97,0.212,-1.4},90,55},
    {VILLAGE_LANTERN_STRING,{28.77,0,-0.95},90,-1},
    {VILLAGE_PLANTER,{30.25,0,1.14},90,-1},
    /* North gate desk entrance; appended to preserve saved prop IDs. */
    {VILLAGE_DOOR,{-2.19,0,-28.72},180,-1},
    {VILLAGE_STEW,{5.25,2,1.65},0,-1},
};
enum { VILLAGE_STEW_INSTANCE=60, VILLAGE_INSTANCES=sizeof(villagePlacements)/sizeof(villagePlacements[0]) };
_Static_assert(VILLAGE_INSTANCES<64,"Village destruction mask exhausted");
#define VILLAGE_ALL ((UINT64_C(1)<<VILLAGE_INSTANCES)-1)
static uint64_t villageBroken;
static float villageBurst[VILLAGE_INSTANCES];
static bool villageSaveDirty, villageRemoteReady;
static void village_draw(void);
static void village_visuals_shutdown(void);
static void village_flush_save(void);

/* Nonzero only during a standard enemy's swing at a particular prop. */
static int villageSwingTarget[MAX_COMBATANTS];
static bool village_finish_swing(int slot);
static void village_stomp(int slot);

#define VILLAGE_STEW_BIT (UINT64_C(1)<<VILLAGE_STEW_INSTANCE)
static bool village_enabled(void);
static Vector3 village_position(int id);
static void village_restock_stew(void);
