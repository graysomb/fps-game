/* Array order is the permanent save/LAN ID and the number on the overhead map. */
enum VillagePropId {
    VILLAGE_DOOR, VILLAGE_PLANTER, VILLAGE_LANTERN, VILLAGE_CRATES,
    VILLAGE_WORKBENCH, VILLAGE_AWNING, VILLAGE_WINDOW, VILLAGE_TABLE,
    VILLAGE_WHEEL, VILLAGE_CABLE, VILLAGE_BOOKSHELF, VILLAGE_CHAIR, VILLAGE_BOOK,
    VILLAGE_PORCH, VILLAGE_FIREWOOD, VILLAGE_VINES, VILLAGE_LANTERN_STRING,
    VILLAGE_BREAD_STALL, VILLAGE_SCALE, VILLAGE_BREAD, VILLAGE_BARTER_SCRAP,
    VILLAGE_WATERING_CAN, VILLAGE_PRODUCE_TRAY, VILLAGE_MALLET, VILLAGE_CLOTHESLINE,
    VILLAGE_PATH, VILLAGE_STOOLS, VILLAGE_RUG, VILLAGE_CUPS, VILLAGE_SPOONS,
    VILLAGE_COUNT
};
_Static_assert(VILLAGE_COUNT < 32, "Village prop IDs must fit in the save and LAN mask");
#define VILLAGE_ALL ((1u << VILLAGE_COUNT) - 1u)

typedef struct {
    const char *name;
    Vector3 position;
    Vector3 size;
    float yaw;
    Color fragments[2];
} VillageProp;

static const VillageProp villageProps[VILLAGE_COUNT] = {
    {"Round timber door", {21.5,0,15.16}, {1.95f,2.1f,.46f}, 0, {{135,90,48,255},{153,144,117,255}}},
    {"Flower planter",    {16,0,9.1}, {1.5f,.74f,.67f}, 0, {{100,129,63,255},{224,158,98,255}}},
    {"Amber lantern",      {19.9,0,14}, {.52f,1.85f,.52f}, 0, {{231,172,76,255},{83,89,80,255}}},
    {"Slatted crates",     {-23.5,0,-1.8}, {1.15f,1.49f,.96f}, 0, {{144,100,55,255},{92,59,37,255}}},
    {"Salvage workbench", {12.5,0,11.7}, {1.95f,1.72f,.9f},   0, {{123,80,48,255},{142,168,167,255}}},
    {"Striped awning",    {21.5,0,14.15}, {2.35f,2.28f,1.4f},  0, {{169,111,73,255},{221,183,133,255}}},
    {"Round amber window",{24.15,0,15.15}, {1.65f,1.86f,.54f},   0, {{230,165,81,255},{146,138,112,255}}},
    {"Feast table",        {3.9,2.05,1.6}, {1.63f,.666f,.89f},   0, {{129,87,54,255},{178,150,101,255}}},
    {"Hand-crank wheel",     {-22,0,-26.3}, {1.04f,1.53f,.65f}, 0, {{207,183,129,255},{138,158,157,255}}},
    {"Trailing power cable", {-19.65,0,-26.6},  {4.0f,.16f,.86f},   0, {{87,99,101,255},{157,145,97,255}}},
    {"Bookshelf",            {-18,0,-26.1}, {1.8f,2.02f,.67f},0, {{141,95,56,255},{223,201,156,255}}},
    {"Reading chair",        {-17.8,0,-27.55}, {.91f,1.12f,.92f},0, {{125,86,51,255},{92,132,126,255}}},
    {"Open book",            {-17.8,0.64,-27.6},  {.53f,.12f,.36f}, 0, {{220,207,169,255},{112,71,44,255}}},
    {"Plank porch",          {21.5,0,13.96}, {2.8f,.88f,2.05f},  0, {{148,104,66,255},{101,67,44,255}}},
    {"Stacked firewood",     {18.75,0,14.8}, {1.39f,.80f,.87f},  0, {{118,78,44,255},{182,138,85,255}}},
    {"Hanging vines",        {26.05,0,15.15},  {1.62f,2.15f,.53f}, 0, {{79,126,56,255},{146,100,59,255}}},
    {"String of lanterns",   {4,2,3.5}, {3.8f,2.03f,.71f},0, {{245,180,81,255},{70,80,82,255}}},
    {"Striped bread stall",  {-21,0,-1.8},  {2.62f,2.42f,1.66f},0,{{220,201,164,255},{93,142,133,255}}},
    {"Two-pan balance scale",{-21.55,0.985,-1.89},  {1.16f,.87f,.65f},0, {{154,175,177,255},{191,154,96,255}}},
    {"Bread loaves",         {-20.49,0.985,-1.95},  {.98f,.26f,.55f},0, {{201,136,61,255},{234,189,102,255}}},
    {"Barter scrap",         {-21.08,0.985,-1.4},   {.59f,.35f,.58f},  0, {{127,149,156,255},{158,117,78,255}}},
    {"Watering can",         {15,0,9.35},   {.84f,.44f,.49f},  0, {{116,164,160,255},{79,110,118,255}}},
    {"Produce tray",         {14.55,0,10.6},   {1.09f,.33f,.80f}, 0, {{198,110,51,255},{114,149,72,255}}},
    {"Mallet",               {12,0.8,11.5},    {.83f,.20f,.31f},  0, {{138,92,51,255},{144,165,169,255}}},
    {"Clothesline",          {16,0,7.9},   {3.3f,2.17f,.63f}, 0, {{139,172,174,255},{225,199,156,255}}},
    {"Stepping-stone path",  {18.65,0,12.65},   {3.1f,.14f,.91f},  0, {{135,149,143,255},{173,175,150,255}}},
    {"Cushioned stools",     {3.9,2.05,0.6},  {1.80f,.65f,.71f}, 0, {{130,90,57,255},{80,127,128,255}}},
    {"Striped rug",          {3.9,2,1.43},  {2.25f,.055f,1.60f},0,{{83,131,133,255},{191,156,110,255}}},
    {"Cups",                 {3.67,2.72,1.67},  {.81f,.27f,.39f},  0, {{179,152,106,255},{227,191,113,255}}},
    {"Spoons",               {4.37,2.72,1.49},   {.80f,.12f,.53f},  0, {{162,181,179,255},{200,165,112,255}}},
};

static uint32_t villageBroken;
static float villageBurst[VILLAGE_COUNT];
static bool villageSaveDirty, villageRemoteReady;
static void village_draw(void);
static void village_visuals_shutdown(void);
static void village_flush_save(void);
