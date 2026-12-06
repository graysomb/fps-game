/* Civilian targets follow the four decoys in the AI target ID range. */
enum { CIVILIAN_COUNT=6, CIVILIAN_FIRST=MAX_COMBATANTS+MAX_PLAYERS, AI_TARGET_COUNT=CIVILIAN_FIRST+CIVILIAN_COUNT };
typedef struct {Player body;Vector3 remote;float turn;} Civilian;
static Civilian civilians[CIVILIAN_COUNT];
static unsigned civilianDeaths;
static bool civiliansReady;
static bool civilian_alive(int id);
static void civilian_kill(int id);
static void civilian_draw(void);
static BoundingBox civilian_bounds(int id,Vector3 origin);
static bool target_is_civilian(int t){return t>=CIVILIAN_FIRST && t<AI_TARGET_COUNT;}
