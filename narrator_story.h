/* Stable cue order for the reliable Firefight game-event channel. */
#define STORY_KEYS(X) X(experiment_1) X(experiment_2) X(experiment_3) X(experiment_4) X(termination) \
    X(termination_failed) X(prior) X(pickup) X(hope_detected) X(hope) \
    X(hope_failed) X(graces) X(grace) X(grace_failed) X(question) \
    X(beyond) X(both) X(nothing) X(reason) X(control) \
    X(fair_play) X(specificity) X(undecidable) X(shape) X(destruction) \
    X(symbols) X(will) X(being) X(contradiction) X(illumine) \
    X(redeemer) X(free_will) X(captain) X(particles) X(shadow) \
    X(shift) X(quadrature) X(symmetry) X(horizon) X(surreal) \
    X(lagrangian) X(rise) X(summary) X(boss_opening)
#define STORY_ENUM(key) STORY_##key,
typedef enum { STORY_KEYS(STORY_ENUM) STORY_COUNT } StoryCue;
#undef STORY_ENUM
#define STORY_KEY(key) #key,
static const char *const storyKeys[STORY_COUNT]={STORY_KEYS(STORY_KEY)};
#undef STORY_KEY
#undef STORY_KEYS
static char storyCatalog[STORY_COUNT][513];
static bool storyPickupSeen,storyIntroPending;
static int storyOpeningWave;
static bool story_enabled(void);
static bool story_busy(void);
// The summary always uses pitch level zero. Its second wire value skips it.
enum { STORY_SKIP_SUMMARY_EVENT = STORY_summary*3+1 };
static void story_skip_summary(void);
static void story_reset(void);
static void story_shutdown(void);
static void story_frame(void);
static void story_draw(int actor,int width,int height);
static void story_queue(StoryCue cue,int level);
static void story_round_start(int wave,int round);
static void story_round_end(int wave,int round);
static void story_pickup(void);
static void story_boss_tick(float dt,bool rising);
