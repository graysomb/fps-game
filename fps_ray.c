// Raylib split-screen FPS prototype (port of fps_game.c)
/*
 * # Constructor-Brawler Gameplay Loop
 *
 * ## Core Mechanics:
 * - Matter: A single resource (0-100) replacing Health and Ammo.
 * - Exposed State: When Matter is 0, the player is vulnerable to one-hit kills via Melee or Physics.
 *
 * ## Player Actions:
 * - Melee (Z/M): Short range. Destroys voxels to harvest Matter (+10). 
 *   Applies knockback to enemies. Kills Exposed enemies.
 * - Shoot (LCTRL/RCTRL): Consumes 1 Matter. Deals damage to enemy Matter.
 *   Deals 0 damage to Exposed players.
 * - Build (E/O): Consumes 10 Matter. Places a static voxel.
 * - Gravity Tether (R/P): Hold to grab dynamic voxels or chunks. Release to throw.
 *   High-velocity impacts kill Exposed players.
 *
 * ## Controls:
 * P1 (Keyboard): WASD (Move), F/H/T/G (Look), Space (Jump), LCtrl (Shoot), Z (Melee), E (Build), R (Tether)
 * P2 (Keyboard): IJKL (Move), Arrows (Look), RShift (Jump), RCtrl (Shoot), M (Melee), O (Build), P (Tether)
 * Gamepad: LS (Move), RS (Look), A (Jump), RT (Shoot), B (Melee), RB (Build), LT (Tether)
 * gcc fps_ray.c -o fps_ray.exe   -I /c/raylib/src -L /c/raylib/src   -lraylib -lopengl32 -lgdi32 -lwinmm -lpthread   -static -static-libgcc
 */
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef NOGDI
#define NOGDI
#endif
#ifndef NOUSER
#define NOUSER
#endif
#ifndef NOSOUND
#define NOSOUND
#endif
#endif

#include "raylib.h"
#if defined(__APPLE__)
#include "macos/macos_gamepad.h"
#endif
#include "rlgl.h" // for rlBegin/rlEnd
#include "raymath.h" // for MatrixIdentity()
#include "physics_backend.h"
#include "net_transport.h"
#include "weapon_renderer.h"
#include "character_renderer.h"
#if defined(GRAPHICS_API_OPENGL_43)
#include "external/glad.h"
#endif
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdbool.h>
#include <time.h>
#include <string.h>
#include <stdarg.h>
#include <stdint.h>
#include <stddef.h>
#include <limits.h>
#include <float.h>
#include <stdarg.h>
#include <pthread.h>
#include <stdatomic.h>
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef NOGDI
#define NOGDI
#endif
#ifndef NOUSER
#define NOUSER
#endif
#ifndef NOSOUND
#define NOSOUND
#endif
#include <windows.h>
#else
#include <unistd.h>
#endif

#include "greek_grammar.h"
#include "greek_rasterizer.h"
#include "greek_grammar.c"

#include "megalith_grammar.h"
#include "megalith_rasterizer.h"
#include "megalith_grammar.c"

#include "hyperborean_grammar.h"
#include "hyperborean_rasterizer.h"
#include "hyperborean_grammar.c"

#include "forerunner_grammar.h"
#include "forerunner_rasterizer.h"
#include "forerunner_grammar.c"

#include "unified_sanctum_grammar.h"
#include "unified_sanctum_rasterizer.h"
#include "unified_sanctum_grammar.c"

typedef enum {
    FLUID_RENDER_PARTICLES = 0,
    FLUID_RENDER_SURFACE = 1
} FluidRenderMode;

static FluidRenderMode fluidRenderMode = FLUID_RENDER_SURFACE;
static PhysicsBackendStatus physicsBackend = {
    .requested = PHYSICS_BACKEND_AUTO,
    .active = PHYSICS_BACKEND_CPU_ST
};
static bool physicsReportRequested = false;
static bool gpuTransferStatsEnabled = false;
static bool pbdProfileEnabled = false;

typedef struct PbdCpuProfile {
    uint64_t step_count;
    double t_total_ms;
    double t_integrate_ms;
    double t_metadata_ms;
    double t_hash_ms;
    double t_pair_collisions_ms;
    double t_vgs_shape_ms;
    double t_static_collisions_ms;
    double t_break_masks_ms;
    double t_wake_timers_ms;
    double t_velocities_ms;
    double t_parallel_overhead_ms;
} PbdCpuProfile;

static PbdCpuProfile pbdCpuProfile = { 0 };

static inline double pbd_time_now_ms(void) {
#ifdef _WIN32
    LARGE_INTEGER counter;
    LARGE_INTEGER frequency;
    QueryPerformanceCounter(&counter);
    QueryPerformanceFrequency(&frequency);
    return (double)counter.QuadPart * 1000.0 / (double)frequency.QuadPart;
#else
    struct timespec ts;
#ifdef CLOCK_MONOTONIC_RAW
    clock_gettime(CLOCK_MONOTONIC_RAW, &ts);
#else
    clock_gettime(CLOCK_MONOTONIC, &ts);
#endif
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1000000.0;
#endif
}

typedef enum { GPU_TRANSFER_RESIDENT = 0, GPU_TRANSFER_LEGACY = 1 } GpuTransferMode;
static GpuTransferMode gpuTransferMode = GPU_TRANSFER_RESIDENT;
static int physicsSmokeSteps = 0;
static int physicsSmokeVoxels = 2;
static int physicsSmokeBatchSize = 1;
static bool tetherThrowCcdEnabled = true;
static bool weaponBloomEnabled = true;
static bool voxelCaEnabled = true;
static bool aiSmokeTestRequested = false;
static const char *enemyLabRequested=NULL,*enemySmokeRequested=NULL;

static NetTransport netTransport;
static NetRole netRequestedRole = NET_ROLE_OFFLINE;
static char netConnectHost[256] = "127.0.0.1";
static uint16_t netRequestedPort = FPS_NET_DEFAULT_PORT;
static bool netRequestedCreative = false;
static bool netStatsEnabled = false;
static int netRequestedLocalPlayers = 1;

static int debug_parse_argument(int argc, char **argv, int *index);
static bool debug_run_requested(void);
static bool debug_show_window_requested(void);
static int run_debug_harness(void);

const char *physics_backend_name(PhysicsBackendKind kind) {
    switch (kind) {
        case PHYSICS_BACKEND_AUTO: return "auto";
        case PHYSICS_BACKEND_GPU_GL43: return "gpu-gl43";
        case PHYSICS_BACKEND_GPU_METAL: return "gpu-metal";
        case PHYSICS_BACKEND_CPU_MT: return "cpu-mt";
        case PHYSICS_BACKEND_CPU_ST: return "cpu-st";
        default: return "unknown";
    }
}

static PhysicsBackendKind physics_native_gpu_backend(void) {
#if defined(__APPLE__)
    return PHYSICS_BACKEND_GPU_METAL;
#else
    return PHYSICS_BACKEND_GPU_GL43;
#endif
}

static bool physics_backend_is_gpu(PhysicsBackendKind kind) {
    return kind == PHYSICS_BACKEND_GPU_GL43 || kind == PHYSICS_BACKEND_GPU_METAL;
}

bool physics_backend_parse(const char *value, PhysicsBackendKind *out) {
    if (!value || !out) return false;
    if (strcmp(value, "auto") == 0) *out = PHYSICS_BACKEND_AUTO;
    else if (strcmp(value, "gpu") == 0) *out = physics_native_gpu_backend();
    else if (strcmp(value, "gpu-gl43") == 0) *out = PHYSICS_BACKEND_GPU_GL43;
    else if (strcmp(value, "gpu-metal") == 0) *out = PHYSICS_BACKEND_GPU_METAL;
    else if (strcmp(value, "cpu-mt") == 0 || strcmp(value, "mt") == 0) *out = PHYSICS_BACKEND_CPU_MT;
    else if (strcmp(value, "cpu-st") == 0 || strcmp(value, "st") == 0) *out = PHYSICS_BACKEND_CPU_ST;
    else return false;
    return true;
}

static bool parse_physics_arguments(int argc, char **argv) {
    physicsBackend.requested = PHYSICS_BACKEND_AUTO;
    for (int i = 1; i < argc; ++i) {
        const char *arg = argv[i];
        if(strncmp(arg,"--enemy-lab=",12)==0) {enemyLabRequested=arg+12;continue;}
        if(strncmp(arg,"--enemy-smoke=",14)==0) {enemySmokeRequested=arg+14;continue;}
        if (strcmp(arg, "--no-voxel-ca") == 0) { voxelCaEnabled=false;continue; }
        if (strcmp(arg, "--no-weapon-bloom") == 0) {
            weaponBloomEnabled = false;
            continue;
        }
        if (strcmp(arg, "--lan-host") == 0) {
            netRequestedRole = NET_ROLE_HOST;
            continue;
        }
        if (strncmp(arg, "--lan-host=", 11) == 0) {
            netRequestedRole = NET_ROLE_HOST;
            int port = atoi(arg + 11);
            if (port < 1 || port > 65535) return false;
            netRequestedPort = (uint16_t)port;
            continue;
        }
        if (strncmp(arg, "--lan-connect=", 14) == 0) {
            netRequestedRole = NET_ROLE_CLIENT;
            const char *address = arg + 14;
            const char *colon = strrchr(address, ':');
            size_t host_length = colon ? (size_t)(colon - address) : strlen(address);
            if (host_length == 0 || host_length >= sizeof(netConnectHost)) return false;
            memcpy(netConnectHost, address, host_length);
            netConnectHost[host_length] = '\0';
            if (colon) {
                int port = atoi(colon + 1);
                if (port < 1 || port > 65535) return false;
                netRequestedPort = (uint16_t)port;
            }
            continue;
        }
        if (strcmp(arg, "--lan-creative") == 0) {
            netRequestedCreative = true;
            continue;
        }
        if (strncmp(arg, "--lan-local-players=", 20) == 0) {
            netRequestedLocalPlayers = atoi(arg + 20);
            if (netRequestedLocalPlayers < 1 || netRequestedLocalPlayers > (int)FPS_NET_MAX_PLAYERS) {
                fprintf(stderr, "LAN local player count must be between 1 and %u\n", FPS_NET_MAX_PLAYERS);
                return false;
            }
            continue;
        }
        if (strcmp(arg, "--net-stats") == 0) {
            netStatsEnabled = true;
            continue;
        }
        if (strcmp(arg, "--physics-report") == 0) {
            physicsReportRequested = true;
            continue;
        }
        if (strcmp(arg, "--physics-profile") == 0) {
            pbdProfileEnabled = true;
            gpuTransferStatsEnabled = true;
            continue;
        }
        if (strcmp(arg, "--gpu-transfer-stats") == 0) {
            gpuTransferStatsEnabled = true;
            continue;
        }
        if (strcmp(arg, "--tether-throw-ccd") == 0) {
            tetherThrowCcdEnabled = true;
            continue;
        }
        if (strcmp(arg, "--no-tether-throw-ccd") == 0) {
            tetherThrowCcdEnabled = false;
            continue;
        }
        if (strncmp(arg, "--gpu-transfer-mode=", 20) == 0) {
            const char *mode = arg + 20;
            if (strcmp(mode, "resident") == 0) gpuTransferMode = GPU_TRANSFER_RESIDENT;
            else if (strcmp(mode, "legacy") == 0) gpuTransferMode = GPU_TRANSFER_LEGACY;
            else {
                fprintf(stderr, "Unknown GPU transfer mode '%s' (expected resident or legacy)\n", mode);
                return false;
            }
            continue;
        }
        if (strcmp(arg, "--physics-smoke") == 0) {
            physicsSmokeSteps = 30;
            continue;
        }
        if (strncmp(arg, "--physics-smoke=", 16) == 0) {
            physicsSmokeSteps = atoi(arg + 16);
            if (physicsSmokeSteps < 1) physicsSmokeSteps = 1;
            if (physicsSmokeSteps > 10000) physicsSmokeSteps = 10000;
            continue;
        }
        if (strncmp(arg, "--physics-smoke-voxels=", 23) == 0) {
            physicsSmokeVoxels = atoi(arg + 23);
            if (physicsSmokeVoxels < 1) physicsSmokeVoxels = 1;
            if (physicsSmokeVoxels > 4096) physicsSmokeVoxels = 4096;
            continue;
        }
        if (strncmp(arg, "--physics-smoke-batch=", 22) == 0) {
            physicsSmokeBatchSize = atoi(arg + 22);
            if (physicsSmokeBatchSize < 1) physicsSmokeBatchSize = 1;
            if (physicsSmokeBatchSize > 8) physicsSmokeBatchSize = 8;
            continue;
        }
        if (strcmp(arg, "--ai-smoke") == 0) {
            aiSmokeTestRequested = true;
            continue;
        }
        const char *fluid_render_value = NULL;
        if (strncmp(arg, "--fluid-render=", 15) == 0) {
            fluid_render_value = arg + 15;
        } else if (strcmp(arg, "--fluid-render") == 0 && i + 1 < argc) {
            fluid_render_value = argv[++i];
        }
        if (fluid_render_value) {
            if (strcmp(fluid_render_value, "particles") == 0) {
                fluidRenderMode = FLUID_RENDER_PARTICLES;
            } else if (strcmp(fluid_render_value, "surface") == 0) {
                fluidRenderMode = FLUID_RENDER_SURFACE;
            } else {
                fprintf(stderr, "Unknown fluid render mode '%s' (expected particles or surface)\n",
                        fluid_render_value);
                return false;
            }
            continue;
        }
        int debug_parse_result = debug_parse_argument(argc, argv, &i);
        if (debug_parse_result < 0) {
            return false;
        }
        if (debug_parse_result > 0) {
            continue;
        }
        const char *value = NULL;
        if (strncmp(arg, "--physics=", 10) == 0) value = arg + 10;
        else if (strcmp(arg, "--physics") == 0 && i + 1 < argc) value = argv[++i];
        if (value && !physics_backend_parse(value, &physicsBackend.requested)) {
            fprintf(stderr, "Unknown physics backend '%s' (expected auto, gpu, gpu-gl43, gpu-metal, cpu-mt, or cpu-st)\n", value);
            return false;
        }
    }
    return true;
}

static inline uint32_t float_to_bits(float value) {
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
}

static inline float bits_to_float(uint32_t bits) {
    float value;
    memcpy(&value, &bits, sizeof(value));
    return value;
}

// Game state enum
typedef enum {
    GAME_STATE_MENU,
    GAME_STATE_LOBBY,
    GAME_STATE_PLAYING,
    GAME_STATE_PAUSED,
    GAME_STATE_SETTINGS,
    GAME_STATE_GAMEOVER,
    GAME_STATE_DRONE_INTRO,
    GAME_STATE_CREATIVE
} GameState;
static GameState gameState = GAME_STATE_MENU;

// Game Mode
typedef enum {
    GAME_MODE_DEATHMATCH = 0,
    GAME_MODE_FIREFIGHT
} GameMode;
static GameMode gameMode = GAME_MODE_DEATHMATCH;

typedef enum {
    ENEMY_TYPE_STANDARD = 0,
    ENEMY_TYPE_SWARMER,
    ENEMY_TYPE_GOLIATH,
    ENEMY_TYPE_SCRAPPER, ENEMY_TYPE_SHIELDBEARER, ENEMY_TYPE_SAPPER,
    ENEMY_TYPE_LOBBER, ENEMY_TYPE_BUILDER, ENEMY_TYPE_ANCHOR,
    ENEMY_TYPE_FOUNDRY, ENEMY_TYPE_COUNT
} EnemyType;

typedef enum {
    FIREFIGHT_STATE_ACTIVE = 0,
    FIREFIGHT_STATE_INTERMISSION,
    FIREFIGHT_STATE_VICTORY,
    FIREFIGHT_STATE_DEFEAT, FIREFIGHT_STATE_RESTART, FIREFIGHT_STATE_LOOT
} FirefightWaveState;

static int firefightWave = 1;
static int firefightWaveEnemiesTotal = 3;
static int firefightWaveEnemiesRemaining = 6;
static int firefightRound = 1;
static int firefightEnemiesSpawned = 3;
static int firefightTeamLives = 3;
static int firefightScore = 0;
static int firefightKillsTotal = 0;
static float firefightIntermissionTimer = 0.0f;
static float firefightWaveBannerTimer = 0.0f;
static FirefightWaveState firefightWaveState = FIREFIGHT_STATE_ACTIVE;
static int firefightHumans = 1;
static bool firefightEndless = false;
static bool firefightFoundry = true;
static bool firefightPractice = false;
static int practiceStep = 0;


// Win condition globals
static int winningScore = 7;
static int winnerId = -1;
static bool droneIntroEnabled = true;
static float droneTimer = 0.0f;
static float pbdTimeAccumulator = 0.0f;

// Confetti system
typedef struct {
    Vector2 pos;
    Vector2 vel;
    Color color;
    float rotation;
    float rotSpeed;
    bool active;
} Confetti;

static Confetti confetti[1000];

static void init_confetti(void) {
    for (int i = 0; i < 1000; ++i) {
        confetti[i].pos = (Vector2){ (float)GetScreenWidth() / 2.0f, (float)GetScreenHeight() + 10.0f }; // Start from bottom or center
        confetti[i].pos = (Vector2){ (float)GetRandomValue(0, GetScreenWidth()), -10.0f }; // Rain down
        confetti[i].vel = (Vector2){ (float)GetRandomValue(-200, 200) / 100.0f, (float)GetRandomValue(100, 500) / 100.0f };
        confetti[i].color = (Color){ GetRandomValue(50, 255), GetRandomValue(50, 255), GetRandomValue(50, 255), 255 };
        confetti[i].rotation = (float)GetRandomValue(0, 360);
        confetti[i].rotSpeed = (float)GetRandomValue(-5, 5);
        confetti[i].active = true;
    }
}

static void update_draw_confetti(void) {
    for (int i = 0; i < 1000; ++i) {
        if (!confetti[i].active) continue;

        confetti[i].pos.x += confetti[i].vel.x;
        confetti[i].pos.y += confetti[i].vel.y;
        confetti[i].rotation += confetti[i].rotSpeed;

        if (confetti[i].pos.y > GetScreenHeight()) {
             confetti[i].pos.y = -10.0f;
             confetti[i].pos.x = (float)GetRandomValue(0, GetScreenWidth());
        }

        DrawRectanglePro(
            (Rectangle){ confetti[i].pos.x, confetti[i].pos.y, 8.0f, 8.0f },
            (Vector2){ 4.0f, 4.0f },
            confetti[i].rotation,
            confetti[i].color
        );
    }
}

// Input type enum
#define MAX_PLAYERS 4
#define MAX_COMBATANTS 28
#include "firefight_rules.h"
_Static_assert(MAX_PLAYERS == FF_SEATS && MAX_COMBATANTS == FF_ACTORS, "Firefight capacity mismatch");
_Static_assert(ENEMY_TYPE_COUNT == FF_TYPE_COUNT, "Enemy definitions and wave counts must match");
typedef enum {
    INPUT_TYPE_KEYBOARD,
    INPUT_TYPE_GAMEPAD,
    INPUT_TYPE_BOT_EASY,
    INPUT_TYPE_BOT_MEDIUM,
    INPUT_TYPE_BOT_HARD
} InputType;
static InputType playerInput[MAX_COMBATANTS] = {
    INPUT_TYPE_KEYBOARD,
    INPUT_TYPE_KEYBOARD,
    INPUT_TYPE_GAMEPAD,
    INPUT_TYPE_GAMEPAD
};
static InputType multiplayerPlayerInput[MAX_PLAYERS] = {
    INPUT_TYPE_KEYBOARD,
    INPUT_TYPE_KEYBOARD,
    INPUT_TYPE_GAMEPAD,
    INPUT_TYPE_GAMEPAD
};

static inline bool is_player_bot(int player_index) {
    if (player_index < 0 || player_index >= MAX_COMBATANTS) return false;
    if(netTransport.role!=NET_ROLE_OFFLINE && player_index<MAX_PLAYERS)return false;
    return (playerInput[player_index] == INPUT_TYPE_BOT_EASY ||
            playerInput[player_index] == INPUT_TYPE_BOT_MEDIUM ||
            playerInput[player_index] == INPUT_TYPE_BOT_HARD);
}

//gcc fps_ray.c -o fps_ray  $(pkg-config --cflags --libs raylib) -lm -Wl,-rpath,/usr/local/lib
// Screen and game constants
#define SCREEN_WIDTH    1600
#define SCREEN_HEIGHT    900
#define MOVE_SPEED      5.0f    // units per second (unused: using acceleration)
#define TURN_SPEED     90.0f    // degrees per second
#define JUMP_SPEED     7.5f    // initial jump velocity
#ifndef GRAVITY
#define GRAVITY         9.8f*1.0f    // gravity acceleration
#endif
#define BASE_EYE_HEIGHT 1.0f    // player eye height above floor
#define HUD_FONT_SIZE      28
#define HUD_BAR_HEIGHT      6
#define HUD_PADDING_X      10
#define HUD_PADDING_Y       8
#define HUD_BAR_WIDTH     320
#define HUD_BAR_THICKNESS  30
#define HUD_BAR_SPACING     8
#define HUD_BAR_TEXT_SIZE  22
#define RADAR_PIXEL_RADIUS 128
#define RADAR_WORLD_RADIUS 36.0f
#define RADAR_MOVE_SPEED_THRESHOLD 0.35f
#define CREATIVE_BRUSH_MIN 1
#define CREATIVE_BRUSH_MAX 20
#define CREATIVE_FLY_SPEED 10.0f
#define CREATIVE_FLY_SPEED_FAST 22.0f
#define CREATIVE_RAY_RANGE 40.0f
#define BULLET_COOLDOWN_SECONDS 0.12f
#define ACCELERATION   400.0f    // horizontal acceleration
#define FREEZE_GROUND_WEIGHT       0.9f
#define FREEZE_NEIGHBOR_WEIGHT     0.4f*0.0f
#define FREEZE_GROUND_REF_HEIGHT   6.0f
#define FREEZE_PROPAGATION_ITERATIONS 100
#define FREEZE_PROPAGATION_ATTENUATION 1.0f
#define FREEZE_PROPAGATION_EPSILON 1e-6f
#define FREEZE_PATH_DECAY 0.85f
#define FREEZE_OVERHANG_DECAY 0.7f
#define ACTIVATION_VELOCITY_WEIGHT 0.6f
#define ACTIVATION_VELOCITY_REF_SPEED 12.0f
#define ACTIVATION_STRAIN_WEIGHT   0.1f
#define ACTIVATION_STRAIN_REF      0.1f
#define ACTIVATION_GLUE_WEIGHT     0.1f
#define ACTIVATION_GLUE_REF_SPEED  3.0f
#define ACTIVATION_DYNAMIC_WEIGHT  0.5f
#define ACTIVATION_TYPE0_BULLET_BELIEF 0.3f
#define ACTIVATION_TETHER_BELIEF 20.0f
#define FREEZE_BELIEF_IMPORTANCE   0.8f
#define ACTIVATION_HYSTERESIS      0.1f
#define FRICTION       400.0f    // ground friction deceleration
#define TURN_ACCELERATION 400.0f
#define TURN_FRICTION 400.0f
#define PLAYER_RADIUS   0.5f
static float worldFloorHalfSize=20.0f;
#define FLOOR_SIZE worldFloorHalfSize // Runtime bounds, shared by movement and physics.
#define MAX_STATIC_COLLISION_NEIGHBORS 64
#define PLAYER_SIZE 0.5f
#define PARTICLE_RADIUS (VOXEL_SIZE * 0.5f)
#define VGS_ALPHA 0.9f
#define VGS_BETA 0.9f
#define VGS_ITERS 3
#define VGS_EPS 1e-6f
#define VGS_EARLY_OUT_EPS 0.0002f
#define VOXEL_CORNER_COUNT 8
#define VOXEL_CENTER_INDEX 8
#define VOXEL_PARTICLE_COUNT 9
#define TARGET_FRAME_RATE 60
#define BULLET_MAX_FRAMES (TARGET_FRAME_RATE * 3)
#define PBD_MAX_STEP_DT (1.0f/TARGET_FRAME_RATE)
#define PBD_SUBSTEPS 2
#define PBD_CONSTRAINT_ITERS 3
#define PBD_SOR_FACTOR 1.0f
#define BREAK_DAMP_FRAMES 0
#define COARSENING_WAKE_FRAMES 30
#define COARSENING_MASS_SCALE 0.1f
#define STRAIN_BREAK_THRESHOLD 0.4f
#define SHEAR_BREAK_THRESHOLD 0.4f
#define PBD_MAX_ACCUM_STEPS 8
#define COLLISION_RELAXATION 0.99f
#define COLLISION_CENTROID_ONLY_DT 10.2f
#define SPLIT_VELOCITY_DAMP 0.1f
#define CENTER_RELAXATION 0.99f
#ifndef VELOCITY_DAMPING
#define VELOCITY_DAMPING .99f
#endif
#define GLUE_RELAXATION 0.9f
//#define GLUE_EPS 1e-6f
#define GLUE_EPS 0.0002f
#define GLUE_BREAK_STRAIN 0.4f
#define GLUE_BREAK_HINGE_ANGLE_DEG 20.0f
#define FLOOR_TANGENTIAL_VELOCITY_RETENTION 0.05f
#define GLUE_BREAK_VELOCITY_SKIP_FRAMES 3
#define GLUE_VIRTUAL_EDGE_STRENGTH 0.4f
#define GLUE_VIRTUAL_CENTER_STRENGTH 0.2f
// Legacy frame-named lifetime fields store 60 Hz elapsed-time ticks, not rendered frames.
#define RECYCLE_TICKS_PER_SECOND 60.0
#define RECYCLE_DYNAMIC_MAX_FRAMES (60 * 10)
#define CHUNK_SIZE 32
#define CHUNK_SHIFT 5
#define CHUNK_MASK (CHUNK_SIZE - 1)
#define RECYCLE_STATIC_RESTORE_DELAY (60 * 15)
#define RECYCLE_OWNED_STATIC_MAX_FRAMES (60 * 30)
#define STATIC_DEBRIS_OWNER (-2)
#define ENEMY_SCRAP_OWNER (-3) /* Untouched supply groups remain available for later waves. */
#define VOXEL_HASH_REBUILD_INTERVAL 2
#define TABLE_CACHE_SIZE 4

#define MAX_NEIGHBOR_VOXELS 128
#define MAX_FACE_NEIGHBORS   64
static const float GRID_EPSILON = 1e-4f;
static const float STATIC_SUPPORT_GROUND_EPS = 0.02f;
#define VOXEL_ACTIVATION_RADIUS 2*1
//#define VOXEL_ACTIVATION_UNIT_BUDGET 128
#define VOXEL_ACTIVATION_UNIT_BUDGET 128*5
#define VOXEL_DEACTIVATION_VELOCITY_THRESHOLD 0.75f
#define VOXEL_DEACTIVATION_STRAIN_THRESHOLD 0.2f
#define VOXEL_DEACTIVATION_SHEAR_THRESHOLD 0.2f
#define VOXEL_DEACTIVATION_FRAMES 10
#define VOXEL_SLEEP_SNAP_POSITION_TOLERANCE (VOXEL_SIZE * 0.25f)
#define VOXEL_MAX_DEACTIVATIONS_PER_FRAME 128*5
#define FLUID_DEACTIVATION_VELOCITY_THRESHOLD 0.75f
#define FLUID_DEACTIVATION_FRAMES 5
#define STATIC_RESTORE_SEARCH_RADIUS 2*1
#define DEBRIS_ACTIVATION_COOLDOWN_FRAMES (60 * 10)
#define STATIC_REBUILD_ACTIVATION_COOLDOWN_FRAMES (60 * 10)

// KD-stats constants
#define VOXEL_DAMAGE 34
#define MATTER_MAX_DEFAULT 100.0f
#define MATTER_MELEE_HARVEST 25.0f
#define MATTER_MELEE_DAMAGE (MATTER_MELEE_HARVEST + 1.0f)
#define MATTER_SHOT_COST 1.0f
#define MATTER_BUILD_COST 10.0f
#define MELEE_RANGE 2.0f
#define MELEE_KNOCKBACK_SPEED 14.0f
#define MELEE_UPWARD_BOOST 2.0f
#define MELEE_COOLDOWN_SECONDS 0.0f
#define MELEE_ANIM_DURATION_SECONDS 0.32f
#define MELEE_ACTIVE_START_NORM WEAPON_MELEE_ACTIVE_START
#define MELEE_ACTIVE_END_NORM WEAPON_MELEE_ACTIVE_END
#define MELEE_REACH_PEAK_NORM WEAPON_MELEE_PEAK
#define MELEE_BASE_REACH_FRAC 0.18f
#define BUILD_COOLDOWN_SECONDS 0.5f
#define TETHER_RANGE 8.0f
#define GOLD_TETHER_RANGE (TETHER_RANGE * 3.0f)
#define TETHER_HOLD_FORWARD 1.5f
#define GOLD_TETHER_HOLD_FORWARD (TETHER_HOLD_FORWARD * 3.0f)
#define GOLD_TETHER_RELEASE_GRACE_STEPS 12
#define TETHER_HOLD_RIGHT 0.55f
#define TETHER_HOLD_UP 0.2f
#define TETHER_SPRING 200.0f
#define TETHER_DAMPING 10.0f
#define TETHER_REFERENCE_MASS 8.0f /* one isolated voxel: 8 unit-mass corners */
#define TETHER_THROW_IMPULSE 50.0f
#define TETHER_THROW_CCD_MIN_SPEED 30.0f
#define TETHER_THROW_CCD_FRAMES 30
#define TETHER_THROW_CCD_SNAPSHOT_CAPACITY (MAX_COMBATANTS * TETHER_THROW_CCD_FRAMES)
#define TETHER_THROW_CCD_SKIN (VOXEL_SIZE * 0.01f)
#define TETHER_THROW_CCD_RESTITUTION 0.15f
#define TETHER_THROW_IMPACT_LIFETIME_FRAMES 8
#define POINTS_UPDATE_DURATION 0.6f
#define BULLET_MAX_SPAN 4
#define BULLET_DAMAGE_SCALE_MAX 3.0f
#define VOID_INVULN_DURATION 30.0f
#define PLAYER_RESPAWN_TIME 5.0f
#define DEATH_CAM_DISTANCE 4.0f
#define DEATH_CAM_HEIGHT 2.0f
#define GAMEPAD_DEADZONE 0.15f
#define AIM_ASSIST_MAX_DISTANCE 18.0f
#define AIM_ASSIST_MAX_ANGLE_DEG 12.0f
#define AIM_ASSIST_TURN_RATE 5.0f
#define AIM_ASSIST_RATE_MIN_MULT 0.1f
#define AIM_ASSIST_RATE_MAX_MULT 10.0f
#define AIM_ASSIST_MIN_INPUT 0.05f

// Voxel physics constants
#define MAX_VOXELS    131072
#define HASH_SIZE     524288    // must be power of two
#define VOXEL_SIZE     0.5f    // size of each voxel cube
#include "world_topology.h"
static bool periodic_visible(Vector3 center,float radius);
#define PARTICLE_RADIUS (VOXEL_SIZE * 0.5f)
#define MAX_PARTICLES (MAX_VOXELS * 8)
#define PARTICLE_HASH_SIZE 262144

#define VOXEL_TYPE_SOLID 0
#define VOXEL_TYPE_FLUID 3
#define PBF_PARTICLE_SPACING (VOXEL_SIZE * 0.5f)
#define PBF_PARTICLE_RADIUS (PBF_PARTICLE_SPACING * 0.45f)
#define PBF_SMOOTHING_RADIUS VOXEL_SIZE
#define PBF_REST_DENSITY 1000.0f
#define PBF_PARTICLE_MASS (PBF_REST_DENSITY * PBF_PARTICLE_SPACING * PBF_PARTICLE_SPACING * PBF_PARTICLE_SPACING)
#define PBF_DENSITY_ITERS 2
#define PBF_LAMBDA_EPSILON 1e-6f
#define PBF_SCORR_K 0.2f
#define PBF_SCORR_N 4.0f
#define PBF_SCORR_DELTA_Q (PBF_SMOOTHING_RADIUS * 0.2f)
#define PBF_XSPH_VISCOSITY 0.15f
#define PBF_SURFACE_SPLAT_RADIUS (PBF_PARTICLE_SPACING * 0.9f)
#define PBF_MAX_POSITION_CORRECTION (PBF_PARTICLE_SPACING * 0.025f)
#define PBF_RENDER_SPHERE_RINGS 6
#define PBF_RENDER_SPHERE_SLICES 8
#define PBF_HULL_CELL_SIZE VOXEL_SIZE
#define PBF_HULL_ISO_LEVEL 0.5f
#define PBF_DYNAMIC_SOLID_REACTION 0.02f
#define PBF_SETTLE_REQUIRED_STEPS 90
#define PBF_SETTLE_MEAN_SPEED 0.65f
#define PBF_SETTLE_MAX_SPEED 2.0f
#define PBF_SETTLE_CENTROID_SPEED 0.08f
#define PBF_REDUCED_RATE_DIVISOR 4
#define PBF_WAKE_PLAYER_RADIUS 1.5f
#define PBF_H2 (PBF_SMOOTHING_RADIUS * PBF_SMOOTHING_RADIUS)
#define PBF_H6 (PBF_H2 * PBF_H2 * PBF_H2)
#define PBF_H9 (PBF_H6 * PBF_H2 * PBF_SMOOTHING_RADIUS)
#define PBF_POLY6_COEFFICIENT (315.0f / (64.0f * PI * PBF_H9))
#define PBF_SPIKY_GRADIENT_COEFFICIENT (-45.0f / (PI * PBF_H6))
#define PBF_SCORR_COEFF (-PBF_SCORR_K * (PBF_PARTICLE_SPACING * PBF_PARTICLE_SPACING))
#define PBF_MAX_NEIGHBORS 64

typedef enum {
    PARTICLE_MATERIAL_SOLID = 0,
    PARTICLE_MATERIAL_FLUID = 1
} ParticleMaterial;

typedef enum {
    CREATIVE_MATERIAL_SOLID = 0,
    CREATIVE_MATERIAL_FLUID = 1
} CreativeMaterial;
// Tunable voxel edit brush (per-axis span of the add/remove operation)
static int voxelBrushSpan = 3;

// Player structure
typedef struct {
    Vector3 pos;
    Vector3 death_pos;
    float yaw;
    float pitch;
    float death_yaw;
    float yaw_vel;
    float pitch_vel;
    Vector3 vel;
    bool onGround;
    int kills;
    int debrisKills;
    int deaths;
    float kd_ratio;
    float matter;
    float matterMax;
    bool isExposed;
    float last_damage_time;
    float last_shot_time;
    float last_melee_time;
    float last_build_time;
    float invuln_timer;
    float respawn_timer;
    int last_points;
    float points_update_timer;
    float points_jiggle_phase;
    float matter_flash_timer;
    float exposed_flash_timer;
    bool tetherHolding;
    int drainTarget; // Target slot + 1; zero means no drain lock.
    bool netDrainVisualActive;
    bool netDrainIdle;
    bool goldTetherCharged;
    bool goldTetherHolding;
    bool netGoldTetherVisualActive;
    int tetherVoxel;
    uint64_t tetherVoxelIdentity;
    int tetherFace;
    bool netTetherVisualActive;
    Vector3 netTetherVisualTarget;
    Vector3 netGrappleAnchorVelocity;
    uint32_t netGrappleAnchorTick;
    int actorGrappleTarget; // Slot + 1 while attached to a combatant.
    bool grappleInputHeld;
    bool grappleAirborne;
    float netGrappleInverseMass;
    bool meleeKnockbackActive;
    bool meleeSwingActive;
    bool swordSwing; // Attack kind is independent of the equipped weapon.
    bool meleeSwingHitApplied;
    float meleeSwingStartTime;
    bool dynamicShotActive;
    EnemyType enemyType;
    float contactDamageTimer;
} Player;
static Player players[MAX_COMBATANTS];
/* Local movement contacts, never replicated or retained across actor relocation. */
typedef struct {uint64_t identity;Vector3 normal,position,start;bool moved;int index;} PlayerSupportContact;
static PlayerSupportContact playerSupport[MAX_COMBATANTS];
static CharacterAnimation characterAnimations[MAX_PLAYERS];
static float characterSampleTime[MAX_PLAYERS];

static CombatantLifeState combatantLife[MAX_COMBATANTS];
static int combatantTeam[MAX_COMBATANTS];
static float reviveProgress[MAX_PLAYERS];
static int reviveOwner[MAX_PLAYERS], reviveCount[MAX_PLAYERS];
static int prepChoices[MAX_PLAYERS];
static bool prepReady[MAX_PLAYERS];
static bool prepMenuOpen[MAX_PLAYERS];
static unsigned personalRanks[MAX_PLAYERS][3];
static float ff_build_cost(int i);

#include "controls.h"
typedef struct { int device; float sensitivity, deadzone; bool invert; } LocalPlayerSeat;
static LocalPlayerSeat localSeats[MAX_PLAYERS] = {{0,1,.15f,false},{1,1,.15f,false},{2,1,.15f,false},{3,1,.15f,false}};
static int seat_device(int i) { return i>=0 && i<MAX_PLAYERS ? localSeats[i].device : -1; }
static unsigned ff_rank(int i,int upgrade){
    return gameMode==GAME_MODE_FIREFIGHT && i>=0 && i<firefightHumans?personalRanks[i][upgrade]:0;
}
static float ff_harvest_amount(int i){
    return gameMode==GAME_MODE_FIREFIGHT && i>=0 && i<firefightHumans?10+5*ff_rank(i,UPGRADE_HARVEST):MATTER_MELEE_HARVEST;
}
static float ff_capacity(int i){return MATTER_MAX_DEFAULT+10*ff_rank(i,UPGRADE_CAPACITY);}
static void ff_restore_human(int i, float matter);
static void ff_wave_complete(void);
static void ff_resolve_death(int i);
static void ff_update_coop(float dt);
static void ff_draw_hud(int i, int w, int h);
static bool couch_frame(void);
static void couch_load_settings(void);
static bool ff_input_blocked(int i) {
    return gameMode==GAME_MODE_FIREFIGHT && i<firefightHumans &&
        (firefightWaveState==FIREFIGHT_STATE_RESTART || (firefightWaveState==FIREFIGHT_STATE_INTERMISSION && prepMenuOpen[i]));
}

static WeaponVisual weaponVisuals[MAX_COMBATANTS];
static WeaponBloom weaponBlooms[MAX_PLAYERS];
static bool weaponRenderingReady;

#define GOLIATH_MAX_ATTACHED 18
#define GOLIATH_ARMOR_REGEN_SECONDS 2.0f
#define GOLIATH_MIN_ARMOR_TO_THROW 6
#define GOLIATH_ARMOR_REGEN_COST MATTER_BUILD_COST
typedef struct {
    uint64_t voxelIdentity;
    Vector3 localOffset;
} GoliathVoxelArmor;

typedef struct {
    GoliathVoxelArmor voxels[GOLIATH_MAX_ATTACHED];
    int count;
    float launchTimer;
    float regenTimer;
} GoliathState;
static GoliathState goliathStates[MAX_COMBATANTS];

static const Vector3 goliathArmorOffsets[GOLIATH_MAX_ATTACHED] = {
    { 0.55f, 0.0f, 0.0f },
    { -0.55f, 0.0f, 0.0f },
    { 0.0f, 0.55f, 0.0f },
    { 0.0f, -0.55f, 0.0f },
    { 0.0f, 0.0f, 0.55f },
    { 0.0f, 0.0f, -0.55f },
    { 0.55f, 0.55f, 0.55f },
    { 0.55f, 0.55f, -0.55f },
    { 0.55f, -0.55f, 0.55f },
    { 0.55f, -0.55f, -0.55f },
    { -0.55f, 0.55f, 0.55f },
    { -0.55f, 0.55f, -0.55f },
    { -0.55f, -0.55f, 0.55f },
    { -0.55f, -0.55f, -0.55f },
    { 0.55f, 0.0f, 0.55f },
    { 0.55f, 0.0f, -0.55f },
    { -0.55f, 0.0f, 0.55f },
    { -0.55f, 0.0f, -0.55f }
};
static bool netPlayerPresent[MAX_PLAYERS] = { true, false, false, false };
static bool player_uses_rat(int i) {
    // LAN slots are human-owned; local input settings do not describe remote slots.
    return i>=0 && i<MAX_PLAYERS && (netTransport.role!=NET_ROLE_OFFLINE ? netPlayerPresent[i] : !is_player_bot(i));
}


#include "golem_combat.h"

/* The gameplay position remains the eye/camera anchor for human players. */
static BoundingBox combatant_bounds_at(int slot,Vector3 pos,float legacy_half) {
    if(go_combat_actor(slot))legacy_half=.30f;
    if(slot>=MAX_PLAYERS && slot<MAX_COMBATANTS && players[slot].enemyType==ENEMY_TYPE_FOUNDRY)legacy_half=.75f;
    if(player_uses_rat(slot)) return (BoundingBox){
        {pos.x-CHARACTER_HALF_WIDTH,pos.y-BASE_EYE_HEIGHT,pos.z-CHARACTER_HALF_WIDTH},
        {pos.x+CHARACTER_HALF_WIDTH,pos.y+CHARACTER_BODY_TOP,pos.z+CHARACTER_HALF_WIDTH}};
    return (BoundingBox){{pos.x-legacy_half,pos.y-legacy_half,pos.z-legacy_half},
                         {pos.x+legacy_half,pos.y+legacy_half,pos.z+legacy_half}};
}
static BoundingBox combatant_bounds(int slot,float legacy_half) {
    return combatant_bounds_at(slot,players[slot].pos,legacy_half);
}
static BoundingBox expand_bounds(BoundingBox b,float radius) {
    b.min.x-=radius;b.min.y-=radius;b.min.z-=radius;
    b.max.x+=radius;b.max.y+=radius;b.max.z+=radius;return b;
}
/* Each peer owns a mask of globally numbered player slots. */
static uint8_t netPeerPlayerMask[MAX_PLAYERS] = { 1u, 0u, 0u, 0u };
static int netLocalPlayerSlots[MAX_PLAYERS] = { 0, -1, -1, -1 };
static int netLocalPlayerCount = 1;
static int activePlayers = 2;
static int multiplayerActivePlayers = 2;
static uint32_t netServerTick = 0;
static uint32_t netInputSequence[MAX_PLAYERS] = { 0 };
static uint32_t netPredictedMeleeSequence[MAX_PLAYERS] = { 0 };
static uint32_t netLastProcessedInput[MAX_PLAYERS] = { 0 };
static uint32_t netLastGrenadeInput[MAX_PLAYERS] = {0};
static uint32_t netLastHologramInput[MAX_PLAYERS] = {0};
static uint32_t netPreviousHeld[MAX_PLAYERS] = { 0 };
static NetInputCommand netPendingInput[MAX_PLAYERS];
static bool netHasPendingInput[MAX_PLAYERS] = { false };
static double netTickAccumulator = 0.0;
static double netLastStatsTime = 0.0;
static bool netWorldReady = false;
static bool netLobbyStarted = false;
static bool netPlayerReady[MAX_PLAYERS] = { false };

#define NET_PREDICTION_HISTORY 256
typedef struct NetPredictedCommand {
    NetInputCommand command;
    float dt;
} NetPredictedCommand;
static NetPredictedCommand netPredictionHistory[MAX_PLAYERS][NET_PREDICTION_HISTORY];
static int netPredictionHead[MAX_PLAYERS] = { 0 };
static int netPredictionCount[MAX_PLAYERS] = { 0 };

typedef struct NetPlayerWireState {
    Vector3 pos;
    Vector3 vel;
    float yaw;
    float pitch;
    float yaw_vel;
    float pitch_vel;
    float matter;
    float respawn_timer;
    uint32_t acknowledged_input;
    int16_t kills;
    int16_t deaths;
    int16_t debris_kills;
    uint8_t flags;
    uint8_t grenades;
    NetPlayerVisualState visual;
} NetPlayerWireState;

static int net_local_index_for_slot(int slot) {
    for (int i = 0; i < netLocalPlayerCount; ++i) {
        if (netLocalPlayerSlots[i] == slot) return i;
    }
    return -1;
}

static bool net_player_is_local(int slot) {
    return netTransport.role == NET_ROLE_OFFLINE || net_local_index_for_slot(slot) >= 0;
}

static void net_set_host_local_players(int count) {
    if (count < 1) count = 1;
    if (count > MAX_PLAYERS) count = MAX_PLAYERS;
    memset(netPlayerPresent, 0, sizeof(netPlayerPresent));
    memset(netPlayerReady, 0, sizeof(netPlayerReady));
    memset(netPeerPlayerMask, 0, sizeof(netPeerPlayerMask));
    memset(netInputSequence, 0, sizeof(netInputSequence));
    memset(netLastProcessedInput, 0, sizeof(netLastProcessedInput));
    memset(netLastGrenadeInput,0,sizeof(netLastGrenadeInput));
    memset(netLastHologramInput,0,sizeof(netLastHologramInput));
    memset(netPreviousHeld, 0, sizeof(netPreviousHeld));
    memset(netHasPendingInput, 0, sizeof(netHasPendingInput));
    memset(netPredictionHead, 0, sizeof(netPredictionHead));
    memset(netPredictionCount, 0, sizeof(netPredictionCount));
    memset(netPredictedMeleeSequence, 0, sizeof(netPredictedMeleeSequence));
    for (int i = 0; i < MAX_PLAYERS; ++i) weapon_visual_reset(&weaponVisuals[i]);
    netLocalPlayerCount = count;
    netPeerPlayerMask[0] = 0;
    for (int i = 0; i < MAX_PLAYERS; ++i) netLocalPlayerSlots[i] = -1;
    for (int i = 0; i < count; ++i) {
        netLocalPlayerSlots[i] = i;
        netPlayerPresent[i] = true;
        netPlayerReady[i] = true;
        netPeerPlayerMask[0] |= (uint8_t)(1u << i);
    }
    netTransport.local_player_slot = 0;
    activePlayers = count;
}

static void net_prepare_client_local_players(int count) {
    if (count < 1) count = 1;
    if (count > MAX_PLAYERS) count = MAX_PLAYERS;
    netLocalPlayerCount = count;
    memset(netInputSequence, 0, sizeof(netInputSequence));
    memset(netPredictionHead, 0, sizeof(netPredictionHead));
    memset(netPredictionCount, 0, sizeof(netPredictionCount));
    memset(netPredictedMeleeSequence, 0, sizeof(netPredictedMeleeSequence));
    for (int i = 0; i < MAX_PLAYERS; ++i) weapon_visual_reset(&weaponVisuals[i]);
    for (int i = 0; i < MAX_PLAYERS; ++i) netLocalPlayerSlots[i] = -1;
}

#define NET_PROXY_HASH_SIZE 262144
typedef struct NetVoxelProxy {
    uint64_t identity;
    Vector3 center;
    Vector3 x_axis;
    Vector3 y_axis;
    Vector3 z_axis;
    Color color;
    uint32_t last_tick;
    bool is_bullet;
} NetVoxelProxy;
static NetVoxelProxy *netVoxelProxies = NULL;
static int netVoxelProxyCount = 0;
static int *netVoxelProxyMap = NULL;
static int netDynamicSendCursor = 0;
static uint64_t netLastStaticGenerationSent = 0;

static uint32_t net_identity_hash(uint64_t identity) {
    identity ^= identity >> 33; identity *= UINT64_C(0xff51afd7ed558ccd);
    identity ^= identity >> 33; identity *= UINT64_C(0xc4ceb9fe1a85ec53);
    identity ^= identity >> 33;
    return (uint32_t)identity & (NET_PROXY_HASH_SIZE - 1u);
}

static void net_proxy_map_clear(void) {
    if (!netVoxelProxyMap) {
        netVoxelProxyMap = (int *)malloc(sizeof(int) * NET_PROXY_HASH_SIZE);
        netVoxelProxies = (NetVoxelProxy *)malloc(sizeof(NetVoxelProxy) * MAX_VOXELS);
    }
    if (netVoxelProxyMap) for (int i = 0; i < NET_PROXY_HASH_SIZE; ++i) netVoxelProxyMap[i] = -1;
    netVoxelProxyCount = 0;
}

static int net_proxy_find_slot(uint64_t identity, bool insert) {
    if (!netVoxelProxyMap) return -1;
    uint32_t slot = net_identity_hash(identity);
    int first_tombstone = -1;
    for (uint32_t probe = 0; probe < NET_PROXY_HASH_SIZE; ++probe) {
        int index = netVoxelProxyMap[slot];
        if (index == -1) return insert ? (first_tombstone >= 0 ? first_tombstone : (int)slot) : -1;
        if (index == -2) {
            if (insert && first_tombstone < 0) first_tombstone = (int)slot;
            slot = (slot + 1u) & (NET_PROXY_HASH_SIZE - 1u);
            continue;
        }
        if (index < netVoxelProxyCount && netVoxelProxies[index].identity == identity) return (int)slot;
        slot = (slot + 1u) & (NET_PROXY_HASH_SIZE - 1u);
    }
    return -1;
}

static void net_proxy_upsert(NetVoxelProxy proxy) {
    int map_slot = net_proxy_find_slot(proxy.identity, true);
    if (map_slot < 0) return;
    int index = netVoxelProxyMap[map_slot];
    if (index < 0) {
        if (netVoxelProxyCount >= MAX_VOXELS) return;
        index = netVoxelProxyCount++;
        netVoxelProxyMap[map_slot] = index;
    }
    netVoxelProxies[index] = proxy;
}

static void net_proxy_expire(uint32_t tick) {
    for (int i = 0; i < netVoxelProxyCount; ) {
        if (tick - netVoxelProxies[i].last_tick <= FPS_NET_TICK_RATE * 5u) { ++i; continue; }
        int old_slot = net_proxy_find_slot(netVoxelProxies[i].identity, false);
        if (old_slot >= 0) netVoxelProxyMap[old_slot] = -2;
        int last = --netVoxelProxyCount;
        if (i != last) {
            netVoxelProxies[i] = netVoxelProxies[last];
            int moved_slot = net_proxy_find_slot(netVoxelProxies[i].identity, false);
            if (moved_slot >= 0) netVoxelProxyMap[moved_slot] = i;
        }
    }
}
static int tetherTag[MAX_VOXELS];
static int tetherHoldClusterTag[MAX_VOXELS];
static uint8_t goldReleaseGraceFrames[MAX_VOXELS];
static int goldReleaseGraceActiveCount = 0;
static Vector3 tetherTargetByPlayer[MAX_COMBATANTS];
static Vector3 tetherComByPlayer[MAX_COMBATANTS];
static float tetherScaleByPlayer[MAX_COMBATANTS];

typedef struct {
    float reactionTimer;
    float pathTimer;
    float stateTimer;
    int targetIndex; // -1 for none
    Vector3 moveTarget;
    bool hasTarget;
    bool justBuilt;
    Vector3 lastKnownTargetPos;
    float lostTrackTimer;
    uint8_t swarmerWanderPhase;
    float swarmerWanderTimer;
    float swarmerWanderYaw;
    float swarmerWanderRemaining;
    float swarmerWanderStuckTime;
    Vector3 swarmerWanderLastPos;
    float botStuckTime;
    float botStrafeSign;
} BotState;
static BotState botStates[MAX_COMBATANTS];
#include "ai_combat.h"
#include "hologram.h"
#include "duck_gameplay.h"
static bool randomSpawnEnabled = true;
static const Vector3 playerSpawnPositions[MAX_PLAYERS] = {
    { 0.0f,  BASE_EYE_HEIGHT, -14.0f },
    { 0.0f,  BASE_EYE_HEIGHT,  14.0f },
    { -12.0f, BASE_EYE_HEIGHT, -12.0f },
    {  12.0f, BASE_EYE_HEIGHT,  12.0f }
};

typedef struct {
    Vector3 dx;
    float weight;
} JacobiSlot;

typedef struct {
    Vector3 pos;
    Vector3 prev_pos;
    Vector3 predicted_pos;
    Vector3 vel;
    float radius;
    bool authored_shape;
    float inv_mass;
    float base_inv_mass;
    _Atomic uint32_t corr_sum_x;
    _Atomic uint32_t corr_sum_y;
    _Atomic uint32_t corr_sum_z;
    _Atomic uint32_t corr_weight_bits;
    int refcount;
    bool active;
    int active_index;
    int sim_index;
    int break_timer;
    int extra_mass;
    bool touched_by_simulated;
    int sync_stamp;
    int tether_stamp;
    int cell_x;
    int cell_y;
    int cell_z;
    int rest_cell_x;
    int rest_cell_y;
    int rest_cell_z;
    int collision_group;
    int glue_count;
    JacobiSlot jacobi_slots[8];
    ParticleMaterial material;
    int fluid_index;
    float pbf_density;
    float pbf_lambda;
    Vector3 pbf_delta;
} Particle;

// Voxel structure
typedef struct {
    Vector3 pos;
    Vector3 vel;
    bool simulate;
    bool vgs_active;
    // Dynamic voxels have a separate sleep state.  Sleeping voxels retain their
    // exact particle-space transform instead of being rebuilt on the world grid.
    bool sleeping;
    bool fixed;
    bool glueEligible;
    bool cutDetached; // Sword debris remains physical but cannot weld the cut closed.
    bool pendingActivation;
    bool isBullet;
    bool labImpactPending;
    bool goliathProjectile;
    Vector3 shotOrigin;
    uint32_t towerTag;
    uint8_t foundryTrapId;
    bool foundryTrapHeavy;
    Vector3 foundryTrapPrevious;
    float foundryTrapPreviousSpeed;
    float explosionUntil;
    uint8_t hologramHitMask;
    bool wasTethered;
    int tetherReleaseOverlap; /* Holder + 1, only until initial overlap ends. */
    int activationCooldownFrames;
    Color color;
    int type;
    int owner;
    int activator;
    /* Visible faces mask: surface[i]=true if face i is visible:
       0=+X,1=-X,2=+Y,3=-Y,4=+Z,5=-Z */
    bool surface[6];
    int  gx, gy, gz;
    bool reinforced;
    bool persistentConstruction;
    bool golemOwned;
    float golemReclaimStart;
    float golemDebrisAge;
    uint64_t identity;
    int  min_gx, max_gx;
    int  min_gy, max_gy;
    int  min_gz, max_gz;
    int  rest_min_gx, rest_max_gx;
    int  rest_min_gy, rest_max_gy;
    int  rest_min_gz, rest_max_gz;
    int  orig_min_gx, orig_max_gx;
    int  orig_min_gy, orig_max_gy;
    int  orig_min_gz, orig_max_gz;
    Particle *particles[8]; //pointer
    float rest_volume;
    Vector3 rest_dimensions; /* Cuboids default to the legacy scalar edge. */
    float rest_edge;
    float particle_radius;
    bool glued_faces[6];
    int glued_neighbors[6];
    bool full_neighbors;
    bool simulate_dofs;
    int wake_timer;
    bool wake_source;
    uint8_t break_mask;
    int sleepFrames;
    float freezeBelief;
    float activationBelief;
    float groundSupport;
    uint8_t neighborSupport;
    uint8_t supportMask;
    uint8_t skipCollisionVelocityFrames;
    uint8_t tetherThrowCcdFrames;
    int lifeFrames; // Elapsed lifetime ticks (60/second); queue snapshots store enqueue ticks.
    int debugClusterTag;
    // The original static voxel was already captured by activation.  Dynamic
    // descendants carrying this flag must not enqueue a second restoration
    // snapshot when their sleeping island is recycled.
    bool restorationQueued;
    // Absolute recycleFrameCounter deadline for the queued original.  The
    // dynamic island must be gone before restoration starts at this frame.
    int restorationDeadlineFrame;
    int prevGlueClusterId;
    int prevGlueClusterSize;
    int prevGlueClusterTag;
    uint8_t prevGlueClusterValid;
} Voxel;
static Voxel voxels[MAX_VOXELS];
static uint64_t nextVoxelIdentity = 1;
static int voxel_count = 0;
static Particle particles_pool[MAX_PARTICLES];
static Particle *active_particles[MAX_PARTICLES]; //pointer
static Particle *sim_particles[MAX_PARTICLES]; //pointer
// Collision traversal is intentionally independent from the full simulation
// list.  Interior structural particles still integrate and participate in VGS,
// but do not need to be hashed or projected against scene geometry.
static Particle *collision_particles[MAX_PARTICLES]; //pointer
static Particle *fluid_particles[MAX_PARTICLES];
static int particle_pool_count = 0;
static int active_particle_count = 0;
static int sim_particle_count = 0;
static int collision_particle_count = 0;
static int fluid_particle_count = 0;
static int fluidSettleSteps = 0;
static int fluidReducedRatePhase = 0;
static bool fluidReducedRate = false;
static bool fluidPreviousCentroidValid = false;
static Vector3 fluidPreviousCentroid = { 0.0f, 0.0f, 0.0f };
static _Atomic int fluidDynamicCollisionCount = 0;
static int fluidDynamicVoxelIndices[MAX_VOXELS];
static int fluidDynamicVoxelCount = 0;
static int active_fluid_particle_count = 0;
static uint16_t collision_particle_structural_refs[MAX_PARTICLES];
static uint16_t collision_particle_shell_refs[MAX_PARTICLES];
static int free_particle_indices[MAX_PARTICLES];
static int free_particle_count = 0;
static int particle_sync_stamp = 1;
static bool collisionTopologyDirty = true;
static uint64_t collisionMetadataGeneration = 1;
static uint64_t tetherThrowCcdHitCount = 0;
static uint64_t tetherThrowCcdIdentities[TETHER_THROW_CCD_SNAPSHOT_CAPACITY];
static int tetherThrowCcdActiveCount = 0;

typedef struct {
    int gx, gy, gz;
    uint64_t source_identity;
    Vector3 impulse;
    int frames_remaining;
} PendingTetherImpact;

static PendingTetherImpact pendingTetherImpacts[TETHER_THROW_CCD_SNAPSHOT_CAPACITY];
static int pendingTetherImpactCount = 0;

typedef struct {
    int id;
    int x, y, z;
    float t;
    Vector3 normal;
} VoxelHit;

typedef struct {
    uint64_t identity;
    Vector3 particle_start[VOXEL_CORNER_COUNT];
} TetherThrowCcdSnapshot;

static inline bool voxel_is_awake_dynamic(const Voxel *voxel) 
{
    return voxel && voxel->simulate && !voxel->sleeping;
}

static int active_voxels[MAX_VOXELS];
static int active_voxel_count = 0;
static int dynamic_voxels[MAX_VOXELS];
static int dynamic_voxel_count = 0;
static bool dynamic_voxels_dirty = true;

static void ensure_dynamic_voxels(void) {
    if (!dynamic_voxels_dirty) return;
    dynamic_voxels_dirty = false;
    dynamic_voxel_count = 0;
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].simulate) {
            dynamic_voxels[dynamic_voxel_count++] = i;
        }
    }
}

static void rebuild_active_voxels(void) {
    active_voxel_count = 0;
    dynamic_voxel_count = 0;
    dynamic_voxels_dirty = false;
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].simulate) {
            dynamic_voxels[dynamic_voxel_count++] = i;
            if (voxel_is_awake_dynamic(&voxels[i])) {
                active_voxels[active_voxel_count++] = i;
            }
        }
    }
}
static int collisionVoxelClusterIds[MAX_VOXELS];
static int collisionVoxelGlueNeighbors[MAX_VOXELS][6];
static int glueTopologyHashVoxel[HASH_SIZE];
static int glueTopologyHashX[HASH_SIZE];
static int glueTopologyHashY[HASH_SIZE];
static int glueTopologyHashZ[HASH_SIZE];
static int particleHashActiveSize = 1024;
static int tether_apply_stamp = 1;
static _Atomic int particle_hash_head[PARTICLE_HASH_SIZE];
static int particle_hash_next[MAX_PARTICLES];
static Particle *particle_snapshot[MAX_PARTICLES];
typedef struct { float x, y, z, weight; } PairCorrection;
static PairCorrection *pairCorrectionScratch = NULL; 
static size_t pairCorrectionScratchCapacity = 0;
static int pairCorrectionScratchSlots = 0;
static int glueClusterIndices[MAX_VOXELS];
static unsigned char glueClusterVisited[MAX_VOXELS];
static unsigned char sleepClusterVisited[MAX_VOXELS];
static unsigned char recycleSleepReady[MAX_VOXELS];
static int recycleLifetimeParent[MAX_VOXELS];
static int recycleLifetimeHead[MAX_VOXELS];
static int recycleLifetimeNext[MAX_VOXELS];
static int recycleLifetimeParticleVoxel[MAX_PARTICLES];
static int deactIslandParent[MAX_VOXELS];
static int deactIslandHead[MAX_VOXELS];
static int deactIslandNext[MAX_VOXELS];
static int deactParticleVoxel[MAX_PARTICLES];
static unsigned char recycleLifetimeExpired[MAX_VOXELS];
static unsigned char recycleLifetimeOutside[MAX_VOXELS];
static unsigned char recycleRestorationDue[MAX_VOXELS];
static unsigned char recycleComponentAllSleeping[MAX_VOXELS];
static unsigned char recycleComponentAllAwake[MAX_VOXELS];
static int recycleComponentRestoreCount[MAX_VOXELS];
static unsigned char voxelCalmFlags[MAX_VOXELS];
static _Atomic unsigned char activationClaims[MAX_VOXELS];
static bool dynamicGlueClustersInitialized = false;
#define DEBUG_CLUSTER_TAG_MAX 64
#define DEBUG_CONTAINER_TAG 60
static float freezeBeliefScratch[MAX_VOXELS];
static int freezeDistance[MAX_VOXELS];
static int overhangDistance[MAX_VOXELS];
static uint8_t freezeBoundaryFlags[MAX_VOXELS];
static uint8_t staticBeliefDirty[MAX_VOXELS];
static int staticBeliefDirtyList[MAX_VOXELS];
static int staticBeliefDirtyCount = 0;
static uint8_t staticBeliefQueued[MAX_VOXELS];
static bool staticBeliefsInitialized = false;
static bool staticBeliefsForceFullRefresh = false;
// Activation removes many static voxels before support is read again. During
// that transaction, one full-refresh request replaces per-voxel world scans.
static unsigned int staticBeliefBatchDepth = 0;

#ifdef ACTIVATION_PROFILE
static struct {
    uint64_t columnScans, columnVisits, supportRefreshes;
    double removalMs, supportMs;
} activationProfile;
#endif
static int debugSmushLogBudget = 0;
static Voxel recycleQueue[MAX_VOXELS];
static Voxel recycleQueueScratch[MAX_VOXELS];
static int recycleQueueHead = 0;
static int recycleQueueTail = 0;
static int recycleQueueCount = 0;
static int recycleFrameCounter = 0; // Elapsed gameplay time in 60 Hz ticks.
static double recycleTickRemainder = 0;
#if defined(FIREFIGHT_TESTING) && !defined(DEBRIS_BENCHMARK)
#define DEBRIS_COUNT(x) ((void)(x))
#else
#define DEBRIS_COUNT(x) ((void)0)
#endif
static atomic_uint activationClaimRevision;
static bool completeSleepIsland;
static int enemy_equipment_owner(int v);
static unsigned long long sleepGroupsChecked,sleepGroupsBlocked,sleepGroupsFrozen,wakeQueries,wakeTransitions;
static unsigned long long sleepProtected,sleepMixed,sleepNotCalm,sleepUnsupported;
static int recycleUpdateCounter = 0; // Actual updates, for same-update damage deduplication.
static bool staticEditBatch = false;
static void regeneration_step(float dt);
static void regeneration_reset(void);
static void regeneration_shutdown(void);
static void regeneration_draw(void);
static void regeneration_net_send(int peer, bool active);
static bool regeneration_net_receive(NetMessageType type, NetReader *reader);
static inline int grid_to_chunk_coord(int g);
static int addVoxel(float px, float py, float pz, bool fixed, bool simulate, Color color, int type);
static void golem_physics_reset(void);
static void golem_lab_draw(void);
static void golem_collision_groups(void);
static int add_fluid_cell(float px, float py, float pz, Color color);
static void rebuild_voxel_hash(void);
static void voxel_measure_strain(const Voxel *voxel,
                                 float *out_max_strain,
                                 float *out_max_shear);
static int build_glue_cluster_indices(int start_idx, int *out_indices);
static void build_glue_cluster_ids(int *out_cluster_id);
static void rebuild_particle_collision_metadata(void);
static int gather_glued_neighbors(int voxel_idx, int *out, int max_out);
static int gather_glued_neighbors_symmetric(int voxel_idx, int *out, int max_out);
static bool voxel_connected_to_static_world(const Voxel *voxel);
static bool glue_cluster_has_static_support(const int *cluster, int cluster_count);
static void measure_tether_cluster(int player_idx, const int *cluster, int cluster_count);
static bool clarity_is_remains(uint64_t id);
static bool freeze_dynamic_cluster_in_place(const int *cluster, int cluster_count);
static int recycle_lifetime_find_root(int voxel_idx);
static void recycle_lifetime_union(int a, int b);
static bool build_recycle_physical_island_graph(void);
static bool restore_glue_cluster_to_static(const int *cluster, int cluster_count);
static bool cluster_is_near_original_grid_pose(const int *cluster, int cluster_count);
static void solve_static_collisions(float dt);
static void solve_fluid_static_collisions(void);
static void activate_fluid_cell(int voxel_idx);
static void activate_fluid_cluster(int seed_idx);
static void deactivate_fluid_cell(int voxel_idx);
static void log_dynamic_glue_cluster_breaks(void);
static int enemy_voxel(uint64_t id);
static int get_goliath_owner_of_voxel(int voxel_idx);
typedef struct {
    int gx, gy, gz;
    Color color;
    int type;
    bool fixed;
    bool reinforced;
    bool persistentConstruction;
    int voxelIndex;
    int debugTag;
    uint32_t towerTag;
    int activator;
    bool restorationQueued;
    int restorationDeadlineFrame;
} UnitVoxelSeed;

typedef struct {
    UnitVoxelSeed voxels[MAX_VOXELS];
    int count;
} UnitVoxelBuffer;

static void refresh_static_voxel_beliefs(void);
static void mark_static_beliefs_dirty_for_voxel(const Voxel *voxel);
static void mark_static_beliefs_dirty_column_above(int gx, int gz, int gy);
static void update_dynamic_activation_beliefs(void);
static bool activate_static_voxel_for_tether(int voxel_idx, int activator, float activationBelief);
typedef enum {LAB_NONE, LAB_LOGS, LAB_SWING, LAB_PIT, LAB_TOWER, LAB_FOREST} TrapLabCase;
static TrapLabCase trapLabCase;
static void trap_lab_start(TrapLabCase which);
static void trap_lab_tick(float dt);
static void trap_lab_draw(void);
static bool trap_lab_switch(int id,int owner);
static void trap_lab_ramp(Player *p,float originalZ);
static const char *trapLabNames[]={"","logs","swing","pit","tower","forest"};
static bool foundry_trap_hit(int voxel_idx,int actor,bool payload);
static void foundry_traps_prepare(void);
struct RocketBlastCover;
static void foundry_traps_blast(Vector3 pos,int owner,const struct RocketBlastCover *cover);
static void foundry_traps_hits(void);
static void foundry_traps_reset(void);
static void foundry_traps_draw(void);
static int rip_single_static_voxel(int voxel_idx, int activator);
static bool activate_static_voxels_near_region(int minx, int maxx,
                                                int miny, int maxy,
                                                int minz, int maxz,
                                                int activator);
static bool wake_sleeping_cluster_in_place(int start_idx);

#define PBD_MAX_THREADS 8
#define PBD_PARALLEL_MIN_WORK 512
#define PBD_PARALLEL_MIN_CHUNK 32

typedef void (*PbdParallelFn)(int start, int end, int worker_id, void *user);

typedef struct {
    pthread_t *threads;
    struct PbdWorkerCtx *ctxs;
    int thread_count;
    pthread_mutex_t mutex;
    pthread_cond_t cond;
    pthread_cond_t done;
    bool shutdown;
    int job_epoch;
    int range_start;
    int range_end;
    int chunk;
    PbdParallelFn fn;
    void *user;
    int pending;
    atomic_int next_index;
} PbdThreadPool;

typedef struct PbdWorkerCtx {
    PbdThreadPool *pool;
    int id;
} PbdWorkerCtx;

static PbdThreadPool pbd_pool = { 0 };
static bool physics_force_single_cpu = false;

static void pbd_threadpool_run_job(PbdThreadPool *pool,
                                   int worker_id,
                                   PbdParallelFn fn,
                                   void *user,
                                   int range_end,
                                   int chunk) {
    (void)worker_id;
    for (;;) {
        int start = atomic_fetch_add_explicit(&pool->next_index, chunk, memory_order_relaxed);
        if (start >= range_end) {
            break;
        }
        int end = start + chunk;
        if (end > range_end) {
            end = range_end;
        }
        fn(start, end, worker_id, user);
    }
}

static void *pbd_worker_main(void *arg) {
    PbdWorkerCtx *ctx = (PbdWorkerCtx *)arg;
    PbdThreadPool *pool = ctx->pool;
    int last_epoch = 0;
    for (;;) {
        pthread_mutex_lock(&pool->mutex);
        while (!pool->shutdown && pool->job_epoch == last_epoch) {
            pthread_cond_wait(&pool->cond, &pool->mutex);
        }
        if (pool->shutdown) {
            pthread_mutex_unlock(&pool->mutex);
            break;
        }
        PbdParallelFn fn = pool->fn;
        void *user = pool->user;
        int range_end = pool->range_end;
        int chunk = pool->chunk;
        int epoch = pool->job_epoch;
        pthread_mutex_unlock(&pool->mutex);

        pbd_threadpool_run_job(pool, ctx->id, fn, user, range_end, chunk);

        pthread_mutex_lock(&pool->mutex);
        pool->pending--;
        if (pool->pending == 0) {
            pthread_cond_signal(&pool->done);
        }
        last_epoch = epoch;
        pthread_mutex_unlock(&pool->mutex);
    }
    return NULL;
}

static int pbd_worker_count_from_system(void) {
    if (getenv("FPS_FORCE_CPU_ST") != NULL) return 0;
#ifdef _WIN32
    DWORD cores = 0;
#if defined(_WIN32_WINNT) && _WIN32_WINNT >= 0x0601
    cores = GetActiveProcessorCount(ALL_PROCESSOR_GROUPS);
#else
    SYSTEM_INFO info;
    GetSystemInfo(&info);
    cores = info.dwNumberOfProcessors;
#endif
    if (cores < 2) {
        return 0;
    }
    int workers = (int)cores - 1;
#else
    long cores = sysconf(_SC_NPROCESSORS_ONLN);
    if (cores < 2) {
        return 0;
    }
    int workers = (int)cores - 1;
#endif
    if (workers > PBD_MAX_THREADS) {
        workers = PBD_MAX_THREADS;
    }
    return workers;
}

static void init_pbd_thread_pool(void) {
    if (pbd_pool.threads) {
        return;
    }
    int workers = pbd_worker_count_from_system();
    if (workers <= 0 || physicsBackend.requested == PHYSICS_BACKEND_CPU_ST) {
        physicsBackend.cpu_workers = 0;
        return;
    }
    pbd_pool.thread_count = 0;
    pbd_pool.threads = (pthread_t *)calloc((size_t)workers, sizeof(pthread_t));
    pbd_pool.ctxs = (PbdWorkerCtx *)calloc((size_t)workers, sizeof(PbdWorkerCtx));
    if (!pbd_pool.threads || !pbd_pool.ctxs) {
        free(pbd_pool.threads);
        free(pbd_pool.ctxs);
        pbd_pool.threads = NULL;
        pbd_pool.ctxs = NULL;
        physicsBackend.cpu_workers = 0;
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason),
                 "CPU worker allocation failed; using single-threaded physics");
        return;
    }
    pthread_mutex_init(&pbd_pool.mutex, NULL);
    pthread_cond_init(&pbd_pool.cond, NULL);
    pthread_cond_init(&pbd_pool.done, NULL);
    pbd_pool.shutdown = false;
    pbd_pool.job_epoch = 0;
    pbd_pool.pending = 0;
    for (int i = 0; i < workers; ++i) {
        pbd_pool.ctxs[i].pool = &pbd_pool;
        pbd_pool.ctxs[i].id = i;
        if (pthread_create(&pbd_pool.threads[i], NULL, pbd_worker_main, &pbd_pool.ctxs[i]) != 0) {
            snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason),
                     "created %d of %d requested CPU workers", pbd_pool.thread_count, workers);
            break;
        }
        pbd_pool.thread_count++;
    }
    physicsBackend.cpu_workers = pbd_pool.thread_count;
    if (pbd_pool.thread_count <= 0) {
        pthread_cond_destroy(&pbd_pool.cond);
        pthread_cond_destroy(&pbd_pool.done);
        pthread_mutex_destroy(&pbd_pool.mutex);
        free(pbd_pool.threads);
        free(pbd_pool.ctxs);
        pbd_pool.threads = NULL;
        pbd_pool.ctxs = NULL;
    }
}

static void shutdown_pbd_thread_pool(void) {
    free(pairCorrectionScratch);
    pairCorrectionScratch = NULL;
    pairCorrectionScratchCapacity = 0;
    pairCorrectionScratchSlots = 0;
    if (!pbd_pool.threads) {
        return;
    }
    pthread_mutex_lock(&pbd_pool.mutex);
    pbd_pool.shutdown = true;
    pthread_cond_broadcast(&pbd_pool.cond);
    pthread_mutex_unlock(&pbd_pool.mutex);
    for (int i = 0; i < pbd_pool.thread_count; ++i) {
        pthread_join(pbd_pool.threads[i], NULL);
    }
    pthread_cond_destroy(&pbd_pool.cond);
    pthread_cond_destroy(&pbd_pool.done);
    pthread_mutex_destroy(&pbd_pool.mutex);
    free(pbd_pool.threads);
    free(pbd_pool.ctxs);
    pbd_pool.threads = NULL;
    pbd_pool.ctxs = NULL;
    pbd_pool.thread_count = 0;
    physicsBackend.cpu_workers = 0;
    pbd_pool.shutdown = false;
}

static void pbd_parallel_for(int start, int end, PbdParallelFn fn, void *user) {
    if (end <= start) {
        return;
    }
    int range = end - start;
    if (physics_force_single_cpu || !pbd_pool.threads || pbd_pool.thread_count <= 0 || range < PBD_PARALLEL_MIN_WORK) {
        fn(start, end, -1, user);
        return;
    }
    int chunk = range / (pbd_pool.thread_count * 4);
    if (chunk < PBD_PARALLEL_MIN_CHUNK) {
        chunk = PBD_PARALLEL_MIN_CHUNK;
    }
    if (chunk < 1) {
        chunk = 1;
    }

    double t0 = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
    pthread_mutex_lock(&pbd_pool.mutex);
    pbd_pool.fn = fn;
    pbd_pool.user = user;
    pbd_pool.range_start = start;
    pbd_pool.range_end = end;
    pbd_pool.chunk = chunk;
    pbd_pool.pending = pbd_pool.thread_count;
    pbd_pool.job_epoch++;
    if (pbd_pool.job_epoch == 0) {
        pbd_pool.job_epoch = 1;
    }
    atomic_store_explicit(&pbd_pool.next_index, start, memory_order_relaxed);
    pthread_cond_broadcast(&pbd_pool.cond);
    pthread_mutex_unlock(&pbd_pool.mutex);
    double t_dispatch = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;

    pbd_threadpool_run_job(&pbd_pool, -1, fn, user, end, chunk);
    double t_job = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;

    pthread_mutex_lock(&pbd_pool.mutex);
    while (pbd_pool.pending > 0) {
        pthread_cond_wait(&pbd_pool.done, &pbd_pool.mutex);
    }
    pthread_mutex_unlock(&pbd_pool.mutex);
    double t_wait = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
    if (pbdProfileEnabled) {
        pbdCpuProfile.t_parallel_overhead_ms += (t_dispatch - t0) + (t_wait - t_job);
    }
}
static float compute_cluster_freeze_belief(const UnitVoxelBuffer *buffer, int startIndex);
static void rollback_activation_buffer(UnitVoxelBuffer *buffer, int startIndex);
static bool dynamic_belief_overcomes_static(float dynamicBelief, float frozenBelief);
static bool ranges_overlap(int minA, int maxA, int minB, int maxB);
static uint8_t compute_static_support_mask(const Voxel *voxel);
static bool list_contains_index(const int *list, int count, int value);
static int gather_static_face_neighbors(const Voxel *voxel, int *out, int max_out);
static int gather_static_voxels_near_point(Vector3 point, float radius, int *out, int max_out);
static bool push_particle_out_of_static(const Voxel *static_voxel, Particle *particle, float radius); //pointer
static void glue_dynamic_voxel_to_static_neighbors(void);
static void glue_dynamic_voxel_to_static_neighbors_for_voxel(int voxel_idx);
static bool recycle_queue_push(const Voxel *voxel);
static void recycle_queue_remove_region(int minx, int maxx,
                                        int miny, int maxy,
                                        int minz, int maxz);
static bool voxel_is_at_rest_location(const Voxel *voxel);
static bool voxel_outside_world_bounds(const Voxel *voxel);
static void recycle_dead_voxels(float dt);
static void update_projectiles(float dt);
static void handle_pbd_projectile_hits(void);
static bool keyboard_player_index(int index);
static void mark_chunk_dirty_for_grid(int gx, int gy, int gz);
static void mark_chunks_dirty_for_region(int minx,int maxx,int miny,int maxy,int minz,int maxz);
static void refresh_surfaces_in_region(int minx,int maxx,int miny,int maxy,int minz,int maxz);
static void mark_all_chunks_dirty(void);
static void clear_all_chunks(void);
#if defined(_MSC_VER)
#define FORCE_INLINE static __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define FORCE_INLINE static inline __attribute__((always_inline))
#else
#define FORCE_INLINE static inline
#endif

FORCE_INLINE Vector3 v_add(Vector3 a, Vector3 b) {
    return (Vector3){ a.x + b.x, a.y + b.y, a.z + b.z };
}
FORCE_INLINE Vector3 v_sub(Vector3 a, Vector3 b) {
    return (Vector3){ a.x - b.x, a.y - b.y, a.z - b.z };
}
FORCE_INLINE Vector3 v_mul(Vector3 v, float s) {
    return (Vector3){ v.x * s, v.y * s, v.z * s };
}
FORCE_INLINE float v_dot(Vector3 a, Vector3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
FORCE_INLINE Vector3 v_cross(Vector3 a, Vector3 b) {
    return (Vector3){
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    };
}
FORCE_INLINE float v_length(Vector3 v) {
    return sqrtf(v.x * v.x + v.y * v.y + v.z * v.z);
}
FORCE_INLINE Vector3 v_norm(Vector3 v) {
    float len = v_length(v);
    if (len == 0.0f) {
        return (Vector3){ 0.0f, 0.0f, 0.0f };
    }
    return v_mul(v, 1.0f / len);
}
FORCE_INLINE bool v_isfinite(Vector3 v) {
    return isfinite(v.x) && isfinite(v.y) && isfinite(v.z);
}
static void set_voxel_velocity(Voxel *voxel, Vector3 vel);
static void draw_creative_help_overlay(int player_idx, int view_w, int view_h);
static bool ce_mouse_blocked(void);

static void unit_voxel_buffer_clear(UnitVoxelBuffer *buffer) {
    if (!buffer) {
        return;
    }
    int existing = buffer->count;
    if (existing < 0 || existing > MAX_VOXELS) {
        existing = 0;
    }
    for (int i = 0; i < existing; ++i) {
        int idx = buffer->voxels[i].voxelIndex;
        if (idx >= 0 && idx < voxel_count) {
            voxels[idx].pendingActivation = false;
            atomic_store_explicit(&activationClaims[idx], 0, memory_order_release);
        }
    }
    buffer->count = 0;
}

static bool unit_voxel_buffer_push(UnitVoxelBuffer *buffer,
                                   int gx, int gy, int gz,
                                   Color color, int type,
                                   bool fixed, int voxelIndex,
                                   int debugTag, int activator)
{
    if (!buffer || buffer->count >= MAX_VOXELS) {
        return false;
    }
    buffer->voxels[buffer->count++] = (UnitVoxelSeed){
        .gx = gx,
        .gy = gy,
        .gz = gz,
        .color = color,
        .type = type,
        .fixed = fixed,
        .voxelIndex = voxelIndex,
        .reinforced = voxelIndex>=0 && voxelIndex<voxel_count && voxels[voxelIndex].reinforced,
        .persistentConstruction = voxelIndex>=0 && voxelIndex<voxel_count && voxels[voxelIndex].persistentConstruction,
        .towerTag=voxelIndex>=0 && voxelIndex<voxel_count?voxels[voxelIndex].towerTag:0,
        .debugTag = debugTag,
        .activator = activator,
        .restorationQueued = false,
        .restorationDeadlineFrame = 0
    };
    return true;
}

static void rollback_activation_buffer(UnitVoxelBuffer *buffer, int startIndex)
{
    if (!buffer) {
        return;
    }
    if (startIndex < 0) {
        startIndex = 0;
    }
    if (startIndex > buffer->count) {
        return;
    }
    for (int i = startIndex; i < buffer->count; ++i) {
        int idx = buffer->voxels[i].voxelIndex;
        if (idx >= 0 && idx < voxel_count) {
            voxels[idx].pendingActivation = false;
            atomic_store_explicit(&activationClaims[idx], 0, memory_order_release);
        }
    }
    if(buffer->count!=startIndex)atomic_fetch_add_explicit(&activationClaimRevision,1,memory_order_release);
    buffer->count = startIndex;
}

static inline float voxel_particle_radius(const Voxel *v) {
    float r = v->particle_radius;
    if (r <= 0.0f) {
        r = 0.5f * v->rest_edge;
    }
    return r;
}

static bool debugDrawParticles = false;
static bool debugColorParticlesByVelocity = false;
static bool debugConsoleOpen = false;
static int mouseSeat=-1,mouseSlot=-1;
static bool mouseCaptured,mouseButtonsArmed,mouseTetherHeld;
static Vector2 mouseFrameDelta;
static bool mouse_owns(int slot){return slot==mouseSlot && slot>=0;}
static void mouse_sync(void);
static void mouse_frame(float dt);
static void mouse_command(NetInputCommand *command,int seat,int slot,float dt);
static const float PARTICLE_DEBUG_MARKER_RADIUS = 0.6f;
static const float PARTICLE_DEBUG_MAX_SPEED = 20.0f;
static bool debugLogGlueClusters = false;
static bool sfxEnabled = true;
static Music gameMusic;
static bool gameMusicReady = false;
static bool gameMusicPlaying = false;

enum { LAB_SHOTGUN, LAB_RAIL, LAB_GLOB, LAB_SPLAT, LAB_LAUNCH, LAB_BOOM, LAB_DMR, LAB_GLOCK,
       LAB_DEFAULT, LAB_VOXEL, LAB_FRACTURE, LAB_SWISH, LAB_SHEAR, LAB_STRIKE, LAB_VOICE_COUNT };
enum { LAB_VARIANTS = 4 };
typedef enum {
    SFX_FIRE = 0,
    SFX_IMPACT,
    SFX_MELEE,
    SFX_GLUE_BREAK,
    SFX_KILL,
    SFX_DEATH,
    SFX_SHIELD,
    SFX_SMUSH,
    SFX_EXPLOSION,
    SFX_TETHER,
    SFX_WIN,
    SFX_SHIELD_BREAK,
    SFX_STEP_1, SFX_STEP_2, SFX_STEP_3, SFX_SQUEAK,
    SFX_PLAYER_HURT, SFX_SIGHT_GROWL, SFX_EXPOSED,
    SFX_LAB_FIRST, SFX_LAB_BEAM = SFX_LAB_FIRST + LAB_VARIANTS*LAB_VOICE_COUNT,
    SFX_LAB_SIZZLE, SFX_LAB_MOTOR, SFX_COUNT
} SfxId;

static Sound sfxSounds[SFX_COUNT];
static float sfxLastPlay[SFX_COUNT];
static const float sfxCooldowns[SFX_COUNT] = {
    0.0f,  // fire
    0.1f,  // impact
    0.05f, // melee
    0.1f,  // glue break
    0.0f,  // kill
    0.0f,  // death
    0.00f, // shield
    0.0f,  // smush
    0.0f,  // explosion
    0.1f,  // tether
    0.0f,  // win
    0.1f,  // shield break
    .08f,.08f,.08f,0,.15f,0,0
};
static const float sfxChances[SFX_COUNT] = {
    1.00f,  // fire
    0.5f,  // impact
    1.00f,  // melee
    0.5f,  // glue break
    1.00f,  // kill
    1.00f,  // death
    1.00f,  // shield
    1.00f,  // smush
    1.00f,  // explosion
    1.00f,  // tether
    1.00f,  // win
    1.00f,  // shield break
    1,1,1,1,1,1,1
};
static bool sfxReady = false;
static float smushBannerTimer = 0.0f;
static bool debugLogVoxelRecycle = false;
static bool debugLogActivationFailures = false;
static bool debugLogRestoreFailures = false;
static bool debugLogVoxelBlowup = false;
static bool debugLogSmush = false;
static bool debugLogSmushHits = false;
static bool debugLogSmushDeaths = false;
static bool debugLogRestoreClusters = false;
static int debugBlowupLogBudget = 0;
static bool debugLogClusterBreaksOnly = false;
static bool debugSfxKeysEnabled = false;
static bool aimAssistEnabled = true;
static bool aimAssistDebugDraw = false;
static Vector3 aimAssistDebugTarget[MAX_COMBATANTS];
static bool aimAssistDebugHasTarget[MAX_COMBATANTS];
static bool creativeModeActive = false;
static int creativeBrushSpan[MAX_PLAYERS] = { 3, 3, 3, 3 };
static int creativePickupType[MAX_PLAYERS] = { 0, 0, 0, 0 };
static int creativeMapSlot = 0;
static bool useCustomMap = false;
static int creativeBlockColorIndex[MAX_PLAYERS] = { 0, 0, 0, 0 };
static bool creativeHelpVisible[MAX_PLAYERS] = { true, true, true, true };
static bool debugLogActivation = false;
static bool debugLogVoxelDeactivation = false;
static FILE *debugLogFile = NULL;
static bool logsEnabled = true;
static int logLevelEnabled = LOG_ALL;
static int debugSupportLogBudget = 512;
static const float DEBUG_FALL_LOG_THRESHOLD = -5.0f;
static const int DEBUG_FALL_LOG_BUDGET = 32;
static bool debugLogFall = false;
static bool debugShowBeliefColors = false;
static unsigned char debugTagBreakLogged[DEBUG_CLUSTER_TAG_MAX];

static const char *trace_level_label(int level) {
    switch (level) {
        case LOG_TRACE: return "TRACE";
        case LOG_DEBUG: return "DEBUG";
        case LOG_INFO: return "INFO";
        case LOG_WARNING: return "WARN";
        case LOG_ERROR: return "ERROR";
        case LOG_FATAL: return "FATAL";
        default: return "LOG";
    }
}


static bool debug_should_log_message(const char *text) {
    if (!debugLogClusterBreaksOnly) {
        return true;
    }
    if (!text) {
        return false;
    }
    if (strstr(text, "[GlueClusterBreak]")) {
        return true;
    }
    if (strstr(text, "[GlueTagBreak]")) {
        return true;
    }
    if (strstr(text, "[Recycle]")) {
        return true;
    }
    if (strstr(text, "[ActivationFail]")) {
        return true;
    }
    if (strstr(text, "[RestoreFail]")) {
        return true;
    }
    if (strstr(text, "[VoxelBlowup]")) {
        return true;
    }
    if (strstr(text, "[DynamicVoxel]")) {
        return true;
    }
    if (strstr(text, "[Smush]")) {
        return true;
    }
    if (text[0] == '[') {
        return true;
    }
    if (strstr(text, "Logging TraceLog output to")) {
        return true;
    }
    if (strstr(text, "Failed to open log file")) {
        return true;
    }
    return false;
}

static void DebugTraceLogCallback(int logLevel, const char *text, va_list args) {
    if (!debug_should_log_message(text)) {
        return;
    }
    FILE *console = (logLevel >= LOG_WARNING) ? stderr : stdout;
    //FILE *console = (logLevel >= LOG_FATAL) ? stderr : stdout;
    va_list console_args;
    va_copy(console_args, args);
    vfprintf(console, text, console_args);
    fprintf(console, "\n");
    va_end(console_args);

    if (!debugLogFile) {
        return;
    }

    va_list file_args;
    va_copy(file_args, args);
    fprintf(debugLogFile, "[%s] ", trace_level_label(logLevel));
    vfprintf(debugLogFile, text, file_args);
    fprintf(debugLogFile, "\n");
    fflush(debugLogFile);
    va_end(file_args);
}

static void InitDebugLogging(void) {
    const char *log_path = getenv("FPS_RAY_LOG");
    if (!log_path || log_path[0] == '\0') {
        log_path = "fps_ray.log";
    }
    debugLogFile = fopen(log_path, "w");
    SetTraceLogCallback(DebugTraceLogCallback);
    if (debugLogFile) {
        TraceLog(LOG_INFO, "Logging TraceLog output to %s", log_path);
    } else {
        TraceLog(LOG_WARNING, "Failed to open log file at %s", log_path);
    }
}

static void SetLoggingEnabled(bool enabled) {
    if (enabled) {
        if (!debugLogFile) {
            InitDebugLogging();
        }
        SetTraceLogLevel(logLevelEnabled);
        logsEnabled = true;
    } else {
        if (logsEnabled) {
            SetTraceLogLevel(LOG_NONE);
            if (debugLogFile) {
                fclose(debugLogFile);
                debugLogFile = NULL;
            }
            logsEnabled = false;
        }
    }
}

static const int corner_signs[8][3] = {
    { -1, -1, -1 }, {  1, -1, -1 },
    { -1,  1, -1 }, {  1,  1, -1 },
    { -1, -1,  1 }, {  1, -1,  1 },
    { -1,  1,  1 }, {  1,  1,  1 }
};

static const int face_corner_indices[6][4] = {
    { 1, 3, 5, 7 }, // +X
    { 0, 2, 4, 6 }, // -X
    { 2, 3, 6, 7 }, // +Y
    { 0, 1, 4, 5 }, // -Y
    { 4, 5, 6, 7 }, // +Z
    { 0, 1, 2, 3 }  // -Z
};

static const int face_offsets[6][3] = {
    { 1, 0, 0 },
    { -1, 0, 0 },
    { 0, 1, 0 },
    { 0, -1, 0 },
    { 0, 0, 1 },
    { 0, 0, -1 }
};

static const int opposite_face[6] = { 1, 0, 3, 2, 5, 4 };

static const int voxel_edge_pairs[12][2] = {
    {0,1},{1,3},{3,2},{2,0},
    {4,5},{5,7},{7,6},{6,4},
    {0,4},{1,5},{3,7},{2,6}
};

typedef struct {
    float minx, maxx;
    float miny, maxy;
    float minz, maxz;
} VoxelWorldBounds;

static void voxel_world_bounds(const Voxel *v, VoxelWorldBounds *out) {
    if (!out || !v) {
        return;
    }
    float half = 0.5f * v->rest_edge;
    out->minx = v->pos.x - half;
    out->maxx = v->pos.x + half;
    out->miny = v->pos.y - half;
    out->maxy = v->pos.y + half;
    out->minz = v->pos.z - half;
    out->maxz = v->pos.z + half;
}

static void voxel_particle_world_bounds(const Voxel *v, VoxelWorldBounds *out)
{
    if (!out || !v) {
        return;
    }
    Vector3 p = v->particles[0]->pos;
    float minx = p.x, maxx = p.x;
    float miny = p.y, maxy = p.y;
    float minz = p.z, maxz = p.z;
    for (int i = 1; i < 8; ++i) {
        p = v->particles[i]->pos;
        if (p.x < minx) minx = p.x;
        if (p.x > maxx) maxx = p.x;
        if (p.y < miny) miny = p.y;
        if (p.y > maxy) maxy = p.y;
        if (p.z < minz) minz = p.z;
        if (p.z > maxz) maxz = p.z;
    }
    out->minx = minx;
    out->maxx = maxx;
    out->miny = miny;
    out->maxy = maxy;
    out->minz = minz;
    out->maxz = maxz;
}


static float randf_range(float min_val, float max_val)
{
    float t = (float)rand() / (float)RAND_MAX;
    return min_val + (max_val - min_val) * t;
}

static Wave make_sfx_wave(float freq1, float freq2, float duration,
                          float amp, float noise_amp, float decay)
{
    const int sample_rate = 44100;
    int frame_count = (int)(duration * (float)sample_rate);
    if (frame_count < 1) {
        frame_count = 1;
    }
    short *data = (short *)malloc((size_t)frame_count * sizeof(short));
    if (!data) {
        return (Wave){ 0 };
    }

    const float two_pi = 2.0f * PI;
    for (int i = 0; i < frame_count; ++i) {
        float t = (float)i / (float)sample_rate;
        float env = expf(-decay * t);
        float tone = sinf(two_pi * freq1 * t);
        if (freq2 > 0.0f) {
            tone += 0.5f * sinf(two_pi * freq2 * t);
        }
        float noise = noise_amp * randf_range(-1.0f, 1.0f);
        float sample = (amp * env * tone) + (env * noise);
        if (sample > 1.0f) sample = 1.0f;
        if (sample < -1.0f) sample = -1.0f;
        data[i] = (short)(sample * 32767.0f);
    }

    Wave wave = { 0 };
    wave.frameCount = frame_count;
    wave.sampleRate = sample_rate;
    wave.sampleSize = 16;
    wave.channels = 1;
    wave.data = data;
    return wave;
}

/* A short voiced chirp, with a rising/falling pitch and soft ends (no clicks). */
static Wave make_hologram_squeak(void) {
    const int rate=44100,count=10584;
    short *data=malloc(count*sizeof(*data));if(!data)return (Wave){0};
    float phase=0;
    for(int n=0;n<count;n++){
        float t=(float)n/count,arch=sinf(PI*t);
        float frequency=1800+1900*arch+100*sinf(2*PI*7*t);
        phase+=2*PI*frequency/rate;
        data[n]=(short)(32767*.38f*arch*arch*(sinf(phase)+.18f*sinf(2*phase)));
    }
    return (Wave){.data=data,.frameCount=count,.sampleRate=rate,.sampleSize=16,.channels=1};
}
static Wave make_alert_wave(bool growl)
{
    const int rate = 44100;
    int frames = growl ? 15000 : 10000;
    short *data = calloc(frames, sizeof(*data));
    if (!data) return (Wave){0};
    float phase = 0, roughness = 0;
    for (int n = 0; n < frames; n++) {
        float t = (float)n / rate;
        float u = (float)n / frames;
        float sample;
        if (growl) {
            phase += 2*PI*(115 - 56*u + 8*sinf(2*PI*24*t))/rate;
            roughness += .13f*(randf_range(-1,1) - roughness);
            sample = sinf(PI*u)*(.34f*sinf(phase) + .16f*sinf(3*phase) + .6f*roughness);
        } else {
            bool second = t >= .12f;
            float pulse = (t - (second ? .12f : 0)) / .09f;
            float envelope = pulse < 1 ? sinf(PI*pulse) : 0;
            sample = .48f*envelope*envelope*sinf(2*PI*(second ? 540 : 810)*t);
        }
        data[n] = (short)(sample*32767);
    }
    return (Wave){.data=data,.frameCount=frames,.sampleRate=rate,.sampleSize=16,.channels=1};
}

static Wave make_footstep_wave(int variant) {
    Wave w={.frameCount=3969,.sampleRate=44100,.sampleSize=16,.channels=1};
    short *data=calloc(w.frameCount,sizeof(short));if(!data)return (Wave){0};
    unsigned seed=7919u+variant*101u;float filtered=0;
    for(unsigned n=0;n<w.frameCount;n++) {
        float t=(float)n/w.sampleRate;seed=1664525u*seed+1013904223u;
        float noise=(float)(seed>>8)/8388607.5f-1;
        filtered+=.18f*(noise-filtered);
        float attack=fminf(1,t/.002f),release=fmaxf(0,1-t/.09f);
        float tap=(.65f*filtered+.12f*sinf(2*PI*(80+variant*7)*t))*expf(-55*t);
        data[n]=(short)(32767*tap*attack*release);
    }
    w.data=data;return w;
}

static Wave make_win_song_wave(void) {
    const int sample_rate = 44100;
    float notes[] = { 261.63f, 329.63f, 392.00f, 523.25f, 392.00f, 523.25f };
    float durs[] =  { 0.15f,   0.15f,   0.15f,   0.3f,    0.15f,   0.6f };
    int count = 6;
    
    int total_frames = 0;
    for(int i=0; i<count; ++i) total_frames += (int)(durs[i] * sample_rate);
    
    short *data = (short *)malloc((size_t)total_frames * sizeof(short));
    if (!data) return (Wave){0};

    int ptr = 0;
    const float two_pi = 2.0f * PI;
    
    for (int n = 0; n < count; ++n) {
        float freq = notes[n];
        int frames = (int)(durs[n] * sample_rate);
        for (int i = 0; i < frames; ++i) {
            float t = (float)i / (float)sample_rate;
            float env = 1.0f;
            if (t > durs[n] - 0.05f) env = 1.0f - (t - (durs[n] - 0.05f)) / 0.05f;
            
            float tone = sinf(two_pi * freq * t);
            tone += 0.5f * sinf(two_pi * freq * 2.0f * t);
            
            float sample = 0.5f * env * tone;
            if (sample > 1.0f) sample = 1.0f;
            if (sample < -1.0f) sample = -1.0f;

            data[ptr++] = (short)(sample * 32767.0f);
        }
    }
    
    Wave wave = { 0 };
    wave.frameCount = total_frames;
    wave.sampleRate = sample_rate;
    wave.sampleSize = 16;
    wave.channels = 1;
    wave.data = data;
    return wave;
}

static bool load_game_music_from(const char *path)
{
    if (!path || !path[0] || !FileExists(path)) {
        return false;
    }
    gameMusic = LoadMusicStream(path);
    if (gameMusic.ctxData == NULL || gameMusic.frameCount == 0) {
        if (gameMusic.ctxData != NULL) {
            UnloadMusicStream(gameMusic);
        }
        gameMusic = (Music){ 0 };
        return false;
    }
    gameMusic.looping = true;
    SetMusicVolume(gameMusic, 0.45f);
    gameMusicReady = true;
    return true;
}

static void init_game_music(void)
{
    if (gameMusicReady) {
        return;
    }
    const char *name = "game_song.mp3";
    if (load_game_music_from(name)) {
        return;
    }
    const char *app_dir = GetApplicationDirectory();
    if (app_dir && app_dir[0]) {
        char path[1024];
        if (snprintf(path, sizeof(path), "%s%s", app_dir, name) < (int)sizeof(path) &&
            load_game_music_from(path)) {
            return;
        }
        if (snprintf(path, sizeof(path), "%s../Resources/%s", app_dir, name) < (int)sizeof(path) &&
            load_game_music_from(path)) {
            return;
        }
    }
}

static void shutdown_game_music(void)
{
    if (gameMusicPlaying) {
        StopMusicStream(gameMusic);
        gameMusicPlaying = false;
    }
    if (gameMusicReady) {
        UnloadMusicStream(gameMusic);
        gameMusic = (Music){ 0 };
        gameMusicReady = false;
    }
}

static bool gameplay_music_wanted(void)
{
    if (gameState != GAME_STATE_PLAYING &&
        gameState != GAME_STATE_PAUSED &&
        gameState != GAME_STATE_DRONE_INTRO) {
        return false;
    }
    return gameMode == GAME_MODE_DEATHMATCH || gameMode == GAME_MODE_FIREFIGHT;
}

static void update_game_music(void)
{
    if (!gameMusicReady) {
        return;
    }
    bool want = gameplay_music_wanted();
    if (want && !gameMusicPlaying) {
        PlayMusicStream(gameMusic);
        gameMusicPlaying = true;
    } else if (!want && gameMusicPlaying) {
        StopMusicStream(gameMusic);
        SeekMusicStream(gameMusic, 0.0f);
        gameMusicPlaying = false;
    }
    if (gameMusicPlaying) {
        UpdateMusicStream(gameMusic);
    }
}

#include "weapon_audio.inc"
static void init_sfx(void)
{
    if (sfxReady) {
        return;
    }
    InitAudioDevice();
    for (int i = 0; i < SFX_COUNT; ++i) {
        sfxLastPlay[i] = -1000.0f;
    }

    Wave wave = { 0 };
    wave = make_sfx_wave(1400.0f, 2200.0f, 0.05f, 0.8f, 0.02f, 45.0f);
    sfxSounds[SFX_FIRE] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(220.0f, 0.0f, 0.16f, 0.65f, 0.55f, 18.0f);
    sfxSounds[SFX_IMPACT] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(320.0f, 640.0f, 0.12f, 0.7f, 0.25f, 16.0f);
    sfxSounds[SFX_MELEE] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(520.0f, 900.0f, 0.10f, 0.55f, 0.08f, 24.0f);
    sfxSounds[SFX_GLUE_BREAK] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(760.0f, 1020.0f, 0.22f, 0.7f, 0.04f, 10.0f);
    sfxSounds[SFX_KILL] = LoadSoundFromWave(wave);
    UnloadWave(wave);
    
    wave = make_sfx_wave(140.0f, 90.0f, 0.30f, 0.75f, 0.20f, 6.0f);
    sfxSounds[SFX_DEATH] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(980.0f, 2600.0f, 0.10f, 0.65f, 0.18f, 20.0f);
    sfxSounds[SFX_SHIELD] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(180.0f, 420.0f, 0.24f, 0.7f, 0.45f, 12.0f);
    sfxSounds[SFX_SHIELD_BREAK] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(140.0f, 0.0f, 0.20f, 0.9f, 0.45f, 10.0f);
    sfxSounds[SFX_SMUSH] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(100.0f, 20.0f, 0.10f, 1.2f, 0.4f, 20.0f);
    sfxSounds[SFX_EXPLOSION] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    wave = make_sfx_wave(520.0f, 1200.0f, 0.12f, 0.75f, 0.10f, 18.0f);
    sfxSounds[SFX_TETHER] = LoadSoundFromWave(wave);
    UnloadWave(wave);
    
    wave = make_win_song_wave();
    sfxSounds[SFX_WIN] = LoadSoundFromWave(wave);
    UnloadWave(wave);

    for(int n=0;n<3;n++) {
        wave=make_footstep_wave(n);
        sfxSounds[SFX_STEP_1+n]=LoadSoundFromWave(wave);UnloadWave(wave);
    }
    wave=make_sfx_wave(125,350,.09f,.56f,.42f,32);
    sfxSounds[SFX_PLAYER_HURT]=LoadSoundFromWave(wave);UnloadWave(wave);
    wave=make_alert_wave(true);
    sfxSounds[SFX_SIGHT_GROWL]=LoadSoundFromWave(wave);UnloadWave(wave);
    wave=make_alert_wave(false);
    sfxSounds[SFX_EXPOSED]=LoadSoundFromWave(wave);UnloadWave(wave);
    wave=make_hologram_squeak();
    sfxSounds[SFX_SQUEAK]=LoadSoundFromWave(wave);UnloadWave(wave);
    lab_audio_init();
    sfxReady = true;
    init_game_music();
}

static void clarity_audio_shutdown(void);
static void shutdown_sfx(void)
{
    if (!sfxReady) {
        return;
    }
    for (int i=0;i<MAX_PLAYERS;i++) {
        atomic_store(&labChargeLevel[i],0);
        lab_release_sustain(&labBeam[i]);
        lab_release_sustain(&labContact[i]);
        UnloadAudioStream(labChargeStream[i]);
    }
    for (int n=0; n<32; ++n) lab_release_sustain(&labMotors[n]);
    clarity_audio_shutdown();
    shutdown_game_music();
    for (int i = 0; i < SFX_COUNT; ++i) {
        UnloadSound(sfxSounds[i]);
    }
    CloseAudioDevice();
    sfxReady = false;
}

static void play_sfx(SfxId id)
{
    if (!sfxReady || !sfxEnabled) {
        return;
    }
    float now = (float)GetTime();
    if ((now - sfxLastPlay[id]) < sfxCooldowns[id]) {
        return;
    }
    if (sfxChances[id] < 1.0f && randf_range(0.0f, 1.0f) > sfxChances[id]) {
        return;
    }
    if (id == SFX_FIRE || id == SFX_IMPACT || id == SFX_MELEE || id == SFX_GLUE_BREAK) {
        SetSoundPitch(sfxSounds[id], randf_range(0.95f, 1.05f));
    }
    PlaySound(sfxSounds[id]);
    sfxLastPlay[id] = now;
}

static void handle_sfx_debug_keys(void) {
    if (!debugSfxKeysEnabled) {
        return;
    }
    if (IsKeyPressed(KEY_ONE)) play_sfx(SFX_FIRE);
    if (IsKeyPressed(KEY_TWO)) play_sfx(SFX_IMPACT);
    if (IsKeyPressed(KEY_THREE)) play_sfx(SFX_MELEE);
    if (IsKeyPressed(KEY_FOUR)) play_sfx(SFX_GLUE_BREAK);
    if (IsKeyPressed(KEY_FIVE)) play_sfx(SFX_KILL);
    if (IsKeyPressed(KEY_SIX)) play_sfx(SFX_DEATH);
    if (IsKeyPressed(KEY_SEVEN)) play_sfx(SFX_SHIELD);
    if (IsKeyPressed(KEY_EIGHT)) play_sfx(SFX_SMUSH);
    if (IsKeyPressed(KEY_NINE)) play_sfx(SFX_EXPLOSION);
    if (IsKeyPressed(KEY_ZERO)) play_sfx(SFX_TETHER);
    if (IsKeyPressed(KEY_MINUS) || IsKeyPressed(KEY_KP_SUBTRACT)) play_sfx(SFX_WIN);
}

static void translate_voxel_particles(Voxel *voxel, Vector3 delta)
{
    if (!voxel) {
        return;
    }
    for (int i = 0; i < 8; ++i) {
        voxel->particles[i]->pos = v_add(voxel->particles[i]->pos, delta);
        voxel->particles[i]->prev_pos = v_add(voxel->particles[i]->prev_pos, delta);
        voxel->particles[i]->predicted_pos = v_add(voxel->particles[i]->predicted_pos, delta);
    }
}

static bool segment_intersects_aabb(Vector3 start, Vector3 end,
                                    Vector3 box_min, Vector3 box_max)
{
    Vector3 dir = v_sub(end, start);
    float tmin = 0.0f;
    float tmax = 1.0f;
    const float eps = 1e-6f;

    float min_vals[3] = { box_min.x, box_min.y, box_min.z };
    float max_vals[3] = { box_max.x, box_max.y, box_max.z };
    float start_vals[3] = { start.x, start.y, start.z };
    float dir_vals[3] = { dir.x, dir.y, dir.z };

    for (int axis = 0; axis < 3; ++axis) {
        float d = dir_vals[axis];
        float s = start_vals[axis];
        if (fabsf(d) < eps) {
            if (s < min_vals[axis] || s > max_vals[axis]) {
                return false;
            }
            continue;
        }
        float inv_d = 1.0f / d;
        float t1 = (min_vals[axis] - s) * inv_d;
        float t2 = (max_vals[axis] - s) * inv_d;
        if (t1 > t2) {
            float tmp = t1;
            t1 = t2;
            t2 = tmp;
        }
        if (t1 > tmin) tmin = t1;
        if (t2 < tmax) tmax = t2;
        if (tmin > tmax) {
            return false;
        }
    }
    return true;
}


static int table_get(int x, int y, int z);
static int table_get_static_only(int x, int y, int z);
static void rebuild_glue_constraints(void);
static void voxel_compute_bounds(const Voxel *v,
                                 int *minx, int *maxx,
                                 int *miny, int *maxy,
                                 int *minz, int *maxz)
{
    if (minx) *minx = v->gx;
    if (maxx) *maxx = v->gx;
    if (miny) *miny = v->gy;
    if (maxy) *maxy = v->gy;
    if (minz) *minz = v->gz;
    if (maxz) *maxz = v->gz;
}

static void voxel_grid_bounds(const Voxel *v,
                              int *minx, int *maxx,
                              int *miny, int *maxy,
                              int *minz, int *maxz)
{
    if (v->max_gx >= v->min_gx && v->max_gy >= v->min_gy && v->max_gz >= v->min_gz) {
        if (minx) *minx = v->min_gx;
        if (maxx) *maxx = v->max_gx;
        if (miny) *miny = v->min_gy;
        if (maxy) *maxy = v->max_gy;
        if (minz) *minz = v->min_gz;
        if (maxz) *maxz = v->max_gz;
        return;
    }

    voxel_compute_bounds(v, minx, maxx, miny, maxy, minz, maxz);
}


// Utility functions
static float randomInRange(float min, float max) {
    return min + ((float)rand()/ (float)RAND_MAX) * (max - min);
}
static float clampf(float v, float lo, float hi) {
    if (v < lo) return lo;
    if (v > hi) return hi;
    return v;
}

static int clampi(int v, int lo, int hi) {
    if (v < lo) return lo;
    if (v > hi) return hi;
    return v;
}

static float saturatef(float v) {
    return clampf(v, 0.0f, 1.0f);
}

static float smoothstepf(float t) {
    t = saturatef(t);
    return t * t * (3.0f - 2.0f * t);
}

static float mixf(float a, float b, float t) {
    return a * (1.0f - t) + b * t;
}

static float angle_diff_deg(float from, float to) {
    float diff = fmodf(to - from + 540.0f, 360.0f) - 180.0f;
    return diff;
}


static float point_segment_distance_sq(Vector3 point, Vector3 a, Vector3 b) {
    Vector3 ab = v_sub(b, a);
    float ab_len_sq = v_dot(ab, ab);
    if (ab_len_sq <= 1e-6f) {
        Vector3 delta = v_sub(point, a);
        return v_dot(delta, delta);
    }
    float t = v_dot(v_sub(point, a), ab) / ab_len_sq;
    t = clampf(t, 0.0f, 1.0f);
    Vector3 closest = v_add(a, v_mul(ab, t));
    Vector3 delta = v_sub(point, closest);
    return v_dot(delta, delta);
}

static Particle *voxel_particle_at(Voxel *voxel, int idx) { //this is the pointer lookup code
    if (idx < 0 || idx >= VOXEL_CORNER_COUNT) {
        return voxel->particles[0];
    }
    return voxel->particles[idx];
}

static void reset_particle_pool(void) {
    particle_pool_count = 0;
    active_particle_count = 0;
    sim_particle_count = 0;
    collision_particle_count = 0;
    fluid_particle_count = 0;
    active_fluid_particle_count = 0;
    free_particle_count = 0;
    particle_sync_stamp = 1;
    tether_apply_stamp = 1;
    collisionTopologyDirty = true;
    fluidSettleSteps = 0;
    fluidReducedRatePhase = 0;
    fluidReducedRate = false;
    fluidPreviousCentroidValid = false;
    fluidPreviousCentroid = (Vector3){ 0.0f, 0.0f, 0.0f };
    memset(particles_pool, 0, sizeof(particles_pool));
    memset(active_particles, 0, sizeof(active_particles));
    memset(sim_particles, 0, sizeof(sim_particles));
    memset(collision_particles, 0, sizeof(collision_particles));
    memset(fluid_particles, 0, sizeof(fluid_particles));
}

static inline bool voxel_is_fluid(const Voxel *voxel) {
    return voxel && voxel->type == VOXEL_TYPE_FLUID;
}

static inline int dynamic_particle_count(void) {
    return sim_particle_count + active_fluid_particle_count;
}

static inline Particle *dynamic_particle_at(int index) {
    if (index < 0) return NULL;
    if (index < sim_particle_count) return sim_particles[index];
    index -= sim_particle_count;
    return (index < active_fluid_particle_count) ? fluid_particles[index] : NULL;
}

static inline bool voxel_uses_spatial_hash(const Voxel *voxel) {
    if (!voxel) return false;
    if (voxel_is_fluid(voxel)) {
        return !voxel->simulate;
    }
    return true;
}

static void fluid_particle_deactivate(Particle *p) {
    if (!p || p->fluid_index < 0 || p->fluid_index >= active_fluid_particle_count) {
        return;
    }
    int idx = p->fluid_index;
    int target = active_fluid_particle_count - 1;
    if (idx != target) {
        Particle *swap = fluid_particles[target];
        fluid_particles[idx] = swap;
        swap->fluid_index = idx;
        fluid_particles[target] = p;
        p->fluid_index = target;
    }
    active_fluid_particle_count--;
    p->inv_mass = 0.0f;
    p->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
}

static void fluid_particle_activate(Particle *p) {
    if (!p || p->fluid_index < active_fluid_particle_count || p->fluid_index >= fluid_particle_count) {
        return;
    }
    int idx = p->fluid_index;
    int target = active_fluid_particle_count;
    if (idx != target) {
        Particle *swap = fluid_particles[target];
        fluid_particles[idx] = swap;
        swap->fluid_index = idx;
        fluid_particles[target] = p;
        p->fluid_index = target;
    }
    active_fluid_particle_count++;
    p->inv_mass = 1.0f / PBF_PARTICLE_MASS;
    p->base_inv_mass = 1.0f / PBF_PARTICLE_MASS;
}

static void fluid_reset_reduced_rate_state(void) {
    fluidSettleSteps = 0;
    fluidReducedRatePhase = 0;
    fluidReducedRate = false;
    fluidPreviousCentroidValid = false;
}

static bool fluid_near_active_player(void) {
    if (fluid_particle_count <= 0 || activePlayers <= 0) return false;
    const float wake_radius_sq = PBF_WAKE_PLAYER_RADIUS * PBF_WAKE_PLAYER_RADIUS;
    for (int player = 0; player < activePlayers; ++player) {
        if (players[player].respawn_timer > 0.0f) continue;
        for (int i = 0; i < fluid_particle_count; ++i) {
            Particle *particle = fluid_particles[i];
            if (!particle) continue;
            Vector3 delta = world_delta(particle->pos, players[player].pos);
            if (v_dot(delta, delta) <= wake_radius_sq) return true;
        }
    }
    return false;
}

static bool fluid_has_wake_activity(void) {
    return sim_particle_count > 0 || fluid_near_active_player();
}

static void fluid_zero_motion(void) {
    for (int i = 0; i < fluid_particle_count; ++i) {
        Particle *particle = fluid_particles[i];
        if (!particle) continue;
        particle->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
        particle->prev_pos = particle->pos;
        particle->predicted_pos = particle->pos;
        particle->pbf_delta = (Vector3){ 0.0f, 0.0f, 0.0f };
    }
    for (int i = 0; i < voxel_count; ++i) {
        if (voxel_is_fluid(&voxels[i])) {
            voxels[i].vel = (Vector3){ 0.0f, 0.0f, 0.0f };
        }
    }
}

static bool fluid_should_skip_reduced_rate_step(void) {
    if (!fluidReducedRate || fluid_particle_count <= 0) return false;
    if (fluid_has_wake_activity()) {
        fluid_reset_reduced_rate_state();
        return false;
    }
    fluidReducedRatePhase = (fluidReducedRatePhase + 1) % PBF_REDUCED_RATE_DIVISOR;
    return fluidReducedRatePhase != 0;
}

static void fluid_note_completed_step(float dt) {
    if (fluid_particle_count <= 0) {
        fluid_reset_reduced_rate_state();
        return;
    }
    if (fluid_has_wake_activity()) {
        fluid_reset_reduced_rate_state();
        return;
    }
    if (fluidReducedRate) {
        fluid_zero_motion();
        return;
    }

    Vector3 centroid = { 0.0f, 0.0f, 0.0f };
    float speed_sum = 0.0f;
    float max_speed = 0.0f;
    int valid_count = 0;
    for (int i = 0; i < fluid_particle_count; ++i) {
        Particle *particle = fluid_particles[i];
        if (!particle || !v_isfinite(particle->pos) || !v_isfinite(particle->vel)) continue;
        float speed = v_length(particle->vel);
        centroid = v_add(centroid, particle->pos);
        speed_sum += speed;
        if (speed > max_speed) max_speed = speed;
        valid_count++;
    }
    if (valid_count <= 0) {
        fluid_reset_reduced_rate_state();
        return;
    }
    centroid = v_mul(centroid, 1.0f / (float)valid_count);
    float mean_speed = speed_sum / (float)valid_count;
    float centroid_speed = FLT_MAX;
    if (fluidPreviousCentroidValid && dt > 0.0f) {
        centroid_speed = v_length(v_sub(centroid, fluidPreviousCentroid)) / dt;
    }
    fluidPreviousCentroid = centroid;
    fluidPreviousCentroidValid = true;

    if (mean_speed <= PBF_SETTLE_MEAN_SPEED &&
        max_speed <= PBF_SETTLE_MAX_SPEED &&
        centroid_speed <= PBF_SETTLE_CENTROID_SPEED) {
        fluidSettleSteps++;
    } else {
        fluidSettleSteps = 0;
    }
    if (fluidSettleSteps >= PBF_SETTLE_REQUIRED_STEPS) {
        fluidReducedRate = true;
        fluidReducedRatePhase = 0;
        fluid_zero_motion();
    }
}

static void fluid_particles_add(Particle *p) {
    if (!p || p->fluid_index >= 0 || fluid_particle_count >= MAX_PARTICLES) {
        return;
    }
    if (active_fluid_particle_count == fluid_particle_count) {
        p->fluid_index = fluid_particle_count;
        fluid_particles[fluid_particle_count++] = p;
        active_fluid_particle_count++;
    } else {
        Particle *sleeping = fluid_particles[active_fluid_particle_count];
        fluid_particles[fluid_particle_count] = sleeping;
        sleeping->fluid_index = fluid_particle_count;
        fluid_particle_count++;
        p->fluid_index = active_fluid_particle_count;
        fluid_particles[active_fluid_particle_count++] = p;
    }
    fluid_reset_reduced_rate_state();
}

static void fluid_particles_remove(Particle *p) {
    if (!p || p->fluid_index < 0 || p->fluid_index >= fluid_particle_count) {
        return;
    }
    if (p->fluid_index < active_fluid_particle_count) {
        fluid_particle_deactivate(p);
    }
    int idx = p->fluid_index;
    int last = fluid_particle_count - 1;
    if (idx != last) {
        Particle *swap = fluid_particles[last];
        fluid_particles[idx] = swap;
        swap->fluid_index = idx;
    }
    fluid_particles[last] = NULL;
    fluid_particle_count--;
    p->fluid_index = -1;
    fluid_reset_reduced_rate_state();
}

static void sim_particles_add(Particle *p);
static void sim_particles_remove(Particle *p);

static void particle_set_material(Particle *p, ParticleMaterial material) {
    if (!p || p->material == material) {
        return;
    }
    if (p->material == PARTICLE_MATERIAL_FLUID) {
        fluid_particles_remove(p);
    }
    p->material = material;
    if (material == PARTICLE_MATERIAL_FLUID) {
        sim_particles_remove(p);
        fluid_particles_add(p);
    } else if (p->base_inv_mass > 0.0f) {
        sim_particles_add(p);
    }
}

static void sim_particles_add(Particle *p) {
    if (!p || p->sim_index >= 0) {
        return;
    }
    p->sim_index = sim_particle_count;
    sim_particles[sim_particle_count++] = p;
    collisionTopologyDirty = true;
}

static void sim_particles_remove(Particle *p) {
    if (!p || p->sim_index < 0 || p->sim_index >= sim_particle_count) {
        return;
    }
    int idx = p->sim_index;
    int last_idx = sim_particle_count - 1;
    if (idx != last_idx) {
        Particle *swap = sim_particles[last_idx];
        sim_particles[idx] = swap;
        swap->sim_index = idx;
    }
    sim_particles[last_idx] = NULL;
    sim_particle_count--;
    p->sim_index = -1;
    collisionTopologyDirty = true;
}

static Particle *particle_create(Vector3 pos, float inv_mass) { //pointer
    Particle *p = NULL;
    if (free_particle_count > 0) {
        int idx = free_particle_indices[--free_particle_count];
        if (idx >= 0 && idx < particle_pool_count) {
            p = &particles_pool[idx];
        }
    }
    if (!p) {
        if (particle_pool_count >= MAX_PARTICLES) {
            return NULL;
        }
        p = &particles_pool[particle_pool_count++];
    }
    p->pos = pos;
    p->prev_pos = pos;
    p->predicted_pos = pos;
    p->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
    p->radius = PARTICLE_RADIUS;p->authored_shape=false;
    p->inv_mass = inv_mass;
    p->base_inv_mass = inv_mass;
    atomic_store_explicit(&p->corr_sum_x, float_to_bits(0.0f), memory_order_relaxed);
    atomic_store_explicit(&p->corr_sum_y, float_to_bits(0.0f), memory_order_relaxed);
    atomic_store_explicit(&p->corr_sum_z, float_to_bits(0.0f), memory_order_relaxed);
    atomic_store_explicit(&p->corr_weight_bits, float_to_bits(0.0f), memory_order_relaxed);
    p->refcount = 1;
    p->active = true;
    p->active_index = active_particle_count;
    p->sim_index = -1;
    active_particles[active_particle_count++] = p;
    if (inv_mass > 0.0f) {
        sim_particles_add(p);
    }
    p->break_timer = 0;
    p->extra_mass = 0;
    p->touched_by_simulated = false;
    p->sync_stamp = 0;
    p->tether_stamp = 0;
    p->cell_x = 0;
    p->cell_y = 0;
    p->cell_z = 0;
    const float rest_grid_step = VOXEL_SIZE * 0.5f;
    p->rest_cell_x = (int)lroundf(pos.x / rest_grid_step);
    p->rest_cell_y = (int)lroundf(pos.y / rest_grid_step);
    p->rest_cell_z = (int)lroundf(pos.z / rest_grid_step);
    p->collision_group = -1;
    p->glue_count = 0;
    memset(p->jacobi_slots, 0, sizeof(p->jacobi_slots));
    p->material = PARTICLE_MATERIAL_SOLID;
    p->fluid_index = -1;
    p->pbf_density = 0.0f;
    p->pbf_lambda = 0.0f;
    p->pbf_delta = (Vector3){ 0.0f, 0.0f, 0.0f };
    return p;
}

static Particle *particle_clone(const Particle *src) { //pointer
    if (!src) {
        return NULL;
    }
    Particle *p = NULL;
    if (free_particle_count > 0) {
        int idx = free_particle_indices[--free_particle_count];
        if (idx >= 0 && idx < particle_pool_count) {
            p = &particles_pool[idx];
        }
    }
    if (!p) {
        if (particle_pool_count >= MAX_PARTICLES) {
            return NULL;
        }
        p = &particles_pool[particle_pool_count++];
    }
    *p = *src;
    p->refcount = 1;
    p->active = true;
    p->active_index = active_particle_count;
    p->sim_index = -1;
    p->fluid_index = -1;
    active_particles[active_particle_count++] = p;
    if (p->base_inv_mass > 0.0f && p->material != PARTICLE_MATERIAL_FLUID) {
        sim_particles_add(p);
    }
    atomic_store_explicit(&p->corr_sum_x, float_to_bits(0.0f), memory_order_relaxed);
    atomic_store_explicit(&p->corr_sum_y, float_to_bits(0.0f), memory_order_relaxed);
    atomic_store_explicit(&p->corr_sum_z, float_to_bits(0.0f), memory_order_relaxed);
    atomic_store_explicit(&p->corr_weight_bits, float_to_bits(0.0f), memory_order_relaxed);
    p->tether_stamp = 0;
    p->glue_count = 0;
    memset(p->jacobi_slots, 0, sizeof(p->jacobi_slots));
    if (p->material == PARTICLE_MATERIAL_FLUID) {
        fluid_particles_add(p);
    }
    return p;
}

static void particle_retain(Particle *p) {
    if (!p) {
        return;
    }
    p->refcount++;
}

static void particle_release(Particle *p) {
    if (!p) {
        return;
    }
    p->refcount--;
    if (p->refcount > 0) {
        return;
    }
    p->active = false;
    fluid_particles_remove(p);
    sim_particles_remove(p);
    int idx = p->active_index;
    if (idx < 0 || idx >= active_particle_count) {
        return;
    }
    int last_idx = active_particle_count - 1;
    if (idx != last_idx) {
        Particle *swap = active_particles[last_idx];
        active_particles[idx] = swap;
        swap->active_index = idx;
    }
    active_particles[last_idx] = NULL;
    active_particle_count--;
    int pool_idx = (int)(p - particles_pool);
    if (pool_idx >= 0 && pool_idx < particle_pool_count &&
        free_particle_count < MAX_PARTICLES) {
        free_particle_indices[free_particle_count++] = pool_idx;
    }
}

static void particle_promote_static_leftover(Particle *p)
{
    if (!p || !p->active || p->refcount <= 0) {
        return;
    }
    if (p->base_inv_mass > 0.0f || p->material == PARTICLE_MATERIAL_FLUID) {
        return;
    }
    p->inv_mass = 1.0f;
    p->base_inv_mass = 1.0f;
    if (p->sim_index < 0) {
        sim_particles_add(p);
    }
}

static inline int particle_hash(int x, int y, int z) {
    x=world_grid(x);z=world_grid(z);
    uint32_t h = (uint32_t)(x * 73856093) ^ (uint32_t)(y * 19349663) ^ (uint32_t)(z * 83492791);
    return (int)(h & (uint32_t)(particleHashActiveSize - 1));
}

static int particle_hash_size_for_count(int count) {
    // Keep hash-only chain collisions rare; exact cell checks preserve
    // correctness, but dense false chains cost more than clearing extra heads.
    size_t target = (size_t)((count > 0) ? count : 1) * 16u;
    int size = 1024;
    while ((size_t)size < target && size < PARTICLE_HASH_SIZE) size <<= 1;
    if (size > PARTICLE_HASH_SIZE) size = PARTICLE_HASH_SIZE;
    return size;
}

static inline float atomic_add_float(_Atomic uint32_t *target, float value) {
    uint32_t expected = atomic_load_explicit(target, memory_order_relaxed);
    for (;;) {
        float expected_f = bits_to_float(expected);
        float desired_f = expected_f + value;
        uint32_t desired = float_to_bits(desired_f);
        if (atomic_compare_exchange_weak_explicit(target, &expected, desired,
                                                  memory_order_relaxed,
                                                  memory_order_relaxed)) {
            return expected_f;
        }
    }
}

typedef struct {
    Particle **list;
    int count;
} ParticleHashBuildJob;


static void particle_hash_build_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    ParticleHashBuildJob *job = (ParticleHashBuildJob *)user;
    Particle **list = job->list;
    for (int i = start; i < end; ++i) {
        Particle *p = list[i];
        if (!p) {
            continue;
        }
        int gx = (int)floorf(p->predicted_pos.x / VOXEL_SIZE);
        int gy = (int)floorf(p->predicted_pos.y / VOXEL_SIZE);
        int gz = (int)floorf(p->predicted_pos.z / VOXEL_SIZE);
        p->cell_x = world_grid(gx);
        p->cell_y = gy;
        p->cell_z = world_grid(gz);
        int h = particle_hash(gx, gy, gz);
        int prev = atomic_exchange_explicit(&particle_hash_head[h], i, memory_order_relaxed);
        particle_hash_next[i] = prev;
    }
}

static void build_particle_hash(Particle **list, int count) {
    particleHashActiveSize = particle_hash_size_for_count(count);
    memset(particle_hash_head, 0xFF, (size_t)particleHashActiveSize * sizeof(particle_hash_head[0]));
    ParticleHashBuildJob job = { .list = list, .count = count };
    pbd_parallel_for(0, count, particle_hash_build_range, &job);
}

typedef struct {
    int count;
    int neighbors[PBF_MAX_NEIGHBORS];
} PbfNeighborCache;

static PbfNeighborCache *pbf_neighbor_cache = NULL;
static int pbf_neighbor_cache_capacity = 0;

typedef struct {
    Particle **hash_list;
    int hash_count;
    bool populate_cache;
} PbfJob;

static inline float pbf_poly6(float distance_sq) {
    if (distance_sq < 0.0f || distance_sq >= PBF_H2) return 0.0f;
    float term = PBF_H2 - distance_sq;
    return PBF_POLY6_COEFFICIENT * term * term * term;
}

static inline Vector3 pbf_spiky_gradient(Vector3 delta) {
    float distance_sq = v_dot(delta, delta);
    if (distance_sq <= 1e-12f || distance_sq >= PBF_H2) {
        return (Vector3){ 0.0f, 0.0f, 0.0f };
    }
    float distance = sqrtf(distance_sq);
    float term = PBF_SMOOTHING_RADIUS - distance;
    return v_mul(delta, PBF_SPIKY_GRADIENT_COEFFICIENT * term * term / distance);
}

static void pbf_compute_lambda_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    PbfJob *job = (PbfJob *)user;
    const float volume = PBF_PARTICLE_MASS / PBF_REST_DENSITY;
    for (int fluid_index = start; fluid_index < end; ++fluid_index) {
        Particle *particle = fluid_particles[fluid_index];
        if (!particle) continue;
        float density = 0.0f;
        Vector3 gradient_i = { 0.0f, 0.0f, 0.0f };
        float gradient_sum_sq = 0.0f;

        if (job->populate_cache || !pbf_neighbor_cache) {
            int nb_count = 0;
            for (int dz = -1; dz <= 1; ++dz) {
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dx = -1; dx <= 1; ++dx) {
                        int nx = particle->cell_x + dx;
                        int ny = particle->cell_y + dy;
                        int nz = particle->cell_z + dz;
                        int item = atomic_load_explicit(
                            &particle_hash_head[particle_hash(nx, ny, nz)], memory_order_relaxed);
                        for (; item != -1; item = particle_hash_next[item]) {
                            if (item < 0 || item >= job->hash_count) break;
                            Particle *neighbor = job->hash_list[item];
                            if (!neighbor || neighbor->material != PARTICLE_MATERIAL_FLUID ||
                                neighbor->cell_x != world_grid(nx) || neighbor->cell_y != ny || neighbor->cell_z != world_grid(nz)) {
                                continue;
                            }
                            Vector3 separation = world_delta(particle->predicted_pos, neighbor->predicted_pos);
                            float distance_sq = v_dot(separation, separation);
                            if (distance_sq < PBF_H2) {
                                if (pbf_neighbor_cache && nb_count < PBF_MAX_NEIGHBORS) {
                                    pbf_neighbor_cache[fluid_index].neighbors[nb_count++] = item;
                                }
                                density += PBF_PARTICLE_MASS * pbf_poly6(distance_sq);
                                if (neighbor != particle) {
                                    Vector3 gradient_j = v_mul(pbf_spiky_gradient(separation), -volume);
                                    gradient_sum_sq += v_dot(gradient_j, gradient_j);
                                    gradient_i = v_sub(gradient_i, gradient_j);
                                }
                            }
                        }
                    }
                }
            }
            if (pbf_neighbor_cache) pbf_neighbor_cache[fluid_index].count = nb_count;
        } else {
            int nb_count = pbf_neighbor_cache[fluid_index].count;
            for (int k = 0; k < nb_count; ++k) {
                int item = pbf_neighbor_cache[fluid_index].neighbors[k];
                if (item < 0 || item >= job->hash_count) continue;
                Particle *neighbor = job->hash_list[item];
                if (!neighbor) continue;
                Vector3 separation = world_delta(particle->predicted_pos, neighbor->predicted_pos);
                float distance_sq = v_dot(separation, separation);
                density += PBF_PARTICLE_MASS * pbf_poly6(distance_sq);
                if (neighbor != particle) {
                    Vector3 gradient_j = v_mul(pbf_spiky_gradient(separation), -volume);
                    gradient_sum_sq += v_dot(gradient_j, gradient_j);
                    gradient_i = v_sub(gradient_i, gradient_j);
                }
            }
        }

        gradient_sum_sq += v_dot(gradient_i, gradient_i);
        float constraint = density / PBF_REST_DENSITY - 1.0f;
        particle->pbf_density = density;
        particle->pbf_lambda = -constraint / (gradient_sum_sq + PBF_LAMBDA_EPSILON);
    }
}

static void pbf_compute_delta_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    PbfJob *job = (PbfJob *)user;
    const float volume = PBF_PARTICLE_MASS / PBF_REST_DENSITY;
    const float reference_kernel = pbf_poly6(PBF_SCORR_DELTA_Q * PBF_SCORR_DELTA_Q);
    for (int fluid_index = start; fluid_index < end; ++fluid_index) {
        Particle *particle = fluid_particles[fluid_index];
        if (!particle) continue;
        Vector3 delta_sum = { 0.0f, 0.0f, 0.0f };
        if (pbf_neighbor_cache) {
            int nb_count = pbf_neighbor_cache[fluid_index].count;
            for (int k = 0; k < nb_count; ++k) {
                int item = pbf_neighbor_cache[fluid_index].neighbors[k];
                if (item < 0 || item >= job->hash_count) continue;
                Particle *neighbor = job->hash_list[item];
                if (!neighbor || neighbor == particle ||
                    neighbor->material != PARTICLE_MATERIAL_FLUID) {
                    continue;
                }
                Vector3 separation = world_delta(particle->predicted_pos, neighbor->predicted_pos);
                float distance_sq = v_dot(separation, separation);
                float kernel = pbf_poly6(distance_sq);
                if (kernel <= 0.0f) continue;
                float ratio = (reference_kernel > 0.0f) ? kernel / reference_kernel : 0.0f;
                float ratio_sq = ratio * ratio;
                float scorr = PBF_SCORR_COEFF * (ratio_sq * ratio_sq);
                float scale = volume * (particle->pbf_lambda + neighbor->pbf_lambda + scorr);
                delta_sum = v_add(delta_sum, v_mul(pbf_spiky_gradient(separation), scale));
            }
        } else {
            for (int dz = -1; dz <= 1; ++dz) {
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dx = -1; dx <= 1; ++dx) {
                        int nx = particle->cell_x + dx;
                        int ny = particle->cell_y + dy;
                        int nz = particle->cell_z + dz;
                        int item = atomic_load_explicit(
                            &particle_hash_head[particle_hash(nx, ny, nz)], memory_order_relaxed);
                        for (; item != -1; item = particle_hash_next[item]) {
                            if (item < 0 || item >= job->hash_count) break;
                            Particle *neighbor = job->hash_list[item];
                            if (!neighbor || neighbor == particle ||
                                neighbor->material != PARTICLE_MATERIAL_FLUID ||
                                neighbor->cell_x != world_grid(nx) || neighbor->cell_y != ny || neighbor->cell_z != world_grid(nz)) {
                                continue;
                            }
                            Vector3 separation = world_delta(particle->predicted_pos, neighbor->predicted_pos);
                            float distance_sq = v_dot(separation, separation);
                            float kernel = pbf_poly6(distance_sq);
                            if (kernel <= 0.0f) continue;
                            float ratio = (reference_kernel > 0.0f) ? kernel / reference_kernel : 0.0f;
                            float ratio_sq = ratio * ratio;
                            float scorr = PBF_SCORR_COEFF * (ratio_sq * ratio_sq);
                            float scale = volume * (particle->pbf_lambda + neighbor->pbf_lambda + scorr);
                            delta_sum = v_add(delta_sum, v_mul(pbf_spiky_gradient(separation), scale));
                        }
                    }
                }
            }
        }
        float delta_length = v_length(delta_sum);
        if (delta_length > PBF_MAX_POSITION_CORRECTION) {
            delta_sum = v_mul(delta_sum, PBF_MAX_POSITION_CORRECTION / delta_length);
        }
        particle->pbf_delta = delta_sum;
    }
}

static void pbf_apply_position_delta_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        Particle *particle = fluid_particles[i];
        if (!particle) continue;
        particle->predicted_pos = v_add(particle->predicted_pos, particle->pbf_delta);
        particle->pbf_delta = (Vector3){ 0.0f, 0.0f, 0.0f };
    }
}

static void solve_pbf_density_constraints(Particle **hash_list, int hash_count) {
    if (active_fluid_particle_count <= 0) return;
    if (active_fluid_particle_count > pbf_neighbor_cache_capacity) {
        int new_cap = active_fluid_particle_count + 256;
        PbfNeighborCache *new_cache = (PbfNeighborCache *)realloc(pbf_neighbor_cache, (size_t)new_cap * sizeof(PbfNeighborCache));
        if (new_cache) {
            pbf_neighbor_cache = new_cache;
            pbf_neighbor_cache_capacity = new_cap;
        }
    }
    PbfJob job = { .hash_list = hash_list, .hash_count = hash_count, .populate_cache = true };
    for (int iteration = 0; iteration < PBF_DENSITY_ITERS; ++iteration) {
        job.populate_cache = (iteration == 0);
        pbd_parallel_for(0, active_fluid_particle_count, pbf_compute_lambda_range, &job);
        pbd_parallel_for(0, active_fluid_particle_count, pbf_compute_delta_range, &job);
        if (active_fluid_particle_count < 1024) {
            pbf_apply_position_delta_range(0, active_fluid_particle_count, -1, NULL);
        } else {
            pbd_parallel_for(0, active_fluid_particle_count, pbf_apply_position_delta_range, NULL);
        }
        solve_fluid_static_collisions();
    }
}

static void pbf_compute_viscosity_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    PbfJob *job = (PbfJob *)user;
    for (int fluid_index = start; fluid_index < end; ++fluid_index) {
        Particle *particle = fluid_particles[fluid_index];
        if (!particle) continue;
        Vector3 velocity_delta = { 0.0f, 0.0f, 0.0f };
        if (pbf_neighbor_cache) {
            int nb_count = pbf_neighbor_cache[fluid_index].count;
            for (int k = 0; k < nb_count; ++k) {
                int item = pbf_neighbor_cache[fluid_index].neighbors[k];
                if (item < 0 || item >= job->hash_count) continue;
                Particle *neighbor = job->hash_list[item];
                if (!neighbor || neighbor == particle ||
                    neighbor->material != PARTICLE_MATERIAL_FLUID) {
                    continue;
                }
                Vector3 separation = world_delta(particle->pos, neighbor->pos);
                float kernel = pbf_poly6(v_dot(separation, separation));
                float density = fmaxf(neighbor->pbf_density, PBF_REST_DENSITY * 0.1f);
                float scale = PBF_XSPH_VISCOSITY * PBF_PARTICLE_MASS * kernel / density;
                velocity_delta = v_add(velocity_delta,
                                       v_mul(v_sub(neighbor->vel, particle->vel), scale));
            }
        } else {
            for (int dz = -1; dz <= 1; ++dz) {
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dx = -1; dx <= 1; ++dx) {
                        int nx = particle->cell_x + dx;
                        int ny = particle->cell_y + dy;
                        int nz = particle->cell_z + dz;
                        int item = atomic_load_explicit(
                            &particle_hash_head[particle_hash(nx, ny, nz)], memory_order_relaxed);
                        for (; item != -1; item = particle_hash_next[item]) {
                            if (item < 0 || item >= job->hash_count) break;
                            Particle *neighbor = job->hash_list[item];
                            if (!neighbor || neighbor == particle ||
                                neighbor->material != PARTICLE_MATERIAL_FLUID ||
                                neighbor->cell_x != world_grid(nx) || neighbor->cell_y != ny || neighbor->cell_z != world_grid(nz)) {
                                continue;
                            }
                            Vector3 separation = world_delta(particle->pos, neighbor->pos);
                            float kernel = pbf_poly6(v_dot(separation, separation));
                            float density = fmaxf(neighbor->pbf_density, PBF_REST_DENSITY * 0.1f);
                            float scale = PBF_XSPH_VISCOSITY * PBF_PARTICLE_MASS * kernel / density;
                            velocity_delta = v_add(velocity_delta,
                                                   v_mul(v_sub(neighbor->vel, particle->vel), scale));
                        }
                    }
                }
            }
        }
        particle->pbf_delta = velocity_delta;
    }
}

static void pbf_apply_viscosity_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        Particle *particle = fluid_particles[i];
        if (!particle) continue;
        particle->vel = v_add(particle->vel, particle->pbf_delta);
        particle->pbf_delta = (Vector3){ 0.0f, 0.0f, 0.0f };
    }
}

static void apply_pbf_viscosity(Particle **hash_list, int hash_count) {
    if (active_fluid_particle_count <= 0) return;
    PbfJob job = { .hash_list = hash_list, .hash_count = hash_count, .populate_cache = false };
    pbd_parallel_for(0, active_fluid_particle_count, pbf_compute_viscosity_range, &job);
    if (active_fluid_particle_count < 1024) {
        pbf_apply_viscosity_range(0, active_fluid_particle_count, -1, NULL);
    } else {
        pbd_parallel_for(0, active_fluid_particle_count, pbf_apply_viscosity_range, NULL);
    }
}
static inline void accumulate_particle_correction(Particle *p, Vector3 delta, float weight) {
    if (weight <= 0.0f) {
        return;
    }
    float dx = delta.x * weight;
    float dy = delta.y * weight;
    float dz = delta.z * weight;
    if (physics_force_single_cpu || pbd_pool.thread_count <= 0) {
        float cur_x = bits_to_float(atomic_load_explicit(&p->corr_sum_x, memory_order_relaxed));
        float cur_y = bits_to_float(atomic_load_explicit(&p->corr_sum_y, memory_order_relaxed));
        float cur_z = bits_to_float(atomic_load_explicit(&p->corr_sum_z, memory_order_relaxed));
        float cur_w = bits_to_float(atomic_load_explicit(&p->corr_weight_bits, memory_order_relaxed));
        atomic_store_explicit(&p->corr_sum_x, float_to_bits(cur_x + dx), memory_order_relaxed);
        atomic_store_explicit(&p->corr_sum_y, float_to_bits(cur_y + dy), memory_order_relaxed);
        atomic_store_explicit(&p->corr_sum_z, float_to_bits(cur_z + dz), memory_order_relaxed);
        atomic_store_explicit(&p->corr_weight_bits, float_to_bits(cur_w + weight), memory_order_relaxed);
        return;
    }
    atomic_add_float(&p->corr_sum_x, dx);
    atomic_add_float(&p->corr_sum_y, dy);
    atomic_add_float(&p->corr_sum_z, dz);
    atomic_add_float(&p->corr_weight_bits, weight);
}

static void reset_particle_accumulators_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        Particle *p = dynamic_particle_at(i);
        if (!p) continue;
        memset(p->jacobi_slots, 0, sizeof(p->jacobi_slots));
        atomic_store_explicit(&p->corr_sum_x, float_to_bits(0.0f), memory_order_relaxed);
        atomic_store_explicit(&p->corr_sum_y, float_to_bits(0.0f), memory_order_relaxed);
        atomic_store_explicit(&p->corr_sum_z, float_to_bits(0.0f), memory_order_relaxed);
        atomic_store_explicit(&p->corr_weight_bits, float_to_bits(0.0f), memory_order_relaxed);
    }
}

static void reset_particle_accumulators(void) {
    pbd_parallel_for(0, dynamic_particle_count(), reset_particle_accumulators_range, NULL);
}

static void apply_particle_accumulators_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        Particle *p = dynamic_particle_at(i);
        if (!p || !p->active || p->inv_mass <= 0.0f) continue;
        Vector3 total_dx = {0, 0, 0};
        float total_weight = 0.0f;
        for (int slot = 0; slot < 8; ++slot) {
            if (p->jacobi_slots[slot].weight > 0.0f) {
                total_dx = v_add(total_dx, p->jacobi_slots[slot].dx);
                total_weight += p->jacobi_slots[slot].weight;
            }
        }
        float corr_weight = bits_to_float(atomic_load_explicit(&p->corr_weight_bits, memory_order_relaxed));
        if (corr_weight > 0.0f) {
            Vector3 corr_sum = {
                bits_to_float(atomic_load_explicit(&p->corr_sum_x, memory_order_relaxed)),
                bits_to_float(atomic_load_explicit(&p->corr_sum_y, memory_order_relaxed)),
                bits_to_float(atomic_load_explicit(&p->corr_sum_z, memory_order_relaxed))
            };
            total_dx = v_add(total_dx, corr_sum);
            total_weight += corr_weight;
            atomic_store_explicit(&p->corr_sum_x, float_to_bits(0.0f), memory_order_relaxed);
            atomic_store_explicit(&p->corr_sum_y, float_to_bits(0.0f), memory_order_relaxed);
            atomic_store_explicit(&p->corr_sum_z, float_to_bits(0.0f), memory_order_relaxed);
            atomic_store_explicit(&p->corr_weight_bits, float_to_bits(0.0f), memory_order_relaxed);
        }
        if (total_weight > 0.0f) {
            Vector3 delta = v_mul(total_dx, PBD_SOR_FACTOR / total_weight);
            p->predicted_pos = v_add(p->predicted_pos, delta);
            memset(p->jacobi_slots, 0, sizeof(p->jacobi_slots));
        }
    }
}

static void apply_particle_accumulators(void) {
    pbd_parallel_for(0, dynamic_particle_count(), apply_particle_accumulators_range, NULL);
}


// Patch for a merged quad in one of the principal planes
typedef struct {
    int   plane;     // 0=XY,1=XZ,2=YZ
    int   layer;     // z for XY, y for XZ, x for YZ
    int   i0, j0;    // lower-left grid cell in plane coords
    int   di, dj;    // width/height in voxels along in-plane axes
    bool  positive;  // true => positive-facing side (+Z,+Y,+X), else negative
    Color col;       // face color
    int   voxelIndex; // representative voxel driving this patch's debug color
} Patch;

typedef struct {
    int plane, layer, i, j;
    bool positive;
    bool used;
} StaticSurfaceFace;

typedef struct {
    int x, y, z;
    int patch;
} StaticSurfaceRef;

typedef struct {
    int x, y, z;
    int start, count;
} StaticSurfaceCell;

static Patch *patches = NULL;
static int   patchCount = 0;
static int   patchCapacity = 0;
static StaticSurfaceCell *staticSurfaceCells = NULL;
static int staticSurfaceCellCount = 0;
static int staticSurfaceCellCapacity = 0;
static int *staticSurfacePatchRefs = NULL;
static int staticSurfacePatchRefCount = 0;
static int staticSurfacePatchRefCapacity = 0;
static int *staticSurfaceHash = NULL;
static int staticSurfaceHashSize = 0;
static uint64_t staticSurfaceGeneration = 0;
static int staticSurfaceOccupiedCellCount = 0;
#include "static_cache_storage.inc"
static Mesh  greedyMesh = { 0 };
static Material greedyMaterial;
static bool greedyMaterialInit = false;
static bool  meshDirty  = true;

static Color voxel_belief_debug_color(const Voxel *voxel)
{
    if (!voxel) {
        return (Color){ 255, 255, 255, 255 };
    }
    float belief = voxel->simulate ? voxel->activationBelief : voxel->freezeBelief;
    belief = clampf(belief, 0.0f, 1.0f);
    float hue = voxel->simulate ? 5.0f : 210.0f;
    float saturation = 0.35f + 0.65f * belief;
    float value = 0.25f + 0.75f * belief;
    Color col = ColorFromHSV(hue, saturation, value);
    col.a = 255;
    return col;
}

static Color voxel_display_color(const Voxel *voxel)
{
    if (!voxel) {
        return (Color){ 160, 160, 160, 255 };
    }
    if (debugShowBeliefColors) {
        return voxel_belief_debug_color(voxel);
    }
    Color base = voxel->color;
    if (!voxel->simulate && voxel->activationCooldownFrames > 0) {
        base = (Color){
            (unsigned char)clampf(base.r * 0.75f, 0.0f, 255.0f),
            (unsigned char)clampf(base.g * 0.75f, 0.0f, 255.0f),
            (unsigned char)clampf(base.b * 0.75f, 0.0f, 255.0f),
            base.a
        };
    }
    return base;
}

static bool emit_patch(int plane, int layer, int i0, int j0, int di, int dj, bool positive)
{
    if (patchCount >= patchCapacity) {
        int next_capacity = patchCapacity ? patchCapacity * 2 : 1024;
        Patch *next = realloc(patches, (size_t)next_capacity * sizeof(*next));
        if (!next) return false;
        patches = next;
        patchCapacity = next_capacity;
    }
    Patch *pt = &patches[patchCount++];
    pt->plane = plane;
    pt->layer = layer;
    pt->i0 = i0;
    pt->j0 = j0;
    pt->di = di;
    pt->dj = dj;
    pt->positive = positive;

    int baseIdx = -1;
    switch (plane) {
        case 0: baseIdx = table_get_static_only(pt->i0, pt->j0, layer); break;
        case 1: baseIdx = table_get_static_only(pt->i0, layer, pt->j0); break;
        case 2: baseIdx = table_get_static_only(layer, pt->i0, pt->j0); break;
    }
    pt->voxelIndex = baseIdx;
    Color baseColor = { 160, 160, 160, 255 };
    if (baseIdx >= 0 && baseIdx < voxel_count) {
        baseColor = voxel_display_color(&voxels[baseIdx]);
    }
    pt->col = baseColor;
    return true;
}

static int freezeQueue[MAX_VOXELS];


// Spatial hash table for voxels
//static struct { int key, idx; } table[HASH_SIZE];
// Spatial hash helpers
// static int hashVoxel(int x, int y, int z) {
//     unsigned int h = (unsigned int)(x*73856093 ^ y*19349663 ^ z*83492791);
//     return (int)(h & (HASH_SIZE - 1));
// }
// static void table_set(int x, int y, int z, int idx) {
//     int h = hashVoxel(x,y,z);
//     while (table[h].key) h = (h + 1) & (HASH_SIZE - 1);
//     table[h].key = 1;
//     table[h].idx = idx;
// }
// static int table_get(int x, int y, int z) {
//     int h = hashVoxel(x,y,z);
//     while (table[h].key) {
//         Voxel *v = &voxels[table[h].idx];
//         if (v->gx==x && v->gy==y && v->gz==z) return table[h].idx;
//         h = (h + 1) & (HASH_SIZE - 1);
//     }
//     return -1;
// }

/*----------------------------------------------------------*/
/*  Morton helpers                                           */
/*----------------------------------------------------------*/

static inline uint64_t part1by2(uint32_t n)
/* Interleave lower 21 bits of n with two 0-bits. */
{
    uint64_t x = n & 0x1FFFFFu;            // keep 21 bits, promote to 64-bit

    x = (x | (x << 32)) & 0x1F00000000FFFFULL;
    x = (x | (x << 16)) & 0x1F0000FF0000FFULL;
    x = (x | (x <<  8)) & 0x100F00F00F00F00FULL;
    x = (x | (x <<  4)) & 0x10C30C30C30C30C3ULL;
    x = (x | (x <<  2)) & 0x1249249249249249ULL;
    return x;
}

static inline uint64_t mortonKey(int x, int y, int z)
/* Pack signed coords into an **unsigned** Morton key.
 * We bias them by +2^20 so −1 048 575..+1 048 575 map into 0..2^21-1. */
{
    const uint32_t bias = 1u << 20;       // 1 048 576
    return  (part1by2((uint32_t)(x + bias))      ) |   // bits 0,3,6…
            (part1by2((uint32_t)(y + bias)) << 1 ) |   // bits 1,4,7…
            (part1by2((uint32_t)(z + bias)) << 2 );    // bits 2,5,8…
}

/*----------------------------------------------------------*/
/*  Hash table bucket & hash function                       */
/*----------------------------------------------------------*/

typedef struct {
    uint64_t key;   // 0 = empty
    int      idx;   // index in `voxels[]`
} Bucket;

static Bucket static_table[HASH_SIZE];
static Bucket dynamic_table[HASH_SIZE];
static bool staticHashDirty = false;
static uint64_t staticHashGeneration = 1;

typedef struct {
    uint64_t key;
    int idx;
    uint32_t gen;
} TableCacheEntry;
static TableCacheEntry tableCache[TABLE_CACHE_SIZE];
static uint32_t tableCacheGeneration = 1;
static uint32_t tableCacheCursor = 0;
static int voxelHashFramesSinceRebuild = 0;

static inline void table_cache_invalidate(void)
{
    ++tableCacheGeneration;
    if (tableCacheGeneration == 0) {
        tableCacheGeneration = 1;
    }
}

static inline size_t hashVoxelKey(uint64_t k)
/*  SplitMix64 finalizer—fast avalanche, single multiply.
 *  HASH_SIZE **must** be a power of two so `&` is equivalent to % */
{
    k ^= k >> 30;  k *= 0xbf58476d1ce4e5b9ULL;
    k ^= k >> 27;  k *= 0x94d049bb133111ebULL;
    k ^= k >> 31;
    return (size_t)(k & (HASH_SIZE - 1));
}

/*----------------------------------------------------------*/
/*  Public helpers                                          */
/*----------------------------------------------------------*/

// Forward declarations
static void static_table_insert(int x, int y, int z, int idx);

/* Lazy bounds for blocks of static voxel slots. Registration and swap-removal
 * invalidate only the affected leaves between full static-grid rebuilds. */
enum { CRUSH_LEAF_SIZE = 32 };
typedef struct { bool valid; uint32_t members; BoundingBox bounds; } CrushLeaf;
static CrushLeaf crushLeaves[(MAX_VOXELS + CRUSH_LEAF_SIZE - 1) / CRUSH_LEAF_SIZE];

static void init_static_hash(void) {
    memset(crushLeaves, 0, sizeof crushLeaves);
    memset(static_table, 0, sizeof(static_table));
    for (int i = 0; i < voxel_count; i++) {
        Voxel *v = &voxels[i];
        if (v->simulate) continue;

        // Ensure grid coordinates are up to date
        v->gx = (int)floorf(v->pos.x / VOXEL_SIZE);
        v->gy = (int)floorf(v->pos.y / VOXEL_SIZE);
        v->gz = (int)floorf(v->pos.z / VOXEL_SIZE);

        int minx, maxx, miny, maxy, minz, maxz;
        voxel_compute_bounds(v, &minx, &maxx, &miny, &maxy, &minz, &maxz);
        v->min_gx = minx; v->max_gx = maxx;
        v->min_gy = miny; v->max_gy = maxy;
        v->min_gz = minz; v->max_gz = maxz;

        for (int x = minx; x <= maxx; ++x) {
            for (int y = miny; y <= maxy; ++y) {
                for (int z = minz; z <= maxz; ++z) {
                    static_table_insert(x, y, z, i);
                }
            }
        }
    }
}

static void mark_static_hash_dirty(void) {
    staticHashDirty = true;
    if (staticEditBatch) return;
    if(staticCacheReady && staticCacheMutationSerial==staticCacheMarkedSerial)staticCacheForceRebuild=true;
    staticCacheMarkedSerial=staticCacheMutationSerial;
    staticHashGeneration++;
    if (staticHashGeneration == 0) staticHashGeneration = 1;
}

static void rebuild_static_hash_if_dirty(void) {
    if (!staticHashDirty) {
        return;
    }
    init_static_hash();
    table_cache_invalidate();
    staticHashDirty = false;
}

static void static_table_insert(int x, int y, int z, int idx)
{
    uint64_t k = mortonKey(world_grid(x), y, world_grid(z));
    size_t   h = hashVoxelKey(k);
    while (static_table[h].key && static_table[h].key != k)
        h = (h + 1) & (HASH_SIZE - 1);
    static_table[h].key = k;
    static_table[h].idx = idx;
}

static void dynamic_table_insert(int x, int y, int z, int idx)
{
    uint64_t k = mortonKey(world_grid(x), y, world_grid(z));
    size_t   h = hashVoxelKey(k);
    while (dynamic_table[h].key && dynamic_table[h].key != k)
        h = (h + 1) & (HASH_SIZE - 1);
    dynamic_table[h].key = k;
    dynamic_table[h].idx = idx;
}


static int table_get(int x, int y, int z)
/*  Returns voxel index or –1 if empty */
{
    uint64_t k = mortonKey(world_grid(x), y, world_grid(z));
    for (int i = 0; i < TABLE_CACHE_SIZE; ++i) {
        if (tableCache[i].gen == tableCacheGeneration && tableCache[i].key == k) {
            int c_idx = tableCache[i].idx;
            if (c_idx >= 0 && c_idx < voxel_count && voxels[c_idx].simulate && !voxels[c_idx].vgs_active) {
                tableCache[i].gen = 0;
                break;
            }
            return c_idx;
        }
    }
    
    // 1. Check Dynamic Table
    size_t h = hashVoxelKey(k);
    while (1) {
        uint64_t bk = dynamic_table[h].key;
        if (bk == 0) break; // Miss
        if (bk == k) {
            int idx = dynamic_table[h].idx;
            if (idx >= 0 && idx < voxel_count && voxels[idx].simulate && !voxels[idx].vgs_active) {
                break;
            }
            // Update Cache
            tableCache[tableCacheCursor].key = k;
            tableCache[tableCacheCursor].idx = idx;
            tableCache[tableCacheCursor].gen = tableCacheGeneration;
            tableCacheCursor = (tableCacheCursor + 1) & (TABLE_CACHE_SIZE - 1);
            return idx;
        }
        h = (h + 1) & (HASH_SIZE - 1);
    }

    // 2. Check Static Table
    h = hashVoxelKey(k);
    while (1) {
        uint64_t bk = static_table[h].key;
        if (bk == 0) {
            // Full Miss
            tableCache[tableCacheCursor].key = k;
            tableCache[tableCacheCursor].idx = -1;
            tableCache[tableCacheCursor].gen = tableCacheGeneration;
            tableCacheCursor = (tableCacheCursor + 1) & (TABLE_CACHE_SIZE - 1);
            return -1;
        }
        if (bk == k) {
            int idx = static_table[h].idx;
            // Update Cache
            tableCache[tableCacheCursor].key = k;
            tableCache[tableCacheCursor].idx = idx;
            tableCache[tableCacheCursor].gen = tableCacheGeneration;
            tableCacheCursor = (tableCacheCursor + 1) & (TABLE_CACHE_SIZE - 1);
            return idx;
        }
        h = (h + 1) & (HASH_SIZE - 1);
    }
}

static void static_table_remove(int x, int y, int z) {
    uint64_t k = mortonKey(world_grid(x), y, world_grid(z));
    size_t mask = HASH_SIZE - 1;
    size_t h = hashVoxelKey(k);
    while (static_table[h].key) {
        if (static_table[h].key == k) break;
        h = (h + 1) & mask;
    }
    if (!static_table[h].key) return;
    static_table[h].key = 0;
    size_t j = (h + 1) & mask;
    while (static_table[j].key) {
        uint64_t k2 = static_table[j].key;
        int idx2 = static_table[j].idx;
        static_table[j].key = 0;
        size_t h2 = hashVoxelKey(k2);
        while (static_table[h2].key) {
            h2 = (h2 + 1) & mask;
        }
        static_table[h2].key = k2;
        static_table[h2].idx = idx2;
        j = (j + 1) & mask;
    }
}

static void dynamic_table_remove(int x, int y, int z) {
    uint64_t k = mortonKey(world_grid(x), y, world_grid(z));
    size_t mask = HASH_SIZE - 1;
    size_t h = hashVoxelKey(k);
    while (dynamic_table[h].key) {
        if (dynamic_table[h].key == k) break;
        h = (h + 1) & mask;
    }
    if (!dynamic_table[h].key) return;
    dynamic_table[h].key = 0;
    size_t j = (h + 1) & mask;
    while (dynamic_table[j].key) {
        uint64_t k2 = dynamic_table[j].key;
        int idx2 = dynamic_table[j].idx;
        dynamic_table[j].key = 0;
        size_t h2 = hashVoxelKey(k2);
        while (dynamic_table[h2].key) {
            h2 = (h2 + 1) & mask;
        }
        dynamic_table[h2].key = k2;
        dynamic_table[h2].idx = idx2;
        j = (j + 1) & mask;
    }
}


static void voxel_table_register(Voxel *v, int idx)
{
    if (!v->simulate) crushLeaves[idx / CRUSH_LEAF_SIZE].valid = false;
    int minx, maxx, miny, maxy, minz, maxz;
    voxel_compute_bounds(v, &minx, &maxx, &miny, &maxy, &minz, &maxz);
    v->min_gx = minx; v->max_gx = maxx;
    v->min_gy = miny; v->max_gy = maxy;
    v->min_gz = minz; v->max_gz = maxz;
    if (!v->simulate) static_cache_dirty_bounds(minx,maxx,miny,maxy,minz,maxz);
    bool surface_only = false;
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                if (surface_only &&
                    x != minx && x != maxx &&
                    y != miny && y != maxy &&
                    z != minz && z != maxz) {
                    continue;
                }
                if (v->simulate) {
                    dynamic_table_insert(x, y, z, idx);
                } else {
                    static_table_insert(x, y, z, idx);
                }
            }
        }
    }
}

static void voxel_table_unregister(const Voxel *v)
{
    if (!v) {
        return;
    }
    if (!v->simulate) crushLeaves[(v - voxels) / CRUSH_LEAF_SIZE].valid = false;
    int minx, maxx, miny, maxy, minz, maxz;
    voxel_grid_bounds(v, &minx, &maxx, &miny, &maxy, &minz, &maxz);
    if (!v->simulate) static_cache_dirty_bounds(minx,maxx,miny,maxy,minz,maxz);
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                if (v->simulate) {
                    dynamic_table_remove(x, y, z);
                } else {
                    static_table_remove(x, y, z);
                }
            }
        }
    }
}

static void remove_voxel_index(int idx)
{
    if (idx < 0 || idx >= voxel_count) {
        return;
    }
    table_cache_invalidate();
    int voxel_count_before = voxel_count;
    Voxel *victim = &voxels[idx];
    if (goldReleaseGraceFrames[idx] > 0) goldReleaseGraceActiveCount--;
    if (!victim->simulate) {
        mark_static_beliefs_dirty_for_voxel(victim);
    }
    voxel_table_unregister(victim);
    if(!victim->simulate)mark_static_hash_dirty();
    bool was_static = !victim->simulate;
    int dirty_minx,dirty_maxx,dirty_miny,dirty_maxy,dirty_minz,dirty_maxz;
    voxel_grid_bounds(victim,&dirty_minx,&dirty_maxx,&dirty_miny,&dirty_maxy,&dirty_minz,&dirty_maxz);
    for (int j = 0; j < 8; ++j) {
        Particle *p = victim->particles[j];
        if (!p) {
            continue;
        }
        if (p->glue_count > 0) {
            p->glue_count--;
        }
        particle_release(p);
        victim->particles[j] = NULL;
        if (was_static) {
            particle_promote_static_leftover(p);
        }
    }

    for (int f = 0; f < 6; ++f) {
        if (victim->glued_faces[f]) {
            int nidx = victim->glued_neighbors[f];
            if (nidx >= 0 && nidx < voxel_count && nidx != idx) {
                voxels[nidx].glued_faces[opposite_face[f]] = false;
                voxels[nidx].glued_neighbors[opposite_face[f]] = -1;
            }
        }
    }

    int last = voxel_count - 1;
    for (int player_index = 0; player_index < activePlayers; ++player_index) {
        Player *player = &players[player_index];
        if (!player->tetherHolding) continue;
        if (player->tetherVoxel == idx) {
            player->tetherHolding = false;
            player->goldTetherHolding = false;
            player->tetherVoxel = -1;
            player->tetherVoxelIdentity = 0;
        } else if (idx != last && player->tetherVoxel == last) {
            player->tetherVoxel = idx;
        }
    }
    if (idx != last) {
        tetherTag[idx] = tetherTag[last];
        tetherHoldClusterTag[idx] = tetherHoldClusterTag[last];
        goldReleaseGraceFrames[idx] = goldReleaseGraceFrames[last];
    } else {
        tetherTag[idx] = 0;
        goldReleaseGraceFrames[idx] = 0;
    }
    tetherTag[last] = 0;
    tetherHoldClusterTag[last] = 0;
    goldReleaseGraceFrames[last] = 0;
    if (idx != last) {
        Voxel *moved = &voxels[last];
        staticCacheSuppressEdits=true;
        voxel_table_unregister(moved);
        voxels[idx] = *moved;
        voxel_table_register(&voxels[idx], idx);
        staticCacheSuppressEdits=false;
        for (int f = 0; f < 6; ++f) {
            if (voxels[idx].glued_faces[f]) {
                int nidx = voxels[idx].glued_neighbors[f];
                if (nidx >= 0 && nidx < voxel_count && nidx != idx) {
                    voxels[nidx].glued_neighbors[opposite_face[f]] = idx;
                }
            }
        }
        if (!voxels[idx].simulate) {
            mark_static_beliefs_dirty_for_voxel(&voxels[idx]);
        }
    }
    --voxel_count;
    if(was_static) {
        mark_chunks_dirty_for_region(dirty_minx,dirty_maxx,dirty_miny,dirty_maxy,dirty_minz,dirty_maxz);
        refresh_surfaces_in_region(dirty_minx,dirty_maxx,dirty_miny,dirty_maxy,dirty_minz,dirty_maxz);
    }
    dynamic_voxels_dirty = true;
    if (debugLogVoxelDeactivation) {
        TraceLog(LOG_INFO,
                 "[RemoveVoxel] idx=%d voxel_count_before=%d moved_from=%d voxel_count_after=%d",
                 idx, voxel_count_before, (idx != last) ? last : -1, voxel_count);
    }
}

static bool occupied(int x, int y, int z) {
    int idx = table_get(x, y, z);
    if (idx < 0 || idx >= voxel_count) return false;
    return !voxel_is_fluid(&voxels[idx]);
}

/* The material swatch travels with ordinary static voxels in world snapshots. */
static const Color spawnGlassColor={112,206,231,60};
static bool spawn_glass(int id) {
    return id>=0 && !voxels[id].simulate && ColorIsEqual(voxels[id].color,spawnGlassColor);
}

static int add_static_voxel_at_grid(int gx, int gy, int gz, Color color, int type)
{
    gx=world_grid(gx);gz=world_grid(gz);
    int existing = table_get_static_only(gx, gy, gz);
    if (existing >= 0 && existing < voxel_count) {
        static_cache_dirty_bounds(gx,gx,gy,gy,gz,gz);
        mark_static_hash_dirty();
        voxels[existing].color = color;
        voxels[existing].type = type;
        mark_chunk_dirty_for_grid(gx,gy,gz);
        return existing;
    }
    float px = ((float)gx + 0.5f) * VOXEL_SIZE;
    float py = ((float)gy + 0.5f) * VOXEL_SIZE;
    float pz = ((float)gz + 0.5f) * VOXEL_SIZE;
    int idx = addVoxel(px, py, pz, true, false, color, type);
    if (idx >= 0) {
        mark_chunk_dirty_for_grid(gx, gy, gz);
    }
    return idx;
}

static void tag_owned_static_voxel(int idx, int owner)
{
    if (idx < 0 || idx >= voxel_count) {
        return;
    }
    Voxel *voxel = &voxels[idx];
    if (voxel->simulate) {
        return;
    }
    voxel->owner = owner;
    voxel->lifeFrames = 0;
}

static bool grid_region_is_free(int minx, int maxx,
                                int miny, int maxy,
                                int minz, int maxz)
{
    if (minx > maxx || miny > maxy || minz > maxz) {
        return false;
    }
    if (miny < 0) {
        return false;
    }
    for (int z = minz; z <= maxz; ++z) {
        for (int y = miny; y <= maxy; ++y) {
            for (int x = minx; x <= maxx; ++x) {
                int idx = table_get(x, y, z);
                if (idx < 0 || idx >= voxel_count) {
                    continue;
                }
                Voxel *blocker = &voxels[idx];
                if (blocker->simulate) {
                    return false;
                }
            }
        }
    }
    return true;
}

static void remove_static_voxels_in_region(int minx, int maxx,
                                           int miny, int maxy,
                                           int minz, int maxz)
{
    if (minx > maxx || miny > maxy || minz > maxz) {
        return;
    }
    for (int z = minz; z <= maxz; ++z) {
        for (int y = miny; y <= maxy; ++y) {
            for (int x = minx; x <= maxx; ++x) {
                while (1) {
                    int idx = table_get(x, y, z);
                    if (idx < 0 || idx >= voxel_count) {
                        break;
                    }
                    Voxel *candidate = &voxels[idx];
                    if (candidate->simulate) {
                        break;
                    }
                    if (voxel_is_fluid(candidate)) {
                        activate_fluid_cluster(idx);
                        break;
                    }
                    remove_voxel_index(idx);
                }
            }
        }
    }
}

static void remove_static_voxels_in_region_recycle(int minx, int maxx,
                                                  int miny, int maxy,
                                                  int minz, int maxz)
{
    if (minx > maxx || miny > maxy || minz > maxz) {
        return;
    }
    for (int z = minz; z <= maxz; ++z) {
        for (int y = miny; y <= maxy; ++y) {
            for (int x = minx; x <= maxx; ++x) {
                while (1) {
                    int idx = table_get(x, y, z);
                    if (idx < 0 || idx >= voxel_count) {
                        break;
                    }
                    Voxel *candidate = &voxels[idx];
                    if (candidate->simulate) {
                        break;
                    }
                    if (voxel_is_fluid(candidate)) {
                        activate_fluid_cluster(idx);
                        break;
                    }
                    if (candidate->owner == -1) {
                        if (recycle_queue_push(candidate) && debugLogVoxelRecycle) {
                            TraceLog(LOG_INFO,
                                     "[Recycle] enqueue-bullet voxel=%d rest=(%d..%d,%d..%d,%d..%d)",
                                     idx,
                                     candidate->rest_min_gx, candidate->rest_max_gx,
                                     candidate->rest_min_gy, candidate->rest_max_gy,
                                     candidate->rest_min_gz, candidate->rest_max_gz);
                        }
                    }
                    remove_voxel_index(idx);
                }
            }
        }
    }
}

static bool remove_dynamic_voxels_in_region(int minx, int maxx,
                                            int miny, int maxy,
                                            int minz, int maxz)
{
    bool removed_any = false;
    int i = 0;
    while (i < voxel_count) {
        Voxel *v = &voxels[i];
        if (!v->simulate || voxel_is_fluid(v) || get_goliath_owner_of_voxel(i) >= 0) {
            ++i;
            continue;
        }
        int vminx, vmaxx, vminy, vmaxy, vminz, vmaxz;
        voxel_grid_bounds(v, &vminx, &vmaxx, &vminy, &vmaxy, &vminz, &vmaxz);
        if (!ranges_overlap(minx, maxx, vminx, vmaxx) ||
            !ranges_overlap(miny, maxy, vminy, vmaxy) ||
            !ranges_overlap(minz, maxz, vminz, vmaxz)) {
            ++i;
            continue;
        }
        remove_voxel_index(i);
        removed_any = true;
    }
    return removed_any;
}

static void remove_unowned_static_voxels_in_region(int minx, int maxx,
                                                   int miny, int maxy,
                                                   int minz, int maxz)
{
    if (minx > maxx || miny > maxy || minz > maxz) {
        return;
    }
    for (int z = minz; z <= maxz; ++z) {
        for (int y = miny; y <= maxy; ++y) {
            for (int x = minx; x <= maxx; ++x) {
                while (1) {
                    int idx = table_get(x, y, z);
                    if (idx < 0 || idx >= voxel_count) {
                        break;
                    }
                    Voxel *candidate = &voxels[idx];
                    if (candidate->simulate || voxel_is_fluid(candidate)) {
                        break;
                    }
                    if (candidate->owner >= 0) {
                        break;
                    }
                    remove_voxel_index(idx);
                }
            }
        }
    }
}

static void remove_debris_static_in_columns(int minx, int maxx,
                                            int minz, int maxz,
                                            int miny, int maxy)
{
    if (minx > maxx || minz > maxz || miny > maxy) {
        return;
    }
    for (int z = minz; z <= maxz; ++z) {
        for (int y = miny; y <= maxy; ++y) {
            for (int x = minx; x <= maxx; ++x) {
                while (1) {
                    int idx = table_get(x, y, z);
                    if (idx < 0 || idx >= voxel_count) {
                        break;
                    }
                    Voxel *candidate = &voxels[idx];
                    if (candidate->simulate) {
                        break;
                    }
                    if (candidate->owner != STATIC_DEBRIS_OWNER) {
                        break;
                    }
                    remove_voxel_index(idx);
                }
            }
        }
    }
}

static bool find_nearest_free_static_region(int base_minx, int base_maxx,
                                            int base_miny, int base_maxy,
                                            int base_minz, int base_maxz,
                                            int min_y_limit,
                                            int *out_minx, int *out_maxx,
                                            int *out_miny, int *out_maxy,
                                            int *out_minz, int *out_maxz)
{
    if (!out_minx || !out_maxx || !out_miny || !out_maxy || !out_minz || !out_maxz) {
        return false;
    }
    if (base_miny < min_y_limit) {
        base_maxy += (min_y_limit - base_miny);
        base_miny = min_y_limit;
    }
    if (grid_region_is_free(base_minx, base_maxx,
                            base_miny, base_maxy,
                            base_minz, base_maxz))
    {
        *out_minx = base_minx; *out_maxx = base_maxx;
        *out_miny = base_miny; *out_maxy = base_maxy;
        *out_minz = base_minz; *out_maxz = base_maxz;
        return true;
    }

    const int search = STATIC_RESTORE_SEARCH_RADIUS;
    for (int radius = 1; radius <= search; ++radius) {
        bool found = false;
        int best_dx = 0, best_dy = 0, best_dz = 0;
        int best_dist_sq = INT_MAX;
        int limit = radius;
        for (int dz = -limit; dz <= limit; ++dz) {
            for (int dy = -limit; dy <= limit; ++dy) {
                for (int dx = -limit; dx <= limit; ++dx) {
                    if (dx == 0 && dy == 0 && dz == 0) {
                        continue;
                    }
                    int dist_sq = dx*dx + dy*dy + dz*dz;
                    if (dist_sq > radius * radius) {
                        continue;
                    }
                    int test_minx = base_minx + dx;
                    int test_maxx = base_maxx + dx;
                    int test_miny = base_miny + dy;
                    int test_maxy = base_maxy + dy;
                    int test_minz = base_minz + dz;
                    int test_maxz = base_maxz + dz;
                    if (test_miny < min_y_limit) {
                        continue;
                    }
                    if (!grid_region_is_free(test_minx, test_maxx,
                                             test_miny, test_maxy,
                                             test_minz, test_maxz)) {
                        continue;
                    }
                    if (dist_sq < best_dist_sq) {
                        best_dist_sq = dist_sq;
                        best_dx = dx;
                        best_dy = dy;
                        best_dz = dz;
                        found = true;
                    }
                }
            }
        }

        if (found) {
            *out_minx = base_minx + best_dx;
            *out_maxx = base_maxx + best_dx;
            *out_miny = base_miny + best_dy;
            *out_maxy = base_maxy + best_dy;
            *out_minz = base_minz + best_dz;
            *out_maxz = base_maxz + best_dz;
            return true;
        }
    }

    return false;
}

static bool spawn_static_covering_voxel(const Voxel *voxel)
{
    if (!voxel) {
        TraceLog(LOG_WARNING, "[StaticRestore] failed: null voxel");
        return false;
    }
    int base_minx, base_maxx, base_miny, base_maxy, base_minz, base_maxz;
    bool has_orig_bounds =
        (voxel->orig_min_gx <= voxel->orig_max_gx) &&
        (voxel->orig_min_gy <= voxel->orig_max_gy) &&
        (voxel->orig_min_gz <= voxel->orig_max_gz);
    bool has_rest_bounds =
        (voxel->rest_min_gx <= voxel->rest_max_gx) &&
        (voxel->rest_min_gy <= voxel->rest_max_gy) &&
        (voxel->rest_min_gz <= voxel->rest_max_gz);

    if (has_orig_bounds) {
        base_minx = voxel->orig_min_gx;
        base_maxx = voxel->orig_max_gx;
        base_miny = voxel->orig_min_gy;
        base_maxy = voxel->orig_max_gy;
        base_minz = voxel->orig_min_gz;
        base_maxz = voxel->orig_max_gz;
    } else if (has_rest_bounds) {
        float rest_center_x = 0.5f * ((float)voxel->rest_min_gx + (float)voxel->rest_max_gx + 1.0f);
        float rest_center_y = 0.5f * ((float)voxel->rest_min_gy + (float)voxel->rest_max_gy + 1.0f);
        float rest_center_z = 0.5f * ((float)voxel->rest_min_gz + (float)voxel->rest_max_gz + 1.0f);
        float current_center_x = voxel->pos.x / VOXEL_SIZE;
        float current_center_y = voxel->pos.y / VOXEL_SIZE;
        float current_center_z = voxel->pos.z / VOXEL_SIZE;

        int shift_x = (int)roundf(current_center_x - rest_center_x);
        int shift_y = (int)roundf(current_center_y - rest_center_y);
        int shift_z = (int)roundf(current_center_z - rest_center_z);

        base_minx = voxel->rest_min_gx + shift_x;
        base_maxx = voxel->rest_max_gx + shift_x;
        base_miny = voxel->rest_min_gy + shift_y;
        base_maxy = voxel->rest_max_gy + shift_y;
        base_minz = voxel->rest_min_gz + shift_z;
        base_maxz = voxel->rest_max_gz + shift_z;
    } else {
        voxel_grid_bounds(voxel, &base_minx, &base_maxx, &base_miny, &base_maxy, &base_minz, &base_maxz);
    }

    if (base_minx > base_maxx || base_miny > base_maxy || base_minz > base_maxz) {
        TraceLog(LOG_WARNING,
                 "[StaticRestore] failed: invalid bounds (%d..%d,%d..%d,%d..%d)",
                 base_minx, base_maxx, base_miny, base_maxy, base_minz, base_maxz);
        return false;
    }

    int minx = base_minx;
    int maxx = base_maxx;
    int miny = base_miny;
    int maxy = base_maxy;
    int minz = base_minz;
    int maxz = base_maxz;

    bool placed = find_nearest_free_static_region(base_minx, base_maxx,
                                                  base_miny, base_maxy,
                                                  base_minz, base_maxz,
                                                  base_miny,
                                                  &minx, &maxx,
                                                  &miny, &maxy,
                                                  &minz, &maxz);
    if (!placed && (has_orig_bounds || has_rest_bounds)) {
        int curr_minx, curr_maxx, curr_miny, curr_maxy, curr_minz, curr_maxz;
        voxel_grid_bounds(voxel, &curr_minx, &curr_maxx, &curr_miny, &curr_maxy, &curr_minz, &curr_maxz);
        placed = find_nearest_free_static_region(curr_minx, curr_maxx,
                                                 curr_miny, curr_maxy,
                                                 curr_minz, curr_maxz,
                                                 curr_miny,
                                                 &minx, &maxx,
                                                 &miny, &maxy,
                                                 &minz, &maxz);
    }
    if (!placed) {
        TraceLog(LOG_WARNING,
                 "[StaticRestore] failed: no free cells near (%.2f, %.2f, %.2f)",
                 voxel->pos.x, voxel->pos.y, voxel->pos.z);
        return false;
    }

    int span_count_x = maxx - minx + 1;
    int span_count_y = maxy - miny + 1;
    int span_count_z = maxz - minz + 1;
    if (span_count_x <= 0 || span_count_y <= 0 || span_count_z <= 0) {
        TraceLog(LOG_WARNING,
                 "[StaticRestore] failed: empty bounds (%d,%d,%d)",
                 span_count_x, span_count_y, span_count_z);
        return false;
    }
    int cell_count = span_count_x * span_count_y * span_count_z;
    if (cell_count <= 0) {
        TraceLog(LOG_WARNING,
                 "[StaticRestore] failed: invalid cell count %d",
                 cell_count);
        return false;
    }
    if (voxel_count + cell_count > MAX_VOXELS) {
        TraceLog(LOG_WARNING, "[StaticRestore] skipped: insufficient capacity (%d needed)", cell_count);
        return false;
    }

    remove_static_voxels_in_region(minx, maxx, miny, maxy, minz, maxz);

    for (int gz = minz; gz <= maxz; ++gz) {
        for (int gy = miny; gy <= maxy; ++gy) {
            for (int gx = minx; gx <= maxx; ++gx) {
                int idx = add_static_voxel_at_grid(gx, gy, gz, voxel->color, voxel->type);
                if (idx < 0) {
                    TraceLog(LOG_WARNING,
                             "[StaticRestore] aborted: failed to spawn voxel at (%d,%d,%d)",
                             gx, gy, gz);
                    remove_static_voxels_in_region(minx, maxx, miny, maxy, minz, maxz);
                    return false;
                }
                if (voxel->owner == -1) {
                    voxels[idx].owner = STATIC_DEBRIS_OWNER;
                    voxels[idx].lifeFrames = 0;
                } else {
                    voxels[idx].owner = voxel->owner;
                    voxels[idx].lifeFrames = 0;
                }
                voxels[idx].towerTag=voxel->towerTag;voxels[idx].reinforced=voxel->reinforced;voxels[idx].persistentConstruction=voxel->persistentConstruction;
                voxels[idx].debugClusterTag = voxel->debugClusterTag;
            }
        }
    }
    return true;
}


static void mark_surface(int idx) {
    Voxel *v = &voxels[idx];
    int minx, maxx, miny, maxy, minz, maxz;
    voxel_grid_bounds(v, &minx, &maxx, &miny, &maxy, &minz, &maxz);

    v->surface[0] = true; // +X
    for (int y = miny; y <= maxy && v->surface[0]; ++y) {
        for (int z = minz; z <= maxz; ++z) {
            if (occupied(maxx + 1, y, z)) {
                v->surface[0] = false;
                break;
            }
        }
    }

    v->surface[1] = true; // -X
    for (int y = miny; y <= maxy && v->surface[1]; ++y) {
        for (int z = minz; z <= maxz; ++z) {
            if (occupied(minx - 1, y, z)) {
                v->surface[1] = false;
                break;
            }
        }
    }

    v->surface[2] = true; // +Y
    for (int x = minx; x <= maxx && v->surface[2]; ++x) {
        for (int z = minz; z <= maxz; ++z) {
            if (occupied(x, maxy + 1, z)) {
                v->surface[2] = false;
                break;
            }
        }
    }

    v->surface[3] = true; // -Y
    for (int x = minx; x <= maxx && v->surface[3]; ++x) {
        for (int z = minz; z <= maxz; ++z) {
            if (occupied(x, miny - 1, z)) {
                v->surface[3] = false;
                break;
            }
        }
    }

    v->surface[4] = true; // +Z
    for (int x = minx; x <= maxx && v->surface[4]; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            if (occupied(x, y, maxz + 1)) {
                v->surface[4] = false;
                break;
            }
        }
    }

    v->surface[5] = true; // -Z
    for (int x = minx; x <= maxx && v->surface[5]; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            if (occupied(x, y, minz - 1)) {
                v->surface[5] = false;
                break;
            }
        }
    }
}
// Mark surfaces of voxels adjacent to a given world position
static void mark_surface_neighbors(Vector3 pos) {
    // Compute grid coordinates of the given position
    int gx = (int)floorf(pos.x / VOXEL_SIZE);
    int gy = (int)floorf(pos.y / VOXEL_SIZE);
    int gz = (int)floorf(pos.z / VOXEL_SIZE);

    // Offsets for the 6 face-adjacent neighbors
    const int offs[6][3] = {
        { 1,  0,  0 }, { -1,  0,  0 },
        { 0,  1,  0 }, {  0, -1,  0 },
        { 0,  0,  1 }, {  0,  0, -1 }
    };

    // Lookup each neighbor and mark its surface
    for (int i = 0; i < 6; i++) {
        int nx = gx + offs[i][0];
        int ny = gy + offs[i][1];
        int nz = gz + offs[i][2];
        int neighbor_idx = table_get(nx, ny, nz);
        if (neighbor_idx >= 0) {
            mark_surface(neighbor_idx);
        }
    }
}

/* Mutation-time updates use coordinates, so voxel-array compaction cannot leave stale indices. */
static void refresh_surfaces_in_region(int minx,int maxx,int miny,int maxy,int minz,int maxz) {
    for(int z=minz-1;z<=maxz+1;z++)for(int y=miny-1;y<=maxy+1;y++)for(int x=minx-1;x<=maxx+1;x++) {
        int idx=table_get(x,y,z);
        if(idx>=0 && idx<voxel_count)mark_surface(idx);
    }
}

static void rebuild_all_voxel_surfaces(void) {
    for (int i = 0; i < voxel_count; ++i) {
        mark_surface(i);
    }
}
//-----------------------------------------------------------------------------
// Check for voxels adjacent to a given world position
// neighbors[0] = +X, neighbors[1] = -X,
// neighbors[2] = +Y, neighbors[3] = -Y,
// neighbors[4] = +Z, neighbors[5] = -Z
static void get_adjacent_voxel_directions(Vector3 pos, bool neighbors[6]) {
    // Compute grid coordinates of the position
    int gx = (int)floorf(pos.x / VOXEL_SIZE);
    int gy = (int)floorf(pos.y / VOXEL_SIZE-VOXEL_SIZE);
    int gz = (int)floorf(pos.z / VOXEL_SIZE);
    // Offsets for the 6 face-adjacent neighbors
    const int offs[6][3] = {
        { 1,  0,  0 }, { -1,  0,  0 },
        { 0,  1,  0 }, {  0, -1,  0 },
        { 0,  0,  1 }, {  0,  0, -1 }
    };
    // Test occupancy at each neighboring cell
    for (int i = 0; i < 6; i++) {
        neighbors[i] = occupied(
            gx + offs[i][0],
            gy + offs[i][1],
            gz + offs[i][2]
        );
    }
}

static bool init_voxel_struct(Voxel *v,
                              float px, float py, float pz,
                              bool fixed, bool simulate,
                              Color color, int type,
                              int owner)
{
    if (!v) {
        return false;
    }
    float edge = VOXEL_SIZE;
    float half = 0.5f * edge;

    v->pos = (Vector3){ px, py, pz };
    v->vel = (Vector3){ 0,0,0 };
    v->fixed = fixed;
    v->simulate = simulate;
    v->sleeping = false;
    v->glueEligible = simulate;
    v->cutDetached = false;
    v->pendingActivation = false;
    v->isBullet = false;
    v->labImpactPending = false;
    v->goliathProjectile = false;
    v->shotOrigin=v->pos;
    v->towerTag=0;
    v->foundryTrapId=0;v->foundryTrapHeavy=false;
    v->foundryTrapPrevious=v->pos;v->foundryTrapPreviousSpeed=0;
    v->explosionUntil = 0;
    v->wasTethered = false;
    v->hologramHitMask = 0;
    v->tetherReleaseOverlap = 0;
    v->activationCooldownFrames = 0;
    v->color = color;
    v->type = type;
    v->owner = owner;
    v->activator = -1;
    memset(v->surface, 0, sizeof v->surface);
    v->gx = (int)floorf(px / VOXEL_SIZE);
    v->gy = (int)floorf(py / VOXEL_SIZE);
    v->gz = (int)floorf(pz / VOXEL_SIZE);
    v->identity = nextVoxelIdentity++;
    v->reinforced=false;v->persistentConstruction=false;v->golemOwned=false;v->golemReclaimStart=0;v->golemDebrisAge=0;
    if (nextVoxelIdentity == 0) nextVoxelIdentity = 1;
    v->min_gx = v->max_gx = v->gx;
    v->min_gy = v->max_gy = v->gy;
    v->min_gz = v->max_gz = v->gz;
    v->rest_min_gx = v->rest_max_gx = v->gx;
    v->rest_min_gy = v->rest_max_gy = v->gy;
    v->rest_min_gz = v->rest_max_gz = v->gz;
    v->orig_min_gx = v->orig_max_gx = v->gx;
    v->orig_min_gy = v->orig_max_gy = v->gy;
    v->orig_min_gz = v->orig_max_gz = v->gz;
    v->rest_dimensions = (Vector3){edge,edge,edge};
    v->rest_edge = edge;
    v->rest_volume = edge * edge * edge;
    v->particle_radius = 0.5f * edge;
    v->vgs_active = true;
    memset(v->glued_faces, 0, sizeof(v->glued_faces));
    for (int f = 0; f < 6; ++f) v->glued_neighbors[f] = -1;
    v->full_neighbors = false;
    v->simulate_dofs = true;
    v->wake_timer = 0;
    v->wake_source = false;
    v->break_mask = 0;
    for (int i = 0; i < VOXEL_CORNER_COUNT; ++i) {
        Vector3 p_pos = {
            px + corner_signs[i][0] * half,
            py + corner_signs[i][1] * half,
            pz + corner_signs[i][2] * half
        };
        float inv_mass = (fixed || !simulate) ? 0.0f : 1.0f;
        Particle *p = particle_create(p_pos, inv_mass); //pointer
        if (!p) {
            for (int j = 0; j < i; ++j) {
                if (v->particles[j]->glue_count > 0) {
                    v->particles[j]->glue_count--;
                }
                particle_release(v->particles[j]);
                v->particles[j] = NULL;
            }
            return false;
        }
        p->radius = voxel_particle_radius(v);
        p->glue_count++;
        v->particles[i] = p;
    }
    v->sleepFrames = 0;
    v->freezeBelief = 0.0f;
    v->activationBelief = 0.0f;
    v->groundSupport = 0.0f;
    v->neighborSupport = 0;
    v->supportMask = 0;
    v->skipCollisionVelocityFrames = 0;
    v->tetherThrowCcdFrames = 0;
    v->lifeFrames = 0;
    v->debugClusterTag = 0;
    // Dense-array slots can still contain an expired terrain descendant.
    // Only activation's seed-copy path may attach a restoration deadline.
    v->restorationQueued = false;
    v->restorationDeadlineFrame = 0;
    v->prevGlueClusterId = -1;
    v->prevGlueClusterSize = 0;
    v->prevGlueClusterTag = 0;
    v->prevGlueClusterValid = 0;
    return true;
}

// Add a voxel (static or dynamic)
static int addVoxel(float px, float py, float pz, bool fixed, bool simulate, Color color, int type) {
    if (voxel_count >= MAX_VOXELS) {
        if (debugLogActivationFailures) {
            TraceLog(LOG_WARNING,
                     "[ActivationFail] addVoxel capacity full simulate=%d pos=(%.2f,%.2f,%.2f)",
                     simulate ? 1 : 0, px, py, pz);
        }
        return -1;
    }
    int idx = voxel_count++;
    Voxel *v = &voxels[idx];
    if (!init_voxel_struct(v, px, py, pz, fixed, simulate, color, type, -1)) {
        voxel_count--;
        return -1;
    }
    table_cache_invalidate();
    voxel_table_register(v, idx);
    if (!simulate) {
        if (!staticEditBatch) {
            mark_static_beliefs_dirty_for_voxel(v);
            mark_chunk_dirty_for_grid(v->gx,v->gy,v->gz);
            refresh_surfaces_in_region(v->gx,v->gx,v->gy,v->gy,v->gz,v->gz);
        }
        mark_static_hash_dirty();
    } else {
        dynamic_voxels_dirty = true;
    }
    return idx;
}

static int add_fluid_cell(float px, float py, float pz, Color color) {
    int index = addVoxel(px, py, pz, false, true, color, VOXEL_TYPE_FLUID);
    if (index < 0) {
        return -1;
    }
    Voxel *voxel = &voxels[index];
    voxel->glueEligible = false;
    voxel->simulate_dofs = false;
    voxel->particle_radius = PBF_PARTICLE_RADIUS;
    voxel->rest_edge = PBF_PARTICLE_SPACING;
    voxel->rest_volume = PBF_PARTICLE_SPACING * PBF_PARTICLE_SPACING * PBF_PARTICLE_SPACING;
    float offset = 0.5f * PBF_PARTICLE_SPACING;
    float inv_mass = 1.0f / PBF_PARTICLE_MASS;
    for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
        Particle *particle = voxel->particles[corner];
        Vector3 position = {
            px + (float)corner_signs[corner][0] * offset,
            py + (float)corner_signs[corner][1] * offset,
            pz + (float)corner_signs[corner][2] * offset
        };
        particle->pos = position;
        particle->prev_pos = position;
        particle->predicted_pos = position;
        particle->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
        particle->radius = PBF_PARTICLE_RADIUS;
        particle->inv_mass = inv_mass;
        particle->base_inv_mass = inv_mass;
        particle_set_material(particle, PARTICLE_MATERIAL_FLUID);
    }
    return index;
}

static void glue_dynamic_face_to_static(Voxel *dynamic, Voxel *stat, int face_dynamic, int face_static);

/* Lift a newly joining island into its neighbor's image before sharing corners.
 * Never move fixed terrain or close an inconsistent world-spanning glue loop. */
static bool periodic_align_glue(int moving,int neighbor) {
    if(!worldPeriodic)return true;
    Vector3 shift=v_sub(world_image(voxels[moving].pos,voxels[neighbor].pos),voxels[moving].pos);
    if(v_dot(shift,shift)<1)return true;
    static int queue[MAX_VOXELS];static unsigned seen[MAX_VOXELS],stamp;
    if(++stamp==0){memset(seen,0,sizeof(seen));stamp=1;}
    int count=1;queue[0]=moving;seen[moving]=stamp;
    for(int i=0;i<count;i++) {
        Voxel *v=&voxels[queue[i]];
        if(!v->simulate || queue[i]==neighbor)return false;
        for(int f=0;f<6;f++)if(v->glued_faces[f]) {
            int n=v->glued_neighbors[f];if(n<0 || n>=voxel_count || seen[n]==stamp)continue;
            seen[n]=stamp;queue[count++]=n;
        }
    }
    int particleStamp=++particle_sync_stamp;
    for(int i=0;i<count;i++) {
        Voxel *v=&voxels[queue[i]];v->pos=v_add(v->pos,shift);
        for(int c=0;c<8;c++) {
            Particle *p=v->particles[c];if(!p || p->sync_stamp==particleStamp)continue;
            p->sync_stamp=particleStamp;p->pos=v_add(p->pos,shift);
            p->prev_pos=v_add(p->prev_pos,shift);p->predicted_pos=v_add(p->predicted_pos,shift);
        }
    }
    return true;
}

static void glue_neighbor_faces_for_voxel(int voxel_idx) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) {
        return;
    }

    Voxel *a = &voxels[voxel_idx];
    if (!a->simulate || a->isBullet || !a->glueEligible || a->cutDetached) {
        return;
    }

    for (int f = 0; f < 6; ++f) {
        int nx = a->gx + face_offsets[f][0];
        int ny = a->gy + face_offsets[f][1];
        int nz = a->gz + face_offsets[f][2];

        // Check static neighbors first (fast path for mixed clusters)
        int neighbor_idx = table_get(nx, ny, nz);
        if (neighbor_idx < 0) {
            // Also check pure static table if dynamic table missed (e.g. during build)
            neighbor_idx = table_get_static_only(nx, ny, nz);
        }

        if (neighbor_idx < 0 || neighbor_idx >= voxel_count) {
            continue;
        }

        Voxel *b = &voxels[neighbor_idx];
        if(a->towerTag!=b->towerTag)continue;
        if(a->foundryTrapId!=b->foundryTrapId && (a->foundryTrapId || b->foundryTrapId))continue;
        if(!periodic_align_glue(voxel_idx,neighbor_idx))continue;
        int faceA = f;
        int faceB = opposite_face[f];

        if (!b->simulate) {
            int holder = tetherTag[voxel_idx] - 1;
            if (holder >= 0 && holder < MAX_COMBATANTS && players[holder].goldTetherHolding)
                continue;
            glue_dynamic_face_to_static(a, b, faceA, faceB);
            continue;
        }

        if (b->isBullet || !b->glueEligible || b->cutDetached) {
            continue;
        }

        // Dynamic-Dynamic Glue
        // 'a' adopts 'b's particles to merge into existing cluster
        for (int c = 0; c < 4; ++c) {
            int ia = face_corner_indices[faceA][c];
            int ib = face_corner_indices[faceB][c];

            Particle *shared = b->particles[ib]; // Existing neighbor particle
            Particle *old = a->particles[ia];    // My new particle
            if (shared == old) {
                continue;
            }
            if (old && old->glue_count > 0) {
                old->glue_count--;
            }
            particle_release(old);
            particle_retain(shared);
            if (shared) {
                shared->glue_count++;
            }
            a->particles[ia] = shared;
        }

        a->glued_faces[faceA] = true;
        b->glued_faces[faceB] = true;
        a->glued_neighbors[faceA] = neighbor_idx;
        b->glued_neighbors[faceB] = voxel_idx;
        collisionTopologyDirty = true;
    }
}

static void glue_neighbor_faces(void) {
    for (int i = 0; i < voxel_count; ++i) {
        glue_neighbor_faces_for_voxel(i);
    }
}

static void detach_face_particles(Voxel *voxel, int face_index) {
    if (!voxel) {
        return;
    }

    for (int c = 0; c < 4; ++c) {
        int corner = face_corner_indices[face_index][c];
        Particle *p_old = voxel->particles[corner];
        if (!p_old) {
            continue;
        }
        if (p_old->refcount <= 1 && p_old->inv_mass > 0.0f) {
            continue;
        }

        Particle *p_new = particle_clone(p_old);
        if (!p_new) {
            continue;
        }

        if (voxel->simulate) {
            p_new->inv_mass = 1.0f;
            p_new->base_inv_mass = 1.0f;
            p_new->vel = voxel->vel;
            if (p_new->sim_index < 0) {
                sim_particles_add(p_new);
            }
        }

        p_new->break_timer = BREAK_DAMP_FRAMES;
        p_old->break_timer = BREAK_DAMP_FRAMES;

        voxel->particles[corner] = p_new;
        particle_release(p_old);
    }
}

static void break_face_link(Voxel *voxel, int face_index) {
    if (!voxel || !voxel->glued_faces[face_index]) {
        return;
    }

    detach_face_particles(voxel, face_index);
    int nidx = voxel->glued_neighbors[face_index];
    if (nidx >= 0 && nidx < voxel_count) {
        voxels[nidx].glued_faces[opposite_face[face_index]] = false;
        voxels[nidx].glued_neighbors[opposite_face[face_index]] = -1;
    }
    voxel->glued_faces[face_index] = false;
    voxel->glued_neighbors[face_index] = -1;
    collisionTopologyDirty = true;
}


static int emit_unit_voxels_from_units(const UnitVoxelBuffer *buffer,
                                       bool fixed, bool simulate,
                                       int type_override)
{
    if (!buffer || buffer->count <= 0) {
        return 0;
    }

    int spawned = 0;
    for (int i = 0; i < buffer->count; ++i) {
        const UnitVoxelSeed *seed = &buffer->voxels[i];
        int gx = seed->gx;
        int gy = seed->gy;
        int gz = seed->gz;
        Color color = seed->color;
        int spawn_type = (type_override >= 0) ? type_override : seed->type;
        float px = ((float)gx + 0.5f) * VOXEL_SIZE;
        float py = ((float)gy + 0.5f) * VOXEL_SIZE;
        float pz = ((float)gz + 0.5f) * VOXEL_SIZE;
        int new_idx = addVoxel(px, py, pz, fixed, simulate, color, spawn_type);
        if (new_idx >= 0) {
            voxels[new_idx].reinforced=seed->reinforced;voxels[new_idx].persistentConstruction=seed->persistentConstruction;
            voxels[new_idx].towerTag=seed->towerTag;
            voxels[new_idx].debugClusterTag = seed->debugTag;
            voxels[new_idx].activator = seed->activator;;
            voxels[new_idx].restorationQueued = seed->restorationQueued;
            voxels[new_idx].restorationDeadlineFrame = seed->restorationDeadlineFrame;

            if (simulate) {
                glue_neighbor_faces_for_voxel(new_idx); 
            }
            ++spawned;
        }
    }

    return spawned;
}


static void refresh_activation_surfaces(const UnitVoxelBuffer *buffer) {
    for(int i=0;i<buffer->count;i++) {
        const UnitVoxelSeed *v=&buffer->voxels[i];
        refresh_surfaces_in_region(v->gx,v->gx,v->gy,v->gy,v->gz,v->gz);
    }
}

static int activation_index_descending(const void *a,const void *b) {
    int left=*(const int *)a,right=*(const int *)b;return (right>left)-(right<left);
}
static void remove_buffered_static_voxels(UnitVoxelBuffer *buffer)
{
    if (!buffer) {
        return;
    }
#ifdef ACTIVATION_PROFILE
    double removalStart = GetTime();
#endif
    ++staticBeliefBatchDepth;
    static int indices[MAX_VOXELS];
    int idx_count = 0;
    for (int i = 0; i < buffer->count; ++i) {
        const UnitVoxelSeed *seed = &buffer->voxels[i];
        if (seed->voxelIndex >= 0 && idx_count < MAX_VOXELS) {
            indices[idx_count++] = seed->voxelIndex;
        }
    }
    qsort(indices,(size_t)idx_count,sizeof(indices[0]),activation_index_descending);
    // Deduplicate indices (must be done after sort, descending order)
    if (idx_count > 0) {
        int write = 0;
        for (int read = 1; read < idx_count; ++read) {
            if (indices[read] != indices[write]) {
                write++;
                indices[write] = indices[read];
            }
        }
        idx_count = write + 1;
    }
    for (int i = 0; i < idx_count; ++i) {
        int idx = indices[i];
        if (idx >= 0 && idx < voxel_count) {
            Voxel *voxel = &voxels[idx];
            if (!voxel->simulate && voxel->owner == -1) {
                if (recycle_queue_push(voxel)) {
                    // A greedy static voxel may expand into several unit seeds.
                    // Mark every descendant: the one queued coarse snapshot owns
                    // restoration for all of them.
                    for (int seed_idx = 0; seed_idx < buffer->count; ++seed_idx) {
                        if (buffer->voxels[seed_idx].voxelIndex == idx) {
                            buffer->voxels[seed_idx].restorationQueued = true;
                            buffer->voxels[seed_idx].restorationDeadlineFrame =
                                recycleFrameCounter + RECYCLE_STATIC_RESTORE_DELAY;
                        }
                    }
                    if (debugLogVoxelRecycle) {
                        TraceLog(LOG_INFO,
                                 "[Recycle] enqueue-activation voxel=%d rest=(%d..%d,%d..%d,%d..%d)",
                                 idx,
                                 voxel->orig_min_gx, voxel->orig_max_gx,
                                 voxel->orig_min_gy, voxel->orig_max_gy,
                                 voxel->orig_min_gz, voxel->orig_max_gz);
                    }
                }
            }
            remove_voxel_index(idx);
        }
    }
    --staticBeliefBatchDepth;
#ifdef ACTIVATION_PROFILE
    activationProfile.removalMs += (GetTime() - removalStart) * 1000.0;
#endif
}

static bool activation_try_enqueue(int voxel_idx,
                                   int activator,
                                   int center_gx, int center_gy, int center_gz,
                                   float radius_sq,
                                   UnitVoxelBuffer *buffer,
                                   int queue[],
                                   int *tail)
{
    if (!buffer || buffer->count >= VOXEL_ACTIVATION_UNIT_BUDGET) {
        return false;
    }
    if (voxel_idx < 0 || voxel_idx >= voxel_count) {
        return false;
    }

    Voxel *candidate = &voxels[voxel_idx];
    if (candidate->simulate || voxel_is_fluid(candidate)) {
        return false;
    }
    unsigned char expected_claim = 0;
    if (!atomic_compare_exchange_strong_explicit(&activationClaims[voxel_idx],
                                                  &expected_claim, 1,
                                                  memory_order_acq_rel,
                                                  memory_order_acquire)) return false;
    if (candidate->simulate || candidate->pendingActivation || voxel_is_fluid(candidate)) {
        atomic_store_explicit(&activationClaims[voxel_idx], 0, memory_order_release);
        return false;
    }

    if (radius_sq >= 0.0f) {
        float dx = (float)(candidate->gx - center_gx);
        float dy = (float)(candidate->gy - center_gy);
        float dz = (float)(candidate->gz - center_gz);
        if ((dx*dx + dy*dy + dz*dz) > radius_sq) {
            atomic_store_explicit(&activationClaims[voxel_idx], 0, memory_order_release);
            return false;
        }
    }

    atomic_fetch_add_explicit(&activationClaimRevision,1,memory_order_release);
    candidate->pendingActivation = true;
    if (!unit_voxel_buffer_push(buffer,
                                candidate->gx, candidate->gy, candidate->gz,
                                candidate->color, candidate->type,
                                candidate->fixed, voxel_idx,
                                candidate->debugClusterTag, activator))
    {
        candidate->pendingActivation = false;
        atomic_store_explicit(&activationClaims[voxel_idx], 0, memory_order_release);
        return false;
    }

    if (queue && tail && *tail < VOXEL_ACTIVATION_UNIT_BUDGET) {
        queue[(*tail)++] = voxel_idx;
    }
    return true;
}

static int collect_static_activation_cluster(int seed_idx,
                                             int activator,
                                             int center_gx, int center_gy, int center_gz,
                                             float seed_radius_sq,
                                             UnitVoxelBuffer *buffer)
{
    if (!buffer || buffer->count >= VOXEL_ACTIVATION_UNIT_BUDGET) {
        return 0;
    }

    int queue[VOXEL_ACTIVATION_UNIT_BUDGET];
    int head = 0;
    int tail = 0;
    int added = 0;

    if (!activation_try_enqueue(seed_idx, activator, center_gx, center_gy, center_gz,
                                seed_radius_sq, buffer, queue, &tail))
    {
        return 0;
    }
    added++;

    static const int neighbor_dirs[6][3] = {
        { 1,  0,  0 }, { -1,  0,  0 },
        { 0,  1,  0 }, {  0, -1,  0 },
        { 0,  0,  1 }, {  0,  0, -1 }
    };

    while (head < tail && buffer->count < VOXEL_ACTIVATION_UNIT_BUDGET) {
        int current_idx = queue[head++];
        if (current_idx < 0 || current_idx >= voxel_count) {
            continue;
        }
        const Voxel *current = &voxels[current_idx];
        int base_gx = current->gx;
        int base_gy = current->gy;
        int base_gz = current->gz;

        for (int n = 0; n < 6 && buffer->count < VOXEL_ACTIVATION_UNIT_BUDGET; ++n) {
            int nx = base_gx + neighbor_dirs[n][0];
            int ny = base_gy + neighbor_dirs[n][1];
            int nz = base_gz + neighbor_dirs[n][2];
            int neighbor_idx = table_get_static_only(nx, ny, nz);
            if (neighbor_idx < 0) {
                continue;
            }
            if (neighbor_idx >= 0 && neighbor_idx < voxel_count && voxel_is_fluid(&voxels[neighbor_idx])) {
                continue;
            }
            if (activation_try_enqueue(neighbor_idx, activator, center_gx, center_gy, center_gz,
                                       seed_radius_sq, buffer, queue, &tail))
            {
                added++;
                if (buffer->count >= VOXEL_ACTIVATION_UNIT_BUDGET) {
                    break;
                }
            }
        }
    }

    return added;
}

static int expand_activation_cluster_unbounded(UnitVoxelBuffer *buffer, int startIndex,
                                               float dynamicBelief, int activator)
{
    if (!buffer) {
        return 0;
    }
    if (startIndex < 0) {
        startIndex = 0;
    }
    if (startIndex >= buffer->count) {
        return 0;
    }

    int queue[VOXEL_ACTIVATION_UNIT_BUDGET];
    int head = 0;
    int tail = 0;
    for (int i = startIndex; i < buffer->count && tail < VOXEL_ACTIVATION_UNIT_BUDGET; ++i) {
        int idx = buffer->voxels[i].voxelIndex;
        if (idx >= 0 && idx < voxel_count) {
            queue[tail++] = idx;
        }
    }

    static const int neighbor_dirs[6][3] = {
        { 1,  0,  0 }, { -1,  0,  0 },
        { 0,  1,  0 }, {  0, -1,  0 },
        { 0,  0,  1 }, {  0,  0, -1 }
    };

    int added = 0;
    while (head < tail && buffer->count < VOXEL_ACTIVATION_UNIT_BUDGET) {
        int current_idx = queue[head++];
        if (current_idx < 0 || current_idx >= voxel_count) {
            continue;
        }
        const Voxel *current = &voxels[current_idx];
        int base_gx = current->gx;
        int base_gy = current->gy;
        int base_gz = current->gz;

        for (int n = 0; n < 6 && buffer->count < VOXEL_ACTIVATION_UNIT_BUDGET; ++n) {
            int nx = base_gx + neighbor_dirs[n][0];
            int ny = base_gy + neighbor_dirs[n][1];
            int nz = base_gz + neighbor_dirs[n][2];
            int neighbor_idx = table_get_static_only(nx, ny, nz);
            if (neighbor_idx < 0) {
                continue;
            }
            if (neighbor_idx >= 0 && neighbor_idx < voxel_count) {
                Voxel *neighbor = &voxels[neighbor_idx];
                if (voxel_is_fluid(neighbor)) {
                    continue;
                }
                if (!dynamic_belief_overcomes_static(dynamicBelief, neighbor->freezeBelief)) {
                    continue;
                }
            }
            if (activation_try_enqueue(neighbor_idx, activator, 0, 0, 0,
                                       -1.0f, buffer, queue, &tail))
            {
                ++added;
                if (buffer->count >= VOXEL_ACTIVATION_UNIT_BUDGET) {
                    break;
                }
            }
        }
    }

    return added;
}

static float compute_cluster_freeze_belief(const UnitVoxelBuffer *buffer, int startIndex)
{
    if (!buffer) {
        return 0.0f;
    }
    if (startIndex < 0) {
        startIndex = 0;
    }
    if (startIndex >= buffer->count) {
        return 0.0f;
    }
    float accum = 0.0f;
    float minBelief = 1.0f;
    int count = 0;
    for (int i = startIndex; i < buffer->count; ++i) {
        int idx = buffer->voxels[i].voxelIndex;
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        float belief = voxels[idx].freezeBelief;
        accum += belief;
        if (belief < minBelief) {
            minBelief = belief;
        }
        ++count;
    }
    if (count <= 0) {
        return 0.0f;
    }
    float average = accum / (float)count;
    return 0.5f * (average + minBelief);
}

static bool dynamic_belief_overcomes_static(float dynamicBelief, float frozenBelief)
{
    float weightedDynamic = dynamicBelief * ACTIVATION_DYNAMIC_WEIGHT;
    float weightedFrozen = frozenBelief * FREEZE_BELIEF_IMPORTANCE + ACTIVATION_HYSTERESIS;
    return weightedDynamic >= weightedFrozen;
}

static int compare_unit_voxel_seed(const void *a, const void *b) {
    const UnitVoxelSeed *ua = (const UnitVoxelSeed *)a;
    const UnitVoxelSeed *ub = (const UnitVoxelSeed *)b;
    if (ua->gz != ub->gz) return ua->gz - ub->gz;
    if (ua->gy != ub->gy) return ua->gy - ub->gy;
    return ua->gx - ub->gx;
}

static bool fluid_voxel_has_support(const Voxel *voxel) {
    if (!voxel) return false;
    float floor_top = 0.5f * VOXEL_SIZE;
    if (voxel->pos.y <= floor_top + 1.0f * VOXEL_SIZE) {
        return true;
    }
    int gx = (int)floorf(voxel->pos.x / VOXEL_SIZE);
    int gy = (int)floorf(voxel->pos.y / VOXEL_SIZE);
    int gz = (int)floorf(voxel->pos.z / VOXEL_SIZE);
    for (int dz = -1; dz <= 1; ++dz) {
        for (int dx = -1; dx <= 1; ++dx) {
            int below_idx = table_get_static_only(gx + dx, gy - 1, gz + dz);
            if (below_idx >= 0 && below_idx < voxel_count) {
                return true;
            }
        }
    }
    return false;
}

static int gather_adjacent_fluid_voxels(int voxel_idx, int *out, int max_out) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) return 0;
    const Voxel *v = &voxels[voxel_idx];
    int count = 0;
    float r = VOXEL_SIZE * 1.5f;
    float r_sq = r * r;
    for (int i = 0; i < voxel_count && count < max_out; ++i) {
        if (i == voxel_idx) continue;
        const Voxel *other = &voxels[i];
        if (!other->simulate || !voxel_is_fluid(other)) continue;
        Vector3 d = world_delta(v->pos, other->pos);
        if (v_dot(d, d) <= r_sq) {
            out[count++] = i;
        }
    }
    return count;
}

static void deactivate_fluid_cell(int voxel_idx) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) return;
    Voxel *voxel = &voxels[voxel_idx];
    if (!voxel->simulate || !voxel_is_fluid(voxel)) return;

    voxel->simulate = false;
    voxel->gx = (int)floorf(voxel->pos.x / VOXEL_SIZE);
    voxel->gy = (int)floorf(voxel->pos.y / VOXEL_SIZE);
    voxel->gz = (int)floorf(voxel->pos.z / VOXEL_SIZE);
    voxel->min_gx = voxel->max_gx = voxel->gx;
    voxel->min_gy = voxel->max_gy = voxel->gy;
    voxel->min_gz = voxel->max_gz = voxel->gz;

    voxel_table_register(voxel, voxel_idx);
    mark_chunk_dirty_for_grid(voxel->gx,voxel->gy,voxel->gz);

    for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
        if (voxel->particles[c]) {
            fluid_particle_deactivate(voxel->particles[c]);
        }
    }
    mark_static_hash_dirty();
}

static void activate_fluid_cell(int voxel_idx) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) return;
    Voxel *voxel = &voxels[voxel_idx];
    if (voxel->simulate || !voxel_is_fluid(voxel)) return;

    voxel_table_unregister(voxel);
    voxel->simulate = true;
    voxel->sleepFrames = 0;
    voxel->wake_timer = 30;
    voxel->activationCooldownFrames = 0;

    for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
        if (voxel->particles[c]) {
            fluid_particle_activate(voxel->particles[c]);
        }
    }
    mark_static_hash_dirty();
}

static void activate_fluid_cluster(int seed_idx) {
    if (seed_idx < 0 || seed_idx >= voxel_count) return;
    Voxel *seed = &voxels[seed_idx];
    if (seed->simulate || !voxel_is_fluid(seed)) return;

    static int wake_queue[MAX_VOXELS];
    int head = 0;
    int tail = 0;

    activate_fluid_cell(seed_idx);
    wake_queue[tail++] = seed_idx;

    while (head < tail) {
        int idx = wake_queue[head++];
        Voxel *voxel = &voxels[idx];

        for (int f = 0; f < 6; ++f) {
            int nx = voxel->gx + face_offsets[f][0];
            int ny = voxel->gy + face_offsets[f][1];
            int nz = voxel->gz + face_offsets[f][2];
            int nidx = table_get_static_only(nx, ny, nz);
            if (nidx >= 0 && nidx < voxel_count) {
                Voxel *neighbor = &voxels[nidx];
                if (voxel_is_fluid(neighbor) && !neighbor->simulate) {
                    activate_fluid_cell(nidx);
                    if (tail < MAX_VOXELS) {
                        wake_queue[tail++] = nidx;
                    }
                }
            }
        }
    }
}

static void wake_fluid_near_unit_buffer(const UnitVoxelBuffer *buffer) {
    if (!buffer || buffer->count <= 0) return;
    for (int i = 0; i < buffer->count; ++i) {
        int gx = buffer->voxels[i].gx;
        int gy = buffer->voxels[i].gy;
        int gz = buffer->voxels[i].gz;
        for (int dz = -2; dz <= 2; ++dz) {
            for (int dy = -2; dy <= 2; ++dy) {
                for (int dx = -2; dx <= 2; ++dx) {
                    int sidx = table_get_static_only(gx + dx, gy + dy, gz + dz);
                    if (sidx >= 0 && sidx < voxel_count && voxel_is_fluid(&voxels[sidx])) {
                        activate_fluid_cluster(sidx);
                    }
                }
            }
        }
    }
}

static UnitVoxelBuffer activate_thread_buffers[PBD_MAX_THREADS + 1];

typedef struct {
    float radius_sq;
    int radius;
} ActivateJob;

/* Per-worker, per-pass discovery. Rejected components never acquire activation claims. */
typedef struct {
    unsigned seen[MAX_VOXELS], rejected[MAX_VOXELS], search, region, claimRevision;
    float resistance[MAX_VOXELS];
    unsigned short componentSize[MAX_VOXELS];
    int ids[VOXEL_ACTIVATION_UNIT_BUDGET], x,y,z;
    float radius;
    bool centerValid;
    unsigned long long searches,hits,rejects,visited;
} ActivationCandidates;
static ActivationCandidates activationCandidates[PBD_MAX_THREADS+1];
#ifdef FIREFIGHT_TESTING
static bool activationCandidateCacheDisabled;
#endif
static void activation_candidates_reset(void) {
    for(int w=0;w<=PBD_MAX_THREADS;w++){
        ActivationCandidates *c=&activationCandidates[w];c->centerValid=false;
        c->searches=c->hits=c->rejects=c->visited=0;
    }
}
/* Returns true only for a complete rejected component. Incomplete searches use
 * the original collector, preserving its unit-budget and claim handling. */
static bool activation_candidate_rejected(ActivationCandidates *c,int seed,int x,int y,int z,float radius,float force,int budget) {
    unsigned revision=atomic_load_explicit(&activationClaimRevision,memory_order_acquire);
    if(!c->centerValid || c->claimRevision!=revision || c->x!=x || c->y!=y || c->z!=z || c->radius!=radius){
        c->claimRevision=revision;c->centerValid=true;c->x=x;c->y=y;c->z=z;c->radius=radius;
        if(++c->region==0){memset(c->rejected,0,sizeof(c->rejected));c->region=1;}
    }
    bool cached=true;
#ifdef FIREFIGHT_TESTING
    cached=!activationCandidateCacheDisabled;
#endif
    if(cached && c->rejected[seed]==c->region){
        if(c->componentSize[seed]>budget)return false;
        DEBRIS_COUNT(c->hits++);return !dynamic_belief_overcomes_static(force+1e-5f,c->resistance[seed]);
    }
    if(budget<=0)return false;
    DEBRIS_COUNT(c->searches++);
    if(++c->search==0){memset(c->seen,0,sizeof(c->seen));c->search=1;}
    int count=1,head=0;c->ids[0]=seed;c->seen[seed]=c->search;
    float sum=0,minimum=1;
    const int d[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    while(head<count){
        int v=c->ids[head++];Voxel *a=&voxels[v];
        /* Concurrent accepted work changes the available component. Do not cache it. */
        if(atomic_load_explicit(&activationClaims[v],memory_order_acquire))return false;
        sum+=a->freezeBelief;minimum=fminf(minimum,a->freezeBelief);DEBRIS_COUNT(c->visited++);
        for(int k=0;k<6;k++){
            int n=table_get_static_only(a->gx+d[k][0],a->gy+d[k][1],a->gz+d[k][2]);
            if(n<0 || n>=voxel_count || c->seen[n]==c->search || voxels[n].simulate || voxel_is_fluid(&voxels[n]))continue;
            float dx=voxels[n].gx-x,dy=voxels[n].gy-y,dz=voxels[n].gz-z;
            if(radius>=0 && dx*dx+dy*dy+dz*dz>radius)continue;
            if(count==budget)return false;
            c->seen[n]=c->search;c->ids[count++]=n;
        }
    }
    if(atomic_load_explicit(&activationClaimRevision,memory_order_acquire)!=revision)return false;
    float belief=.5f*(sum/count+minimum);
    if(dynamic_belief_overcomes_static(force+1e-5f,belief))return false;
    DEBRIS_COUNT(c->rejects++);
    /* Cache only this source's neighborhood. Accepted work invalidates it below. */
    for(int k=0;k<count;k++){int v=c->ids[k];c->rejected[v]=c->region;c->resistance[v]=belief;c->componentSize[v]=(unsigned short)count;}
    return true;
}

static void activate_static_worker(int start, int end, int worker_id, void *user) {
    ActivateJob *job = (ActivateJob *)user;
    int buf_idx = (worker_id < 0) ? 0 : (worker_id + 1);
    UnitVoxelBuffer *buffer = &activate_thread_buffers[buf_idx];
    float radius_sq = job->radius_sq;
    int radius = job->radius;
    ActivationCandidates *discovery=&activationCandidates[buf_idx];

    for (int i = start; i < end; ++i) {
        if (buffer->count >= VOXEL_ACTIVATION_UNIT_BUDGET) {
            break;
        }
        Voxel *dynamic = &voxels[i];
        if (!voxel_is_awake_dynamic(dynamic) || dynamic->type == 1 || dynamic->type == 2 ||
            voxel_is_fluid(dynamic)) {
            continue;
        }
        if (dynamic->isBullet) {
            continue;
        }
        if (get_goliath_owner_of_voxel(i) >= 0) {
            continue;
        }
        if (dynamic->activationCooldownFrames > 0) {
            continue;
        }
        int center_gx = (int)floorf(dynamic->pos.x / VOXEL_SIZE);
        int center_gy = (int)floorf(dynamic->pos.y / VOXEL_SIZE);
        int center_gz = (int)floorf(dynamic->pos.z / VOXEL_SIZE);

        int activator = dynamic->activator;
        if (activator < 0) {
            activator = dynamic->owner;
        }
        for (int gz = center_gz - radius;
             gz <= center_gz + radius && buffer->count < VOXEL_ACTIVATION_UNIT_BUDGET;
             ++gz)
        {
            for (int gy = center_gy - radius;
                 gy <= center_gy + radius && buffer->count < VOXEL_ACTIVATION_UNIT_BUDGET;
                 ++gy)
            {
                for (int gx = center_gx - radius;
                     gx <= center_gx + radius && buffer->count < VOXEL_ACTIVATION_UNIT_BUDGET;
                     ++gx)
                {
                    float dx = (float)(gx - center_gx);
                    float dy = (float)(gy - center_gy);
                    float dz = (float)(gz - center_gz);
                    if ((dx*dx + dy*dy + dz*dz) > radius_sq) {
                        continue;
                    }

                    int idx = table_get_static_only(gx, gy, gz);
                    if (idx < 0 || idx >= voxel_count) {
                        continue;
                    }
                    Voxel *candidate = &voxels[idx];
                    if (candidate->simulate || candidate->activationCooldownFrames > 0 || voxel_is_fluid(candidate)) {
                        continue;
                    }

                    if(activation_candidate_rejected(discovery,idx,center_gx,center_gy,center_gz,radius_sq,dynamic->activationBelief,VOXEL_ACTIVATION_UNIT_BUDGET-buffer->count))continue;
                    int previousCount = buffer->count;
                    int added = collect_static_activation_cluster(idx, activator,
                                                                  center_gx, center_gy, center_gz,
                                                                  radius_sq,
                                                                  buffer);
                    if (added <= 0) {
                        rollback_activation_buffer(buffer, previousCount);
                        continue;
                    }
                    float clusterBelief = compute_cluster_freeze_belief(buffer, previousCount);
                    if (!dynamic_belief_overcomes_static(dynamic->activationBelief, clusterBelief)) {
                        rollback_activation_buffer(buffer, previousCount);
                        continue;
                    }
                    discovery->centerValid=false;
                    expand_activation_cluster_unbounded(buffer, previousCount,
                                                        dynamic->activationBelief, activator);
                    if (buffer->count >= VOXEL_ACTIVATION_UNIT_BUDGET) {
                        break;
                    }
                }
            }
        }
    }
}

static float voxel_mass_units(const Voxel *voxel)
{
    const float unit_volume = VOXEL_SIZE * VOXEL_SIZE * VOXEL_SIZE;
    if (!voxel || voxel->rest_volume <= 0.0f || unit_volume <= 0.0f) return 1.0f;
    return fmaxf(1.0f, voxel->rest_volume / unit_volume);
}

static bool apply_tether_impact_to_dynamic_island(int target_index,
                                                   uint64_t source_identity,
                                                   Vector3 impulse)
{
    if (target_index < 0 || target_index >= voxel_count ||
        !voxels[target_index].simulate ||
        voxels[target_index].identity == source_identity) return false;

    int cluster_count = build_glue_cluster_indices(target_index, glueClusterIndices);
    if (cluster_count <= 0) return false;

    float island_mass = 0.0f;
    for (int i = 0; i < cluster_count; ++i) {
        int voxel_index = glueClusterIndices[i];
        if (voxel_index < 0 || voxel_index >= voxel_count) continue;
        Voxel *target = &voxels[voxel_index];
        if (!target->simulate || target->identity == source_identity) continue;
        island_mass += voxel_mass_units(target);
    }
    if (island_mass <= 1e-6f) return false;

    Vector3 delta_velocity = v_mul(impulse, 1.0f / island_mass);
    int impact_stamp = ++particle_sync_stamp;
    if (impact_stamp == 0) {
        particle_sync_stamp = 1;
        impact_stamp = 1;
    }
    bool applied = false;
    for (int i = 0; i < cluster_count; ++i) {
        int voxel_index = glueClusterIndices[i];
        if (voxel_index < 0 || voxel_index >= voxel_count) continue;
        Voxel *target = &voxels[voxel_index];
        if (!target->simulate || target->identity == source_identity) continue;

        target->vel = v_add(target->vel, delta_velocity);
        target->sleeping = false;
        target->sleepFrames = 0;
        target->wake_source = true;
        target->wake_timer = COARSENING_WAKE_FRAMES;
        target->activationBelief = fmaxf(target->activationBelief, 1.0f);
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxel_particle_at(target, corner); //pointer
            if (!particle || particle->inv_mass <= 0.0f ||
                particle->sync_stamp == impact_stamp) continue;
            particle->vel = v_add(particle->vel, delta_velocity);
            particle->sync_stamp = impact_stamp;
        }
        applied = true;
    }
    return applied;
}

static void queue_tether_impact(int gx, int gy, int gz,
                                uint64_t source_identity, Vector3 impulse)
{
    if (!v_isfinite(impulse) || v_length(impulse) <= 1e-6f) return;

    for (int i = 0; i < pendingTetherImpactCount; ++i) {
        PendingTetherImpact *pending = &pendingTetherImpacts[i];
        if (pending->gx == gx && pending->gy == gy && pending->gz == gz &&
            pending->source_identity == source_identity) {
            pending->impulse = v_add(pending->impulse, impulse);
            pending->frames_remaining = TETHER_THROW_IMPACT_LIFETIME_FRAMES;
            return;
        }
    }
    if (pendingTetherImpactCount >= TETHER_THROW_CCD_SNAPSHOT_CAPACITY) return;
    pendingTetherImpacts[pendingTetherImpactCount++] = (PendingTetherImpact){
        gx, gy, gz, source_identity, impulse, TETHER_THROW_IMPACT_LIFETIME_FRAMES
    };
}

static void apply_pending_tether_impacts(void)
{
    int retained = 0;
    for (int i = 0; i < pendingTetherImpactCount; ++i) {
        PendingTetherImpact pending = pendingTetherImpacts[i];
        int target_index = table_get(pending.gx, pending.gy, pending.gz);
        if (apply_tether_impact_to_dynamic_island(target_index,
                                                  pending.source_identity,
                                                  pending.impulse)) {
            continue;
        }
        --pending.frames_remaining;
        if (pending.frames_remaining > 0) {
            pendingTetherImpacts[retained++] = pending;
        }
    }
    pendingTetherImpactCount = retained;
}

static bool activate_static_voxels_near_dynamic(void)
{
    static UnitVoxelBuffer buffer;
    unit_voxel_buffer_clear(&buffer);
    refresh_static_voxel_beliefs();
    update_dynamic_activation_beliefs();
    float radius = (float)VOXEL_ACTIVATION_RADIUS;
    float radius_sq = radius * radius;

    activation_candidates_reset();
    bool sleepingFluid=false;
    for (int i = 0; i < voxel_count; ++i) {
        sleepingFluid |= !voxels[i].simulate && voxel_is_fluid(&voxels[i]);
        atomic_store_explicit(&activationClaims[i], 0, memory_order_relaxed);
    }

    for (int i = 0; i < PBD_MAX_THREADS + 1; ++i) {
        activate_thread_buffers[i].count = 0;
    }

    ActivateJob job = { .radius_sq = radius_sq, .radius = VOXEL_ACTIVATION_RADIUS };
    pbd_parallel_for(0, voxel_count, activate_static_worker, &job);

    if(sleepingFluid){
    // Wake sleeping fluid near dynamic solid voxels
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *dyn = &voxels[i];
        if (!dyn->simulate || voxel_is_fluid(dyn) || dyn->isBullet) continue;
        int cgx = (int)floorf(dyn->pos.x / VOXEL_SIZE);
        int cgy = (int)floorf(dyn->pos.y / VOXEL_SIZE);
        int cgz = (int)floorf(dyn->pos.z / VOXEL_SIZE);
        for (int dz = -2; dz <= 2; ++dz) {
            for (int dy = -2; dy <= 2; ++dy) {
                for (int dx = -2; dx <= 2; ++dx) {
                    int sidx = table_get_static_only(cgx + dx, cgy + dy, cgz + dz);
                    if (sidx >= 0 && sidx < voxel_count && voxel_is_fluid(&voxels[sidx])) {
                        activate_fluid_cluster(sidx);
                    }
                }
            }
        }
    }

    // Wake sleeping fluid near players
    for (int p = 0; p < activePlayers; ++p) {
        Player *pl = &players[p];
        if (pl->respawn_timer > 0.0f) continue;
        int min_gx = (int)floorf((pl->pos.x - PLAYER_RADIUS - VOXEL_SIZE) / VOXEL_SIZE);
        int max_gx = (int)floorf((pl->pos.x + PLAYER_RADIUS + VOXEL_SIZE) / VOXEL_SIZE);
        int min_gy = (int)floorf((pl->pos.y - BASE_EYE_HEIGHT - VOXEL_SIZE) / VOXEL_SIZE);
        int max_gy = (int)floorf((pl->pos.y + 0.5f * VOXEL_SIZE) / VOXEL_SIZE);
        int min_gz = (int)floorf((pl->pos.z - PLAYER_RADIUS - VOXEL_SIZE) / VOXEL_SIZE);
        int max_gz = (int)floorf((pl->pos.z + PLAYER_RADIUS + VOXEL_SIZE) / VOXEL_SIZE);
        for (int gz = min_gz; gz <= max_gz; ++gz) {
            for (int gy = min_gy; gy <= max_gy; ++gy) {
                for (int gx = min_gx; gx <= max_gx; ++gx) {
                    int sidx = table_get_static_only(gx, gy, gz);
                    if (sidx >= 0 && sidx < voxel_count && voxel_is_fluid(&voxels[sidx])) {
                        activate_fluid_cluster(sidx);
                    }
                }
            }
        }
    }

    } // No fluid queries are necessary in worlds without sleeping fluid.

    for (int i = 0; i < PBD_MAX_THREADS + 1; ++i) {
        UnitVoxelBuffer *tb = &activate_thread_buffers[i];
        for (int k = 0; k < tb->count; ++k) {
            if (buffer.count >= MAX_VOXELS) break;
            buffer.voxels[buffer.count++] = tb->voxels[k];
        }
    }

    if (buffer.count <= 0) {
        apply_pending_tether_impacts();
        return false;
    }

    qsort(buffer.voxels, (size_t)buffer.count, sizeof(UnitVoxelSeed), compare_unit_voxel_seed);

    remove_buffered_static_voxels(&buffer);
    int activation_base = voxel_count;
    int spawned = emit_unit_voxels_from_units(&buffer, false, true, -1);
    if (debugLogActivation) {
        TraceLog(LOG_INFO,
                 "[Activation] static->dynamic units=%d spawned=%d base=%d after=%d",
                 buffer.count, spawned, activation_base, voxel_count);
    }

    if (spawned > 0) {
        wake_fluid_near_unit_buffer(&buffer);
        rebuild_voxel_hash();
        refresh_activation_surfaces(&buffer);
        //rebuild_glue_constraints();
        glue_dynamic_voxel_to_static_neighbors();
        refresh_static_voxel_beliefs();
        apply_pending_tether_impacts();
        return true;
    }
    apply_pending_tether_impacts();
    return false;
}

static bool activate_all_static_voxels(int activator)
{
    bool activated = false;
    for (;;) {
        static UnitVoxelBuffer buffer;
        unit_voxel_buffer_clear(&buffer);

        for (int i = 0; i < voxel_count && buffer.count < VOXEL_ACTIVATION_UNIT_BUDGET; ++i) {
            Voxel *candidate = &voxels[i];
            if (candidate->simulate || candidate->pendingActivation) {
                continue;
            }
            candidate->pendingActivation = true;
            if (!unit_voxel_buffer_push(&buffer,
                                        candidate->gx, candidate->gy, candidate->gz,
                                        candidate->color, candidate->type,
                                        candidate->fixed, i,
                                        candidate->debugClusterTag, activator))
            {
                candidate->pendingActivation = false;
                break;
            }
        }

        if (buffer.count <= 0) {
            break;
        }

        remove_buffered_static_voxels(&buffer);
        emit_unit_voxels_from_units(&buffer, false, true, -1);
        activated = true;
    }

    if (activated) {
        rebuild_voxel_hash();
        rebuild_all_voxel_surfaces();
        //rebuild_glue_constraints();
        glue_dynamic_voxel_to_static_neighbors();
        refresh_static_voxel_beliefs();
    }
    return activated;
}

static bool activate_static_voxels_near_region(int minx, int maxx,
                                                int miny, int maxy,
                                                int minz, int maxz,
                                                int activator)
{
    if (minx > maxx || miny > maxy || minz > maxz) {
        return false;
    }

    static UnitVoxelBuffer buffer;
    unit_voxel_buffer_clear(&buffer);

    for (int i = 0; i < voxel_count; ++i) {
        atomic_store_explicit(&activationClaims[i], 0, memory_order_relaxed);
    }

    refresh_static_voxel_beliefs();

    int r_minx = minx - 1;
    int r_maxx = maxx + 1;
    int r_miny = miny - 1;
    int r_maxy = maxy + 1;
    int r_minz = minz - 1;
    int r_maxz = maxz + 1;

    for (int gz = r_minz; gz <= r_maxz && buffer.count < VOXEL_ACTIVATION_UNIT_BUDGET; ++gz) {
        for (int gy = r_miny; gy <= r_maxy && buffer.count < VOXEL_ACTIVATION_UNIT_BUDGET; ++gy) {
            for (int gx = r_minx; gx <= r_maxx && buffer.count < VOXEL_ACTIVATION_UNIT_BUDGET; ++gx) {
                // Wake sleeping dynamic voxels near the excavated cavity
                int dyn_idx = table_get(gx, gy, gz);
                if (dyn_idx >= 0 && dyn_idx < voxel_count &&
                    voxels[dyn_idx].simulate && voxels[dyn_idx].sleeping) {
                    wake_sleeping_cluster_in_place(dyn_idx);
                }

                if (gx >= minx && gx <= maxx &&
                    gy >= miny && gy <= maxy &&
                    gz >= minz && gz <= maxz) {
                    continue; // Skip interior cavity that was just removed
                }

                int idx = table_get_static_only(gx, gy, gz);
                if (idx < 0 || idx >= voxel_count) {
                    continue;
                }
                Voxel *candidate = &voxels[idx];
                if (candidate->simulate || candidate->pendingActivation || candidate->activationCooldownFrames > 0) {
                    continue;
                }
                if (voxel_is_fluid(candidate)) {
                    activate_fluid_cluster(idx);
                    continue;
                }

                int previousCount = buffer.count;
                int added = collect_static_activation_cluster(idx, activator,
                                                              candidate->gx, candidate->gy, candidate->gz,
                                                              (float)(VOXEL_ACTIVATION_RADIUS * VOXEL_ACTIVATION_RADIUS),
                                                              &buffer);
                if (added <= 0) {
                    rollback_activation_buffer(&buffer, previousCount);
                    continue;
                }
                float clusterBelief = compute_cluster_freeze_belief(&buffer, previousCount);
                if (dynamic_belief_overcomes_static(1.0f, clusterBelief)) {
                    expand_activation_cluster_unbounded(&buffer, previousCount, 1.0f, activator);
                } else {
                    rollback_activation_buffer(&buffer, previousCount);
                    activation_try_enqueue(idx, activator, candidate->gx, candidate->gy, candidate->gz,
                                           -1.0f, &buffer, NULL, NULL);
                }
            }
        }
    }

    if (buffer.count <= 0) {
        return false;
    }

    qsort(buffer.voxels, (size_t)buffer.count, sizeof(UnitVoxelSeed), compare_unit_voxel_seed);

    remove_buffered_static_voxels(&buffer);
    int activation_base = voxel_count;
    int spawned = emit_unit_voxels_from_units(&buffer, false, true, -1);
    if (debugLogActivation) {
        TraceLog(LOG_INFO,
                 "[Activation] static->dynamic (mine/delete) units=%d spawned=%d base=%d after=%d",
                 buffer.count, spawned, activation_base, voxel_count);
    }

    if (spawned > 0) {
        for (int i = activation_base; i < voxel_count; ++i) {
            if (voxels[i].simulate) {
                voxels[i].activationBelief = 1.0f;
                voxels[i].activator = activator;
                voxels[i].wake_timer = COARSENING_WAKE_FRAMES;
                voxels[i].wake_source = true;
                voxels[i].sleeping = false;
                voxels[i].sleepFrames = 0;
            }
        }
        wake_fluid_near_unit_buffer(&buffer);
        init_static_hash();
        rebuild_voxel_hash();
        refresh_activation_surfaces(&buffer);
        rebuild_glue_constraints();
        glue_dynamic_voxel_to_static_neighbors();
        refresh_static_voxel_beliefs();
        return true;
    }

    return false;
}

static bool restore_dynamic_voxel_to_static(int idx)
{
    if (idx < 0 || idx >= voxel_count) {
        return false;
    }
    Voxel *voxel = &voxels[idx];
    voxel_table_unregister(voxel);
    bool spawned = spawn_static_covering_voxel(voxel);
    if (spawned) {
        voxel_table_register(voxel, idx);
        remove_voxel_index(idx);
        return true;
    }
    voxel_table_register(voxel, idx);
    if (voxel->pos.y < 0.5f * VOXEL_SIZE) {
        float dy = (0.5f * VOXEL_SIZE) - voxel->pos.y;
        voxel->pos.y = 0.5f * VOXEL_SIZE;
        voxel->vel.y = 0.0f;
        for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
            if (voxel->particles[c]) {
                voxel->particles[c]->pos.y += dy;
                voxel->particles[c]->prev_pos.y = voxel->particles[c]->pos.y;
                voxel->particles[c]->predicted_pos.y = voxel->particles[c]->pos.y;
                voxel->particles[c]->vel.y = 0.0f;
            }
        }
    }
    return false;
}

static bool restore_dynamic_snapshot(const Voxel *snapshot)
{
    if (!snapshot) {
        return false;
    }
    if (voxel_count >= MAX_VOXELS) {
        if (debugLogRestoreFailures) {
            TraceLog(LOG_WARNING,
                     "[RestoreFail] dynamic restore capacity exceeded pos=(%.2f,%.2f,%.2f)",
                     snapshot->pos.x, snapshot->pos.y, snapshot->pos.z);
        }
        return false;
    }
    voxels[voxel_count] = *snapshot;
    if (voxels[voxel_count].simulate) {
        voxels[voxel_count].lifeFrames = 0;
    }
    table_cache_invalidate();
    voxel_table_register(&voxels[voxel_count], voxel_count);
    dynamic_voxels_dirty = true;
    ++voxel_count;
    return true;
}

static bool cell_contains_static_voxel(int x, int y, int z)
{
    int idx = table_get_static_only(x, y, z);
    if (idx < 0 || idx >= voxel_count) {
        return false;
    }
    return !voxels[idx].simulate;
}

static bool recycle_queue_push(const Voxel *voxel) {
    if (!voxel || voxel->towerTag || voxel->persistentConstruction || recycleQueueCount >= MAX_VOXELS) {
        return false;
    }
    Voxel snapshot = *voxel;
    snapshot.lifeFrames = recycleFrameCounter;
    recycleQueue[recycleQueueTail] = snapshot;
    recycleQueueTail = (recycleQueueTail + 1) % MAX_VOXELS;
    ++recycleQueueCount;
    return true;
}

static void recycle_queue_remove_region(int minx, int maxx,
                                        int miny, int maxy,
                                        int minz, int maxz) {
    if (recycleQueueCount <= 0) {
        return;
    }
    int keep = 0;
    int count = recycleQueueCount;
    for (int i = 0; i < count; ++i) {
        int idx = (recycleQueueHead + i) % MAX_VOXELS;
        Voxel *snap = &recycleQueue[idx];
        int vminx = snap->rest_min_gx;
        int vmaxx = snap->rest_max_gx;
        int vminy = snap->rest_min_gy;
        int vmaxy = snap->rest_max_gy;
        int vminz = snap->rest_min_gz;
        int vmaxz = snap->rest_max_gz;
        bool overlaps = ranges_overlap(minx, maxx, vminx, vmaxx) &&
                        ranges_overlap(miny, maxy, vminy, vmaxy) &&
                        ranges_overlap(minz, maxz, vminz, vmaxz);
        if (!overlaps) {
            recycleQueueScratch[keep++] = *snap;
        }
    }
    for (int i = 0; i < keep; ++i) {
        recycleQueue[i] = recycleQueueScratch[i];
    }
    recycleQueueHead = 0;
    recycleQueueTail = keep % MAX_VOXELS;
    recycleQueueCount = keep;
}

static int recycle_queue_prune_fully_restored_in_region(int minx, int maxx,
                                                        int miny, int maxy,
                                                        int minz, int maxz)
{
    if (recycleQueueCount <= 0) return 0;

    int keep = 0;
    int removed = 0;
    int count = recycleQueueCount;
    for (int i = 0; i < count; ++i) {
        int queue_idx = (recycleQueueHead + i) % MAX_VOXELS;
        const Voxel *snapshot = &recycleQueue[queue_idx];
        int sminx = snapshot->rest_min_gx;
        int smaxx = snapshot->rest_max_gx;
        int sminy = snapshot->rest_min_gy;
        int smaxy = snapshot->rest_max_gy;
        int sminz = snapshot->rest_min_gz;
        int smaxz = snapshot->rest_max_gz;
        if (snapshot->orig_min_gx <= snapshot->orig_max_gx &&
            snapshot->orig_min_gy <= snapshot->orig_max_gy &&
            snapshot->orig_min_gz <= snapshot->orig_max_gz) {
            sminx = snapshot->orig_min_gx;
            smaxx = snapshot->orig_max_gx;
            sminy = snapshot->orig_min_gy;
            smaxy = snapshot->orig_max_gy;
            sminz = snapshot->orig_min_gz;
            smaxz = snapshot->orig_max_gz;
        }

        bool overlaps_restored = ranges_overlap(minx, maxx, sminx, smaxx) &&
                                 ranges_overlap(miny, maxy, sminy, smaxy) &&
                                 ranges_overlap(minz, maxz, sminz, smaxz);
        bool fully_restored = overlaps_restored;
        for (int gz = sminz; fully_restored && gz <= smaxz; ++gz) {
            for (int gy = sminy; fully_restored && gy <= smaxy; ++gy) {
                for (int gx = sminx; gx <= smaxx; ++gx) {
                    int static_idx = table_get_static_only(gx, gy, gz);
                    if (static_idx < 0 || static_idx >= voxel_count) {
                        fully_restored = false;
                        break;
                    }
                    const Voxel *restored = &voxels[static_idx];
                    if (restored->type != snapshot->type ||
                        restored->color.r != snapshot->color.r ||
                        restored->color.g != snapshot->color.g ||
                        restored->color.b != snapshot->color.b ||
                        restored->color.a != snapshot->color.a) {
                        fully_restored = false;
                        break;
                    }
                }
            }
        }

        if (fully_restored) {
            ++removed;
        } else {
            recycleQueueScratch[keep++] = *snapshot;
        }
    }

    for (int i = 0; i < keep; ++i) recycleQueue[i] = recycleQueueScratch[i];
    recycleQueueHead = 0;
    recycleQueueTail = keep % MAX_VOXELS;
    recycleQueueCount = keep;
    return removed;
}

static bool voxel_is_at_rest_location(const Voxel *voxel) {
    if (!voxel) {
        return true;
    }
    int minx, maxx, miny, maxy, minz, maxz;
    voxel_grid_bounds(voxel, &minx, &maxx, &miny, &maxy, &minz, &maxz);
    if (voxel->orig_min_gx <= voxel->orig_max_gx &&
        voxel->orig_min_gy <= voxel->orig_max_gy &&
        voxel->orig_min_gz <= voxel->orig_max_gz) {
        return (minx == voxel->orig_min_gx && maxx == voxel->orig_max_gx &&
                miny == voxel->orig_min_gy && maxy == voxel->orig_max_gy &&
                minz == voxel->orig_min_gz && maxz == voxel->orig_max_gz);
    }
    return (minx == voxel->rest_min_gx && maxx == voxel->rest_max_gx &&
            miny == voxel->rest_min_gy && maxy == voxel->rest_max_gy &&
            minz == voxel->rest_min_gz && maxz == voxel->rest_max_gz);
}

static bool voxel_outside_world_bounds(const Voxel *voxel) {
    if (!voxel) {
        return false;
    }
    VoxelWorldBounds bounds;
    voxel_world_bounds(voxel, &bounds);
    if (!worldPeriodic && (bounds.maxx < -FLOOR_SIZE || bounds.minx > FLOOR_SIZE)) {
        return true;
    }
    if (!worldPeriodic && (bounds.maxz < -FLOOR_SIZE || bounds.minz > FLOOR_SIZE)) {
        return true;
    }
    if (bounds.maxy < -VOXEL_SIZE || bounds.miny > (FLOOR_SIZE * 2.0f)) {
        return true;
    }
    return false;
}

// Sleeping voxels retain their deformed particle positions, so recycling them
// one at a time would tear a connected island apart and could leave shared
// particles behind. Select complete physical islands. Normally every member
// must be sleeping and aged; a queued-original deadline instead removes the
// complete island before its static source rebuilds, unless a tether holds it.
/* Recycling must preserve the entire physical component of a live tether. */
static bool recycle_voxel_held(int v) {
    int tags[2]={tetherTag[v],tetherHoldClusterTag[v]};
    for(int k=0;k<2;k++)if(tags[k]>0 && tags[k]<=MAX_COMBATANTS && players[tags[k]-1].tetherHolding)return true;
    for(int p=0;p<activePlayers;p++)if(players[p].tetherHolding && players[p].tetherVoxelIdentity==voxels[v].identity)return true;
    return false;
}
static unsigned char recycleHeldIsland[MAX_VOXELS];
static void recycle_mark_held_islands(void) {
    memset(recycleHeldIsland,0,(size_t)voxel_count);
    for(int v=0;v<voxel_count;v++)if(recycleLifetimeParent[v]>=0 && recycle_voxel_held(v))
        recycleHeldIsland[recycle_lifetime_find_root(v)]=1;
    for(int v=0;v<voxel_count;v++)if(recycleLifetimeParent[v]>=0 && recycleHeldIsland[recycle_lifetime_find_root(v)])voxels[v].lifeFrames=0;
}
static bool recycle_sleeping_voxel_islands(void)
{
    if (voxel_count <= 0) return false;
    size_t voxel_count_size = (size_t)voxel_count;
    memset(recycleSleepReady, 0, voxel_count_size);
    memset(recycleLifetimeExpired, 1, voxel_count_size);
    memset(recycleLifetimeOutside, 0, voxel_count_size);
    memset(recycleRestorationDue, 0, voxel_count_size);
    memset(recycleComponentAllSleeping, 1, voxel_count_size);
    memset(recycleComponentRestoreCount, 0, voxel_count_size * sizeof(int));

    for (int i = 0; i < voxel_count; ++i) {
        if (recycleLifetimeParent[i] < 0) continue;
        int root = recycle_lifetime_find_root(i);
        if (!voxels[i].sleeping) {
            recycleComponentAllSleeping[root] = 0;
        }
        if (voxels[i].persistentConstruction || voxels[i].lifeFrames <= RECYCLE_DYNAMIC_MAX_FRAMES) {
            recycleLifetimeExpired[root] = 0;
        }
        if (voxel_outside_world_bounds(&voxels[i])) {
            recycleLifetimeOutside[root] = 1;
        }
        if (voxels[i].restorationQueued &&
            voxels[i].restorationDeadlineFrame > 0 &&
            recycleFrameCounter >= voxels[i].restorationDeadlineFrame) {
            recycleRestorationDue[root] = 1;
        }
        if (voxels[i].owner == -1 && !voxels[i].restorationQueued) {
            ++recycleComponentRestoreCount[root];
        }
    }

    int reserved_restore_slots = 0;
    int ready_islands = 0;
    int ready_voxels = 0;
    for (int root = 0; root < voxel_count; ++root) {
        if (recycleLifetimeParent[root] != root || recycleHeldIsland[root]) continue;
        bool deadline_due = recycleRestorationDue[root] != 0;
        bool normal_ready = recycleComponentAllSleeping[root] &&
                            (recycleLifetimeExpired[root] || recycleLifetimeOutside[root]);
        if (!deadline_due && !normal_ready) continue;
        // At the hard deadline, disappearance takes priority over preserving
        // newly attached, unqueued debris. The queued originals already own
        // restoration for the structure that is about to rebuild.
        int restore_count = deadline_due ? 0 : recycleComponentRestoreCount[root];
        int component_count = 0;
        for (int idx = recycleLifetimeHead[root]; idx >= 0;
             idx = recycleLifetimeNext[idx]) ++component_count;

        // Do not partially recycle a normal island when the delayed restoration
        // queue cannot hold every original-world voxel in it.
        if (recycleQueueCount + reserved_restore_slots + restore_count > MAX_VOXELS) {
            if (debugLogVoxelRecycle) {
                TraceLog(LOG_WARNING,
                         "[Recycle] sleeping-island deferred count=%d restore=%d queue=%d",
                         component_count, restore_count, recycleQueueCount);
            }
            continue;
        }

        for (int idx = recycleLifetimeHead[root]; idx >= 0;
             idx = recycleLifetimeNext[idx]) {
            recycleSleepReady[idx] = !voxels[idx].persistentConstruction;
        }
        reserved_restore_slots += restore_count;
        ready_voxels += component_count;
        ++ready_islands;
    }

    if (ready_voxels <= 0) {
        return false;
    }

    // Queue snapshots while every voxel index still refers to the selected
    // island.  The capacity check above makes these pushes deterministic.
    for (int i = 0; i < voxel_count; ++i) {
        int root = recycleLifetimeParent[i] >= 0 ? recycle_lifetime_find_root(i) : -1;
        bool deadline_due = root >= 0 && recycleRestorationDue[root];
        if (recycleSleepReady[i] && !deadline_due && voxels[i].owner == -1 &&
            !voxels[i].restorationQueued) {
            if (!recycle_queue_push(&voxels[i])) {
                TraceLog(LOG_ERROR,
                         "[Recycle] sleeping-island queue reservation failed unexpectedly");
                return false;
            }
        }
    }

    // Descending removal keeps all not-yet-removed selected indices stable.
    for (int i = voxel_count - 1; i >= 0; --i) {
        if (recycleSleepReady[i]) {
            remove_voxel_index(i);
        }
    }

    if (debugLogVoxelRecycle) {
        TraceLog(LOG_INFO,
                 "[Recycle] sleeping-islands=%d voxels=%d restore=%d queue=%d",
                 ready_islands, ready_voxels, reserved_restore_slots, recycleQueueCount);
    }
    return true;
}

static int recycle_lifetime_find_root(int voxel_idx)
{
    int root = voxel_idx;
    while (root >= 0 && root < voxel_count &&
           recycleLifetimeParent[root] != root) {
        root = recycleLifetimeParent[root];
    }
    while (voxel_idx >= 0 && voxel_idx < voxel_count &&
           recycleLifetimeParent[voxel_idx] != voxel_idx) {
        int next = recycleLifetimeParent[voxel_idx];
        recycleLifetimeParent[voxel_idx] = root;
        voxel_idx = next;
    }
    return root;
}

static void recycle_lifetime_union(int a, int b)
{
    int root_a = recycle_lifetime_find_root(a);
    int root_b = recycle_lifetime_find_root(b);
    if (root_a < 0 || root_b < 0 || root_a == root_b) return;
    if (root_a < root_b) recycleLifetimeParent[root_b] = root_a;
    else recycleLifetimeParent[root_a] = root_b;
}

// Build the physical topology once for this lifecycle update. Both lifetime
// sleeping and recycling aggregate their own state over these same islands.
static bool build_recycle_physical_island_graph(void)
{
    if (voxel_count <= 0) return false;

    size_t voxel_count_size = (size_t)voxel_count;
    memset(recycleLifetimeHead, 0xff, voxel_count_size * sizeof(int));
    memset(recycleLifetimeNext, 0xff, voxel_count_size * sizeof(int));

    bool has_islands = false;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        bool is_attached_armor = (get_goliath_owner_of_voxel(i) >= 0);
        bool eligible = voxel->simulate && voxel->type == 0 && !voxel->isBullet && !is_attached_armor;
        recycleLifetimeParent[i] = eligible ? i : -1;
        has_islands = has_islands || eligible;
    }
    if (!has_islands) return false;

    size_t particle_count = particle_pool_count > 0 ? (size_t)particle_pool_count : 0;
    if (particle_count > MAX_PARTICLES) particle_count = MAX_PARTICLES;
    memset(recycleLifetimeParticleVoxel, 0xff, particle_count * sizeof(int));

    // Shared corner particles remain authoritative after an island rotates away
    // from its original grid coordinates.
    for (int i = 0; i < voxel_count; ++i) {
        if (recycleLifetimeParent[i] < 0) continue;
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxels[i].particles[corner]; //pointer
            ptrdiff_t pool_id = particle ? particle - particles_pool : -1;
            if (pool_id < 0 || (size_t)pool_id >= particle_count) continue;
            int previous = recycleLifetimeParticleVoxel[pool_id];
            if (previous >= 0) recycle_lifetime_union(i, previous);
            else recycleLifetimeParticleVoxel[pool_id] = i;
        }
    }

    for (int i = 0; i < voxel_count; ++i) {
        if (recycleLifetimeParent[i] < 0) continue;
        int root = recycle_lifetime_find_root(i);
        recycleLifetimeNext[i] = recycleLifetimeHead[root];
        recycleLifetimeHead[root] = i;
    }
    return true;
}

static bool freeze_lifetime_expired_islands(void)
{
    if (voxel_count <= 0) return false;
    size_t voxel_bytes = (size_t)voxel_count;
    // A connected active island has a maximum awake lifetime. Newly activated
    // neighbors must not perpetually postpone an older island by resetting the
    // whole component's age requirement.
    memset(recycleLifetimeExpired, 0, voxel_bytes);
    memset(recycleComponentAllAwake, 1, voxel_bytes);

    for (int i = 0; i < voxel_count; ++i) {
        if (recycleLifetimeParent[i] < 0) continue;
        int root = recycle_lifetime_find_root(i);
        if (!voxel_is_awake_dynamic(&voxels[i])) {
            recycleComponentAllAwake[root] = 0;
        } else if (voxels[i].lifeFrames > RECYCLE_DYNAMIC_MAX_FRAMES) {
            recycleLifetimeExpired[root] = 1;
        }
    }

    bool changed = false;
    bool restored_static = false;
    for (int root = 0; root < voxel_count; ++root) {
        if (recycleLifetimeParent[root] != root ||
            recycleHeldIsland[root] || !recycleComponentAllAwake[root] || !recycleLifetimeExpired[root]) {
            continue;
        }
        int count = 0;
        for (int idx = recycleLifetimeHead[root]; idx >= 0;
             idx = recycleLifetimeNext[idx]) {
            if (count < MAX_VOXELS) glueClusterIndices[count++] = idx;
        }
        if (count <= 0) continue;

        bool near_original = cluster_is_near_original_grid_pose(glueClusterIndices, count);
        bool converted = near_original
            ? restore_glue_cluster_to_static(glueClusterIndices, count)
            : freeze_dynamic_cluster_in_place(glueClusterIndices, count);
        // Even a failed restore can compact indices while rolling back snapshots.
        if (!converted && !near_original) continue;

        changed = true;
        restored_static = near_original;
        if (debugLogVoxelRecycle) {
            TraceLog(LOG_INFO,
                     "[Recycle] lifetime->%s island_start=%d count=%d",
                     near_original ? "static" : "sleep", root, count);
        }
        // Static restoration compacts the voxel array, invalidating the graph.
        // Finish processing the remaining islands on the next frame.
        if (restored_static) break;
    }
    if (restored_static) {
        rebuild_voxel_hash();
        rebuild_all_voxel_surfaces();
        rebuild_glue_constraints();
        refresh_static_voxel_beliefs();
        // Static publication compacts voxel indices, including held islands.
        build_recycle_physical_island_graph();
        recycle_mark_held_islands();
    }
    return changed;
}

static void recycle_dead_voxels(float dt) {
    ++recycleUpdateCounter;
    // Carry fractional ticks at high FPS; never clamp away time during overload.
    double elapsedTicks = recycleTickRemainder +
        (isfinite(dt) && dt > 0 ? (double)dt * RECYCLE_TICKS_PER_SECOND : 0);
    int lifetimeTicks = (int)floor(elapsedTicks);
    recycleTickRemainder = elapsedTicks - lifetimeTicks;
    recycleFrameCounter += lifetimeTicks;

    bool has_sleeping_voxels = false;
    bool has_due_restoration = false;

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (!voxel->simulate) {
            continue;
        }
        if (voxel_is_fluid(voxel)) {
            continue;
        }
        if (get_goliath_owner_of_voxel(i) >= 0) {
            voxel->lifeFrames = 0;
            continue;
        }
        if(recycle_voxel_held(i)){voxel->lifeFrames=0;continue;}
        if(voxel->owner==ENEMY_SCRAP_OWNER)voxel->lifeFrames=0;
        else voxel->lifeFrames += lifetimeTicks;
        if (voxel->restorationQueued && voxel->restorationDeadlineFrame > 0 &&
            recycleFrameCounter >= voxel->restorationDeadlineFrame) {
            has_due_restoration = true;
        }
        if (voxel->isBullet) {
            if (voxel->lifeFrames > BULLET_MAX_FRAMES || voxel_outside_world_bounds(voxel)) {
                remove_voxel_index(i);
                --i;
            }
            continue;
        }
        if (voxel->sleeping) {
            has_sleeping_voxels = true;
            continue;
        }
        // Out-of-world cleanup remains immediate. Lifetime expiry is handled
        // component-wise below through the same in-place sleep pipeline used by
        // calm structures, never through per-voxel grid conversion.
        if (voxel_outside_world_bounds(voxel))
        {
            if (debugLogVoxelRecycle) {
                TraceLog(LOG_INFO,
                         "[Recycle] dynamic->static voxel=%d owner=%d life=%d",
                         i, voxel->owner, voxel->lifeFrames);
            }
            if (voxel->owner != -1 || voxel->restorationQueued) {
                remove_voxel_index(i);
                --i;
                continue;
            }
            restore_dynamic_voxel_to_static(i);
            --i;
        }
    }

    bool has_physical_islands = build_recycle_physical_island_graph();
    if(has_physical_islands)recycle_mark_held_islands();
    if (has_physical_islands && freeze_lifetime_expired_islands()) {
        has_sleeping_voxels = true;
    }

    if (has_physical_islands && (has_sleeping_voxels || has_due_restoration)) {
        recycle_sleeping_voxel_islands();
    }

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (voxel->simulate) {
            continue;
        }
        // Sleeping fluid stays in-place as a wakeable static-hash entry.  The
        // solid recycle queue restores voxels to their authored rest location,
        // which would otherwise delete settled fluid particles over time.
        if (voxel_is_fluid(voxel)) {
            continue;
        }
        if(voxel->persistentConstruction)continue;
        if (voxel->owner >= 0) {
            voxel->lifeFrames += lifetimeTicks;
            if (voxel->lifeFrames > RECYCLE_OWNED_STATIC_MAX_FRAMES) {
                if (debugLogVoxelRecycle) {
                    TraceLog(LOG_INFO,
                             "[Recycle] remove-owned-static voxel=%d owner=%d life=%d",
                             i, voxel->owner, voxel->lifeFrames);
                }
                remove_voxel_index(i);
                --i;
            }
            continue;
        }
        if (!voxel_is_at_rest_location(voxel)) {
            if (recycle_queue_push(voxel)) {
                if (debugLogVoxelRecycle) {
                    TraceLog(LOG_INFO,
                             "[Recycle] enqueue-static voxel=%d rest=(%d..%d,%d..%d,%d..%d)",
                             i,
                             voxel->rest_min_gx, voxel->rest_max_gx,
                             voxel->rest_min_gy, voxel->rest_max_gy,
                             voxel->rest_min_gz, voxel->rest_max_gz);
                }
                remove_voxel_index(i);
                --i;
            }
        }
    }

    regeneration_step(dt);
}

#include "chunk_regeneration.inc"

static bool line_contains_static_along_x(int x, int miny, int maxy, int minz, int maxz)
{
    for (int y = miny; y <= maxy; ++y) {
        for (int z = minz; z <= maxz; ++z) {
            if (cell_contains_static_voxel(x, y, z)) {
                return true;
            }
        }
    }
    return false;
}

static bool line_contains_static_along_y(int y, int minx, int maxx, int minz, int maxz)
{
    for (int x = minx; x <= maxx; ++x) {
        for (int z = minz; z <= maxz; ++z) {
            if (cell_contains_static_voxel(x, y, z)) {
                return true;
            }
        }
    }
    return false;
}

static bool line_contains_static_along_z(int z, int minx, int maxx, int miny, int maxy)
{
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            if (cell_contains_static_voxel(x, y, z)) {
                return true;
            }
        }
    }
    return false;
}

static uint8_t compute_static_support_mask(const Voxel *voxel)
{
    if (!voxel) {
        return 0;
    }
    int minx, maxx, miny, maxy, minz, maxz;
    voxel_grid_bounds(voxel, &minx, &maxx, &miny, &maxy, &minz, &maxz);
    if (minx > maxx || miny > maxy || minz > maxz) {
        return 0;
    }

    uint8_t mask = 0;
    if (line_contains_static_along_x(maxx + 1, miny, maxy, minz, maxz)) mask |= (1u << 0);
    if (line_contains_static_along_x(minx - 1, miny, maxy, minz, maxz)) mask |= (1u << 1);
    if (line_contains_static_along_y(maxy + 1, minx, maxx, minz, maxz)) mask |= (1u << 2);
    if (line_contains_static_along_y(miny - 1, minx, maxx, minz, maxz)) mask |= (1u << 3);
    if (line_contains_static_along_z(maxz + 1, minx, maxx, miny, maxy)) mask |= (1u << 4);
    if (line_contains_static_along_z(minz - 1, minx, maxx, miny, maxy)) mask |= (1u << 5);

    return mask;
}

static bool append_static_neighbor_index(int neighbor_idx,
                                         const Voxel *self,
                                         int *out, int *count, int max_out)
{
    if (!out || !count || !self) {
        return false;
    }
    if (neighbor_idx < 0 || neighbor_idx >= voxel_count) {
        return false;
    }
    const Voxel *neighbor = &voxels[neighbor_idx];
    if (neighbor == self || neighbor->simulate) {
        return false;
    }
    if (list_contains_index(out, *count, neighbor_idx)) {
        return false;
    }
    if (*count >= max_out) {
        return false;
    }
    out[(*count)++] = neighbor_idx;
    return true;
}

static int gather_static_face_neighbors(const Voxel *voxel, int *out, int max_out)
{
    if (!voxel || !out || max_out <= 0 || voxel->simulate) {
        return 0;
    }
    int minx, maxx, miny, maxy, minz, maxz;
    voxel_grid_bounds(voxel, &minx, &maxx, &miny, &maxy, &minz, &maxz);
    if (minx > maxx || miny > maxy || minz > maxz) {
        return 0;
    }
    int count = 0;
    for (int y = miny; y <= maxy && count < max_out; ++y) {
        for (int z = minz; z <= maxz && count < max_out; ++z) {
            int idx = table_get_static_only(maxx + 1, y, z);
            append_static_neighbor_index(idx, voxel, out, &count, max_out);
        }
    }
    for (int y = miny; y <= maxy && count < max_out; ++y) {
        for (int z = minz; z <= maxz && count < max_out; ++z) {
            int idx = table_get_static_only(minx - 1, y, z);
            append_static_neighbor_index(idx, voxel, out, &count, max_out);
        }
    }
    for (int x = minx; x <= maxx && count < max_out; ++x) {
        for (int z = minz; z <= maxz && count < max_out; ++z) {
            int idx = table_get_static_only(x, maxy + 1, z);
            append_static_neighbor_index(idx, voxel, out, &count, max_out);
        }
    }
    for (int x = minx; x <= maxx && count < max_out; ++x) {
        for (int z = minz; z <= maxz && count < max_out; ++z) {
            int idx = table_get_static_only(x, miny - 1, z);
            append_static_neighbor_index(idx, voxel, out, &count, max_out);
        }
    }
    for (int x = minx; x <= maxx && count < max_out; ++x) {
        for (int y = miny; y <= maxy && count < max_out; ++y) {
            int idx = table_get_static_only(x, y, maxz + 1);
            append_static_neighbor_index(idx, voxel, out, &count, max_out);
        }
    }
    for (int x = minx; x <= maxx && count < max_out; ++x) {
        for (int y = miny; y <= maxy && count < max_out; ++y) {
            int idx = table_get_static_only(x, y, minz - 1);
            append_static_neighbor_index(idx, voxel, out, &count, max_out);
        }
    }
    return count;
}

static int bitcount_u8(uint8_t value)
{
    int c = 0;
    while (value) {
        c += (value & 1u);
        value >>= 1;
    }
    return c;
}

static void clear_static_belief_dirty(void)
{
    for (int i = 0; i < staticBeliefDirtyCount; ++i) {
        int idx = staticBeliefDirtyList[i];
        if (idx >= 0 && idx < MAX_VOXELS) {
            staticBeliefDirty[idx] = 0;
        }
    }
    staticBeliefDirtyCount = 0;
}

static void mark_static_belief_dirty_index(int idx)
{
    if (idx < 0 || idx >= voxel_count) {
        return;
    }
    Voxel *voxel = &voxels[idx];
    if (voxel->simulate) {
        return;
    }
    if (staticBeliefDirty[idx]) {
        return;
    }
    if (staticBeliefDirtyCount >= MAX_VOXELS) {
        staticBeliefsForceFullRefresh = true;
        return;
    }
    staticBeliefDirty[idx] = 1;
    staticBeliefDirtyList[staticBeliefDirtyCount++] = idx;
}

static void mark_static_beliefs_dirty_column_above(int gx, int gz, int gy)
{
#ifdef ACTIVATION_PROFILE
    ++activationProfile.columnScans;
    activationProfile.columnVisits += voxel_count;
#endif
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (voxel->simulate) {
            continue;
        }
        if (voxel->gx != gx || voxel->gz != gz) {
            continue;
        }
        if (voxel->gy >= gy) {
            mark_static_belief_dirty_index(i);
        }
    }
}

static void mark_static_beliefs_dirty_for_voxel(const Voxel *voxel)
{
    if (!voxel || voxel->simulate) {
        return;
    }
    if (staticBeliefBatchDepth > 0) {
        staticBeliefsForceFullRefresh = true;
        return;
    }
    int idx = (int)(voxel - voxels);
    mark_static_belief_dirty_index(idx);
    int neighbors[MAX_STATIC_COLLISION_NEIGHBORS];
    int neighborCount = gather_static_face_neighbors(voxel, neighbors, MAX_STATIC_COLLISION_NEIGHBORS);
    for (int n = 0; n < neighborCount; ++n) {
        mark_static_belief_dirty_index(neighbors[n]);
    }
    mark_static_beliefs_dirty_column_above(voxel->gx, voxel->gz, voxel->gy);
}


#include "support_cache.inc"

static void recompute_static_freeze_beliefs_path_length(void)
{
    int *queue = freezeQueue;
    int head = 0;
    int tail = 0;

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (voxel->simulate) {
            voxel->supportMask = 0;
            voxel->neighborSupport = 0;
            voxel->groundSupport = 0.0f;
            voxel->freezeBelief = 0.0f;
            freezeBeliefScratch[i] = 0.0f;
            freezeBoundaryFlags[i] = 0;
            freezeDistance[i] = INT_MAX;
            overhangDistance[i] = INT_MAX;
            continue;
        }

        uint8_t supportMask = compute_static_support_mask(voxel);
        voxel->supportMask = supportMask;
        voxel->neighborSupport = (uint8_t)bitcount_u8(supportMask);

        VoxelWorldBounds bounds;
        voxel_world_bounds(voxel, &bounds);
        bool touchesGround = (bounds.miny <= GRID_EPSILON);
        voxel->groundSupport = touchesGround ? 1.0f : 0.0f;

        freezeBoundaryFlags[i] = touchesGround ? 1u : 0u;
        if (touchesGround) {
            freezeDistance[i] = 0;
            if (tail < MAX_VOXELS) {
                queue[tail++] = i;
            }
        } else {
            freezeDistance[i] = INT_MAX;
        }
        overhangDistance[i] = INT_MAX;
    }

    while (head < tail) {
        int idx = queue[head++];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        const Voxel *voxel = &voxels[idx];
        if (voxel->simulate) {
            continue;
        }
        int neighbors[MAX_STATIC_COLLISION_NEIGHBORS];
        int neighborCount = gather_static_face_neighbors(voxel, neighbors, MAX_STATIC_COLLISION_NEIGHBORS);
        for (int n = 0; n < neighborCount; ++n) {
            int nidx = neighbors[n];
            if (nidx < 0 || nidx >= voxel_count) {
                continue;
            }
            if (voxels[nidx].simulate) {
                continue;
            }
            int nextDist = freezeDistance[idx] + 1;
            if (nextDist < freezeDistance[nidx]) {
                freezeDistance[nidx] = nextDist;
                if (tail < MAX_VOXELS) {
                    queue[tail++] = nidx;
                }
            }
        }
    }

    head = 0;
    tail = 0;
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].simulate) {
            continue;
        }
        bool touchesGround = (freezeBoundaryFlags[i] & 1u) != 0;
        bool hasBelow = (voxels[i].supportMask & (1u << 3)) != 0;
        if (touchesGround || hasBelow) {
            continue;
        }
        overhangDistance[i] = 0;
        if (tail < MAX_VOXELS) {
            queue[tail++] = i;
        }
    }

    while (head < tail) {
        int idx = queue[head++];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        const Voxel *voxel = &voxels[idx];
        if (voxel->simulate) {
            continue;
        }
        int neighbors[MAX_STATIC_COLLISION_NEIGHBORS];
        int neighborCount = gather_static_face_neighbors(voxel, neighbors, MAX_STATIC_COLLISION_NEIGHBORS);
        for (int n = 0; n < neighborCount; ++n) {
            int nidx = neighbors[n];
            if (nidx < 0 || nidx >= voxel_count) {
                continue;
            }
            if (voxels[nidx].simulate) {
                continue;
            }
            bool touchesGround = (freezeBoundaryFlags[nidx] & 1u) != 0;
            bool hasBelow = (voxels[nidx].supportMask & (1u << 3)) != 0;
            if (touchesGround || hasBelow) {
                continue;
            }
            int nextDist = overhangDistance[idx] + 1;
            if (nextDist < overhangDistance[nidx]) {
                overhangDistance[nidx] = nextDist;
                if (tail < MAX_VOXELS) {
                    queue[tail++] = nidx;
                }
            }
        }
    }

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (voxel->simulate) {
            continue;
        }
        if (freezeDistance[i] == INT_MAX) {
            voxel->freezeBelief = 0.0f;
        } else {
            voxel->freezeBelief = powf(FREEZE_PATH_DECAY, (float)freezeDistance[i]);
        }
        if (overhangDistance[i] != INT_MAX) {
            voxel->freezeBelief *= powf(FREEZE_OVERHANG_DECAY,
                                        (float)(overhangDistance[i] + 1));
        }
        freezeBeliefScratch[i] = voxel->freezeBelief;
    }
}

static void recompute_static_freeze_beliefs_cached(void)
{
    int *queue = freezeQueue;
    int head = 0;
    int tail = 0;

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (voxel->simulate) {
            voxel->supportMask = 0;
            voxel->neighborSupport = 0;
            voxel->groundSupport = 0.0f;
            voxel->freezeBelief = 0.0f;
            freezeBeliefScratch[i] = 0.0f;
            freezeBoundaryFlags[i] = 0;
            freezeDistance[i] = INT_MAX;
            overhangDistance[i] = INT_MAX;
            continue;
        }

        if (!supportNodes[supportByIndex[i]].affected) continue;
        ++supportVisitedNodes;
        uint8_t supportMask = supportNodes[supportByIndex[i]].mask;
        voxel->supportMask = supportMask;
        voxel->neighborSupport = (uint8_t)bitcount_u8(supportMask);

        VoxelWorldBounds bounds;
        voxel_world_bounds(voxel, &bounds);
        bool touchesGround = (bounds.miny <= GRID_EPSILON);
        voxel->groundSupport = touchesGround ? 1.0f : 0.0f;

        freezeBoundaryFlags[i] = touchesGround ? 1u : 0u;
        if (touchesGround) {
            freezeDistance[i] = 0;
            if (tail < MAX_VOXELS) {
                queue[tail++] = i;
            }
        } else {
            freezeDistance[i] = INT_MAX;
        }
        overhangDistance[i] = INT_MAX;
    }

    while (head < tail) {
        int idx = queue[head++];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        const Voxel *voxel = &voxels[idx];
        if (voxel->simulate) {
            continue;
        }
        int neighbors[MAX_STATIC_COLLISION_NEIGHBORS];
        int neighborCount = support_cached_neighbors(idx, neighbors);
        for (int n = 0; n < neighborCount; ++n) {
            int nidx = neighbors[n];
            if (nidx < 0 || nidx >= voxel_count) {
                continue;
            }
            if (voxels[nidx].simulate) {
                continue;
            }
            int nextDist = freezeDistance[idx] + 1;
            if (nextDist < freezeDistance[nidx]) {
                freezeDistance[nidx] = nextDist;
                if (tail < MAX_VOXELS) {
                    queue[tail++] = nidx;
                }
            }
        }
    }

    head = 0;
    tail = 0;
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].simulate || !supportNodes[supportByIndex[i]].affected) {
            continue;
        }
        bool touchesGround = (freezeBoundaryFlags[i] & 1u) != 0;
        bool hasBelow = (voxels[i].supportMask & (1u << 3)) != 0;
        if (touchesGround || hasBelow) {
            continue;
        }
        overhangDistance[i] = 0;
        if (tail < MAX_VOXELS) {
            queue[tail++] = i;
        }
    }

    while (head < tail) {
        int idx = queue[head++];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        const Voxel *voxel = &voxels[idx];
        if (voxel->simulate) {
            continue;
        }
        int neighbors[MAX_STATIC_COLLISION_NEIGHBORS];
        int neighborCount = support_cached_neighbors(idx, neighbors);
        for (int n = 0; n < neighborCount; ++n) {
            int nidx = neighbors[n];
            if (nidx < 0 || nidx >= voxel_count) {
                continue;
            }
            if (voxels[nidx].simulate) {
                continue;
            }
            bool touchesGround = (freezeBoundaryFlags[nidx] & 1u) != 0;
            bool hasBelow = (voxels[nidx].supportMask & (1u << 3)) != 0;
            if (touchesGround || hasBelow) {
                continue;
            }
            int nextDist = overhangDistance[idx] + 1;
            if (nextDist < overhangDistance[nidx]) {
                overhangDistance[nidx] = nextDist;
                if (tail < MAX_VOXELS) {
                    queue[tail++] = nidx;
                }
            }
        }
    }

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (voxel->simulate || !supportNodes[supportByIndex[i]].affected) {
            continue;
        }
        if (freezeDistance[i] == INT_MAX) {
            voxel->freezeBelief = 0.0f;
        } else {
            voxel->freezeBelief = powf(FREEZE_PATH_DECAY, (float)freezeDistance[i]);
        }
        if (overhangDistance[i] != INT_MAX) {
            voxel->freezeBelief *= powf(FREEZE_OVERHANG_DECAY,
                                        (float)(overhangDistance[i] + 1));
        }
        freezeBeliefScratch[i] = voxel->freezeBelief;
    }
}

static void full_refresh_static_voxel_beliefs(void)
{
    if (!getenv("FPS_SUPPORT_FULL_REBUILD") && support_cache_prepare())
        recompute_static_freeze_beliefs_cached();
    else recompute_static_freeze_beliefs_path_length();
}

static void refresh_static_voxel_beliefs(void)
{
#ifdef ACTIVATION_PROFILE
    double supportStart = GetTime();
#endif
    if (!staticBeliefsInitialized || staticBeliefsForceFullRefresh) {
        full_refresh_static_voxel_beliefs();
        staticBeliefsInitialized = true;
        staticBeliefsForceFullRefresh = false;
        clear_static_belief_dirty();
#ifdef ACTIVATION_PROFILE
        ++activationProfile.supportRefreshes;
        activationProfile.supportMs += (GetTime() - supportStart) * 1000.0;
#endif
        return;
    }

    if (staticBeliefDirtyCount <= 0) {
        return;
    }
    full_refresh_static_voxel_beliefs();
    staticBeliefsInitialized = true;
    staticBeliefsForceFullRefresh = false;
    clear_static_belief_dirty();
#ifdef ACTIVATION_PROFILE
    ++activationProfile.supportRefreshes;
    activationProfile.supportMs += (GetTime() - supportStart) * 1000.0;
#endif
}

static bool voxel_connected_to_static_world(const Voxel *voxel)
{
    if (!voxel) {
        return false;
    }

    // Use particle bounds so ground contact reflects actual PBD state.
    VoxelWorldBounds bounds;
    voxel_particle_world_bounds(voxel, &bounds);
    float contact_miny = bounds.miny;
    // Particle positions are sphere centers. Static floor collision leaves the
    // lowest centers one particle radius above y=0, so include that radius when
    // deciding whether the voxel has ground support.
    if (contact_miny <= STATIC_SUPPORT_GROUND_EPS + voxel_particle_radius(voxel)) {
        return true;
    }

    int minx, maxx, miny, maxy, minz, maxz;
    voxel_grid_bounds(voxel, &minx, &maxx, &miny, &maxy, &minz, &maxz);
    if (minx > maxx || miny > maxy || minz > maxz) {
        if (debugSupportLogBudget > 0) {
        TraceLog(LOG_TRACE,
                 "[Support] voxel bounds invalid pos=(%.2f,%.2f,%.2f) bounds=(%d..%d,%d..%d,%d..%d)",
                 voxel->pos.x, voxel->pos.y, voxel->pos.z,
                 minx, maxx, miny, maxy, minz, maxz);
            --debugSupportLogBudget;
        }
        return false;
    }

    bool adjacent_static = false;
    for (int x = minx; x <= maxx && !adjacent_static; ++x) {
        for (int y = miny; y <= maxy && !adjacent_static; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                bool on_boundary = (x == minx || x == maxx ||
                                    y == miny || y == maxy ||
                                    z == minz || z == maxz);
                if (!on_boundary) {
                    continue;
                }
                if ((x == minx && cell_contains_static_voxel(minx - 1, y, z)) ||
                    (x == maxx && cell_contains_static_voxel(maxx + 1, y, z)) ||
                    (y == miny && cell_contains_static_voxel(x, miny - 1, z)) ||
                    (y == maxy && cell_contains_static_voxel(x, maxy + 1, z)) ||
                    (z == minz && cell_contains_static_voxel(x, y, minz - 1)) ||
                    (z == maxz && cell_contains_static_voxel(x, y, maxz + 1))) {
                    adjacent_static = true;
                    break;
                }
            }
        }
    }
    if (!adjacent_static && debugSupportLogBudget > 0) {
        TraceLog(LOG_TRACE,
                 "[Support] no-static-connection pos=(%.2f,%.2f,%.2f) bounds=(%d..%d,%d..%d,%d..%d)",
                 voxel->pos.x, voxel->pos.y, voxel->pos.z,
                 minx, maxx, miny, maxy, minz, maxz);
        --debugSupportLogBudget;
    }
    return adjacent_static;
}

static bool glue_cluster_has_static_support(const int *cluster, int cluster_count)
{
    if (!cluster || cluster_count <= 0) {
        return false;
    }
    int invalid_indices = 0;
    int checked = 0;
    for (int i = 0; i < cluster_count; ++i) {
        int idx = cluster[i];
        if (idx < 0 || idx >= voxel_count) {
            ++invalid_indices;
            continue;
        }
        ++checked;
        if (voxel_connected_to_static_world(&voxels[idx])) {
            return true;
        }
    }
    TraceLog(LOG_TRACE,
             "[Deactivate] cluster_support=false count=%d checked=%d invalid=%d reason=no-static-connection",
             cluster_count, checked, invalid_indices);
    return false;
}

static bool cluster_is_near_original_grid_pose(const int *cluster, int cluster_count)
{
    if (!cluster || cluster_count <= 0) return false;

    memset(sleepClusterVisited, 0, sizeof(unsigned char) * (size_t)voxel_count);
    int64_t required_static_cells = 0;
    int cluster_min_orig_gy = INT_MAX;
    for (int i = 0; i < cluster_count; ++i) {
        int idx = cluster[i];
        if (idx < 0 || idx >= voxel_count || !voxel_is_awake_dynamic(&voxels[idx])) {
            return false;
        }
        sleepClusterVisited[idx] = 1;
        Voxel *v = &voxels[idx];
        if(v->golemOwned)return false; /* Preserve authored cuboids when they sleep. */
        if (v->orig_min_gx > v->orig_max_gx ||
            v->orig_min_gy > v->orig_max_gy ||
            v->orig_min_gz > v->orig_max_gz) {
            return false;
        }
        if (v->orig_min_gy < cluster_min_orig_gy) {
            cluster_min_orig_gy = v->orig_min_gy;
        }
    }

    for (int i = 0; i < cluster_count; ++i) {
        Voxel *voxel = &voxels[cluster[i]];

        int span_x = voxel->orig_max_gx - voxel->orig_min_gx + 1;
        int span_y = voxel->orig_max_gy - voxel->orig_min_gy + 1;
        int span_z = voxel->orig_max_gz - voxel->orig_min_gz + 1;
        if (span_x <= 0 || span_y <= 0 || span_z <= 0) return false;
        required_static_cells += (int64_t)span_x * (int64_t)span_y * (int64_t)span_z;

        // Contact resolution intentionally deforms the corners on the floor-facing
        // layer.  Requiring every corner to return to its exact pre-activation
        // coordinate therefore rejects an otherwise grid-aligned, calm island.
        // Shape strain and shear were already checked by the equilibrium gate;
        // here we only decide whether each voxel remained near its original cell.
        // For tall structures (e.g. pillars), slight sway and elastic compression
        // produce horizontal tilt and downward sag proportional to height above
        // the cluster's base, while the base layer itself must remain firmly
        // anchored near its original footprint.
        Vector3 original_center = {
            ((float)voxel->orig_min_gx + (float)voxel->orig_max_gx + 1.0f) *
                (VOXEL_SIZE * 0.5f),
            ((float)voxel->orig_min_gy + (float)voxel->orig_max_gy + 1.0f) *
                (VOXEL_SIZE * 0.5f),
            ((float)voxel->orig_min_gz + (float)voxel->orig_max_gz + 1.0f) *
                (VOXEL_SIZE * 0.5f)
        };
        if (!v_isfinite(voxel->pos)) return false;
        Vector3 center_delta = v_sub(voxel->pos, original_center);

        float height_above_base = (float)(voxel->orig_min_gy - cluster_min_orig_gy) * VOXEL_SIZE;
        if (height_above_base < 0.0f) height_above_base = 0.0f;

        float horiz_tol = VOXEL_SLEEP_SNAP_POSITION_TOLERANCE + height_above_base * 0.18f;
        float horiz_dist_sq = center_delta.x * center_delta.x + center_delta.z * center_delta.z;
        if (horiz_dist_sq > horiz_tol * horiz_tol) {
            if (debugLogVoxelDeactivation) {
                TraceLog(LOG_INFO,
                         "[Deactivate] near-origin=false voxel=%d horiz-error=%.4f tolerance=%.4f (h=%.2f)",
                         cluster[i], sqrtf(horiz_dist_sq), horiz_tol, height_above_base);
            }
            return false;
        }

        float vert_up_tol = VOXEL_SLEEP_SNAP_POSITION_TOLERANCE;
        float vert_down_tol = VOXEL_SIZE * 0.60f + height_above_base * 0.05f;
        if (center_delta.y > vert_up_tol || center_delta.y < -vert_down_tol) {
            if (debugLogVoxelDeactivation) {
                TraceLog(LOG_INFO,
                         "[Deactivate] near-origin=false voxel=%d vert-delta=%.4f range=[-%.4f, %.4f] (h=%.2f)",
                         cluster[i], center_delta.y, vert_down_tol, vert_up_tol, height_above_base);
            }
            return false;
        }

        // Snapping must never replace an already-static occupant or a dynamic
        // voxel belonging to another island.
        for (int gx = voxel->orig_min_gx; gx <= voxel->orig_max_gx; ++gx) {
            for (int gy = voxel->orig_min_gy; gy <= voxel->orig_max_gy; ++gy) {
                for (int gz = voxel->orig_min_gz; gz <= voxel->orig_max_gz; ++gz) {
                    if (table_get_static_only(gx, gy, gz) >= 0) {
                        if (debugLogVoxelDeactivation) {
                            TraceLog(LOG_INFO,
                                     "[Deactivate] near-origin=false occupied-static=(%d,%d,%d)",
                                     gx, gy, gz);
                        }
                        return false;
                    }
                    int occupant = table_get(gx, gy, gz);
                    if (occupant >= 0 &&
                        (occupant >= voxel_count || !sleepClusterVisited[occupant])) {
                        if (debugLogVoxelDeactivation) {
                            TraceLog(LOG_INFO,
                                     "[Deactivate] near-origin=false occupied-dynamic=(%d,%d,%d) voxel=%d",
                                     gx, gy, gz, occupant);
                        }
                        return false;
                    }
                }
            }
        }
    }

    return required_static_cells <=
           (int64_t)MAX_VOXELS - (int64_t)(voxel_count - cluster_count);
}

static bool freeze_dynamic_cluster_in_place(const int *cluster, int cluster_count)
{
    if (!cluster || cluster_count <= 0) {
        return false;
    }

    memset(sleepClusterVisited, 0, sizeof(unsigned char) * (size_t)voxel_count);
    int membership_stamp = ++particle_sync_stamp;
    if (membership_stamp == 0) {
        membership_stamp = 1;
        particle_sync_stamp = 1;
    }

    for (int i = 0; i < cluster_count; ++i) {
        int idx = cluster[i];
        if (idx < 0 || idx >= voxel_count || !voxel_is_awake_dynamic(&voxels[idx])) {
            return false;
        }
        sleepClusterVisited[idx] = 1;
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxels[idx].particles[corner]; //pointer
            if (particle) particle->sync_stamp = membership_stamp;
        }
    }

    // Never turn a particle shared with an awake voxel outside this island into
    // an anchor.  This should be rare, but protects partially rebuilt glue graphs.
    for (int i = 0; !completeSleepIsland && i < voxel_count; ++i) {
        if (sleepClusterVisited[i] || !voxel_is_awake_dynamic(&voxels[i])) continue;
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxels[i].particles[corner]; //pointer
            if (particle && particle->sync_stamp == membership_stamp) {
                return false;
            }
        }
    }

    int frozen_stamp = ++particle_sync_stamp;
    if (frozen_stamp == 0) {
        frozen_stamp = 1;
        particle_sync_stamp = 1;
    }
    for (int i = 0; i < cluster_count; ++i) {
        Voxel *voxel = &voxels[cluster[i]];
        voxel->sleeping = true;
        voxel->explosionUntil = 0;
        voxel->sleepFrames = VOXEL_DEACTIVATION_FRAMES;
        voxel->wake_source = false;
        voxel->wake_timer = 0;
        voxel->break_mask = 0;
        voxel->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
        voxel->lifeFrames = 0;
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxel->particles[corner]; //pointer
            if (!particle || particle->sync_stamp == frozen_stamp) continue;
            particle->sync_stamp = frozen_stamp;
            particle->prev_pos = particle->pos;
            particle->predicted_pos = particle->pos;
            particle->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
            particle->inv_mass = 0.0f;
        }
    }
    collisionTopologyDirty = true;
    return true;
}

#define WAKE_BUCKETS 8192
static int wakeHead[WAKE_BUCKETS],wakeNext[MAX_VOXELS];
static uint64_t wakeKey[MAX_VOXELS];
static unsigned char wakeIndexed[MAX_VOXELS];
static bool wakeIndexActive;
static int wake_coord(int g){return (int)floorf(world_grid(g)/4.f);}
static uint64_t wake_key(int x,int y,int z){return mortonKey(x,y,z);}
static void wake_index_add(int i){
    Voxel *a=&voxels[i];
    if(!wakeIndexActive || wakeIndexed[i] || !a->vgs_active || !voxel_is_awake_dynamic(a) ||
       !(a->isBullet || a->wasTethered || v_length(a->vel)>=VOXEL_DEACTIVATION_VELOCITY_THRESHOLD))return;
    uint64_t key=wake_key(wake_coord(a->gx),(int)floorf(a->gy/4.f),wake_coord(a->gz));
    int bucket=hashVoxelKey(key)&(WAKE_BUCKETS-1);
    wakeIndexed[i]=1;wakeKey[i]=key;wakeNext[i]=wakeHead[bucket];wakeHead[bucket]=i;
}
static bool wake_sleeping_cluster_in_place(int start_idx)
{
    if (start_idx < 0 || start_idx >= voxel_count ||
        !voxels[start_idx].simulate || !voxels[start_idx].sleeping) {
        return false;
    }

    int cluster_count = build_glue_cluster_indices(start_idx, glueClusterIndices);
    if (cluster_count <= 0) {
        glueClusterIndices[0] = start_idx;
        cluster_count = 1;
    }

    int wake_stamp = ++particle_sync_stamp;
    if (wake_stamp == 0) {
        wake_stamp = 1;
        particle_sync_stamp = 1;
    }
    bool woke = false;
    for (int i = 0; i < cluster_count; ++i) {
        int idx = glueClusterIndices[i];
        if (idx < 0 || idx >= voxel_count) continue;
        Voxel *voxel = &voxels[idx];
        if (!voxel->simulate || !voxel->sleeping) continue;
        voxel->sleeping = false;
        voxel->sleepFrames = 0;
        voxel->wake_timer = COARSENING_WAKE_FRAMES;
        voxel->wake_source = false;
        voxel->break_mask = 0;
        voxel->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
        wake_index_add(idx);
        voxel->lifeFrames = 0;
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxel->particles[corner]; //pointer
            if (!particle || particle->sync_stamp == wake_stamp) continue;
            particle->sync_stamp = wake_stamp;
            particle->prev_pos = particle->pos;
            particle->predicted_pos = particle->pos;
            particle->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
            particle->inv_mass = particle->base_inv_mass;
        }
        woke = true;
    }
    if (woke) collisionTopologyDirty = true;
    return woke;
}

static bool voxel_bounds_within_margin(const Voxel *a, const Voxel *b, float margin)
{
    VoxelWorldBounds aa, bb;
    voxel_particle_world_bounds(a, &aa);
    voxel_particle_world_bounds(b, &bb);
    Vector3 offset=v_sub(world_image(b->pos,a->pos),b->pos);
    bb.minx+=offset.x;bb.maxx+=offset.x;bb.minz+=offset.z;bb.maxz+=offset.z;
    return aa.maxx + margin >= bb.minx && bb.maxx + margin >= aa.minx &&
           aa.maxy + margin >= bb.miny && bb.maxy + margin >= aa.miny &&
           aa.maxz + margin >= bb.minz && bb.maxz + margin >= aa.minz;
}

static bool wake_sleeping_voxels_near_awake(void)
{
    bool changed = false;
    const float contact_margin = VOXEL_SIZE * 0.15f;
    memset(wakeHead,0xff,sizeof(wakeHead));
    memset(wakeIndexed,0,(size_t)voxel_count);
    wakeIndexActive=true;wakeQueries=wakeTransitions=0;
    for(int i=0;i<voxel_count;i++)wake_index_add(i);
    for(int i=0;i<voxel_count;i++){
        Voxel *sleeper=&voxels[i];if(!sleeper->simulate || !sleeper->sleeping)continue;
        int coords[3][5],counts[3]={0};
        int center[3]={sleeper->gx,sleeper->gy,sleeper->gz};
        for(int axis=0;axis<3;axis++)for(int d=-2;d<=2;d++){
            int c=axis==1?(int)floorf((center[axis]+d)/4.f):wake_coord(center[axis]+d);
            bool found=false;for(int k=0;k<counts[axis];k++)found|=coords[axis][k]==c;
            if(!found)coords[axis][counts[axis]++]=c;
        }
        bool should_wake=false;
        for(int z=0;z<counts[2]&&!should_wake;z++)for(int y=0;y<counts[1]&&!should_wake;y++)for(int x=0;x<counts[0]&&!should_wake;x++){
            uint64_t key=wake_key(coords[0][x],coords[1][y],coords[2][z]);
            DEBRIS_COUNT(wakeQueries++);
            for(int n=wakeHead[hashVoxelKey(key)&(WAKE_BUCKETS-1)];n>=0;n=wakeNext[n]){
                if(n==i || wakeKey[n]!=key)continue;
                Voxel *other=&voxels[n];
                if(abs(world_grid(other->gx-sleeper->gx))>2 || abs(other->gy-sleeper->gy)>2 || abs(world_grid(other->gz-sleeper->gz))>2)continue;
                if(voxel_bounds_within_margin(sleeper,other,contact_margin)){should_wake=true;break;}
            }
        }
        if(should_wake && wake_sleeping_cluster_in_place(i)){changed=true;DEBRIS_COUNT(wakeTransitions++);}
    }
    wakeIndexActive=false;
    return changed;
}


static void keep_cluster_awake(const int *cluster, int cluster_count)
{
    if (!cluster || cluster_count <= 0) {
        return;
    }
    for (int i = 0; i < cluster_count; ++i) {
        int idx = cluster[i];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        Voxel *member = &voxels[idx];
        if (!member->simulate) {
            continue;
        }
        member->sleepFrames = (int)fminf(
            (float)member->sleepFrames,
            (float)(VOXEL_DEACTIVATION_FRAMES - 1));
    }
}

static void evaluate_voxel_calm_range(int start, int end, int worker_id, void *user)
{
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        Voxel *voxel = &voxels[i];
        if (voxel->simulate && voxel->sleeping) {
            voxelCalmFlags[i] = 0;
            continue;
        }
        if (!voxel_is_awake_dynamic(voxel) || voxel->isBullet) {
            voxel->sleepFrames = 0;
            voxelCalmFlags[i] = 0;
            continue;
        }

        if (voxel_is_fluid(voxel)) {
            if (voxel->wake_timer > 0) {
                voxelCalmFlags[i] = 0;
                continue;
            }
            float speed = v_length(voxel->vel);
            bool calm = (speed < FLUID_DEACTIVATION_VELOCITY_THRESHOLD);
            if (calm) {
                for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                    const Particle *p = voxel->particles[c];
                    if (!p) continue;
                    if (v_length(p->vel) >= FLUID_DEACTIVATION_VELOCITY_THRESHOLD * 1.5f) {
                        calm = false;
                        break;
                    }
                    if (p->pbf_density > 0.0f) {
                        float density_ratio = p->pbf_density / PBF_REST_DENSITY;
                        if (fabsf(density_ratio - 1.0f) > 0.25f) {
                            calm = false;
                            break;
                        }
                    }
                }
            }
            voxelCalmFlags[i] = calm ? 1u : 0u;
            continue;
        }

        if (voxel->type != 0) {
            voxel->sleepFrames = 0;
            voxelCalmFlags[i] = 0;
            continue;
        }

        float speed = v_length(voxel->vel);
        float strain = 0.0f;
        float shear = 0.0f;
        voxel_measure_strain(voxel, &strain, &shear);
        bool calm = (speed < VOXEL_DEACTIVATION_VELOCITY_THRESHOLD) &&
                    (strain < VOXEL_DEACTIVATION_STRAIN_THRESHOLD) &&
                    (shear < VOXEL_DEACTIVATION_SHEAR_THRESHOLD) &&
                    (voxel->wake_timer <= 0);
        voxelCalmFlags[i] = calm ? 1u : 0u;
    }
}

static bool deactivate_sleeping_voxels(void)
{
    bool changed = false;
    bool restored_static = false;
    int remaining_budget = VOXEL_MAX_DEACTIVATIONS_PER_FRAME;

    pbd_parallel_for(0, voxel_count, evaluate_voxel_calm_range, NULL);

    /* One ownership map joins BOTH glue neighbors and shared corner particles.
     * Include protected members so a group cannot freeze their shared particles. */
    static int owner[MAX_PARTICLES];
    memset(owner,0xff,(size_t)particle_pool_count*sizeof(*owner));
    for(int i=0;i<voxel_count;i++){
        recycleLifetimeParent[i]=voxels[i].simulate?i:-1;
        recycleLifetimeHead[i]=recycleLifetimeNext[i]=-1;
    }
    for(int i=0;i<voxel_count;i++)if(recycleLifetimeParent[i]>=0){
        for(int c=0;c<VOXEL_CORNER_COUNT;c++){
            Particle *p=voxels[i].particles[c];if(!p)continue;
            ptrdiff_t id=p-particles_pool;if(id<0 || id>=particle_pool_count)continue;
            if(owner[id]>=0)recycle_lifetime_union(i,owner[id]);else owner[id]=i;
        }
        int neighbors[MAX_FACE_NEIGHBORS];
        int n=gather_glued_neighbors_symmetric(i,neighbors,MAX_FACE_NEIGHBORS);
        for(int k=0;k<n;k++)if(neighbors[k]>=0 && neighbors[k]<voxel_count && recycleLifetimeParent[neighbors[k]]>=0)
            recycle_lifetime_union(i,neighbors[k]);
    }
    for(int i=0;i<voxel_count;i++)if(recycleLifetimeParent[i]>=0){
        int root=recycle_lifetime_find_root(i);
        recycleLifetimeNext[i]=recycleLifetimeHead[root];recycleLifetimeHead[root]=i;
    }
    sleepGroupsChecked=sleepGroupsBlocked=sleepGroupsFrozen=0;
    sleepProtected=sleepMixed=sleepNotCalm=sleepUnsupported=0;
    for(int root=0;root<voxel_count && remaining_budget>0;root++){
        if(recycleLifetimeParent[root]!=root)continue;
        bool eligible=true,calm=true,awake=false,near_original=true,hasSleeping=false;
        int count=0,min_sleep=INT_MAX;
        for(int v=recycleLifetimeHead[root];v>=0;v=recycleLifetimeNext[v]){
            Voxel *a=&voxels[v];glueClusterIndices[count++]=v;
            awake|=voxel_is_awake_dynamic(a);hasSleeping|=a->sleeping;
            eligible &= voxel_is_awake_dynamic(a) && a->type==0 && !a->isBullet &&
                !a->persistentConstruction && !recycle_voxel_held(v) &&
                get_goliath_owner_of_voxel(v)<0 && enemy_equipment_owner(v)<0;
            calm &= voxelCalmFlags[v]!=0;if(a->sleepFrames<min_sleep)min_sleep=a->sleepFrames;
            if(a->owner==ENEMY_SCRAP_OWNER || clarity_is_remains(a->identity))near_original=false;
        }
        if(!awake)continue;
        DEBRIS_COUNT(sleepGroupsChecked++);
        if(!eligible){
            DEBRIS_COUNT(sleepGroupsBlocked++);
            if(hasSleeping)DEBRIS_COUNT(sleepMixed++);else DEBRIS_COUNT(sleepProtected++);
            continue;
        }
        if(!calm)DEBRIS_COUNT(sleepNotCalm++);
        int next_sleep=calm?(min_sleep<INT_MAX?min_sleep+1:INT_MAX):0;
        for(int k=0;k<count;k++)voxels[glueClusterIndices[k]].sleepFrames=next_sleep;
        if(next_sleep<VOXEL_DEACTIVATION_FRAMES)continue;
        if(!glue_cluster_has_static_support(glueClusterIndices,count)){
            DEBRIS_COUNT(sleepUnsupported++);
            keep_cluster_awake(glueClusterIndices,count);continue;
        }
        near_original &= cluster_is_near_original_grid_pose(glueClusterIndices,count);
        bool converted;
        if(near_original)converted=restore_glue_cluster_to_static(glueClusterIndices,count);
        else {
            completeSleepIsland=true;
            converted=freeze_dynamic_cluster_in_place(glueClusterIndices,count);
            completeSleepIsland=false;
        }
        if(converted){changed=true;DEBRIS_COUNT(sleepGroupsFrozen++);remaining_budget-=count;}
        /* Restoration (including rollback) can compact voxel indices. */
        if(near_original){restored_static=true;break;}
    }
    if(voxel_count>0)memset(sleepClusterVisited,0,(size_t)voxel_count);

    bool fluid_deactivated = false;
    // Cluster evaluation and deactivation for fluid voxels
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (!voxel->simulate || !voxel_is_fluid(voxel)) {
            continue;
        }
        if (sleepClusterVisited[i]) {
            continue;
        }

        int head = 0;
        int tail = 0;
        glueClusterIndices[tail++] = i;
        sleepClusterVisited[i] = 1;

        bool cluster_calm = (voxelCalmFlags[i] != 0);
        int min_sleep = voxel->sleepFrames;

        while (head < tail) {
            int idx = glueClusterIndices[head++];
            Voxel *member = &voxels[idx];
            if (!voxelCalmFlags[idx]) {
                cluster_calm = false;
            }
            if (member->sleepFrames < min_sleep) {
                min_sleep = member->sleepFrames;
            }
            int neighbors[32];
            int neighbor_count = gather_adjacent_fluid_voxels(idx, neighbors, 32);
            for (int n = 0; n < neighbor_count; ++n) {
                int neighbor = neighbors[n];
                if (neighbor < 0 || neighbor >= voxel_count) continue;
                if (sleepClusterVisited[neighbor]) continue;
                sleepClusterVisited[neighbor] = 1;
                if (tail < MAX_VOXELS) {
                    glueClusterIndices[tail++] = neighbor;
                }
            }
        }

        int next_sleep = cluster_calm ? min_sleep + 1 : 0;
        bool cluster_has_support = false;
        for (int c = 0; c < tail; ++c) {
            int member_idx = glueClusterIndices[c];
            Voxel *member = &voxels[member_idx];
            member->sleepFrames = next_sleep;
            if (fluid_voxel_has_support(member)) {
                cluster_has_support = true;
            }
        }

        if (next_sleep >= FLUID_DEACTIVATION_FRAMES && cluster_has_support && remaining_budget >= tail) {
            for (int c = 0; c < tail; ++c) {
                int member_idx = glueClusterIndices[c];
                deactivate_fluid_cell(member_idx);
            }
            remaining_budget -= tail;
            changed = true;
            fluid_deactivated = true;
        }
    }

    if (restored_static || fluid_deactivated) {
        rebuild_voxel_hash();
        rebuild_all_voxel_surfaces();
        rebuild_glue_constraints();
        refresh_static_voxel_beliefs();
    }

    return changed;
}


static inline int grid_to_world_g(int g) {
    return g - (int)floorf(FLOOR_SIZE / VOXEL_SIZE);
}

static inline void addVoxelAt(int gx, int gy, int gz, Color c) {
    int tgx = grid_to_world_g(gx);
    int tgy = gy;
    int tgz = grid_to_world_g(gz);
    int existing = table_get_static_only(tgx, tgy, tgz);
    if (existing >= 0 && existing < voxel_count) {
        voxels[existing].color = c;
        return;
    }
    float px = (gx + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
    float py = (gy + 0.5f) * VOXEL_SIZE;
    float pz = (gz + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
    addVoxel(px, py, pz, true, false, c, 0);
}

static void add_static_box_at_grid(int minx, int maxx,
                                   int miny, int maxy,
                                   int minz, int maxz,
                                   Color color)
{
    for (int y = miny; y <= maxy; ++y) {
        for (int x = minx; x <= maxx; ++x) {
            for (int z = minz; z <= maxz; ++z) {
                add_static_voxel_at_grid(x, y, z, color, 0);
            }
        }
    }
}

static void add_static_disc_at_grid(int cx, int cz, int radius, int y, Color color)
{
    int r2 = radius * radius;
    for (int dx = -radius; dx <= radius; ++dx) {
        for (int dz = -radius; dz <= radius; ++dz) {
            if (dx * dx + dz * dz > r2) {
                continue;
            }
            add_static_voxel_at_grid(cx + dx, y, cz + dz, color, 0);
        }
    }
}

static void add_static_cylinder_at_grid(int cx, int cz, int radius,
                                        int miny, int maxy,
                                        Color color)
{
    for (int y = miny; y <= maxy; ++y) {
        add_static_disc_at_grid(cx, cz, radius, y, color);
    }
}

static void add_static_ring_at_grid(int cx, int cz,
                                    int radius_outer, int radius_inner,
                                    int miny, int maxy,
                                    Color color)
{
    int outer2 = radius_outer * radius_outer;
    int inner2 = radius_inner * radius_inner;
    for (int y = miny; y <= maxy; ++y) {
        for (int dx = -radius_outer; dx <= radius_outer; ++dx) {
            for (int dz = -radius_outer; dz <= radius_outer; ++dz) {
                int dist2 = dx * dx + dz * dz;
                if (dist2 > outer2 || dist2 < inner2) {
                    continue;
                }
                add_static_voxel_at_grid(cx + dx, y, cz + dz, color, 0);
            }
        }
    }
}

static void add_static_boulder_at_grid(int cx, int cz, int base_y,
                                       int radius, Color color)
{
    static const int offsets[5][2] = {
        { 0, 0 }, { 1, 0 }, { 0, 1 }, { -1, 0 }, { 0, -1 }
    };
    int layers = radius;
    for (int y = 0; y <= layers; ++y) {
        int layer_radius = radius - (y / 2);
        if (layer_radius < 1) {
            layer_radius = 1;
        }
        int oi = y % 5;
        add_static_disc_at_grid(cx + offsets[oi][0],
                                cz + offsets[oi][1],
                                layer_radius, base_y + y, color);
    }
}

static void add_static_ring_with_door_at_grid(int cx, int cz,
                                              int radius_outer, int radius_inner,
                                              int miny, int maxy,
                                              Color color,
                                              int door_dir_x,
                                              int door_width, int door_height)
{
    int outer2 = radius_outer * radius_outer;
    int inner2 = radius_inner * radius_inner;
    for (int y = miny; y <= maxy; ++y) {
        bool door_row = (y <= door_height);
        for (int dx = -radius_outer; dx <= radius_outer; ++dx) {
            for (int dz = -radius_outer; dz <= radius_outer; ++dz) {
                int dist2 = dx * dx + dz * dz;
                if (dist2 > outer2 || dist2 < inner2) {
                    continue;
                }
                if (door_row && abs(dz) <= door_width) {
                    if ((door_dir_x > 0 && dx >= radius_inner) ||
                        (door_dir_x < 0 && dx <= -radius_inner)) {
                        continue;
                    }
                }
                add_static_voxel_at_grid(cx + dx, y, cz + dz, color, 0);
            }
        }
    }
}

static void add_static_hollow_cylinder_at_grid(int cx, int cz,
                                               int radius_outer, int radius_inner,
                                               int miny, int maxy,
                                               Color color)
{
    if (radius_inner < 0) {
        radius_inner = 0;
    }
    if (radius_inner >= radius_outer) {
        radius_inner = radius_outer - 1;
    }
    add_static_ring_at_grid(cx, cz, radius_outer, radius_inner, miny, maxy, color);
}

static void add_static_arch_at_grid(int cx, int cz, int base_y,
                                    int span, int height, int thickness,
                                    Color color)
{
    int radius = span / 2;
    if (radius < 2) {
        return;
    }
    float radius_f = (float)radius;
    int half = span / 2;
    for (int dx = -half; dx <= half; ++dx) {
        float xf = (float)dx;
        float y_arc = 0.0f;
        float inside = radius_f * radius_f - xf * xf;
        if (inside > 0.0f) {
            y_arc = radius_f - sqrtf(inside);
        }
        int y = base_y + height - (int)roundf(y_arc);
        for (int t = 0; t < thickness; ++t) {
            add_static_box_at_grid(cx + dx, cx + dx,
                                   y + t, y + t,
                                   cz - thickness, cz + thickness,
                                   color);
        }
    }
}

static void buildStackedPillar(int cx, int cz, int r,
                               int segH, int segCount, int gapH,
                               int faultY, Color c) {
    int yBase = 0;
    for (int s = 0; s < segCount; ++s) {
        for (int y = 0; y < segH; ++y) {
            for (int dx = -r; dx <= r; ++dx) {
                for (int dz = -r; dz <= r; ++dz) {
                    if (abs(dx) > r || abs(dz) > r) continue;
                    if (abs(dx) == r && abs(dz) == r) continue;
                    int worldY = yBase + y;
                    if (faultY >= 0 && worldY == faultY) {
                        if (abs(dx) <= r - 1 && abs(dz) <= r - 1) {
                            continue;
                        }
                    }
                    addVoxelAt(cx + dx, worldY, cz + dz, c);
                }
            }
        }
        yBase += segH + gapH;
    }
}

static void buildSplitPlatform(int centerX, int centerZ,
                               int baseY, int size, int seamHalf,
                               Color deckC, Color ribC) {
    int half = size / 2;
    int x0 = centerX - half;
    int z0 = centerZ - half;
    int x1 = x0 + size;
    int z1 = z0 + size;

    int midX = centerX;
    int midZ = centerZ;

    for (int x = x0; x < x1; ++x) {
        for (int z = z0; z < z1; ++z) {
            if (seamHalf > 0 &&
                (abs(x - midX) <= seamHalf || abs(z - midZ) <= seamHalf)) {
                continue;
            }
            addVoxelAt(x, baseY, z, deckC);
        }
    }

    int ribY = baseY - 1;
    if (ribY >= 0) {
        for (int x = x0; x < x1; ++x) {
            if (x == midX) continue;
            addVoxelAt(x, ribY, centerZ - 2, ribC);
            addVoxelAt(x, ribY, centerZ + 0, ribC);
            addVoxelAt(x, ribY, centerZ + 2, ribC);
        }
    }

    if (seamHalf > 0) {
        int capY = baseY + 2;
        for (int dz = -2; dz <= 2; ++dz) {
            if (dz == 0) {
                addVoxelAt(centerX, capY, centerZ + dz, deckC);
            }
        }
        for (int dx = -2; dx <= 2; ++dx) {
            if (dx == 0) {
                addVoxelAt(centerX + dx, capY, centerZ, deckC);
            }
        }
    }
}

static void buildLeg2x2Notched(int gx, int gz, int y0, int y1, int topY, Color c) {
    for (int y = y0; y <= y1; ++y) {
        for (int dx = 0; dx < 2; ++dx) {
            for (int dz = 0; dz < 2; ++dz) {
                if (y == topY && dx == 1 && dz == 1) continue;
                addVoxelAt(gx + dx, y, gz + dz, c);
            }
        }
    }
}

static void buildBox(int cx, int cy, int cz, int sx, int sy, int sz, Color c) {
    int x0 = cx - sx / 2, x1 = x0 + sx;
    int y0 = cy,       y1 = y0 + sy;
    int z0 = cz - sz / 2, z1 = z0 + sz;
    for (int x = x0; x < x1; ++x) {
        for (int y = y0; y < y1; ++y) {
            for (int z = z0; z < z1; ++z) {
                addVoxelAt(x, y, z, c);
            }
        }
    }
}

static void buildFortWalls(int cx, int cz, int w, int d, int h, Color c) {
    int x0 = cx - w/2, x1 = x0 + w;
    int z0 = cz - d/2, z1 = z0 + d;
    for (int y = 0; y < h; ++y) {
        for (int x = x0; x < x1; ++x) {
            addVoxelAt(x, y, z0, c);
            addVoxelAt(x, y, z1 - 1, c);
        }
        for (int z = z0; z < z1; ++z) {
            addVoxelAt(x0, y, z, c);
            addVoxelAt(x1 - 1, y, z, c);
        }
    }
}

static void carveFortGateOnX(int cx, int cz, int w, int d,
                             int gate_w, int gate_h, int side) {
    int x0 = cx - w/2, x1 = x0 + w;
    int z0 = cz - d/2, z1 = z0 + d;
    int midZ = cz;
    int xWall = (side < 0) ? x0 : (x1 - 1);
    int halfGate = gate_w / 2;
    for (int y = 0; y <= gate_h; ++y) {
        for (int z = midZ - halfGate; z <= midZ + halfGate; ++z) {
            int gx = grid_to_world_g(xWall);
            int gz = grid_to_world_g(z);
            int idx = table_get(gx, y, gz);
            if (idx >= 0 && idx < voxel_count) {
                remove_voxel_index(idx);
            }
        }
    }
}

static void carveFortWindows(int cx, int cz, int w, int d,
                             int y0, int y1, int window_w) {
    int x0 = cx - w/2, x1 = x0 + w;
    int z0 = cz - d/2, z1 = z0 + d;
    int midX = cx;
    int midZ = cz;
    int halfWin = window_w / 2;
    for (int y = y0; y <= y1; ++y) {
        for (int x = midX - halfWin; x <= midX + halfWin; ++x) {
            int idx = table_get(grid_to_world_g(x), y, grid_to_world_g(z0));
            if (idx >= 0 && idx < voxel_count) remove_voxel_index(idx);
            idx = table_get(grid_to_world_g(x), y, grid_to_world_g(z1 - 1));
            if (idx >= 0 && idx < voxel_count) remove_voxel_index(idx);
        }
        for (int z = midZ - halfWin; z <= midZ + halfWin; ++z) {
            int idx = table_get(grid_to_world_g(x0), y, grid_to_world_g(z));
            if (idx >= 0 && idx < voxel_count) remove_voxel_index(idx);
            idx = table_get(grid_to_world_g(x1 - 1), y, grid_to_world_g(z));
            if (idx >= 0 && idx < voxel_count) remove_voxel_index(idx);
        }
    }
}

static void buildFortRoof(int cx, int cz, int w, int d, int y, Color c) {
    int x0 = cx - w/2, x1 = x0 + w;
    int z0 = cz - d/2, z1 = z0 + d;
    for (int x = x0; x < x1; ++x) {
        for (int z = z0; z < z1; ++z) {
            addVoxelAt(x, y, z, c);
        }
    }
}

static void buildGateFrame(int cx, int cz, int w, int h, int depth, Color c) {
    int x0 = cx - w / 2;
    int x1 = x0 + w;
    int z0 = cz - depth / 2;
    int z1 = z0 + depth;
    for (int y = 0; y < h; ++y) {
        addVoxelAt(x0, y, z0, c);
        addVoxelAt(x1 - 1, y, z0, c);
        addVoxelAt(x0, y, z1 - 1, c);
        addVoxelAt(x1 - 1, y, z1 - 1, c);
    }
    for (int x = x0; x < x1; ++x) {
        for (int z = z0; z < z1; ++z) {
            addVoxelAt(x, h, z, c);
        }
    }
}


static void buildTestWorld(void) {
    // Floor
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);

    // Pillars
    int pillar_height = 15; // 45 - 10
    int pillar_radius = 3;
    int pillar_positions[4][2] = {
        { M / 4, M / 4 },
        { M / 4, 3 * M / 4 },
        { 3 * M / 4, M / 4 },
        { 3 * M / 4, 3 * M / 4 }
    };

    for (int p = 0; p < 4; p++) {
        int cx = pillar_positions[p][0];
        int cz = pillar_positions[p][1];
        for (int y = 0; y <= pillar_height; y++) {
            for (int dx = -pillar_radius; dx <= pillar_radius; dx++) {
                for (int dz = -pillar_radius; dz <= pillar_radius; dz++) {
                    if (dx*dx + dz*dz > pillar_radius*pillar_radius) continue; // circular pillar
                    float px = (cx + dx + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
                    float py = (y + 0.5f) * VOXEL_SIZE;
                    float pz = (cz + dz + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
                    addVoxel(px, py, pz, true, false, (Color){ 200, 100, 50, 255 }, 0);
                }
            }
        }
    }

    // Central platform (n=1)
    int platform_size = 10;
    int platform_height = 1; // 15 / 3
    int platform_base_height = 5; // to keep top at same level (21)
    for (int y = platform_base_height; y <= platform_base_height + platform_height; y++) {
        for (int x = M/2 - platform_size/2; x <= M/2 + platform_size/2; x++) {
            for (int z = M/2 - platform_size/2; z <= M/2 + platform_size/2; z++) {
                float px = (x + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
                float py = (y + 0.5f) * VOXEL_SIZE;
                float pz = (z + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
                addVoxel(px, py, pz, true, false, (Color){ 100, 200, 100, 255 }, 0);
                //addVoxelSized(px, py, pz, false, true, (Color){ 100, 200, 100, 255 }, 0, 1);
            }
        }
    }

    int platform_min = M/2 - platform_size/2;
    int platform_max = M/2 + platform_size/2;
    // Fluids disabled for now
    /*
    // One-voxel retaining lip and a shallow pool on the central platform.
    int platform_lip_y = platform_base_height + platform_height + 1;
    Color platform_lip_color = (Color){ 70, 165, 105, 255 };
    Color platform_fluid_color = (Color){ 45, 145, 235, 220 };
    for (int x = platform_min; x <= platform_max; ++x) {
        for (int z = platform_min; z <= platform_max; ++z) {
            if (x != platform_min && x != platform_max &&
                z != platform_min && z != platform_max) {
                continue;
            }
            float px = (x + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
            float py = (platform_lip_y + 0.5f) * VOXEL_SIZE;
            float pz = (z + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
            addVoxel(px, py, pz, true, false, platform_lip_color, VOXEL_TYPE_SOLID);
        }
    }
    for (int x = platform_min + 2; x <= platform_max - 2; ++x) {
        for (int z = platform_min + 2; z <= platform_max - 2; ++z) {
            float px = (x + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
            float py = (platform_lip_y + 0.5f) * VOXEL_SIZE;
            float pz = (z + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
            add_fluid_cell(px, py, pz, platform_fluid_color);
        }
    }
    */

    // Platform legs: 2x2 columns at each corner down to the floor.
    int leg_min_y = 0;
    int leg_max_y = platform_base_height;
    if (leg_max_y >= leg_min_y) {
        int leg_x[4] = { platform_min, platform_min, platform_max - 1, platform_max - 1 };
        int leg_z[4] = { platform_min, platform_max - 1, platform_min, platform_max - 1 };
        for (int corner = 0; corner < 4; ++corner) {
            for (int y = leg_min_y; y <= leg_max_y; ++y) {
                for (int dx = 0; dx < 2; ++dx) {
                    for (int dz = 0; dz < 2; ++dz) {
                        int x = leg_x[corner] + dx;
                        int z = leg_z[corner] + dz;
                        float px = (x + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
                        float py = (y + 0.5f) * VOXEL_SIZE;
                        float pz = (z + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
                        addVoxel(px, py, pz, true, false, (Color){ 120, 160, 90, 255 }, 0);
                    }
                }
            }
        }
    }

    // Health Pickup Traps (floating 3x3 static voxel cubes)
    // Grid coords for (-18, 3.5, 2) -> (4, 7, 44)
    buildBox(4, 7, 44, 3, 3, 3, DARKGRAY);
    // Grid coords for (18, 3.5, 2) -> (76, 7, 44)
    buildBox(76, 7, 44, 3, 3, 3, DARKGRAY);
    int center = M/2;
    buildBox(center - 20, 0, center + 6, 10, 6, 3, DARKGRAY);
    buildBox(center + 20, 0, center - 6, 10, 6, 3, DARKGRAY);
    buildBox(center - 6, 0, center - 20, 3, 6, 10, DARKGRAY);
    buildBox(center + 6, 0, center + 20, 3, 6, 10, DARKGRAY);
}

static uint32_t proceduralSeed = 1337;

static void buildProceduralWorld(void) {
    SetRandomSeed(proceduralSeed);
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int numStructures = 20;
    
    for (int i = 0; i < numStructures; ++i) {
        int cx = GetRandomValue(5, M - 5);
        int cz = GetRandomValue(5, M - 5);
        int cy;
        int size;

        // At least half grounded
        if (i < numStructures / 2) {
            cy = 0; // Grounded at floor level
            size = GetRandomValue(10, 40); // Larger grounded structures
        } else {
            cy = GetRandomValue(6, 20); // Floating
            size = GetRandomValue(1, 16); // Normal floating debris
        }

        Color c = (Color){ GetRandomValue(50, 200), GetRandomValue(50, 200), GetRandomValue(50, 200), 255 };

        for (int j = 0; j < size; ++j) {
            if (cy >= 0) {
                addVoxelAt(cx, cy, cz, c);
            }
            
            // Random walk
            int axis = GetRandomValue(0, 2);
            int dir = GetRandomValue(0, 1) ? 1 : -1;
            
            if (axis == 0) cx += dir;
            else if (axis == 1) cy += dir;
            else cz += dir;
            
            // Clamp bounds
            if (cx < 0) cx = 0; if (cx >= M) cx = M - 1;
            if (cz < 0) cz = 0; if (cz >= M) cz = M - 1;
            if (cy < 0) cy = 0; if (cy > 40) cy = 40; // Allow cy=0
        }
    }
}

static void buildBloodWorld(void) {
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int center = M / 2;
    int map_radius_cells = center - 2;

    int pillar_radius = 3;
    int pillar_seg_height = 6;
    int pillar_seg_count = 3;
    int pillar_gap = 0;

    int platform_size = (int)roundf(0.25f * (float)map_radius_cells);
    int platform_base_height = (int)roundf(0.10f * (float)map_radius_cells);
    if (platform_size < 12) platform_size = 12;
    if (platform_base_height < 5) platform_base_height = 5;

    int pillar_offset = (int)roundf(0.50f * (float)map_radius_cells);
    if (pillar_offset < 26) pillar_offset = 26;

    int base_offset = (int)roundf(0.62f * (float)map_radius_cells);
    if (base_offset < 30) base_offset = 30;

    Color pillar_color = (Color){ 230, 160, 70, 255 };
    Color deck_color = (Color){ 90, 220, 150, 255 };
    Color rib_color = (Color){ 70, 190, 230, 255 };
    Color leg_color = (Color){ 200, 210, 70, 255 };
    Color cover_color = (Color){ 170, 110, 220, 255 };
    Color wall_color = (Color){ 220, 120, 120, 255 };

    int pillar_fault = pillar_seg_height;
    buildStackedPillar(center - pillar_offset, center - pillar_offset,
                       pillar_radius, pillar_seg_height, pillar_seg_count, pillar_gap,
                       pillar_fault, pillar_color);
    buildStackedPillar(center - pillar_offset, center + pillar_offset,
                       pillar_radius, pillar_seg_height, pillar_seg_count, pillar_gap,
                       pillar_fault, pillar_color);
    buildStackedPillar(center + pillar_offset, center - pillar_offset,
                       pillar_radius, pillar_seg_height, pillar_seg_count, pillar_gap,
                       pillar_fault, pillar_color);
    buildStackedPillar(center + pillar_offset, center + pillar_offset,
                       pillar_radius, pillar_seg_height, pillar_seg_count, pillar_gap,
                       pillar_fault, pillar_color);

    buildSplitPlatform(center, center, platform_base_height,
                       platform_size, 0, deck_color, rib_color);

    int half = platform_size / 2;
    int leg_min_y = 0;
    int leg_max_y = platform_base_height - 1;
    int topY = leg_max_y;
    buildLeg2x2Notched(center - half, center - half, leg_min_y, leg_max_y, topY, leg_color);
    buildLeg2x2Notched(center - half, center + half - 1, leg_min_y, leg_max_y, topY, leg_color);
    buildLeg2x2Notched(center + half - 1, center - half, leg_min_y, leg_max_y, topY, leg_color);
    buildLeg2x2Notched(center + half - 1, center + half - 1, leg_min_y, leg_max_y, topY, leg_color);

    int base_height = 9;
    int base_w = 16;
    int base_d = 12;
    int gate_w = 5;
    int gate_h = 6;
    int window_w = 3;
    int window_y0 = 3;
    int window_y1 = 5;
    buildFortWalls(center - base_offset, center, base_w, base_d, base_height, wall_color);
    buildFortWalls(center + base_offset, center, base_w, base_d, base_height, wall_color);
    buildFortRoof(center - base_offset, center, base_w, base_d, base_height, wall_color);
    buildFortRoof(center + base_offset, center, base_w, base_d, base_height, wall_color);
    carveFortGateOnX(center - base_offset, center, base_w, base_d, gate_w, gate_h, 1);
    carveFortGateOnX(center + base_offset, center, base_w, base_d, gate_w, gate_h, -1);
    carveFortWindows(center - base_offset, center, base_w, base_d, window_y0, window_y1, window_w);
    carveFortWindows(center + base_offset, center, base_w, base_d, window_y0, window_y1, window_w);

    buildBox(center - pillar_offset + 4, 0, center + 14, 4, 4, 4, cover_color);
    buildBox(center + pillar_offset - 4, 0, center - 14, 4, 4, 4, cover_color);
    buildBox(center - pillar_offset + 4, 0, center - 14, 4, 4, 4, cover_color);
    buildBox(center + pillar_offset - 4, 0, center + 14, 4, 4, 4, cover_color);

    int lane_len = 34;
    int lane_height = 5;
    for (int y = 0; y < lane_height; ++y) {
        for (int x = center - lane_len; x <= center + lane_len; ++x) {
            addVoxelAt(x, y, center + 18, wall_color);
            addVoxelAt(x, y, center - 18, wall_color);
        }
    }

    // Extra low cover to break up long sight lines near the center.
    buildBox(center - 10, 0, center + 6, 8, 3, 2, cover_color);
    buildBox(center + 10, 0, center - 6, 8, 3, 2, cover_color);
    buildBox(center - 6, 0, center - 10, 2, 3, 8, cover_color);
    buildBox(center + 6, 0, center + 10, 2, 3, 8, cover_color);

    buildGateFrame(center - pillar_offset - 8, center + 18, 5, 6, 3, wall_color);
    buildGateFrame(center + pillar_offset + 8, center + 18, 5, 6, 3, wall_color);
    buildGateFrame(center - pillar_offset - 8, center - 18, 5, 6, 3, wall_color);
    buildGateFrame(center + pillar_offset + 8, center - 18, 5, 6, 3, wall_color);

    buildBox(center - pillar_offset - 10, 0, center + 18, 4, 4, 4, cover_color);
    buildBox(center + pillar_offset + 10, 0, center + 18, 4, 4, 4, cover_color);
    buildBox(center - pillar_offset - 10, 0, center - 18, 4, 4, 4, cover_color);
    buildBox(center + pillar_offset + 10, 0, center - 18, 4, 4, 4, cover_color);
}

static void buildDebugWorld(void) {
    //init_debug_tag_offsets();
    // Floating dynamic test clusters (mixed span sizes, zero initial glue stress).
    // Debug tags: 1=corner chunk, 2=stacked pillar, 3=three-span bar, 4=plate+cap,
    // 5=step chain, 6=solid cube, 7=long beam, 8=brace frame, 9=staggered stack,
    // 10=unit cube control, 11=single span control, 12=thin slab, 13=flat cross, 14=vertical column,
    // 15=slab as units, 16=slab as span-4, 17=beam as units, 18=beam as span-4, 19=checker slab,
    // 20=vertical beam (Y), 21=depth beam (Z), 22=YZ wall, 23=XZ slab, 24=stacked span-2 (Y).
    // {
    //     int bx = -16, by = 10, bz = -12;
    //     int tag = 1;
    //     add_dynamic_unit_block_tag(bx, by, bz, 2, 2, 2, (Color){ 210, 120, 90, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by, bz, 2, (Color){ 240, 160, 100, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx, by + 2, bz, 2, (Color){ 200, 90, 140, 255 }, tag);
    // }
    // {
    //     int bx = 6, by = 12, bz = -10;
    //     int tag = 2;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 4, (Color){ 180, 150, 80, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 4, by, bz, 2, (Color){ 220, 180, 90, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by + 4, bz + 1, 2, (Color){ 250, 210, 130, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by + 6, bz + 1, 1, (Color){ 240, 200, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 6, bz + 2, 1, (Color){ 240, 200, 120, 255 }, tag);
    // }
    // {
    //     int bx = -8, by = 16, bz = 6;
    //     int tag = 3;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 2, (Color){ 90, 170, 230, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by, bz, 2, (Color){ 70, 140, 210, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 4, by, bz, 2, (Color){ 60, 120, 190, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 2, bz, 1, (Color){ 120, 200, 250, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 2, bz + 1, 1, (Color){ 120, 200, 250, 255 }, tag);
    // }
    // {
    //     int bx = 10, by = 8, bz = 8;
    //     int tag = 4;
    //     add_dynamic_unit_block_tag(bx, by, bz, 3, 1, 3, (Color){ 140, 200, 140, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by + 1, bz + 1, 2, (Color){ 90, 170, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by + 3, bz + 1, 1, (Color){ 60, 140, 90, 255 }, tag);
    // }
    // {
    //     int bx = -2, by = 20, bz = -2;
    //     int tag = 5;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 2, (Color){ 200, 120, 210, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by, bz, 2, (Color){ 170, 90, 180, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx, by + 2, bz, 1, (Color){ 210, 140, 230, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by + 2, bz, 1, (Color){ 210, 140, 230, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 2, bz, 1, (Color){ 210, 140, 230, 255 }, tag);
    // }
    // {
    //     int bx = -14, by = 24, bz = 6;
    //     int tag = 6;
    //     add_dynamic_unit_block_tag(bx, by, bz, 3, 3, 3, (Color){ 200, 170, 110, 255 }, tag);
    // }
    // {
    //     int bx = 2, by = 22, bz = 12;
    //     int tag = 7;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 1, (Color){ 160, 210, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by, bz, 1, (Color){ 160, 210, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by, bz, 1, (Color){ 160, 210, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 3, by, bz, 1, (Color){ 160, 210, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 4, by, bz, 1, (Color){ 160, 210, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 1, bz, 1, (Color){ 120, 170, 90, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by - 1, bz, 1, (Color){ 120, 170, 90, 255 }, tag);
    // }
    // {
    //     int bx = 12, by = 18, bz = -6;
    //     int tag = 8;
    //     add_dynamic_unit_block_tag(bx, by, bz, 3, 1, 3, (Color){ 120, 150, 220, 255 }, tag);
    //     add_dynamic_unit_block_tag(bx, by + 2, bz, 3, 1, 3, (Color){ 120, 150, 220, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx, by + 1, bz, 1, (Color){ 80, 110, 200, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 1, bz, 1, (Color){ 80, 110, 200, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx, by + 1, bz + 2, 1, (Color){ 80, 110, 200, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 1, bz + 2, 1, (Color){ 80, 110, 200, 255 }, tag);
    // }
    // {
    //     int bx = -6, by = 26, bz = -14;
    //     int tag = 9;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 2, (Color){ 210, 140, 120, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 2, by + 1, bz, 2, (Color){ 190, 120, 100, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by + 3, bz + 1, 1, (Color){ 230, 160, 130, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 3, by + 3, bz + 1, 1, (Color){ 230, 160, 130, 255 }, tag);
    // }
    // {
    //     int bx = -20, by = 30, bz = 12;
    //     int tag = 10;
    //     add_dynamic_unit_block_tag(bx, by, bz, 2, 2, 2, (Color){ 200, 200, 200, 255 }, tag);
    // }
    // {
    //     int bx = -10, by = 30, bz = 12;
    //     int tag = 11;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 2, (Color){ 180, 180, 200, 255 }, tag);
    // }
    // {
    //     int bx = 0, by = 30, bz = 12;
    //     int tag = 12;
    //     add_dynamic_unit_block_tag(bx, by, bz, 4, 1, 4, (Color){ 160, 180, 220, 255 }, tag);
    // }
    // {
    //     int bx = 8, by = 30, bz = 14;
    //     int tag = 13;
    //     add_dynamic_unit_block_tag(bx, by, bz, 3, 1, 3, (Color){ 150, 160, 230, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by + 1, bz + 1, 1, (Color){ 110, 130, 210, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 1, by - 1, bz + 1, 1, (Color){ 110, 130, 210, 255 }, tag);
    // }
    // {
    //     int bx = 18, by = 30, bz = 12;
    //     int tag = 14;
    //     add_dynamic_unit_block_tag(bx, by, bz, 1, 5, 1, (Color){ 200, 150, 130, 255 }, tag);
    // }
    // {
    //     int bx = -22, by = 34, bz = -2;
    //     int tag = 15;
    //     add_dynamic_unit_block_tag(bx, by, bz, 4, 1, 4, (Color){ 130, 170, 210, 255 }, tag);
    // }
    // {
    //     int bx = -14, by = 34, bz = -2;
    //     int tag = 16;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 4, (Color){ 110, 150, 190, 255 }, tag);
    // }
    // {
    //     int bx = -6, by = 34, bz = -2;
    //     int tag = 17;
    //     add_dynamic_unit_block_tag(bx, by, bz, 6, 1, 1, (Color){ 140, 200, 160, 255 }, tag);
    // }
    // {
    //     int bx = 2, by = 34, bz = -2;
    //     int tag = 18;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 4, (Color){ 120, 180, 140, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx + 4, by, bz, 2, (Color){ 120, 180, 140, 255 }, tag);
    // }
    // {
    //     int bx = 10, by = 34, bz = -4;
    //     int tag = 19;
    //     for (int x = 0; x < 4; ++x) {
    //         for (int z = 0; z < 4; ++z) {
    //             if (((x + z) & 1) == 0) {
    //                 add_dynamic_span_voxel_at_grid_tag(bx + x, by, bz + z, 1,
    //                                                    (Color){ 180, 140, 160, 255 }, tag);
    //             }
    //         }
    //     }
    // }
    // {
    //     int bx = -22, by = 34, bz = -12;
    //     int tag = 20;
    //     add_dynamic_unit_block_tag(bx, by, bz, 1, 6, 1, (Color){ 160, 190, 230, 255 }, tag);
    // }
    // {
    //     int bx = -14, by = 34, bz = -12;
    //     int tag = 21;
    //     add_dynamic_unit_block_tag(bx, by, bz, 1, 1, 6, (Color){ 180, 210, 170, 255 }, tag);
    // }
    // {
    //     int bx = -6, by = 34, bz = -12;
    //     int tag = 22;
    //     add_dynamic_unit_block_tag(bx, by, bz, 1, 4, 4, (Color){ 140, 170, 200, 255 }, tag);
    // }
    // {
    //     int bx = 2, by = 34, bz = -12;
    //     int tag = 23;
    //     add_dynamic_unit_block_tag(bx, by, bz, 4, 1, 4, (Color){ 200, 170, 140, 255 }, tag);
    // }
    // {
    //     int bx = 12, by = 34, bz = -12;
    //     int tag = 24;
    //     add_dynamic_span_voxel_at_grid_tag(bx, by, bz, 2, (Color){ 170, 140, 200, 255 }, tag);
    //     add_dynamic_span_voxel_at_grid_tag(bx, by + 2, bz, 2, (Color){ 170, 140, 200, 255 }, tag);
    // }
    // for (int x = 0; x <= M; x++) {
    //     for (int z = 0; z <= M; z++) {
    //         float px = (x + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
    //         float pz = (z + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
    //         addVoxel(px, 0, pz, true, false, (Color){ 150, 150, 150, 255 }, 0);
    //     }
    // }
    // UnitVoxelBuffer pyramid_units;
    // unit_voxel_buffer_clear(&pyramid_units);
    // build_oblique_voxel_pyramid(&pyramid_units);
    // emit_static_voxels_from_units(&pyramid_units);
    //Span-2 dynamic voxel near origin for floor collision testing
    {
        int span1 = 3;
        int span2 = 30;
        float px = -2.0f * VOXEL_SIZE;
        float pz = 2.0f * VOXEL_SIZE;
        float py = 0.0f;
        for ( int x = 0; x < span1; x++){
            for ( int z = 0; z < span1; z++){
                for ( int y = 0; y < span2; y++){
            addVoxel(px + x * VOXEL_SIZE, py + y * VOXEL_SIZE, pz + z * VOXEL_SIZE,
                     true, false, (Color){ 240, 160, 60, 255 }, 0);
                     //false, true, (Color){ 240, 160, 60, 255 }, 0);
                }
            }

        }
    }
    // {
    //     int span = 7;
    //     float px = -2.0f * VOXEL_SIZE;
    //     float pz = 2.0f * VOXEL_SIZE;
    //     float py = 2.0f+0.5f * (float)span * VOXEL_SIZE;
    //     addVoxelSized(px, py*2.0f, pz, false, true, (Color){ 240, 160, 60, 255 }, 0, span);
    // }
    // // Static 1x4x4 pad with a span-2 block hovering above for collision testing
    // {
    //     const int layer_size = 4;
    //     const int layer_origin_x = 4;
    //     const int layer_origin_z = -6;
    //     const int layer_y = 1;
    //     Color pad_color = (Color){ 80, 140, 210, 255 };
    //     for (int lx = 0; lx < layer_size; ++lx) {
    //         for (int lz = 0; lz < layer_size; ++lz) {
    //             int gx = layer_origin_x + lx;
    //             int gz = layer_origin_z + lz;
    //             add_static_voxel_at_grid(gx, layer_y, gz, pad_color, 0);
    //         }
    //     }
    //     float center_x = (layer_origin_x + 0.5f * (float)layer_size) * VOXEL_SIZE;
    //     float center_z = (layer_origin_z + 0.5f * (float)layer_size) * VOXEL_SIZE;
    //     float center_y = ((float)layer_y + 0.5f) * VOXEL_SIZE;
    //     int span = 2;
    //     float static_half = 0.5f * VOXEL_SIZE;
    //     float vertical_gap = 2.0f * VOXEL_SIZE;
    //     float dynamic_half = 0.5f * VOXEL_SIZE * (float)span;
    //     float py = center_y + static_half + vertical_gap + dynamic_half;
    //     addVoxelSized(center_x, py, center_z, false, true, (Color){ 230, 80, 120, 255 }, 0, span);
    // }
}

typedef enum {
    WORLD_TYPE_GREEK_TEMPLE = 0,
    WORLD_TYPE_MEGALITH,
    WORLD_TYPE_HYPERBOREAN,
    WORLD_TYPE_FORERUNNER,
    WORLD_TYPE_UNIFIED_SANCTUM,
    WORLD_TYPE_TEST,
    WORLD_TYPE_BLOOD,
    WORLD_TYPE_PROCEDURAL,
    WORLD_TYPE_CROSSCUT,
    WORLD_TYPE_COUNT
} WorldType;
static WorldType currentWorldType = WORLD_TYPE_GREEK_TEMPLE;
static uint32_t templeSeed = 1337;
static TempleStage templeTargetStage = TEMPLE_STAGE_SANCTUARY;

static MegalithArchetype megalithArchetype = MEGALITH_ARCHETYPE_PASSAGE_GRAVE;
static MegalithStage megalithTargetStage = MEGALITH_STAGE_TUMULUS;
static uint32_t megalithSeed = 1337;

static HyperStage hyperTargetStage = HYPER_STAGE_FULL_SANCTUM;
static uint32_t hyperSeed = 1337;

static ForerunnerArchetype forerunnerArchetype = FORERUNNER_ARCHETYPE_CARTOGRAPHER;
static ForerunnerStage forerunnerTargetStage = FORERUNNER_STAGE_CARTOGRAPHER;
static uint32_t forerunnerSeed = 1337;

static int sanctumGrowthSteps = 15;
static uint32_t sanctumSeed = 1337;
static int sanctumTopologyMode = -1; // -1 = Auto (seed % 4), 0 = Stronghold, 1 = Abyssal Rift, 2 = Sunken Crucible, 3 = Asymmetric Outpost
static bool menuEditingSeed = false;
static char menuSeedBuffer[16] = "1337";
static bool menuSetupSubmenuOpen = false;

static int clamp_active_players(int count);
static void ResetGame(void);
static void ffend_reset(void);
#include "enemy_specialists.h"
#include "combat_clarity.h"
#include "combat_ui.h"
#include "equipment.h"
#include "equipment_expansion.h"
#include "firefight_progression.h"
#include "igloo_blueprint.h"
#include "foundry_traps.h"
#include "tether_coupling.h"
static void reset_firefight_match(void);
static void start_firefight_wave(int wave_number);
static void update_firefight_logic(float dt);
static void spawn_goliath_armor(int player_idx);
static void update_goliath_armor_positions(int player_idx);
static void detach_goliath_armor_voxel(int voxel_idx);
static void detach_one_goliath_armor_voxel(int player_idx);
static int enemy_voxel(uint64_t id);
static int get_goliath_owner_of_voxel(int voxel_idx);
static bool goliath_has_armor(int player_idx);
static void goliath_launch_voxel(int bot_idx, int target_idx);
static bool goliath_try_regen_armor(int player_idx);
static void explode_goliath_armor(int player_idx);
static int find_nearest_static_voxel(const Vector3 *pos, float *out_dist_sq);
static EnemyType pick_firefight_enemy_type(int wave, int spawn_index);
static void init_firefight_bot_entity(int i, EnemyType etype, InputType botDiff);

static uint32_t get_current_world_seed(void) {
    switch (currentWorldType) {
        case WORLD_TYPE_GREEK_TEMPLE: return templeSeed;
        case WORLD_TYPE_MEGALITH: return megalithSeed;
        case WORLD_TYPE_HYPERBOREAN: return hyperSeed;
        case WORLD_TYPE_FORERUNNER: return forerunnerSeed;
        case WORLD_TYPE_UNIFIED_SANCTUM: return sanctumSeed;
        case WORLD_TYPE_PROCEDURAL: return proceduralSeed;
        default: return 1337;
    }
}

static void set_current_world_seed(uint32_t s) {
    switch (currentWorldType) {
        case WORLD_TYPE_GREEK_TEMPLE: templeSeed = s; break;
        case WORLD_TYPE_MEGALITH: megalithSeed = s; break;
        case WORLD_TYPE_HYPERBOREAN: hyperSeed = s; break;
        case WORLD_TYPE_FORERUNNER: forerunnerSeed = s; break;
        case WORLD_TYPE_UNIFIED_SANCTUM: sanctumSeed = s; break;
        case WORLD_TYPE_PROCEDURAL: proceduralSeed = s; break;
        default: break;
    }
    snprintf(menuSeedBuffer, sizeof(menuSeedBuffer), "%u", s);
}

static void step_current_world_seed(int delta) {
    uint32_t s = get_current_world_seed();
    int64_t next_s = (int64_t)s + delta;
    if (next_s < 1) next_s = 1;
    if (next_s > 999999999) next_s = 999999999;
    set_current_world_seed((uint32_t)next_s);
    ResetGame();
}

static void roll_random_world_seed(void) {
    uint32_t s = (uint32_t)GetRandomValue(1, 99999);
    set_current_world_seed(s);
    ResetGame();
}

static void switch_world_type(WorldType next) {
    currentWorldType = next;
    snprintf(menuSeedBuffer, sizeof(menuSeedBuffer), "%u", get_current_world_seed());
    ResetGame();
}

static const char *get_sanctum_topology_name(int mode, uint32_t seed) {
    int topo = (mode >= 0 && mode < 4) ? mode : (int)(seed % 4);
    switch (topo) {
        case 0: return (mode >= 0) ? "Stronghold [Forced]" : "Stronghold [Auto]";
        case 1: return (mode >= 0) ? "Abyssal Rift [Forced]" : "Abyssal Rift [Auto]";
        case 2: return (mode >= 0) ? "Sunken Crucible [Forced]" : "Sunken Crucible [Auto]";
        case 3: return (mode >= 0) ? "Asymmetric Outpost [Forced]" : "Asymmetric Outpost [Auto]";
        default: return "Unknown";
    }
}

static void plot_temple_voxel(int gx, int gy, int gz, Color c) {
    // Fluids disabled for now
    /*
    if (c.r == 50 && c.g == 160 && c.b == 220) {
        float px = (gx + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
        float py = (gy + 0.5f) * VOXEL_SIZE;
        float pz = (gz + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
        add_fluid_cell(px, py, pz, c);
    } else
    */
    {
        addVoxelAt(gx, gy, gz, c);
    }
}

static void plot_megalith_voxel(int gx, int gy, int gz, Color c) {
    addVoxelAt(gx, gy, gz, c);
}

static void plot_hyper_voxel(int gx, int gy, int gz, Color c) {
    // Fluids disabled for now
    /*
    if (c.r == 50 && c.g == 160 && c.b == 220) {
        float px = (gx + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
        float py = (gy + 0.5f) * VOXEL_SIZE;
        float pz = (gz + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
        add_fluid_cell(px, py, pz, c);
    } else
    */
    {
        addVoxelAt(gx, gy, gz, c);
    }
}

static void plot_forerunner_voxel(int gx, int gy, int gz, Color c) {
    addVoxelAt(gx, gy, gz, c);
}

static void plot_sanctum_voxel(int gx, int gy, int gz, Color c) {
    // Fluids disabled for now
    /*
    if (c.r == 50 && c.g == 160 && c.b == 220) {
        float px = (gx + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
        float py = (gy + 0.5f) * VOXEL_SIZE;
        float pz = (gz + 0.5f) * VOXEL_SIZE - FLOOR_SIZE;
        add_fluid_cell(px, py, pz, c);
    } else
    */
    {
        addVoxelAt(gx, gy, gz, c);
    }
}

static void void_sanctum_voxel(int gx, int gy, int gz) {
    int idx = table_get(gx, gy, gz);
    if (idx >= 0 && idx < voxel_count) {
        remove_voxel_index(idx);
    }
}

static void buildGreekTempleWorld(uint32_t seed, TempleStage stage) {
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int center = M / 2;
    TemplePlan plan = generate_greek_temple(seed, stage, 2);
    // Base at gy = 3 so stylobate steps connect seamlessly to the floor
    rasterize_temple_plan(&plan, center, center, 3, plot_temple_voxel);
}

static void buildMegalithWorld(uint32_t seed, MegalithArchetype archetype, MegalithStage stage) {
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int center = M / 2;
    MegalithPlan plan = generate_megalith_structure(seed, archetype, stage);
    // Base at gy = 0 so foundation stones rest firmly on the ground arena at y = 0.0f
    rasterize_megalith_plan(&plan, center, center, 0, plot_megalith_voxel);
}

static void buildHyperboreanWorld(uint32_t seed, HyperStage stage) {
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int center = M / 2;
    HyperPlan plan = generate_hyperborean_structure(seed, stage);
    // Base at gy = 0 so columns and menhirs rest flush on the floor at y = 0.0f
    rasterize_hyperborean_plan(&plan, center, center, 0, plot_hyper_voxel);
}

static void buildForerunnerWorld(uint32_t seed, ForerunnerArchetype archetype, ForerunnerStage stage) {
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int center = M / 2;
    ForerunnerPlan plan = generate_forerunner_structure(seed, archetype, stage);
    // Base at gy = 0 so bedrock slab and pylons are grounded at y = 0.0f
    rasterize_forerunner_plan(&plan, center, center, 0, plot_forerunner_voxel);
}

static SanctumCitadelPlan current_sanctum_plan;
static bool current_sanctum_plan_valid = false;
static int current_sanctum_offset_y = 0;

static void update_current_sanctum_offset(void) {
    if (!current_sanctum_plan_valid) {
        current_sanctum_offset_y = 0;
        return;
    }
    int min_non_void_y = 0;
    bool found = false;
    for (int i = 0; i < current_sanctum_plan.node_count; ++i) {
        if (current_sanctum_plan.nodes[i].is_void) continue;
        if (!found || current_sanctum_plan.nodes[i].y < min_non_void_y) {
            min_non_void_y = current_sanctum_plan.nodes[i].y;
            found = true;
        }
    }
    current_sanctum_offset_y = (min_non_void_y < 0) ? -min_non_void_y : 0;
}

static void buildUnifiedSanctumWorld(uint32_t seed, int growth_steps) {
    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int center = M / 2;
    current_sanctum_plan = generate_unified_sanctum_ex(seed, growth_steps, sanctumTopologyMode);
    current_sanctum_plan_valid = true;
    update_current_sanctum_offset();
    // Base at gy = 0 so foundations rest flush on the ground arena at y = 0.0f
    rasterize_sanctum_plan(&current_sanctum_plan, center, center, 0, plot_sanctum_voxel, void_sanctum_voxel);
}

// Fail-safe engine-level grounding pass:
// Scan static voxels that form the base of an upright column/pillar/monolith shaft
// (having vertical continuity above, e.g. gy+1 and gy+2 solid) that hover over a small
// air gap (gap <= 3) and extrude them downward to the underlying solid floor or bedrock (gy = 0).
static void ground_structural_pillars(void) {
    int initial_count = voxel_count;
    for (int i = 0; i < initial_count; ++i) {
        if (voxels[i].simulate) continue;
        int gx = voxels[i].gx;
        int gy = voxels[i].gy;
        int gz = voxels[i].gz;
        if (gy <= 0) continue; // Bedrock level or below

        // Check if directly supported from below (6-connectivity)
        if (table_get_static_only(gx, gy - 1, gz) >= 0) continue;

        // Check if this is the bottom of an upright column/pillar shaft:
        // Must have solid static voxels immediately above it
        if (table_get_static_only(gx, gy + 1, gz) < 0 ||
            table_get_static_only(gx, gy + 2, gz) < 0) {
            continue;
        }

        // Find distance down to solid support or bedrock (gy = 0)
        int support_y = -1;
        for (int test_y = gy - 1; test_y >= 0; --test_y) {
            if (table_get_static_only(gx, test_y, gz) >= 0) {
                support_y = test_y;
                break;
            }
        }

        int target_bottom_y = (support_y >= 0) ? (support_y + 1) : 0;
        int gap = gy - target_bottom_y;

        // Only bridge realistic foundation gaps (1 to 3 voxels: e.g. missed stylobate tiers,
        // courtyard depressions, or foundation steps). Do not fill tall rooms or corridors.
        if (gap >= 1 && gap <= 3) {
            for (int fill_y = gy - 1; fill_y >= target_bottom_y; --fill_y) {
                add_static_voxel_at_grid(gx, fill_y, gz, voxels[i].color, voxels[i].type);
            }
        }
    }
}

// Scan static voxels that lack support directly below but have diagonal contact below,
// and insert an interstitial support voxel to heal the seam into a solid 6-connected load path.
static void heal_structural_seams(void) {
    for (int pass = 0; pass < 2; ++pass) {
        int initial_count = voxel_count;
        for (int i = 0; i < initial_count; ++i) {
            if (voxels[i].simulate) continue;
            int gx = voxels[i].gx;
            int gy = voxels[i].gy;
            int gz = voxels[i].gz;
            if (gy <= 0) continue; // Bedrock level or below

            // Check if directly supported from below (6-connectivity)
            if (table_get_static_only(gx, gy - 1, gz) >= 0) continue;

            // Check 8 horizontal and diagonal neighbors on the layer below
            bool has_support_below =
                (table_get_static_only(gx + 1, gy - 1, gz) >= 0) ||
                (table_get_static_only(gx - 1, gy - 1, gz) >= 0) ||
                (table_get_static_only(gx, gy - 1, gz + 1) >= 0) ||
                (table_get_static_only(gx, gy - 1, gz - 1) >= 0) ||
                (table_get_static_only(gx + 1, gy - 1, gz + 1) >= 0) ||
                (table_get_static_only(gx - 1, gy - 1, gz + 1) >= 0) ||
                (table_get_static_only(gx + 1, gy - 1, gz - 1) >= 0) ||
                (table_get_static_only(gx - 1, gy - 1, gz - 1) >= 0);

            if (has_support_below) {
                add_static_voxel_at_grid(gx, gy - 1, gz, voxels[i].color, voxels[i].type);
            }
        }
    }
}

// Build static demo cube of voxels
#include "foundry_arena.inc"
#include "crosscut_arena.inc"
static void buildDemo(void) {
    if(gameMode==GAME_MODE_FIREFIGHT && (firefightFoundry||firefightPractice)) {
        current_sanctum_plan_valid=false;
        buildFoundryHoldout(); rebuild_glue_constraints(); return;
    }
    if (currentWorldType == WORLD_TYPE_CROSSCUT) {
        buildCrosscut(); rebuild_glue_constraints(); return;
    }
    if (currentWorldType == WORLD_TYPE_GREEK_TEMPLE) {
        buildGreekTempleWorld(templeSeed, templeTargetStage);
    } else if (currentWorldType == WORLD_TYPE_MEGALITH) {
        buildMegalithWorld(megalithSeed, megalithArchetype, megalithTargetStage);
    } else if (currentWorldType == WORLD_TYPE_HYPERBOREAN) {
        buildHyperboreanWorld(hyperSeed, hyperTargetStage);
    } else if (currentWorldType == WORLD_TYPE_FORERUNNER) {
        buildForerunnerWorld(forerunnerSeed, forerunnerArchetype, forerunnerTargetStage);
    } else if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
        buildUnifiedSanctumWorld(sanctumSeed, sanctumGrowthSteps);
    } else if (currentWorldType == WORLD_TYPE_BLOOD) {
        buildBloodWorld();
    } else if (currentWorldType == WORLD_TYPE_PROCEDURAL) {
        buildProceduralWorld();
    } else {
        buildTestWorld();
    }
    ground_structural_pillars();
    heal_structural_seams();
    rebuild_glue_constraints();
}


static int first_voxel_hit(Ray ray, float t_max, int ignore_id);
static bool first_voxel_hit_detailed(Ray ray, float t_max, int ignore_id,
                                     bool static_only, VoxelHit *out_hit);
static bool first_voxel_hit_detailed_ex(Ray ray, float t_max, int ignore_id,
                                        bool static_only, int ignore_goliath_owner,
                                        VoxelHit *out_hit);
static int find_goliath_harvest_voxel(const Player *bot, float *out_dist_sq);
static bool first_swept_voxel_hit(Ray ray, float t_max, int ignore_id,
                                  VoxelHit *out_hit);
static void UpdateKdRatio(int player_index);
static Vector3 pick_player_spawn(int player_index);
static int brush_extent_for_voxel(const Voxel *v);
static float player_max_matter(const Player *p);
static void add_player_matter(Player *p, float amount);
static int player_points(const Player *p);
static int player_bullet_damage(int attacker_index);
static Color scale_color(Color c, float scale, unsigned char alpha);
static void draw_melee_arm_world(int player_index);
static void update_points_animation(float dt);
static Color player_palette_color(int index);
static Vector3 player_hand_position(const Player *p);
static Vector3 player_forward(const Player *p);
static bool find_world_build_plane_hit(const Ray *ray,
                                       int min_g, int max_g, int max_y,
                                       int *out_anchorX, int *out_anchorY, int *out_anchorZ,
                                       int *out_nx, int *out_ny, int *out_nz);

// Reset game: players and voxels
// Pickups
#define MAX_PICKUPS 96
#define PICKUP_RESPAWN_TIME 30.0f
#define PICKUP_VOID_RESPAWN_TIME 300.0f
#define PICKUP_SIZE 0.4f

typedef enum {
    PICKUP_AMMO,
    PICKUP_HEALTH,
    PICKUP_VOID,
    PICKUP_DYNAMIC_SHOT,
    PICKUP_GOLD_TETHER,
    PICKUP_GRENADE,
    PICKUP_SHOTGUN, PICKUP_CUTTER, PICKUP_RAILGUN, PICKUP_ROCKET,
    PICKUP_SWORD, PICKUP_ADHESIVE, PICKUP_REINFORCED,
    PICKUP_GLOB, PICKUP_GLOCK, PICKUP_DMR, PICKUP_BLACK_HOLE, PICKUP_IGLOO, PICKUP_SHIELD_REGEN,
    PICKUP_TYPE_COUNT
} PickupType;

typedef struct {
    Vector3 pos;
    bool active;
    bool droppedMatter;
    float respawnTimer;
    float bobTimer;
    PickupType type;
} Pickup;

static Pickup pickups[MAX_PICKUPS];
#include "creative_map.h"
static const char *pickup_type_label(PickupType type) {
    switch (type) {
        case PICKUP_AMMO: return "Matter";
        case PICKUP_HEALTH: return "Health";
        case PICKUP_VOID: return "Void";
        case PICKUP_DYNAMIC_SHOT: return "Voxel launcher";
        case PICKUP_GOLD_TETHER: return "Upgraded tether";
        case PICKUP_GRENADE: return "Grenade";
        case PICKUP_SHOTGUN:return "Shotgun";case PICKUP_CUTTER:return "Cutter";
        case PICKUP_RAILGUN:return "Railgun";case PICKUP_ROCKET:return "Rocket";
        case PICKUP_SWORD:return "Sword";case PICKUP_ADHESIVE:return "Adhesive";case PICKUP_REINFORCED:return "Reinforced";
        case PICKUP_GLOB:return "Glob";case PICKUP_GLOCK:return "Glock";case PICKUP_DMR:return "DMR";case PICKUP_BLACK_HOLE:return "Black hole";case PICKUP_IGLOO:return "Igloo";case PICKUP_SHIELD_REGEN:return "Shield Regenerator";
        default: return "Unknown";
    }
}

static Color creative_block_palette(int index) {
    static const Color colors[] = {
        { 255, 80, 80, 255 },
        { 80, 255, 140, 255 },
        { 90, 170, 255, 255 },
        { 255, 210, 90, 255 },
        { 200, 120, 255, 255 },
        { 255, 140, 60, 255 }
    };
    int count = (int)(sizeof(colors) / sizeof(colors[0]));
    if (count <= 0) {
        return (Color){ 200, 200, 200, 255 };
    }
    int idx = index % count;
    if (idx < 0) idx += count;
    return colors[idx];
}

static void clear_pickups(void) {
    for (int i = 0; i < MAX_PICKUPS; ++i) {
        pickups[i] = (Pickup){ .pos = { 0.0f, -10.0f, 0.0f }, .type = PICKUP_AMMO };
    }
}

static void clear_world_voxels(void) {
    memset(playerSupport,0,sizeof(playerSupport));
    trapLabCase=LAB_NONE;
    golem_physics_reset();
    foundry_traps_reset();
    memset(tetherTag,0,sizeof(tetherTag));memset(tetherHoldClusterTag,0,sizeof(tetherHoldClusterTag));
    memset(weakTethers,0,sizeof(weakTethers));
    static_cache_reset();
    support_cache_reset();
    regeneration_reset();
    recycleQueueHead = recycleQueueTail = recycleQueueCount = recycleFrameCounter = 0;
    recycleTickRemainder = 0;
    recycleUpdateCounter = 0;
    voxel_count = 0;
    memset(goldReleaseGraceFrames, 0, sizeof(goldReleaseGraceFrames));
    goldReleaseGraceActiveCount = 0;
    tetherThrowCcdActiveCount = 0;
    pendingTetherImpactCount = 0;
    reset_particle_pool();
    staticBeliefsInitialized = false;
    staticBeliefsForceFullRefresh = false;
    staticBeliefDirtyCount = 0;
    dynamicGlueClustersInitialized = false;
    memset(debugTagBreakLogged, 0, sizeof(debugTagBreakLogged));
    memset(staticBeliefDirty, 0, sizeof(staticBeliefDirty));
    memset(staticBeliefQueued, 0, sizeof(staticBeliefQueued));
    memset(static_table, 0, sizeof(static_table));
    memset(dynamic_table, 0, sizeof(dynamic_table));
    // Clearing the world changes authoritative static occupancy just as much as
    // adding or removing one voxel.  Advance the shared generation so the
    // greedy render mesh, CPU collision patches, and GPU static buffers cannot
    // reuse geometry from the previous gameplay/creative world.
    table_cache_invalidate();
    mark_static_hash_dirty();
    clear_all_chunks();
    meshDirty = true;
    dynamic_voxels_dirty = true;
    dynamic_voxel_count = 0;
    active_voxel_count = 0;
}

static const char *map_slot_path(int slot) {
    static char path[64];
    int s = clampf((float)slot, 0.0f, 2.0f);
    snprintf(path, sizeof(path), "creative_map_slot_%d.map", s + 1);
    return path;
}

static bool save_map_slot(int slot) {
    const char *path = map_slot_path(slot);
    FILE *fp = fopen(path, "w");
    if (!fp) {
        return false;
    }
    fprintf(fp, "FPSMAP1\n");
    int static_count = 0;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (!v->simulate && !v->isBullet) {
            static_count++;
        }
    }
    fprintf(fp, "VOXELS %d\n", static_count);
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (!v->simulate && !v->isBullet) {
            fprintf(fp, "%d %d %d %d %d %d %d %d\n",
                    v->gx, v->gy, v->gz,
                    v->color.r, v->color.g, v->color.b, v->color.a,
                    v->type);
        }
    }
    int pickup_count = 0;
    for (int i = 0; i < MAX_PICKUPS; ++i) {
        if (!pickups[i].droppedMatter && (pickups[i].active || pickups[i].respawnTimer > 0.0f)) {
            pickup_count++;
        }
    }
    fprintf(fp, "PICKUPS %d\n", pickup_count);
    for (int i = 0; i < MAX_PICKUPS; ++i) {
        if (!pickups[i].droppedMatter && (pickups[i].active || pickups[i].respawnTimer > 0.0f)) {
            fprintf(fp, "%.3f %.3f %.3f %d %d %.3f\n",
                    pickups[i].pos.x, pickups[i].pos.y, pickups[i].pos.z,
                    (int)pickups[i].type, pickups[i].active ? 1 : 0,
                    pickups[i].respawnTimer);
        }
    }
    fclose(fp);
    return true;
}

static bool load_map_slot(int slot) {
    const char *path = map_slot_path(slot);
    FILE *fp = fopen(path, "r");
    if (!fp) {
        return false;
    }
    char header[32];
    if (!fgets(header, sizeof(header), fp)) {
        fclose(fp);
        return false;
    }
    if (strncmp(header, "FPSMAP1", 7) != 0) {
        fclose(fp);
        return false;
    }

    clear_world_voxels();
    clear_pickups();

    int voxel_count_in = 0;
    if (fscanf(fp, "VOXELS %d\n", &voxel_count_in) != 1) {
        fclose(fp);
        return false;
    }
    for (int i = 0; i < voxel_count_in; ++i) {
        int gx, gy, gz;
        int r, g, b, a;
        int type = 0;
        if (fscanf(fp, "%d %d %d %d %d %d %d %d\n",
                   &gx, &gy, &gz, &r, &g, &b, &a, &type) != 8) {
            break;
        }
        add_static_voxel_at_grid(gx, gy, gz, (Color){ (unsigned char)r, (unsigned char)g, (unsigned char)b, (unsigned char)a }, type);
    }

    int pickup_count = 0;
    if (fscanf(fp, "PICKUPS %d\n", &pickup_count) == 1) {
        for (int i = 0; i < pickup_count; ++i) {
            float px, py, pz;
            int type, active;
            float respawn;
            if (fscanf(fp, "%f %f %f %d %d %f\n", &px, &py, &pz, &type, &active, &respawn) != 6) {
                break;
            }
            int slot_idx = -1;
            for (int k = 0; k < MAX_PICKUPS; ++k) {
                if (!pickups[k].active && pickups[k].respawnTimer <= 0.0f) {
                    slot_idx = k;
                    break;
                }
            }
            if (slot_idx >= 0) {
                pickups[slot_idx].pos = (Vector3){ px, py, pz };
                pickups[slot_idx].type = (type >= 0 && type < PICKUP_TYPE_COUNT)
                    ? (PickupType)type : PICKUP_AMMO;
                pickups[slot_idx].active = active != 0;
                pickups[slot_idx].respawnTimer = respawn;
                pickups[slot_idx].bobTimer = (float)GetRandomValue(0, 100) / 10.0f;
            }
        }
    }
    fclose(fp);

    rebuild_all_voxel_surfaces();
    init_static_hash();
    meshDirty = true;
    return true;
}

#include "creative_map.inc"

enum { CROSSCUT_QUADRANT_PICKUPS=5, CROSSCUT_PRIZE_SLOT=4*CROSSCUT_QUADRANT_PICKUPS };

static bool crosscut_versus(void) {
    return gameMode==GAME_MODE_DEATHMATCH && currentWorldType==WORLD_TYPE_CROSSCUT && !useCustomMap;
}

static void init_pickups_legacy(void) {
    if(crosscut_versus()){clear_pickups();return;} // Place the match roll after terrain construction.
    if(currentWorldType==WORLD_TYPE_CROSSCUT && !useCustomMap &&
       !(gameMode==GAME_MODE_FIREFIGHT && (firefightFoundry||firefightPractice))) {
        clear_pickups();
        for(int i=0;i<5;i++) {
            pickups[i].pos=i?crosscut_supply_point(i-1):(Vector3){0,1,0};
            pickups[i].active=true;
            pickups[i].type=i?PICKUP_AMMO:PICKUP_GOLD_TETHER;
        }
        return;
    }
    if(gameMode==GAME_MODE_FIREFIGHT && (firefightFoundry||firefightPractice)) {
        clear_pickups();
        for(int i=0;i<4;i++) {
            pickups[i].pos=(Vector3){i<2?-4.0f:4.0f,3.0f,i%2?-3.0f:3.0f};
            pickups[i].active=true; pickups[i].type=i%2?PICKUP_AMMO:PICKUP_HEALTH;
        }
        if(!firefightPractice)for(int i=4;i<8;i++) {
            pickups[i].pos=(Vector3){i<6?-12:12,1,i%2?-12:12};
            pickups[i].active=true;pickups[i].type=i%2?PICKUP_GOLD_TETHER:PICKUP_DYNAMIC_SHOT;
        }
        return;
    }

    if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
        if (!current_sanctum_plan_valid) {
            current_sanctum_plan = generate_unified_sanctum_ex(sanctumSeed, sanctumGrowthSteps, sanctumTopologyMode);
            current_sanctum_plan_valid = true;
            update_current_sanctum_offset();
        }
        clear_pickups();
        for (int i = 0; i < current_sanctum_plan.supply_count && i < MAX_PICKUPS; ++i) {
            float wx = (current_sanctum_plan.supply_points[i].pos.x + 0.5f) * VOXEL_SIZE;
            float wy = (current_sanctum_offset_y + current_sanctum_plan.supply_points[i].pos.y + 0.5f) * VOXEL_SIZE + 0.6f;
            float wz = (current_sanctum_plan.supply_points[i].pos.z + 0.5f) * VOXEL_SIZE;
            pickups[i].pos = (Vector3){ wx, wy, wz };
            pickups[i].active = true;
            pickups[i].respawnTimer = 0.0f;
            pickups[i].bobTimer = (float)GetRandomValue(0, 100) / 10.0f;
            pickups[i].type = (PickupType)current_sanctum_plan.supply_points[i].type;
        }
        return;
    }

    int M = (int)(2.0f * FLOOR_SIZE / VOXEL_SIZE);
    int center = M / 2;
    int map_radius_cells = center - 2;
    int platform_base_height = (int)roundf(0.10f * (float)map_radius_cells);
    if (platform_base_height < 5) platform_base_height = 5;
    float platform_y = (platform_base_height + 0.5f) * VOXEL_SIZE;
    float jump_height = (JUMP_SPEED * JUMP_SPEED) / (2.0f * GRAVITY);
    float pickup_y = platform_y + jump_height + (2.0f * VOXEL_SIZE) + (platform_base_height * VOXEL_SIZE);

    clear_pickups();
    pickups[0].pos = (Vector3){ 0.0f, pickup_y, 0.0f };
    pickups[0].active = true;
    pickups[0].respawnTimer = 0.0f;
    pickups[0].bobTimer = (float)GetRandomValue(0, 100) / 10.0f;
    pickups[0].type = PICKUP_DYNAMIC_SHOT;
    if (currentWorldType == WORLD_TYPE_BLOOD) {
        pickups[1].pos = (Vector3){ 0.0f, 1.0f, 5.0f };
        pickups[1].active = true;
        pickups[1].respawnTimer = 0.0f;
        pickups[1].bobTimer = 0.0f;
        pickups[1].type = PICKUP_GOLD_TETHER;
    }
}

static void init_pickups(void) {init_pickups_legacy();}

static float matter_drop_height(Vector3 pos) {
    pos.y = fmaxf(pos.y, .8f);
    VoxelHit hit;
    if (first_voxel_hit_detailed((Ray){ pos, { 0, -1, 0 } }, pos.y, -1, true, &hit)) {
        return pos.y - hit.t + .8f;
    }
    return .8f;
}

static void drop_enemy_matter(Vector3 pos) {
    int slot = -1;
    for (int i = 0; i < MAX_PICKUPS; ++i) {
        Pickup *p = &pickups[i];
        if (!p->active && p->respawnTimer <= 0.0f) {
            slot = i;
            break;
        }
        if (p->droppedMatter && (slot < 0 || p->bobTimer > pickups[slot].bobTimer)) slot = i;
    }
    if (slot < 0) return;
    pos = world_wrap(pos);
    if (!worldPeriodic) {
        float limit = FLOOR_SIZE - PLAYER_RADIUS;
        pos.x = clampf(pos.x, -limit, limit);
        pos.z = clampf(pos.z, -limit, limit);
    }
    pos.y = matter_drop_height(pos);
    pickups[slot] = (Pickup){ .pos = pos, .active = true, .droppedMatter = true, .type = PICKUP_AMMO };
}

static void update_pickups(float dt) {
    if(fp_active())for(int n=0;n<MAX_PICKUPS;n++)if(pickups[n].type!=PICKUP_HEALTH && pickups[n].type!=PICKUP_AMMO && pickups[n].type!=PICKUP_GRENADE)pickups[n].active=false,pickups[n].respawnTimer=0;
    clarity_supply_update();
    for (int i = 0; i < MAX_PICKUPS; i++) {
        Pickup *p = &pickups[i];

        if (i==CROSSCUT_PRIZE_SLOT && crosscut_versus() && crosscutCenterTrap>=0 && crosscutCenterTrap<foundryTrapCount &&
            foundryTraps[crosscutCenterTrap].active && (p->active || p->respawnTimer>0)) {
            // Keep the prize on its pedestal while the slab falls and regenerates.
            p->active=false;
            p->respawnTimer=fmaxf(.01f,p->respawnTimer-dt);
            continue;
        }
        if (!p->active) {
            if (p->respawnTimer <= 0.0f) continue;
            p->respawnTimer -= dt;
            if (p->respawnTimer <= 0.0f) {
                if(clarity_crosscut() && !useCustomMap && !clarity_supply_clear(p->pos)){p->respawnTimer=.5f;continue;}
                p->active = true;
                p->respawnTimer = 0.0f;
            }
            continue;
        }

        p->bobTimer += dt;
        if (p->droppedMatter) {
            if (p->bobTimer >= FP_DROP_SECONDS) {
                p->active = false;
                continue;
            }
            p->pos.y = matter_drop_height(p->pos);
        }

        for (int j = 0; j < activePlayers; j++) {
            Player *pl = &players[j];
            if(pl->respawn_timer>0 || (p->type==PICKUP_GRENADE && is_player_bot(j)))continue;
            Vector3 delta = v_sub(p->pos, pl->pos);
            if (p->droppedMatter) delta = world_wrap(delta);
            delta.y += sinf(p->bobTimer * 2.0f) * 0.2f;
            float distSq = v_dot(delta, delta);
            
            float hitRad = PLAYER_RADIUS + PICKUP_SIZE;
            if (p->type == PICKUP_VOID) hitRad += 1.0f; // Larger hitbox for void

            if (distSq < hitRad*hitRad) {
                if ((p->type == PICKUP_GOLD_TETHER && pl->goldTetherCharged) || (p->type==PICKUP_DYNAMIC_SHOT && pl->dynamicShotActive)) continue;
                if((p->type==PICKUP_AMMO || p->type==PICKUP_HEALTH) && ex_suppressed(j))continue;
                if(p->type==PICKUP_BLACK_HOLE||p->type==PICKUP_IGLOO){if(!ex_grenade_pickup(j,p->type==PICKUP_BLACK_HOLE?GRENADE_GRAVITY:GRENADE_IGLOO))continue;p->active=false;p->respawnTimer=p->type==PICKUP_BLACK_HOLE?60:30;play_sfx(SFX_SHIELD);break;}
                if(p->type==PICKUP_GRENADE && !ex_refill_grenades(j))continue;
                if((eq_pickup_kind(p->type)>=0 || p->type==PICKUP_SHIELD_REGEN) && !(is_player_bot(j)&&p->type==PICKUP_DYNAMIC_SHOT)){if(!eq_pickup(j,p->type,false))continue;p->active=false;p->respawnTimer=(p->type==PICKUP_RAILGUN||p->type==PICKUP_ROCKET||p->type==PICKUP_DMR)?60:30;play_sfx(SFX_SHIELD);break;}
                // Collect
                if (p->type == PICKUP_AMMO) {
                    if (p->droppedMatter && (j >= firefightHumans || combatantLife[j] != LIFE_ALIVE ||
                                             pl->matter >= player_max_matter(pl))) continue;
                    add_player_matter(pl, 25.0f);
                    play_sfx(SFX_SHIELD); 
                    if(!p->droppedMatter && currentWorldType!=WORLD_TYPE_CROSSCUT && !(gameMode==GAME_MODE_FIREFIGHT && firefightFoundry))grenadeInventory[j]=clampi(grenadeInventory[j]+1,0,2);
                } else if(p->type==PICKUP_GRENADE) {
                    // All available grenade types were refilled above.
                    play_sfx(SFX_SHIELD);
                } else if (p->type == PICKUP_HEALTH) {
                    add_player_matter(pl, 50.0f);
                    play_sfx(SFX_SHIELD);
                } else if (p->type == PICKUP_VOID) {
                    pl->invuln_timer = fmaxf(pl->invuln_timer, VOID_INVULN_DURATION);
                    activate_all_static_voxels(j);
                    play_sfx(SFX_WIN); // Special sound
                } else if (p->type == PICKUP_DYNAMIC_SHOT) {
                    pl->dynamicShotActive = true;
                    play_sfx(SFX_SHIELD);
                } else if (p->type == PICKUP_GOLD_TETHER) {
                    pl->goldTetherCharged = true;
                    play_sfx(SFX_SHIELD);
                }
                
                p->active = false;
                if (!p->droppedMatter) p->respawnTimer = (p->type == PICKUP_VOID) ? PICKUP_VOID_RESPAWN_TIME : PICKUP_RESPAWN_TIME;
                break;
            }
        }
    }
}

static void draw_pickup_models(Camera cam,WeaponRenderPass pass) {
    for(int n=0;n<MAX_PICKUPS;n++) {
        Pickup *p=&pickups[n];
        if(!periodic_visible(p->pos,2))continue;
        if(!p->active || (eq_pickup_kind(p->type)<0 && p->type!=PICKUP_GOLD_TETHER && p->type!=PICKUP_SHIELD_REGEN))continue;
        Vector3 pos=p->pos;pos.y+=sinf(p->bobTimer*2)*.2f;
        if(p->type==PICKUP_SHIELD_REGEN){eq_shield_pickup(pos,p->bobTimer,pass);continue;}
        if(eq_pickup_kind(p->type)>=0){WeaponVisual vis={.shot_time=-1000,.charge=.8f,.activity=1};Matrix m=MatrixMultiply(MatrixScale(.4f,.4f,.4f),MatrixRotateY(p->bobTimer*.65f));m=MatrixMultiply(m,MatrixTranslate(pos.x,pos.y,pos.z));weapon_draw((WeaponPose){.kind=eq_pickup_kind(p->type),.transform=m},&vis,cam.position,p->bobTimer,false,pass);}else weapon_draw_pickup(false,pos,cam.position,p->bobTimer,pass);
    }
}

static void draw_pickups(Camera cam) {
    Color dewGreen = (Color){ 100, 255, 0, 200 };
    Color healthRed = (Color){ 230, 40, 40, 200 };
    Color voidBlack = (Color){ 10, 10, 10, 255 };
    Color voidRing = (Color){ 255, 165, 0, 255 }; // Orange
    for (int i = 0; i < MAX_PICKUPS; i++) {
        if (!pickups[i].active || !periodic_visible(pickups[i].pos,2)) continue;

        Pickup *p = &pickups[i];
        float bobOffset = sinf(p->bobTimer * 2.0f) * 0.2f;
        Vector3 drawPos = { p->pos.x, p->pos.y + bobOffset, p->pos.z };

        if(p->type==PICKUP_SHIELD_REGEN){eq_shield_pickup(drawPos,p->bobTimer,WEAPON_COLOR);continue;}
        if(p->type==PICKUP_GRENADE){DrawCube(drawPos,.4f,.5f,.4f,ORANGE);DrawCubeWires(drawPos,.44f,.54f,.44f,YELLOW);continue;}
        DrawCircle3D(v_add(p->pos,(Vector3){0,-.6f,0}),.6f,(Vector3){1,0,0},90,Fade(SKYBLUE,.5f));
        if(eq_pickup_kind(p->type)>=0 || p->type==PICKUP_GOLD_TETHER) {
            if(eq_pickup_kind(p->type)>=0){WeaponVisual vis={.shot_time=-1000,.charge=.8f,.activity=1};Matrix m=MatrixMultiply(MatrixScale(.4f,.4f,.4f),MatrixRotateY(p->bobTimer*.65f));m=MatrixMultiply(m,MatrixTranslate(drawPos.x,drawPos.y,drawPos.z));weapon_draw((WeaponPose){.kind=eq_pickup_kind(p->type),.transform=m},&vis,cam.position,p->bobTimer,false,WEAPON_COLOR);}else weapon_draw_pickup(false,drawPos,cam.position,p->bobTimer,WEAPON_COLOR);
            continue;
        }
        rlPushMatrix();
        rlTranslatef(drawPos.x, drawPos.y, drawPos.z);

        if (p->type == PICKUP_AMMO) {
            // Ammo: Spinning Diamond
            rlRotatef(p->bobTimer * 90.0f, 0, 1, 0); 
            rlRotatef(45.0f, 1, 0, 1); 
            DrawCube((Vector3){0,0,0}, PICKUP_SIZE, PICKUP_SIZE, PICKUP_SIZE, dewGreen);
            DrawCubeWires((Vector3){0,0,0}, PICKUP_SIZE, PICKUP_SIZE, PICKUP_SIZE, WHITE);
            
            // Shining lines
            rlBegin(RL_LINES);
            rlColor4ub(255, 255, 255, 150);
            int numLines = 12;
            float lineLen = PICKUP_SIZE * 2.5f;
            float t = p->bobTimer * 2.0f;
            for (int k = 0; k < numLines; k++) {
                float angle = ((float)k / (float)numLines) * PI * 2.0f + t;
                rlVertex3f(0.0f, 0.0f, 0.0f);
                rlVertex3f(sinf(angle) * lineLen, 0.0f, cosf(angle) * lineLen);
            }
            rlEnd();
        } else if (p->type == PICKUP_HEALTH) {
            // Health: Red Sphere + Orbiting mini spheres
            DrawSphere((Vector3){0,0,0}, PICKUP_SIZE * 0.6f, healthRed);
            DrawSphereWires((Vector3){0,0,0}, PICKUP_SIZE * 0.65f, 8, 8, Fade(WHITE, 0.5f));
            
            // Orbiting spheres
            int numOrbits = 3;
            float orbitRadius = PICKUP_SIZE * 1.2f;
            float t = p->bobTimer * 3.0f;
            for (int k = 0; k < numOrbits; k++) {
                float angle = ((float)k / (float)numOrbits) * PI * 2.0f + t;
                // Inclined orbits
                float ox = sinf(angle) * orbitRadius;
                float oz = cosf(angle) * orbitRadius;
                float oy = sinf(angle * 2.0f) * (orbitRadius * 0.3f);
                
                DrawSphere((Vector3){ox, oy, oz}, PICKUP_SIZE * 0.2f, healthRed);
            }
        } else if (p->type == PICKUP_VOID) {
            // Void: Black Sphere
            DrawSphere((Vector3){0,0,0}, PICKUP_SIZE * 1.5f, voidBlack);
            DrawSphereWires((Vector3){0,0,0}, PICKUP_SIZE * 1.5f, 8, 8, LIGHTGRAY);
            
            // Billboarded Orange Ring
            rlPushMatrix();
                // Get rotation part of view matrix to face camera
                Matrix mat = MatrixInvert(GetCameraMatrix(cam));
                // Only use rotation
                mat.m12 = 0; mat.m13 = 0; mat.m14 = 0;
                rlMultMatrixf(MatrixToFloat(mat));
                
                // Draw Ring
                rlBegin(RL_QUADS);
                rlColor4ub(voidRing.r, voidRing.g, voidRing.b, voidRing.a);
                float rInner = PICKUP_SIZE * 1.6f;
                float rOuter = PICKUP_SIZE * 1.8f;
                int segs = 32;
                for (int k=0; k<segs; k++) {
                    float a1 = ((float)k/(float)segs)*2.0f*PI;
                    float a2 = ((float)(k+1)/(float)segs)*2.0f*PI;
                    rlVertex3f(cosf(a1)*rInner, sinf(a1)*rInner, 0);
                    rlVertex3f(cosf(a1)*rOuter, sinf(a1)*rOuter, 0);
                    rlVertex3f(cosf(a2)*rOuter, sinf(a2)*rOuter, 0);
                    rlVertex3f(cosf(a2)*rInner, sinf(a2)*rInner, 0);
                }
                rlEnd();
            rlPopMatrix();
        }

        rlPopMatrix();
    }
}

static void reset_players_for_creative(void) {
    activePlayers = 2;
    for (int i = 0; i < MAX_PLAYERS; ++i) {
        players[i].pos = (Vector3){ 0.0f, BASE_EYE_HEIGHT + 3.0f, 0.0f };
        players[i].death_pos = players[i].pos;
        players[i].yaw = 0.0f;
        players[i].pitch = 0.0f;
        players[i].death_yaw = players[i].yaw;
        players[i].yaw_vel = 0.0f;
        players[i].pitch_vel = 0.0f;
        players[i].vel = (Vector3){0,0,0};
        players[i].onGround = false;
        players[i].kills = 0;
        players[i].debrisKills = 0;
        players[i].deaths = 0;
        UpdateKdRatio(i);
        players[i].matter = players[i].matterMax;
        players[i].isExposed = false;
        players[i].last_damage_time = -1000.0f;
        players[i].last_shot_time = -1000.0f;
        weapon_visual_reset(&weaponVisuals[i]);
        players[i].last_melee_time = -1000.0f;
        players[i].last_build_time = -1000.0f;
        players[i].invuln_timer = 0.0f;
        players[i].respawn_timer = 0.0f;
        players[i].last_points = 0;
        players[i].points_update_timer = 0.0f;
        players[i].points_jiggle_phase = 0.0f;
        players[i].matter_flash_timer = 0.0f;
        players[i].exposed_flash_timer = 0.0f;
        players[i].tetherHolding = false;
        players[i].goldTetherCharged = false;
        players[i].goldTetherHolding = false;
        players[i].netGoldTetherVisualActive = false;
        players[i].tetherVoxel = -1;
        players[i].tetherVoxelIdentity = 0;
        players[i].meleeKnockbackActive = false;
        players[i].meleeSwingActive = false;
        players[i].meleeSwingHitApplied = false;
        players[i].meleeSwingStartTime = -1000.0f;
        players[i].dynamicShotActive = false;
    }
}

static void ResetCreative(void) {
    worldPeriodic=false;
    worldFloorHalfSize=20.0f;
    creativeModeActive = true;
    for (int i = 0; i < MAX_PLAYERS; ++i) {
        creativeBrushSpan[i] = 3;
        creativePickupType[i] = PICKUP_DYNAMIC_SHOT;
        creativeBlockColorIndex[i] = 0;
        creativeHelpVisible[i] = true;
    }
    clear_world_voxels();
    clear_pickups();
    reset_players_for_creative();
    rebuild_all_voxel_surfaces();
    rebuild_static_hash_if_dirty();
    meshDirty = true;
    ce_begin();
}

static void ResetGame(void) {
    ffend_reset();
    ducks_reset();
    fp_new_run();
    memset(holograms,0,sizeof(holograms));hologramReceiveTick=0;
    clarity_reset();
    eq_reset_all();equipmentLab=false;labPrototype=true;
    enemy_cleanup(true);
    worldFloorHalfSize=(!useCustomMap && (currentWorldType==WORLD_TYPE_CROSSCUT ||
        (gameMode==GAME_MODE_FIREFIGHT && (firefightFoundry||firefightPractice))))?32.0f:20.0f;
    if(gameMode==GAME_MODE_FIREFIGHT && (firefightFoundry||firefightPractice))worldFloorHalfSize=40.0f;
    worldPeriodicDisabled=getenv("FPS_BOUNDED_WORLD")!=NULL;
    worldPeriodic=!worldPeriodicDisabled && !useCustomMap && !enemyLab &&
        ((gameMode==GAME_MODE_FIREFIGHT && firefightFoundry && !firefightPractice) ||
         (gameMode==GAME_MODE_DEATHMATCH && currentWorldType==WORLD_TYPE_CROSSCUT));

    if(netTransport.role==NET_ROLE_OFFLINE && gameMode!=GAME_MODE_FIREFIGHT) activePlayers=clamp_active_players(multiplayerActivePlayers);
    creativeModeActive = false;
    winnerId = -1;
    pbdTimeAccumulator = 0.0f;
    init_confetti();
    init_pickups();
    // init players
    for (int i = 0; i < MAX_COMBATANTS; i++) {
        ai_reset(i);
        combatantLife[i]=LIFE_ALIVE; combatantTeam[i]=i;
        players[i].pos = pick_player_spawn(i);
        players[i].death_pos = players[i].pos;
        players[i].yaw = atan2f(players[i].pos.x, players[i].pos.z) * RAD2DEG;
        players[i].pitch = 0;
        players[i].death_yaw = players[i].yaw;
        players[i].yaw_vel = 0;
        players[i].pitch_vel = 0;
        players[i].vel = (Vector3){0,0,0};
        players[i].onGround = true;
        players[i].kills = 0;
        players[i].debrisKills = 0;
        players[i].deaths = 0;
        UpdateKdRatio(i);
        players[i].enemyType = ENEMY_TYPE_STANDARD;
        players[i].contactDamageTimer = 0.0f;
        players[i].matterMax = MATTER_MAX_DEFAULT;
        players[i].matter = players[i].matterMax;
        players[i].isExposed = false;
        players[i].last_damage_time = -1000.0f;
        players[i].last_shot_time = -1000.0f;
        weapon_visual_reset(&weaponVisuals[i]);
        players[i].last_melee_time = -1000.0f;
        players[i].last_build_time = -1000.0f;
        players[i].invuln_timer = 0.0f;
        players[i].respawn_timer = 0.0f;
        players[i].last_points = player_points(&players[i]);
        players[i].points_update_timer = 0.0f;
        players[i].points_jiggle_phase = 0.0f;
        players[i].matter_flash_timer = 0.0f;
        players[i].exposed_flash_timer = 0.0f;
        players[i].tetherHolding = false;
        players[i].goldTetherCharged = false;
        players[i].goldTetherHolding = false;
        players[i].netGoldTetherVisualActive = false;
        players[i].tetherVoxel = -1;
        players[i].tetherVoxelIdentity = 0;
        players[i].meleeKnockbackActive = false;
        players[i].meleeSwingActive = false;
        players[i].meleeSwingHitApplied = false;
        players[i].meleeSwingStartTime = -1000.0f;
        players[i].dynamicShotActive = false;
        goliathStates[i].count = 0;
    }
    clear_world_voxels();
    // build static blocks
    buildDemo();
    rebuild_all_voxel_surfaces();
    init_static_hash();
    clarity_supply_layout();
    if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
        init_pickups();
        for (int i = 0; i < MAX_COMBATANTS; i++) {
            players[i].pos = pick_player_spawn(i);
            players[i].death_pos = players[i].pos;
            if (i == 0 && current_sanctum_plan.spawn_point_count > 0) {
                players[i].yaw = current_sanctum_plan.spawn_points[0].yaw;
            }
        }
    }
    //rebuild_glue_constraints();
    meshDirty = true;

    if (useCustomMap) {
        if(cmSelectedPath[0] || cmTesting)cm_load_selected();else load_map_slot(creativeMapSlot);
        for(int n=0;n<MAX_PLAYERS;n++){players[n].pos=pick_player_spawn(n);float yaw=players[n].yaw;Vector3 pos;if(cm_spawn(CM_PLAYER,n,&pos,&yaw)){players[n].pos=pos;players[n].yaw=yaw;}players[n].death_pos=players[n].pos;}
    }

    if(currentWorldType==WORLD_TYPE_CROSSCUT && !useCustomMap && gameMode==GAME_MODE_DEATHMATCH) {
        crosscutSpawnCursor=0; crosscutInitialSpawns=true;
        for(int i=0;i<activePlayers;i++) players[i].respawn_timer=9999;
        for(int i=0;i<activePlayers;i++) {
            players[i].pos=pick_player_spawn(i);
            players[i].death_pos=players[i].pos;
            int sector=activePlayers==2?i*2:i;
            Vector3 exitDirection=crosscut_rotate((Vector3){1,0,0},sector%4);
            players[i].yaw=atan2f(-exitDirection.x,-exitDirection.z)*RAD2DEG;
            players[i].death_yaw=players[i].yaw;
            players[i].respawn_timer=0;
        }
        crosscutInitialSpawns=false;
    }

    if (gameMode == GAME_MODE_FIREFIGHT) {
        if (netTransport.role != NET_ROLE_CLIENT) {
            int humans = clamp_active_players(multiplayerActivePlayers);
            if(netTransport.role==NET_ROLE_HOST){humans=1;for(int n=0;n<MAX_PLAYERS;n++)if(netPlayerPresent[n])humans=n+1;}
            if (humans < 1) {
                humans = 1;
            }
            firefightHumans = humans;
            activePlayers = MAX_COMBATANTS;
            for (int p=0;p<MAX_COMBATANTS;p++) {
                combatantTeam[p] = p<MAX_PLAYERS ? 0 : 1;
                combatantLife[p] = p<humans ? LIFE_ALIVE : LIFE_UNUSED;
                players[p].respawn_timer = p<humans ? 0.0f : 9999.0f;
                playerInput[p] = p<humans ? multiplayerPlayerInput[p] : INPUT_TYPE_BOT_EASY;
                if(p<humans && is_player_bot(p)) playerInput[p]=INPUT_TYPE_GAMEPAD;
            }
        }
        reset_firefight_match();
    } else {
        if (netTransport.role == NET_ROLE_OFFLINE) {
            activePlayers = clamp_active_players(multiplayerActivePlayers);
            for (int p = 0; p < MAX_PLAYERS; ++p) {
                playerInput[p] = multiplayerPlayerInput[p];
            }
        }
        firefightWaveBannerTimer = 0.0f;
    }
}

static void creative_place_voxels(int player_idx) {
    Player *p = &players[player_idx];
    Vector3 dir = player_forward(p);
    Ray ray = { p->pos, dir };
    int hit_id = first_voxel_hit(ray, CREATIVE_RAY_RANGE, -1);
    int min_g = (int)ceilf((-FLOOR_SIZE / VOXEL_SIZE) - 0.5f);
    int max_g = (int)floorf((FLOOR_SIZE / VOXEL_SIZE) - 0.5f);
    int max_y = (int)floorf((FLOOR_SIZE * 2.0f) / VOXEL_SIZE - 1.0f);
    int anchorX = 0;
    int anchorY = 0;
    int anchorZ = 0;
    int nx = 0;
    int ny = 0;
    int nz = 0;

    if (hit_id >= 0 && hit_id < voxel_count) {
        Voxel *hit = &voxels[hit_id];
        anchorX = hit->gx;
        anchorY = hit->gy;
        anchorZ = hit->gz;
        Vector3 ray_dir = ray.direction;
        float ax = fabsf(ray_dir.x);
        float ay = fabsf(ray_dir.y);
        float az = fabsf(ray_dir.z);
        if (ax >= ay && ax >= az) {
            nx = (ray_dir.x >= 0.0f) ? -1 : 1;
        } else if (ay >= az) {
            ny = (ray_dir.y >= 0.0f) ? -1 : 1;
        } else {
            nz = (ray_dir.z >= 0.0f) ? -1 : 1;
        }
    } else {
        if (!find_world_build_plane_hit(&ray, min_g, max_g, max_y,
                                        &anchorX, &anchorY, &anchorZ,
                                        &nx, &ny, &nz)) {
            return;
        }
    }

    int brushExtent = clampi(creativeBrushSpan[player_idx], CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
    int halfBrush = brushExtent / 2;
    int anchorBaseX = anchorX - halfBrush;
    int anchorBaseY = anchorY - halfBrush;
    int anchorBaseZ = anchorZ - halfBrush;
    int faceShift = halfBrush + 1;
    int targetX = anchorBaseX + (nx * faceShift);
    int targetY = anchorBaseY + (ny * faceShift);
    int targetZ = anchorBaseZ + (nz * faceShift);
    int minx = targetX;
    int maxx = targetX + brushExtent - 1;
    int miny = targetY;
    int maxy = targetY + brushExtent - 1;
    int minz = targetZ;
    int maxz = targetZ + brushExtent - 1;

    if (maxy < 0) {
        return;
    }
    if (miny < 0) {
        miny = 0;
    }
    if (!worldPeriodic && (maxx < min_g || minx > max_g || maxz < min_g || minz > max_g)) {
        return;
    }
    if (!worldPeriodic) {
        if (minx < min_g) minx = min_g;
        if (maxx > max_g) maxx = max_g;
        if (minz < min_g) minz = min_g;
        if (maxz > max_g) maxz = max_g;
    }
    if (maxy > max_y) maxy = max_y;

    int placed = 0;
    Color c = creative_block_palette(creativeBlockColorIndex[player_idx]);
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                if (occupied(x, y, z)) {
                    continue;
                }
                int idx_added = add_static_voxel_at_grid(x, y, z, c, 0);
                if (idx_added >= 0) {
                    mark_surface(idx_added);
                    mark_surface_neighbors(voxels[idx_added].pos);
                    placed++;
                }
            }
        }
    }
    if (placed > 0) {
        rebuild_all_voxel_surfaces();
        init_static_hash();
        meshDirty = true;
    }
}

static void creative_remove_voxels(int player_idx) {
    Player *p = &players[player_idx];
    Vector3 dir = player_forward(p);
    Ray ray = { p->pos, dir };
    int hit_id = first_voxel_hit(ray, CREATIVE_RAY_RANGE, -1);
    if (hit_id < 0 || hit_id >= voxel_count) {
        return;
    }
    Voxel *hit = &voxels[hit_id];
    int brushExtent = clampi(creativeBrushSpan[player_idx], CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
    int halfBrush = brushExtent / 2;
    int minx = hit->gx - halfBrush;
    int maxx = minx + brushExtent - 1;
    int miny = hit->gy - halfBrush;
    int maxy = miny + brushExtent - 1;
    int minz = hit->gz - halfBrush;
    int maxz = minz + brushExtent - 1;
    bool removed_dynamic = remove_dynamic_voxels_in_region(minx, maxx, miny, maxy, minz, maxz);
    remove_static_voxels_in_region(minx, maxx, miny, maxy, minz, maxz);
    recycle_queue_remove_region(minx, maxx, miny, maxy, minz, maxz);
    activate_static_voxels_near_region(minx, maxx, miny, maxy, minz, maxz, player_idx);
    if (removed_dynamic) {
        rebuild_voxel_hash();
    }
    rebuild_all_voxel_surfaces();
    init_static_hash();
    meshDirty = true;
}

static void creative_place_pickup(int player_idx) {
    Player *p = &players[player_idx];
    Vector3 dir = player_forward(p);
    Ray ray = { p->pos, dir };
    int hit_id = first_voxel_hit(ray, CREATIVE_RAY_RANGE, -1);
    Vector3 pos = v_add(p->pos, v_mul(dir, 4.0f));
    if (hit_id >= 0 && hit_id < voxel_count) {
        Voxel *hit = &voxels[hit_id];
        pos = v_add(hit->pos, v_mul(dir, VOXEL_SIZE * 0.8f));
    }
    int slot = -1;
    for (int i = 0; i < MAX_PICKUPS; ++i) {
        if (!pickups[i].active && pickups[i].respawnTimer <= 0.0f) {
            slot = i;
            break;
        }
    }
    if (slot < 0) {
        slot = 0;
    }
    pickups[slot] = (Pickup){ .pos = pos, .active = true,
        .bobTimer = (float)GetRandomValue(0, 100) / 10.0f, .type = (PickupType)creativePickupType[player_idx] };
}

static void creative_remove_pickup(int player_idx) {
    Player *p = &players[player_idx];
    float best = 2.0f * 2.0f;
    int best_idx = -1;
    for (int i = 0; i < MAX_PICKUPS; ++i) {
        if (!pickups[i].active) {
            continue;
        }
        Vector3 delta = world_delta(pickups[i].pos, p->pos);
        float d2 = v_dot(delta, delta);
        if (d2 < best) {
            best = d2;
            best_idx = i;
        }
    }
    if (best_idx >= 0) {
        pickups[best_idx].active = false;
        pickups[best_idx].respawnTimer = 0.0f;
    }
}

static void creative_activate_structure(int player_idx) {
    Player *p = &players[player_idx];
    Vector3 dir = player_forward(p);
    Ray ray = { p->pos, dir };
    int hit_id = first_voxel_hit(ray, CREATIVE_RAY_RANGE, -1);
    if (hit_id < 0 || hit_id >= voxel_count) {
        return;
    }
    Voxel *hit = &voxels[hit_id];
    if (hit->simulate) {
        return;
    }
    int new_idx = rip_single_static_voxel(hit_id, player_idx);
    if (new_idx >= 0 && new_idx < voxel_count) {
        Voxel *moved = &voxels[new_idx];
        Vector3 vel = v_mul(v_norm(dir), 60.0f);
        set_voxel_velocity(moved, vel);
        moved->glueEligible = true;
        moved->isBullet = false;
        moved->activationBelief = 1.0f;
        moved->wasTethered = true;
    }
}

static void update_creative_player_keyboard(int player_idx, float dt) {
    if (!keyboard_player_index(player_idx)) {
        return;
    }
    Player *p = &players[player_idx];
    float yaw_accel = 0.0f;
    float pitch_accel = 0.0f;
    Vector3 move = { 0 };
    float speed = IsKeyDown(KEY_LEFT_SHIFT) ? CREATIVE_FLY_SPEED_FAST : CREATIVE_FLY_SPEED;
    Vector3 forward = player_forward(p);
    Vector3 right = v_norm(v_cross(forward, (Vector3){ 0.0f, 1.0f, 0.0f }));
    Vector3 up = (Vector3){ 0.0f, 1.0f, 0.0f };

    if (player_idx == 0) {
        if (IsKeyDown(KEY_F)) yaw_accel += TURN_ACCELERATION;
        if (IsKeyDown(KEY_H)) yaw_accel -= TURN_ACCELERATION;
        if (IsKeyDown(KEY_T)) pitch_accel += TURN_ACCELERATION;
        if (IsKeyDown(KEY_G)) pitch_accel -= TURN_ACCELERATION;
        if (IsKeyDown(KEY_W)) move = v_add(move, forward);
        if (IsKeyDown(KEY_S)) move = v_add(move, v_mul(forward, -1.0f));
        if (IsKeyDown(KEY_A)) move = v_add(move, v_mul(right, -1.0f));
        if (IsKeyDown(KEY_D)) move = v_add(move, right);
        if (IsKeyDown(KEY_Q)) move = v_add(move, v_mul(up, -1.0f));
        if (IsKeyDown(KEY_E)) move = v_add(move, up);

        if (IsKeyPressed(KEY_LEFT_BRACKET)) {
            creativeBrushSpan[player_idx] = clampi(creativeBrushSpan[player_idx] - 1, CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
        }
        if (IsKeyPressed(KEY_RIGHT_BRACKET)) {
            creativeBrushSpan[player_idx] = clampi(creativeBrushSpan[player_idx] + 1, CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
        }
        if (IsKeyPressed(KEY_TAB)) {
            creativePickupType[player_idx] = (creativePickupType[player_idx] + 1) % PICKUP_TYPE_COUNT;
        }
        if (IsKeyPressed(KEY_V)) {
            creativeBlockColorIndex[player_idx]++;
        }
        if (IsKeyPressed(KEY_B)) {
            creativeBlockColorIndex[player_idx]--;
        }
        if (IsKeyPressed(KEY_LEFT_CONTROL)) {
            creative_place_voxels(player_idx);
        }
        if (IsKeyPressed(KEY_LEFT_ALT)) {
            creative_remove_voxels(player_idx);
        }
        if (IsKeyPressed(KEY_P)) {
            creative_place_pickup(player_idx);
        }
        if (IsKeyPressed(KEY_BACKSPACE)) {
            creative_remove_pickup(player_idx);
        }
        if (IsKeyPressed(KEY_K)) {
            creative_activate_structure(player_idx);
        }
        if (IsKeyPressed(KEY_SLASH)) {
            creativeHelpVisible[player_idx] = !creativeHelpVisible[player_idx];
        }
    } else {
        if (IsKeyDown(KEY_LEFT)) yaw_accel += TURN_ACCELERATION;
        if (IsKeyDown(KEY_RIGHT)) yaw_accel -= TURN_ACCELERATION;
        if (IsKeyDown(KEY_UP)) pitch_accel += TURN_ACCELERATION;
        if (IsKeyDown(KEY_DOWN)) pitch_accel -= TURN_ACCELERATION;
        if (IsKeyDown(KEY_I)) move = v_add(move, forward);
        if (IsKeyDown(KEY_K)) move = v_add(move, v_mul(forward, -1.0f));
        if (IsKeyDown(KEY_J)) move = v_add(move, v_mul(right, -1.0f));
        if (IsKeyDown(KEY_L)) move = v_add(move, right);
        if (IsKeyDown(KEY_U)) move = v_add(move, v_mul(up, -1.0f));
        if (IsKeyDown(KEY_O)) move = v_add(move, up);

        if (IsKeyPressed(KEY_KP_SUBTRACT)) {
            creativeBrushSpan[player_idx] = clampi(creativeBrushSpan[player_idx] - 1, CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
        }
        if (IsKeyPressed(KEY_KP_ADD)) {
            creativeBrushSpan[player_idx] = clampi(creativeBrushSpan[player_idx] + 1, CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
        }
        if (IsKeyPressed(KEY_KP_MULTIPLY)) {
            creativePickupType[player_idx] = (creativePickupType[player_idx] + 1) % PICKUP_TYPE_COUNT;
        }
        if (IsKeyPressed(KEY_KP_1)) {
            creativeBlockColorIndex[player_idx]--;
        }
        if (IsKeyPressed(KEY_KP_2)) {
            creativeBlockColorIndex[player_idx]++;
        }
        if (IsKeyPressed(KEY_RIGHT_CONTROL)) {
            creative_place_voxels(player_idx);
        }
        if (IsKeyPressed(KEY_RIGHT_SHIFT)) {
            creative_remove_voxels(player_idx);
        }
        if (IsKeyPressed(KEY_KP_0)) {
            creative_place_pickup(player_idx);
        }
        if (IsKeyPressed(KEY_KP_DECIMAL)) {
            creative_remove_pickup(player_idx);
        }
        if (IsKeyPressed(KEY_KP_ENTER)) {
            creative_activate_structure(player_idx);
        }
        if (IsKeyPressed(KEY_KP_DIVIDE)) {
            creativeHelpVisible[player_idx] = !creativeHelpVisible[player_idx];
        }
    }

    if(!mouse_owns(player_idx)) {
    if (yaw_accel != 0.0f) {
        p->yaw_vel += yaw_accel * dt;
    } else {
        if (p->yaw_vel > 0) {
            p->yaw_vel -= TURN_FRICTION * dt;
            if (p->yaw_vel < 0) p->yaw_vel = 0;
        } else if (p->yaw_vel < 0) {
            p->yaw_vel += TURN_FRICTION * dt;
            if (p->yaw_vel > 0) p->yaw_vel = 0;
        }
    }
    p->yaw_vel = clampf(p->yaw_vel, -TURN_SPEED, TURN_SPEED);
    p->yaw += p->yaw_vel * dt;

    if (pitch_accel != 0.0f) {
        p->pitch_vel += pitch_accel * dt;
    } else {
        if (p->pitch_vel > 0) {
            p->pitch_vel -= TURN_FRICTION * dt;
            if (p->pitch_vel < 0) p->pitch_vel = 0;
        } else if (p->pitch_vel < 0) {
            p->pitch_vel += TURN_FRICTION * dt;
            if (p->pitch_vel > 0) p->pitch_vel = 0;
        }
    }
    p->pitch_vel = clampf(p->pitch_vel, -TURN_SPEED, TURN_SPEED);
    p->pitch += p->pitch_vel * dt;
    p->pitch = clampf(p->pitch, -89, 89);

    }
    float len = v_length(move);
    if (len > 0.01f) {
        move = v_mul(move, 1.0f / len);
        p->pos = v_add(p->pos, v_mul(move, speed * dt));
    }
}

static void update_creative_player_gamepad(int player_idx, float dt) {
    if (!IsGamepadAvailable(player_idx)) {
        return;
    }
    Player *p = &players[player_idx];
    float yaw_axis = GetGamepadAxisMovement(player_idx, GAMEPAD_AXIS_RIGHT_X);
    float pitch_axis = GetGamepadAxisMovement(player_idx, GAMEPAD_AXIS_RIGHT_Y);
    float yaw_accel = 0.0f;
    float pitch_accel = 0.0f;
    if (fabsf(yaw_axis) > GAMEPAD_DEADZONE) {
        yaw_accel = -yaw_axis * TURN_ACCELERATION;
    }
    if (fabsf(pitch_axis) > GAMEPAD_DEADZONE) {
        pitch_accel = -pitch_axis * TURN_ACCELERATION;
    }
    if (yaw_accel != 0.0f) {
        p->yaw_vel += yaw_accel * dt;
    } else {
        if (p->yaw_vel > 0) {
            p->yaw_vel -= TURN_FRICTION * dt;
            if (p->yaw_vel < 0) p->yaw_vel = 0;
        } else if (p->yaw_vel < 0) {
            p->yaw_vel += TURN_FRICTION * dt;
            if (p->yaw_vel > 0) p->yaw_vel = 0;
        }
    }
    p->yaw_vel = clampf(p->yaw_vel, -TURN_SPEED, TURN_SPEED);
    p->yaw += p->yaw_vel * dt;

    if (pitch_accel != 0.0f) {
        p->pitch_vel += pitch_accel * dt;
    } else {
        if (p->pitch_vel > 0) {
            p->pitch_vel -= TURN_FRICTION * dt;
            if (p->pitch_vel < 0) p->pitch_vel = 0;
        } else if (p->pitch_vel < 0) {
            p->pitch_vel += TURN_FRICTION * dt;
            if (p->pitch_vel > 0) p->pitch_vel = 0;
        }
    }
    p->pitch_vel = clampf(p->pitch_vel, -TURN_SPEED, TURN_SPEED);
    p->pitch += p->pitch_vel * dt;
    p->pitch = clampf(p->pitch, -89, 89);

    float speed = IsGamepadButtonDown(player_idx, GAMEPAD_BUTTON_RIGHT_TRIGGER_2) ? CREATIVE_FLY_SPEED_FAST : CREATIVE_FLY_SPEED;
    Vector3 forward = player_forward(p);
    Vector3 right = v_norm(v_cross(forward, (Vector3){ 0.0f, 1.0f, 0.0f }));
    Vector3 up = (Vector3){ 0.0f, 1.0f, 0.0f };
    Vector3 move = { 0 };
    float move_x = GetGamepadAxisMovement(player_idx, GAMEPAD_AXIS_LEFT_X);
    float move_y = GetGamepadAxisMovement(player_idx, GAMEPAD_AXIS_LEFT_Y);
    if (fabsf(move_y) > GAMEPAD_DEADZONE) {
        move = v_add(move, v_mul(forward, -move_y));
    }
    if (fabsf(move_x) > GAMEPAD_DEADZONE) {
        move = v_add(move, v_mul(right, move_x));
    }
    if (IsGamepadButtonDown(player_idx, GAMEPAD_BUTTON_LEFT_TRIGGER_1)) {
        move = v_add(move, v_mul(up, -1.0f));
    }
    if (IsGamepadButtonDown(player_idx, GAMEPAD_BUTTON_RIGHT_TRIGGER_1)) {
        move = v_add(move, up);
    }
    float len = v_length(move);
    if (len > 0.01f) {
        move = v_mul(move, 1.0f / len);
        p->pos = v_add(p->pos, v_mul(move, speed * dt));
    }

    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_LEFT_FACE_LEFT)) {
        creativeBrushSpan[player_idx] = clampi(creativeBrushSpan[player_idx] - 1, CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_LEFT_FACE_RIGHT)) {
        creativeBrushSpan[player_idx] = clampi(creativeBrushSpan[player_idx] + 1, CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_LEFT_FACE_UP)) {
        creativeBlockColorIndex[player_idx]--;
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_LEFT_FACE_DOWN)) {
        creativeBlockColorIndex[player_idx]++;
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_RIGHT_FACE_DOWN)) {
        creativePickupType[player_idx] = (creativePickupType[player_idx] + 1) % PICKUP_TYPE_COUNT;
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_RIGHT_TRIGGER_2)) {
        creative_place_voxels(player_idx);
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_LEFT_TRIGGER_2)) {
        creative_remove_voxels(player_idx);
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_RIGHT_FACE_LEFT)) {
        creative_place_pickup(player_idx);
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_RIGHT_FACE_RIGHT)) {
        creative_remove_pickup(player_idx);
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_RIGHT_FACE_UP)) {
        creative_activate_structure(player_idx);
    }
    if (IsGamepadButtonPressed(player_idx, GAMEPAD_BUTTON_RIGHT_THUMB)) {
        creativeHelpVisible[player_idx] = !creativeHelpVisible[player_idx];
    }
}

static void update_creative_mode(float dt) {
    for (int i = 0; i < activePlayers; ++i) {
        if (netTransport.role == NET_ROLE_HOST && i<MAX_PLAYERS && !net_player_is_local(i)) continue;
        if (playerInput[i] == INPUT_TYPE_KEYBOARD) {
            update_creative_player_keyboard(i, dt);
        } else if (playerInput[i] == INPUT_TYPE_GAMEPAD) {
            update_creative_player_gamepad(i, dt);
        }
    }

    if (IsKeyDown(KEY_LEFT_CONTROL) && IsKeyPressed(KEY_ONE)) {
        save_map_slot(0);
    }
    if (IsKeyDown(KEY_LEFT_CONTROL) && IsKeyPressed(KEY_TWO)) {
        save_map_slot(1);
    }
    if (IsKeyDown(KEY_LEFT_CONTROL) && IsKeyPressed(KEY_THREE)) {
        save_map_slot(2);
    }
    if (IsKeyDown(KEY_LEFT_ALT) && IsKeyPressed(KEY_ONE)) {
        load_map_slot(0);
    }
    if (IsKeyDown(KEY_LEFT_ALT) && IsKeyPressed(KEY_TWO)) {
        load_map_slot(1);
    }
    if (IsKeyDown(KEY_LEFT_ALT) && IsKeyPressed(KEY_THREE)) {
        load_map_slot(2);
    }
}

static void draw_creative_help_overlay(int player_idx, int view_w, int view_h) {
    if (!creativeHelpVisible[player_idx]) {
        return;
    }

    const int font = 18;
    const int pad = 12;
    const int line_gap = 6;
    const int max_lines = 16;
    const char *lines[max_lines];
    int count = 0;
    char title[64];

    if (playerInput[player_idx] == INPUT_TYPE_GAMEPAD) {
        snprintf(title, sizeof(title), "Creative Help (toggle: R3)");
        lines[count++] = title;
        lines[count++] = "Move: Left Stick";
        lines[count++] = "Look: Right Stick";
        lines[count++] = "Up/Down: RB/LB";
        lines[count++] = "Fast Fly: Hold RT";
        lines[count++] = "Brush: D-pad Left/Right";
        lines[count++] = "Color: D-pad Up/Down";
        lines[count++] = "Pickup Type: A";
        lines[count++] = "Place Voxels: RT";
        lines[count++] = "Remove Voxels: LT";
        lines[count++] = "Place Pickup: X";
        lines[count++] = "Remove Pickup: B";
        lines[count++] = "Activate: Y";
    } else if (player_idx == 0) {
        snprintf(title, sizeof(title), "Creative Help (toggle: /)");
        lines[count++] = title;
        lines[count++] = "Move: WASD";
        lines[count++] = "Look: F/H, T/G";
        lines[count++] = "Up/Down: Q/E";
        lines[count++] = "Fast Fly: Left Shift";
        lines[count++] = "Brush: [ ]";
        lines[count++] = "Color: V/B";
        lines[count++] = "Pickup Type: Tab";
        lines[count++] = "Place Voxels: Left Ctrl";
        lines[count++] = "Remove Voxels: Left Alt";
        lines[count++] = "Place Pickup: P";
        lines[count++] = "Remove Pickup: Backspace";
        lines[count++] = "Activate: K";
    } else {
        snprintf(title, sizeof(title), "Creative Help (toggle: KP /)");
        lines[count++] = title;
        lines[count++] = "Move: IJKL";
        lines[count++] = "Look: Arrows";
        lines[count++] = "Up/Down: U/O";
        lines[count++] = "Fast Fly: Left Shift";
        lines[count++] = "Brush: KP -/+";
        lines[count++] = "Color: KP 1/2";
        lines[count++] = "Pickup Type: KP *";
        lines[count++] = "Place Voxels: Right Ctrl";
        lines[count++] = "Remove Voxels: Right Shift";
        lines[count++] = "Place Pickup: KP 0";
        lines[count++] = "Remove Pickup: KP .";
        lines[count++] = "Activate: KP Enter";
    }

    int max_w = 0;
    for (int i = 0; i < count; ++i) {
        int w = MeasureText(lines[i], font);
        if (w > max_w) max_w = w;
    }

    int box_w = max_w + pad * 2;
    int box_h = count * font + (count - 1) * line_gap + pad * 2;
    int x = HUD_PADDING_X;
    int y = HUD_PADDING_Y + HUD_FONT_SIZE + 26;
    if (y + box_h > view_h - 10) {
        y = view_h - box_h - 10;
    }

    DrawRectangle(x - pad, y - pad, box_w, box_h, Fade(BLACK, 0.55f));
    for (int i = 0; i < count; ++i) {
        DrawText(lines[i], x, y + i * (font + line_gap), font, WHITE);
    }
}

static void UpdateKdRatio(int player_index) {
    if (player_index < 0 || player_index >= activePlayers) return;
    Player *p = &players[player_index];
    p->kd_ratio = (float)(p->kills + 1) / (p->deaths + 1);

    if (gameMode == GAME_MODE_FIREFIGHT) {
        // Firefight Matter is fixed by enemy type, regardless of K/D.
        p->matterMax = is_player_bot(player_index)?enemy_matter(p->enemyType):ff_capacity(player_index);
    } else {
        // Scale matter max based on K/D: Lower K/D -> More Matter.
        // Base 100 at K/D 1.0. Max ~200 at K/D 0. Min ~20 at K/D 9.
        p->matterMax = 200.0f / (1.0f + p->kd_ratio);
        if (p->matterMax < 10.0f) p->matterMax = 10.0f;
    }
    
    // Clamp current matter to new max
    if (p->matter > p->matterMax) {
        p->matter = p->matterMax;
    }
}

static void add_player_matter(Player *p, float amount) {
    if (!p) {
        return;
    }
    if(amount>0 && ex_suppressed((int)(p-players)))return;
    float max_matter = player_max_matter(p);
    p->matter = clampf(p->matter + amount, 0.0f, max_matter);
    if (p->matter > 0.0f) {
        p->isExposed = false;
    }
}

static bool activate_static_voxel_for_tether(int voxel_idx, int activator, float activationBelief) {
    if(foundry_trap_hit(voxel_idx,activator,true))return false; // Release first; the falling payload can then be grabbed.
    static UnitVoxelBuffer buffer;
    unit_voxel_buffer_clear(&buffer);
    refresh_static_voxel_beliefs();

    if (voxel_idx < 0 || voxel_idx >= voxel_count) {
        return false;
    }
    Voxel *seed = &voxels[voxel_idx];
    if (seed->simulate || seed->pendingActivation) {
        return false;
    }
    if (voxel_is_fluid(seed)) {
        activate_fluid_cluster(voxel_idx);
        return true;
    }

    int previousCount = buffer.count;
    int added = collect_static_activation_cluster(voxel_idx, activator,
                                                  seed->gx, seed->gy, seed->gz,
                                                  (float)(VOXEL_ACTIVATION_RADIUS * VOXEL_ACTIVATION_RADIUS),
                                                  &buffer);
    if (added <= 0) {
        rollback_activation_buffer(&buffer, previousCount);
        return false;
    }
    float clusterBelief = compute_cluster_freeze_belief(&buffer, previousCount);
    if (!dynamic_belief_overcomes_static(activationBelief, clusterBelief)) {
        rollback_activation_buffer(&buffer, previousCount);
        return false;
    }

    remove_buffered_static_voxels(&buffer);
    int activation_base = voxel_count;
    int spawned = emit_unit_voxels_from_units(&buffer, false, true, -1);
    if (spawned > 0) {
        for (int i = activation_base; i < voxel_count; ++i) {
            if (voxels[i].simulate) {
                voxels[i].activationBelief = 1.0f;
                voxels[i].activator = activator;
                voxels[i].owner = activator;
                voxels[i].wake_timer = COARSENING_WAKE_FRAMES;
                voxels[i].wake_source = true;
                voxels[i].sleeping = false;
                voxels[i].sleepFrames = 0;
            }
        }
    }
    wake_fluid_near_unit_buffer(&buffer);
    rebuild_voxel_hash();
    refresh_activation_surfaces(&buffer);
    rebuild_glue_constraints();
    glue_dynamic_voxel_to_static_neighbors();
    refresh_static_voxel_beliefs();
    // Removal already invalidates the affected chunks and their face neighbors.
    return true;
}

static void apply_matter_damage(int player_index,int attacker_index,float damage);
static void kill_player(int player_index, int attacker_index,
                        bool award_kill, bool award_debris)
{
    if (player_index < 0 || player_index >= activePlayers) {
        return;
    }
    if (gameMode == GAME_MODE_FIREFIGHT && attacker_index >= 0 && attacker_index < activePlayers) {
        if (!explosionDamageContext && combatantTeam[player_index] == combatantTeam[attacker_index]) {
            return; // Friendly fire disabled in Firefight
        }
    }
    if(go_combat_actor(player_index)){if(players[player_index].invuln_timer<=0)go_combat_damage_from(35,false,attacker_index);return;}
    Player *player = &players[player_index];
    if(player->enemyType==ENEMY_TYPE_FOUNDRY && enemySpecial[player_index].coreHealth>0) {
        apply_matter_damage(player_index,attacker_index,35);return;
    }
    if(enemyLab && enemyLabGod && player_index<firefightHumans) return;
    if(!enemy_core_open(player_index)) {enemySpecial[player_index].blockedCue=.7f;return;}
    if (player->respawn_timer > 0.0f) {
        return;
    }
    if(gameMode==GAME_MODE_FIREFIGHT && player_index<firefightHumans && player->invuln_timer>0) return;
    playerSupport[player_index]=(PlayerSupportContact){0};
    aim_cancel(player_index);
    combat_ui_damage(player_index,attacker_index);
    combat_ui_death(player_index,attacker_index,award_debris,
        gameMode==GAME_MODE_FIREFIGHT && player_index<firefightHumans &&
        firefightHumans>1 && player->pos.y>=-10.0f && !firefightPractice);
    if(gameMode==GAME_MODE_FIREFIGHT && player_index<firefightHumans &&
       firefightHumans>1 && player->pos.y>=-10.0f && !firefightPractice) {
        combatantLife[player_index]=LIFE_DOWNED;
        reviveProgress[player_index]=0;
        reviveOwner[player_index]=-1;
        player->respawn_timer=9999;
        player->death_pos=player->pos;
        player->death_yaw=player->yaw;
        player->vel=(Vector3){0};
        player->tetherHolding=player->goldTetherHolding=false;
        player->tetherVoxel=-1;
        player->matter=0;
        player->isExposed=true;
        return;
    }
    if (debugLogSmush && debugLogSmushDeaths) {
        TraceLog(LOG_WARNING,
                 "[Smush] death victim=%d attacker=%d awardKill=%d awardDebris=%d matter=%.2f exposed=%d",
                 player_index, attacker_index,
                 award_kill ? 1 : 0, award_debris ? 1 : 0,
                 player->matter, player->isExposed ? 1 : 0);
    }
    if(explosionDamageContext && (attacker_index==player_index || (gameMode==GAME_MODE_FIREFIGHT && attacker_index>=0 && combatantTeam[player_index]==combatantTeam[attacker_index])))award_kill=award_debris=false;
    fp_death(player_index,player->pos);
    ex_reset_player(player_index);
    eq_reset(player_index);
    clarity_death(player_index,award_kill||award_debris?attacker_index:-1);
    ai_reset(player_index);
    if(enemy_is_special(player_index)) enemy_on_death(player_index);
    player->deaths++;
    UpdateKdRatio(player_index);
    if (attacker_index >= 0 && attacker_index < activePlayers && attacker_index != player_index) {
        if (award_kill) {
            players[attacker_index].kills++;
            UpdateKdRatio(attacker_index);
            /* Kill confirmation is delivered with the shared death event. */
        }
        if (award_debris) {
            players[attacker_index].debrisKills++;
            if (debugLogSmush && debugLogSmushDeaths) {
                TraceLog(LOG_INFO,
                         "[Smush] credit attacker=%d victim=%d debrisKills=%d",
                         attacker_index, player_index, players[attacker_index].debrisKills);
            }
        }
    }
    // play_sfx(SFX_DEATH);
    /* Death fragments are cosmetic; avoid spawning extra collision bodies. */
    player->death_pos = player->pos;
    player->death_yaw = player->yaw;
    player->vel = (Vector3){ 0, 0, 0 };
    player->onGround = true;
    player->matter = 0.0f;
    player->isExposed = true;
    player->exposed_flash_timer = 0.35f;
    player->invuln_timer = 0.0f;
    player->tetherHolding = false;
    player->goldTetherCharged = false;
    player->goldTetherHolding = false;
    player->tetherVoxel = -1;
    player->tetherVoxelIdentity = 0;
    player->dynamicShotActive = false;
    if (player->enemyType == ENEMY_TYPE_GOLIATH) {
        explode_goliath_armor(player_index);
    }

    if (gameMode == GAME_MODE_FIREFIGHT) {
        if (is_player_bot(player_index)) {
            if (player_index >= MAX_PLAYERS && netTransport.role != NET_ROLE_CLIENT) {
                drop_enemy_matter(player->death_pos);
            }
            if (firefightWaveEnemiesRemaining > 0) {
                firefightWaveEnemiesRemaining--;
            }
            firefightKillsTotal++;
            combatantLife[player_index]=LIFE_UNUSED;
            if(firefightPractice && ((practiceStep==2 && !award_debris) || (practiceStep==3 && award_debris))) practiceStep++;
            if (player->enemyType == ENEMY_TYPE_GOLIATH) {
                firefightScore += (award_debris ? 350 : 250);
            } else if (player->enemyType == ENEMY_TYPE_SWARMER) {
                firefightScore += (award_debris ? 100 : 75);
            } else {
                firefightScore += (award_debris ? 150 : 100);
            }
            if (firefightEnemiesSpawned < firefightWaveEnemiesTotal) {
                player->respawn_timer = 2.5f; // Wait for reserve spawn
            } else {
                player->respawn_timer = 9999.0f; // No more spawns for this wave
            }
            if (firefightWaveEnemiesRemaining <= 0) {
                ff_wave_complete();
                firefightScore += 500 * firefightWave;
                play_sfx(SFX_WIN);
            }
        } else {
            ff_resolve_death(player_index);
        }
    } else {
        player->respawn_timer = PLAYER_RESPAWN_TIME;
    }
}

static bool tetherDrainDamage;
static void apply_matter_damage(int player_index, int attacker_index, float damage)
{
    if (player_index < 0 || player_index >= activePlayers) {
        return;
    }
    if (gameMode == GAME_MODE_FIREFIGHT && attacker_index >= 0 && attacker_index < activePlayers) {
        if (!explosionDamageContext && combatantTeam[player_index] == combatantTeam[attacker_index]) {
            return; // Friendly fire disabled in Firefight
        }
    }
    if(enemyLab && enemyLabGod && player_index<firefightHumans) return;
    if(!enemy_core_open(player_index)) {enemySpecial[player_index].blockedCue=.7f;return;}
    Player *player = &players[player_index];
    if (player->respawn_timer > 0.0f) {
        return;
    }
    if(go_combat_actor(player_index)){if(player->invuln_timer<=0)go_combat_damage_from(damage,tetherDrainDamage,attacker_index);return;}
    if(damage>0 && player->invuln_timer<=0 && attacker_index>=0 && attacker_index<activePlayers)
        ai_alert(player_index,attacker_index,aiProjectileDamage?aiProjectileOrigin:players[attacker_index].pos,AI_ALERT_HIT);
    if(player->enemyType==ENEMY_TYPE_FOUNDRY) {
        EnemySpecialState *boss=&enemySpecial[player_index];
        boss->coreHealth=fmaxf(0,boss->coreHealth-fmaxf(0,damage));
        player->matter=boss->coreHealth;player->matter_flash_timer=.2f;player->isExposed=false;
        if(boss->coreHealth<=0)kill_player(player_index,attacker_index,true,false);
        return;
    }
    if(damage>0 && player->invuln_timer<=0 && !player->isExposed)eq_shield_damage(player_index);
    player->last_damage_time = (float)GetTime();
    if (player->invuln_timer > 0.0f || player->isExposed) {
        return;
    }
    if(damage>0)combat_ui_damage(player_index,attacker_index);
    float beforeDamage = player->matter;
    player->matter = fmaxf(0.0f, player->matter - damage);
    if (player_uses_rat(player_index) &&
        player->matter > 0 && player->matter < beforeDamage)
        combat_audio_event(CLARITY_PLAYER_HURT, player_index);
    player->matter_flash_timer = 0.2f;
    if(!tetherDrainDamage)play_sfx_at(SFX_IMPACT,player->pos,player_index,1,1);
    if (player->matter <= 0.0f) {
        player->isExposed = true;
        enemySpecial[player_index].exposedAge=0;
        if(firefightPractice && player_index>=MAX_PLAYERS && practiceStep==1) practiceStep=2;
        play_sfx_at(SFX_SHIELD_BREAK,player->pos,player_index,2,1);
        player->exposed_flash_timer = 0.35f;
        player->matter_flash_timer = 0.0f;
    }
    if (attacker_index >= 0 && attacker_index < activePlayers && attacker_index != player_index) {
        players[attacker_index].last_damage_time = (float)GetTime();
    }
}


static void rebuild_voxel_hash(void) {
    table_cache_invalidate();
    memset(dynamic_table, 0, sizeof(dynamic_table));
    table_cache_invalidate();
    for (int i = 0; i < voxel_count; i++) {
        Voxel *v = &voxels[i];
        if (!v->simulate) continue; // Skip static voxels
        if (!v->vgs_active || v->isBullet || v->type != 0 || voxel_is_fluid(v)) continue;

        v->gx = (int)floorf(v->pos.x / VOXEL_SIZE);
        v->gy = (int)floorf(v->pos.y / VOXEL_SIZE);
        v->gz = (int)floorf(v->pos.z / VOXEL_SIZE);
        voxel_table_register(v, i);
    }
    voxelHashFramesSinceRebuild = 0;
}


static void update_projectiles(float dt)
{
    if (debugLogSmush) {
        debugSmushLogBudget = 32;
    }
    bool static_changed = false;
    int i = 0;
    while (i < voxel_count) {
        Voxel *v = &voxels[i];
        if (!v->simulate || voxel_is_fluid(v) || (v->type == 0 && !v->isBullet)) {
            ++i;
            continue;
        }

        if (v->isBullet &&
            (v->lifeFrames > BULLET_MAX_FRAMES || voxel_outside_world_bounds(v))) {
            remove_voxel_index(i);
            continue;
        }

        Vector3 gravity = { 0.0f, -GRAVITY, 0.0f };
        if (v->isBullet) {
            gravity = (Vector3){ 0.0f, 0.0f, 0.0f };
        }
        v->vel = v_mul(v->vel, VELOCITY_DAMPING);
        Vector3 displacement = v_add(v_mul(v->vel, dt), v_mul(gravity, dt * dt));
        v->vel = v_add(v->vel, v_mul(gravity, dt));
        float distance = v_length(displacement);
        if (distance <= 1e-6f) {
            if (v->isBullet) {
                remove_voxel_index(i);
                continue;
            }
            ++i;
            continue;
        }

        Vector3 start = v->pos;
        Vector3 end = v_add(start, displacement);
        hologram_projectile(i,start,end,(float)player_bullet_damage(v->owner));
        ducks_segment(start,end,VOXEL_SIZE*.5f,i);
        ai_near_miss(i,start,end);

        bool handled = false;
        for (int j = 0; j < activePlayers; ++j) {
            if (v->owner == j) {
                continue;
            }
            if (v->activator == j) {
                continue;
            }
            Player *pl = &players[j];
            float bullet_radius = VOXEL_SIZE * 0.5f;
            float body_size = (pl->enemyType == ENEMY_TYPE_SWARMER) ? (PLAYER_SIZE*.5f) : PLAYER_SIZE;
            float hit_extent=body_size*.5f+bullet_radius;
            BoundingBox hitbox=expand_bounds(combatant_bounds_at(j,world_image(pl->pos,start),body_size*.5f),bullet_radius);
            Vector3 box_min=hitbox.min,box_max=hitbox.max;
            if (segment_intersects_aabb(start, end, box_min, box_max)) {
                Ray block_ray = { start, v_norm(v->vel) };
                VoxelHit blocker;
                float player_t = v_length(world_delta(pl->pos, start)) - hit_extent;
                if(player_uses_rat(j)) {
                    RayCollision contact=GetRayCollisionBox((Ray){start,v_norm(v_sub(end,start))},hitbox);
                    if(contact.hit)player_t=contact.distance;
                }
                if (player_t < 0.0f) {
                    player_t = 0.0f;
                }
                if (first_voxel_hit_detailed(block_ray, distance, i, false, &blocker) &&
                    blocker.t < player_t) {
                    break;
                }
                int damage = player_bullet_damage(v->owner);
                aiProjectileDamage=true;aiProjectileOrigin=v->shotOrigin;
                apply_matter_damage(j, v->owner, (float)damage);
                aiProjectileDamage=false;
                remove_voxel_index(i);
                handled = true;
                break;
            }
        }
        if (handled) {
            continue;
        }

        Ray ray = { start, v_norm(v->vel) };
        int hit_id = first_voxel_hit(ray, distance, i);
        if (hit_id >= 0 && hit_id < voxel_count) {
            if(go_shield_hit(hit_id,player_bullet_damage(v->owner))){remove_voxel_index(i);continue;}
            foundry_trap_hit(hit_id,v->owner,false);
            int equipmentOwner=enemy_equipment_owner(hit_id),armorAlert=get_goliath_owner_of_voxel(hit_id);
            if(equipmentOwner>=0)ai_alert(equipmentOwner,v->owner,v->shotOrigin,AI_ALERT_HIT);
            if(armorAlert>=0)ai_alert(armorAlert,v->owner,v->shotOrigin,AI_ALERT_HIT);
            play_sfx(SFX_IMPACT);
            if (voxels[hit_id].simulate && voxels[hit_id].sleeping) {
                wake_sleeping_cluster_in_place(hit_id);
            }
            uint64_t projectileIdentity=v->identity;
            if(clarity_shield_projectile(hit_id)) {
                int projectile=enemy_voxel(projectileIdentity);
                if(projectile>=0)remove_voxel_index(projectile);
                continue;
            }
            int armor_owner = get_goliath_owner_of_voxel(hit_id);
            if (armor_owner >= 0 && v->isBullet) {
                remove_voxel_index(i);
                continue;
            }
            if (armor_owner >= 0) {
                detach_goliath_armor_voxel(hit_id);
                voxels[hit_id].glueEligible = true;
                Vector3 knock = v_mul(v_norm(v->vel), 8.0f);
                voxels[hit_id].vel = knock;
                for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                    if (voxels[hit_id].particles[c]) {
                        voxels[hit_id].particles[c]->vel = knock;
                    }
                }
            }
            
            // Bullet vs Static Voxel
            if (v->isBullet && !voxels[hit_id].simulate) {
                 remove_voxel_index(i);
                 // No need to increment i, as the next voxel is now at i.
                 continue;
            }

            if (!voxels[hit_id].simulate) {
                int brushExtent = brush_extent_for_voxel(v);
                Voxel *hit_voxel = &voxels[hit_id];
                int halfBrush = brushExtent / 2;
                int anchorX = hit_voxel->gx - halfBrush;
                int anchorY = hit_voxel->gy - halfBrush;
                int anchorZ = hit_voxel->gz - halfBrush;
                if (v->type == 2) {
                    Vector3 dir = ray.direction;
                    float ax = fabsf(dir.x);
                    float ay = fabsf(dir.y);
                    float az = fabsf(dir.z);
                    int nx = 0;
                    int ny = 0;
                    int nz = 0;
                    if (ax >= ay && ax >= az) {
                        nx = (dir.x >= 0.0f) ? -1 : 1;
                    } else if (ay >= az) {
                        ny = (dir.y >= 0.0f) ? -1 : 1;
                    } else {
                        nz = (dir.z >= 0.0f) ? -1 : 1;
                    }
                    int faceShift = halfBrush + 1;
                    anchorX += nx * faceShift;
                    anchorY += ny * faceShift;
                    anchorZ += nz * faceShift;
                }
                if (v->type == 2 && hit_voxel->gy <= 0) {
                    anchorY = hit_voxel->gy + 1;
                }
                int minx = anchorX;
                int maxx = anchorX + brushExtent - 1;
                int miny = anchorY;
                int maxy = anchorY + brushExtent - 1;
                int minz = anchorZ;
                int maxz = anchorZ + brushExtent - 1;

                if (v->type == 1) {
                    remove_static_voxels_in_region_recycle(minx, maxx, miny, maxy, minz, maxz);
                    activate_static_voxels_near_region(minx, maxx, miny, maxy, minz, maxz, v->owner);
                    static_changed = true;
                } else if (v->type == 2) {
                    int min_g = (int)ceilf((-FLOOR_SIZE / VOXEL_SIZE) - 0.5f);
                    int max_g = (int)floorf((FLOOR_SIZE / VOXEL_SIZE) - 0.5f);
                    for (int dx = 0; dx < brushExtent; ++dx) {
                        for (int dy = 0; dy < brushExtent; ++dy) {
                            int targetY = anchorY + dy;
                            if (targetY < 0) {
                                continue;
                            }
                            for (int dz = 0; dz < brushExtent; ++dz) {
                                int targetX = anchorX + dx;
                                int targetZ = anchorZ + dz;
                                if (targetX < min_g || targetX > max_g ||
                                    targetZ < min_g || targetZ > max_g) {
                                    continue;
                                }
                                if (!occupied(targetX, targetY, targetZ)) {
                                    int idx = add_static_voxel_at_grid(targetX, targetY, targetZ, v->color, 0);
                                    if (idx >= 0) {
                                        tag_owned_static_voxel(idx, v->owner);
                                    }
                                    static_changed = true;
                                }
                            }
                        }
                    }
                }

                if (v->type != 1 && v->type != 2) {
                    int activator = v->activator;
                    if (activator < 0) {
                        activator = v->owner;
                    }
                    // if (activate_static_neighbors_of_region(minx, maxx, miny, maxy, minz, maxz,
                    //                                         activator,
                    //                                         ACTIVATION_TYPE0_BULLET_BELIEF)) {
                    //     static_changed = true;
                    // }
                }
            }

            remove_voxel_index(i);
            continue;
        }

        if (v->type == 2 && start.y > 0.0f && end.y <= 0.0f) {
            play_sfx(SFX_IMPACT);
            float t = start.y / (start.y - end.y);
            Vector3 hit_pos = v_add(start, v_mul(displacement, t));
            int brushExtent = brush_extent_for_voxel(v);
            int halfBrush = brushExtent / 2;
            int hit_gx = (int)floorf(hit_pos.x / VOXEL_SIZE);
            int hit_gz = (int)floorf(hit_pos.z / VOXEL_SIZE);
            int anchorX = hit_gx - halfBrush;
            int anchorY = 0;
            int anchorZ = hit_gz - halfBrush;
            int min_g = (int)ceilf((-FLOOR_SIZE / VOXEL_SIZE) - 0.5f);
            int max_g = (int)floorf((FLOOR_SIZE / VOXEL_SIZE) - 0.5f);

            for (int dx = 0; dx < brushExtent; ++dx) {
                for (int dy = 0; dy < brushExtent; ++dy) {
                    int targetY = anchorY + dy;
                    if (targetY < 0) {
                        continue;
                    }
                    for (int dz = 0; dz < brushExtent; ++dz) {
                        int targetX = anchorX + dx;
                        int targetZ = anchorZ + dz;
                        if (targetX < min_g || targetX > max_g ||
                            targetZ < min_g || targetZ > max_g) {
                            continue;
                        }
                        if (!occupied(targetX, targetY, targetZ)) {
                            int idx = add_static_voxel_at_grid(targetX, targetY, targetZ, v->color, 0);
                            if (idx >= 0) {
                                tag_owned_static_voxel(idx, v->owner);
                            }
                            static_changed = true;
                        }
                    }
                }
            }

            remove_voxel_index(i);
            continue;
        }

        Vector3 wrappedEnd=world_wrap(end);
        translate_voxel_particles(v,v_add(displacement,v_sub(wrappedEnd,end)));
        v->pos = wrappedEnd;
        ++i;
    }

    if (static_changed) {
        rebuild_voxel_hash();
        rebuild_all_voxel_surfaces();
        rebuild_glue_constraints();
        glue_dynamic_voxel_to_static_neighbors();
        meshDirty = true;
    }
}

static int resolve_smush_activator(int voxel_idx)
{
    if (voxel_idx < 0 || voxel_idx >= voxel_count) {
        return -1;
    }
    Voxel *voxel = &voxels[voxel_idx];
    if (voxel->activator >= 0) {
        return voxel->activator;
    }
    if (voxel->owner >= 0) {
        return voxel->owner;
    }
    int cluster_count = build_glue_cluster_indices(voxel_idx, glueClusterIndices);
    for (int c = 0; c < cluster_count; ++c) {
        int idx = glueClusterIndices[c];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        Voxel *member = &voxels[idx];
        if (member->activator >= 0) {
            return member->activator;
        }
        if (member->owner >= 0) {
            return member->owner;
        }
    }
    return -1;
}

static bool dynamic_voxel_glued_to_static(int voxel_idx)
{
    if (voxel_idx < 0 || voxel_idx >= voxel_count) {
        return false;
    }
    Voxel *voxel = &voxels[voxel_idx];
    if (!voxel->simulate || voxel->isBullet || !voxel->glueEligible) {
        return false;
    }
    int cluster_count = build_glue_cluster_indices(voxel_idx, glueClusterIndices);
    if (cluster_count <= 0) {
        return false;
    }
    return glue_cluster_has_static_support(glueClusterIndices, cluster_count);
}

static bool weapon_audio_enabled(void);
static void lab_play_voice(int voice,Vector3 pos,int source);

static void lab_voxel_contact(Voxel *v, Vector3 pos)
{
    v->labImpactPending=false;
    if (weapon_audio_enabled()) lab_play_voice(LAB_FRACTURE,world_wrap(pos),v->owner);
}

static void lab_check_voxel_landing(int index)
{
    Voxel *v=&voxels[index];
    if (!weapon_audio_enabled()) {v->labImpactPending=false;return;}
    for (int n=0;n<8;n++) {
        Particle *p=v->particles[n];
        if (!p) continue;
        if (p->pos.y <= fmaxf(0,.5f*VOXEL_SIZE-p->radius)+.01f) {
            lab_voxel_contact(v,(Vector3){p->pos.x,0,p->pos.z});
            return;
        }
        Vector3 travel=world_delta(p->pos,p->prev_pos);
        float distance=v_length(travel);
        if (distance<=1e-5f) continue;
        Ray ray={p->prev_pos,v_mul(travel,1/distance)};
        VoxelHit hit;
        if (first_swept_voxel_hit(ray,distance+p->radius,index,&hit)) {
            lab_voxel_contact(v,v_add(ray.position,v_mul(ray.direction,hit.t)));
            return;
        }
    }
}

/* Detection padding around feet is not a crushing impact. Only exempt the
 * contacted cell: another cell in the same falling structure can still strike. */
static bool debris_contact_is_safe(int voxel_index,int actor) {
    Voxel *v=&voxels[voxel_index];
    if(!v->glueEligible || v->isBullet || !player_uses_rat(actor))return false;
    VoxelWorldBounds b;voxel_particle_world_bounds(v,&b);
    BoundingBox body=combatant_bounds_at(actor,world_image(players[actor].pos,v->pos),PLAYER_SIZE*.5f);
    /* The broad-phase cube can overlap while a deformed cell is entirely
     * beside the body. Padding alone must not produce a damage event. */
    if(b.maxx<body.min.x || b.minx>body.max.x || b.maxz<body.min.z || b.minz>body.max.z || b.miny>body.max.y+.025f)return true;
    const float surfaceEpsilon=.025f;
    if(b.maxy<=body.min.y+surfaceEpsilon)return true;
    PlayerSupportContact *contact=&playerSupport[actor];
    /* A downward crossing from above is a landing even when a loose/deformed
     * cell was absent from the movement grid. Never turn that fall into damage. */
    bool current=contact->moved && v_length(world_delta(contact->position,players[actor].pos))<.001f;
    if(current && contact->start.y>=players[actor].pos.y &&
       b.maxy<=contact->start.y-BASE_EYE_HEIGHT+surfaceEpsilon && b.miny<body.min.y)return true;
    /* The movement grid and physical surface can differ slightly. Allow only
     * the existing hit-padding distance for a verified upward landing contact. */
    return contact->identity==v->identity && contact->normal.y>.5f &&
        v_length(world_delta(contact->position,players[actor].pos))<.001f &&
        b.miny<body.min.y && b.maxy<=body.min.y+.1f;
}

static int find_voxel_by_identity(uint64_t identity);
static void settle_player_supports(void){
    for(int actor=0;actor<activePlayers;actor++){
        Player *p=&players[actor];PlayerSupportContact *c=&playerSupport[actor];
        if(!c->identity || !p->onGround || p->vel.y>0 || p->respawn_timer>0 ||
           v_length(world_delta(c->position,p->pos))>.001f)continue;
        int id=c->index;
        if(id<0 || id>=voxel_count || voxels[id].identity!=c->identity)id=find_voxel_by_identity(c->identity);
        if(id<0){*c=(PlayerSupportContact){0};continue;}
        VoxelWorldBounds surface;voxel_particle_world_bounds(&voxels[id],&surface);
        Vector3 image=world_image(p->pos,voxels[id].pos);
        if(image.x+CHARACTER_HALF_WIDTH<=surface.minx || image.x-CHARACTER_HALF_WIDTH>=surface.maxx ||
           image.z+CHARACTER_HALF_WIDTH<=surface.minz || image.z-CHARACTER_HALF_WIDTH>=surface.maxz)continue;
        float feet=p->pos.y-BASE_EYE_HEIGHT;
        ensure_dynamic_voxels();
        for(int n=0;n<dynamic_voxel_count;n++){
            int other=dynamic_voxels[n];Voxel *v=&voxels[other];
            if(v->isBullet || !v->glueEligible || voxel_is_fluid(v))continue;
            Vector3 at=world_image(p->pos,v->pos);VoxelWorldBounds b;voxel_particle_world_bounds(v,&b);
            if(b.minx>=at.x+CHARACTER_HALF_WIDTH || b.maxx<=at.x-CHARACTER_HALF_WIDTH ||
               b.minz>=at.z+CHARACTER_HALF_WIDTH || b.maxz<=at.z-CHARACTER_HALF_WIDTH)continue;
            if(v->pos.y<=feet && b.miny<feet && b.maxy<=feet+v->rest_edge && b.maxy>surface.maxy){surface=b;id=other;}
        }
        float lift=surface.maxy-feet;
        if(lift<=0 || lift>voxels[id].rest_edge)continue;
        Vector3 at=p->pos;at.y+=lift;BoundingBox body=combatant_bounds_at(actor,at,PLAYER_SIZE*.5f);bool blocked=false;
        for(int x=(int)floorf(body.min.x/VOXEL_SIZE);x<=(int)floorf((body.max.x-1e-5f)/VOXEL_SIZE)&&!blocked;x++)
        for(int y=(int)floorf(body.min.y/VOXEL_SIZE);y<=(int)floorf((body.max.y-1e-5f)/VOXEL_SIZE)&&!blocked;y++)
        for(int z=(int)floorf(body.min.z/VOXEL_SIZE);z<=(int)floorf((body.max.z-1e-5f)/VOXEL_SIZE);z++)if(table_get_static_only(x,y,z)>=0){blocked=true;break;}
        if(!blocked){p->pos=at;c->position=at;c->index=id;c->identity=voxels[id].identity;}
    }
}
static void handle_pbd_projectile_hits(void)
{
    settle_player_supports();
    foundry_traps_hits();
    if (debugLogSmush) {
        debugSmushLogBudget = 32;
    }
    int i = 0;
    while (i < voxel_count) {
        Voxel *v = &voxels[i];
        if(v->labImpactPending)lab_check_voxel_landing(i);
        if(v->simulate && !v->sleeping && !voxel_is_fluid(v))
            ducks_segment(v_sub(v->pos,v_mul(v->vel,PBD_MAX_STEP_DT)),v->pos,v->rest_edge*.6f,i);
        if(v->foundryTrapHeavy){++i;continue;}
        /* Mounted body cells collide through the particle solver. They are not
         * disposable projectiles when a player walks into the golem. */
        if(v->golemOwned && (v->persistentConstruction || (goCombatEnabled&&!v->wasTethered))){++i;continue;}
        if (!v->simulate || v->sleeping || voxel_is_fluid(v)) {
            ++i;
            continue;
        }
        if (v->type == 0 && v->isBullet) {
            ++i;
            continue;
        }
        if (get_goliath_owner_of_voxel(i) >= 0) {
            ++i;
            continue;
        }
        hologram_projectile(i,v_sub(v->pos,v_mul(v->vel,PBD_MAX_STEP_DT)),v->pos,(float)VOXEL_DAMAGE);
        bool removed = false;
        for (int j = 0; j < activePlayers; ++j) {
            if(players[j].respawn_timer>0)continue;
            if (tetherTag[i] == j + 1 || tetherHoldClusterTag[i] == j + 1) {
                continue;
            }
            if (v->goliathProjectile && v->owner == j && v->explosionUntil<=clarityClock) continue;
            int goliath_owner = get_goliath_owner_of_voxel(i);
            if (goliath_owner >= 0 && goliath_owner == j) {
                continue;
            }
            Vector3 separation=world_delta(v->pos,players[j].pos);
            float dx=separation.x,dy=separation.y,dz=separation.z;
            float voxel_radius = v->rest_edge * 0.5f;
            float threshold = (PLAYER_SIZE * 0.5f) + voxel_radius + 0.1f;
            BoundingBox smush=expand_bounds(combatant_bounds_at(j,world_image(players[j].pos,v->pos),PLAYER_SIZE*.5f),voxel_radius+.1f);
            bool human_hit=(v->pos.x>=smush.min.x && v->pos.x<=smush.max.x && v->pos.y>=smush.min.y && v->pos.y<=smush.max.y && v->pos.z>=smush.min.z && v->pos.z<=smush.max.z);
            if(v->tetherReleaseOverlap==j+1){
                if(human_hit)continue;
                v->tetherReleaseOverlap=0;
            }
            if ((player_uses_rat(j)||players[j].enemyType==ENEMY_TYPE_FOUNDRY)?human_hit:(fabsf(dx) < threshold && fabsf(dy) < threshold && fabsf(dz) < threshold)) {
                bool held=recycle_voxel_held(i);
                if(held && players[j].contactDamageTimer>0)continue;
                if(clarity_debris_hit(i,j))continue;
                if(enemy_lob_hit(i,j))continue;
                if(debris_contact_is_safe(i,j))continue;
                if (dynamic_voxel_glued_to_static(i)) {
                    ++i;
                    removed = true;
                    break;
                }
                bool is_projectile = !v->glueEligible;
                int activator = is_projectile ? -1 : resolve_smush_activator(i);
                bool debris = (!is_projectile && activator >= 0);
                int attacker = debris ? activator : v->owner;
                bool award_kill = !debris;
                bool award_debris = debris;
                if (debugLogSmush && debugLogSmushHits && debugSmushLogBudget > 0) {
                    TraceLog(LOG_INFO,
                             "[Smush] hit-check victim=%d voxel=%d owner=%d activator=%d simulate=%d projectile=%d debris=%d",
                             j, i, v->owner, activator, v->simulate ? 1 : 0,
                             is_projectile ? 1 : 0, debris ? 1 : 0);
                    --debugSmushLogBudget;
                }
                if (debris && v->activator < 0) {
                    v->activator = activator;
                }
                if (debugLogSmush && debugLogSmushHits && debris && debugSmushLogBudget > 0) {
                    TraceLog(LOG_INFO,
                             "[Smush] hit victim=%d attacker=%d voxel=%d",
                             j, attacker, i);
                    --debugSmushLogBudget;
                }
                if(v->labImpactPending)lab_voxel_contact(v,v->pos);
                play_sfx(SFX_SMUSH);
                int cluster_count = build_glue_cluster_indices(i, glueClusterIndices);
                if (cluster_count < 1) {
                    cluster_count = 1;
                }
                float damage = (float)VOXEL_DAMAGE * (float)cluster_count;
                bool lethal_hit = players[j].isExposed ||
                    (players[j].invuln_timer <= 0.0f && players[j].matter <= damage);
                bool priorOriginKnown=damageOriginKnown;Vector3 priorOrigin=damageOrigin;
                damageOriginKnown=true;damageOrigin=v_sub(v->pos,v_mul(v_norm(v->vel),2));
                if (lethal_hit) {
                    DeathCause priorCause=deathContext;deathContext=is_projectile?DEATH_PROJECTILE:DEATH_DEBRIS;
                    kill_player(j, attacker, award_kill, award_debris);
                    deathContext=priorCause;
                    smushBannerTimer = 1.0f;
                } else {
                    apply_matter_damage(j, attacker, damage);
                }
                damageOriginKnown=priorOriginKnown;damageOrigin=priorOrigin;
                if(held){players[j].contactDamageTimer=.35f;break;}
                remove_voxel_index(i);
                removed = true;
                break;
            }
        }
        if (!removed) {
            ++i;
        }
    }
}


static int table_get_static_only(int x, int y, int z)
/* Returns static voxel index or -1 if empty. Does not consult dynamic table. */
{
    uint64_t k = mortonKey(world_grid(x), y, world_grid(z));
    size_t h = hashVoxelKey(k);
    while (1) {
        uint64_t bk = static_table[h].key;
        if (bk == 0) {
            return -1;
        }
        if (bk == k) {
            return static_table[h].idx;
        }
        h = (h + 1) & (HASH_SIZE - 1);
    }
}


static int table_get_uncached_for_physics(int x, int y, int z) {
    uint64_t key = mortonKey(world_grid(x), y, world_grid(z));
    size_t h = hashVoxelKey(key);
    while (dynamic_table[h].key != 0) {
        if (dynamic_table[h].key == key) return dynamic_table[h].idx;
        h = (h + 1) & (HASH_SIZE - 1);
    }
    h = hashVoxelKey(key);
    while (static_table[h].key != 0) {
        if (static_table[h].key == key) return static_table[h].idx;
        h = (h + 1) & (HASH_SIZE - 1);
    }
    return -1;
}

static void update_wake_timers_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        int v_idx = active_voxels[i];
        Voxel *v = &voxels[v_idx];
        if (v->isBullet) {
            continue;
        }

        bool neighbor_wake = v->wake_source;
        if (!neighbor_wake) {
            for (int face = 0; face < 6; ++face) {
                int nx = v->gx + face_offsets[face][0];
                int ny = v->gy + face_offsets[face][1];
                int nz = v->gz + face_offsets[face][2];
                int nidx = table_get_uncached_for_physics(nx, ny, nz);
                if (nidx >= 0 && voxels[nidx].wake_source && !voxels[nidx].isBullet) {
                    neighbor_wake = true;
                    break;
                }
            }
        }

        int timer = (v->wake_timer > 0) ? (v->wake_timer - 1) : 0;
        if (neighbor_wake) {
            timer = COARSENING_WAKE_FRAMES;
        }
        v->wake_timer = timer;
    }
}

static void update_wake_timers(void) {
    pbd_parallel_for(0, active_voxel_count, update_wake_timers_range, NULL);
    // wake_source is a one-frame pulse used above to refresh neighbors.
    // Clear it after the pass so the timer can actually run down.
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].simulate) {
            voxels[i].wake_source = false;
        }
    }
}

static void decrement_particle_timers_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        Particle *p = sim_particles[i];
        if (p->break_timer > 0) {
            p->break_timer--;
        }
    }
}

static void evaluate_voxel_fracture(Voxel *voxel) {
    if (!voxel->simulate || !voxel->vgs_active || voxel->isBullet ||
        voxel->goliathProjectile || clarity_is_remains(voxel->identity) || voxel->type != 0 ||
        voxel->debugClusterTag == DEBUG_CONTAINER_TAG) {
        return;
    }
    int voxel_idx = (int)(voxel - voxels);
    if (voxel_idx >= 0 && voxel_idx < voxel_count &&
        get_goliath_owner_of_voxel(voxel_idx) >= 0) return;
    int holder = (voxel_idx >= 0 && voxel_idx < voxel_count) ? tetherTag[voxel_idx] - 1 : -1;
    if ((holder >= 0 && holder < MAX_COMBATANTS && players[holder].goldTetherHolding) ||
        goldReleaseGraceFrames[voxel_idx] > 0) return;
    if (voxel->rest_edge <= 0.0f) {
        return;
    }

    Vector3 p[8];
    for (int i = 0; i < 8; ++i) {
        Particle *part = voxel->particles[i];
        if (!part) return;
        p[i] = part->predicted_pos;
    }

    Vector3 v0 = v_add(v_add(v_sub(p[1], p[0]), v_sub(p[3], p[2])),
                       v_add(v_sub(p[5], p[4]), v_sub(p[7], p[6])));
    v0 = v_mul(v0, 0.25f);

    Vector3 v1 = v_add(v_add(v_sub(p[2], p[0]), v_sub(p[3], p[1])),
                       v_add(v_sub(p[6], p[4]), v_sub(p[7], p[5])));
    v1 = v_mul(v1, 0.25f);

    Vector3 v2 = v_add(v_add(v_sub(p[4], p[0]), v_sub(p[5], p[1])),
                       v_add(v_sub(p[6], p[2]), v_sub(p[7], p[3])));
    v2 = v_mul(v2, 0.25f);

    float len_v0 = v_length(v0);
    float len_v1 = v_length(v1);
    float len_v2 = v_length(v2);

    float dim_x=voxel->rest_dimensions.x>0?voxel->rest_dimensions.x:voxel->rest_edge;
    float strain_x = fabsf(len_v0 - dim_x) / dim_x;
    float dim_y=voxel->rest_dimensions.y>0?voxel->rest_dimensions.y:voxel->rest_edge;
    float strain_y = fabsf(len_v1 - dim_y) / dim_y;
    float dim_z=voxel->rest_dimensions.z>0?voxel->rest_dimensions.z:voxel->rest_edge;
    float strain_z = fabsf(len_v2 - dim_z) / dim_z;

    float inv_len0 = (len_v0 > VGS_EPS) ? 1.0f / len_v0 : 0.0f;
    float inv_len1 = (len_v1 > VGS_EPS) ? 1.0f / len_v1 : 0.0f;
    float inv_len2 = (len_v2 > VGS_EPS) ? 1.0f / len_v2 : 0.0f;

    float shear_xy = (inv_len0 > 0.0f && inv_len1 > 0.0f) ? fabsf(v_dot(v0, v1)) * inv_len0 * inv_len1 : 0.0f;
    float shear_xz = (inv_len0 > 0.0f && inv_len2 > 0.0f) ? fabsf(v_dot(v0, v2)) * inv_len0 * inv_len2 : 0.0f;
    float shear_yz = (inv_len1 > 0.0f && inv_len2 > 0.0f) ? fabsf(v_dot(v1, v2)) * inv_len1 * inv_len2 : 0.0f;

    float durability=voxel->reinforced?2.f:1.f;
    bool should_break = (strain_x > STRAIN_BREAK_THRESHOLD*durability ||
                         strain_y > STRAIN_BREAK_THRESHOLD*durability ||
                         strain_z > STRAIN_BREAK_THRESHOLD*durability ||
                         shear_xy > SHEAR_BREAK_THRESHOLD*durability ||
                         shear_xz > SHEAR_BREAK_THRESHOLD*durability ||
                         shear_yz > SHEAR_BREAK_THRESHOLD*durability);

    if (!should_break) {
        Vector3 axes[3] = { v_mul(v0, inv_len0), v_mul(v1, inv_len1), v_mul(v2, inv_len2) };
        const float hinge_cos_limit = cosf(GLUE_BREAK_HINGE_ANGLE_DEG * durability * DEG2RAD);
        for (int face = 0; face < 6; ++face) {
            if (!voxel->glued_faces[face]) continue;
            int shared_corner_count = 0;
            for (int face_corner = 0; face_corner < 4; ++face_corner) {
                Particle *particle = voxel->particles[face_corner_indices[face][face_corner]];
                if (particle && particle->refcount > 1) ++shared_corner_count;
            }
            if (shared_corner_count > 1) continue;
            int neighbor_idx = voxel->glued_neighbors[face];
            if (neighbor_idx < 0 || neighbor_idx >= voxel_count) continue;
            Voxel *neighbor = &voxels[neighbor_idx];
            if (!neighbor->simulate || neighbor->isBullet || neighbor->type != 0) continue;
            Vector3 q[8];
            for (int corner = 0; corner < 8; ++corner) {
                Particle *np = neighbor->particles[corner];
                if (!np) { q[0] = (Vector3){0}; break; }
                q[corner] = np->predicted_pos;
            }
            Vector3 m0 = v_mul(v_add(v_add(v_sub(q[1], q[0]), v_sub(q[3], q[2])),
                                     v_add(v_sub(q[5], q[4]), v_sub(q[7], q[6]))), 0.25f);
            Vector3 m1 = v_mul(v_add(v_add(v_sub(q[2], q[0]), v_sub(q[3], q[1])),
                                     v_add(v_sub(q[6], q[4]), v_sub(q[7], q[5]))), 0.25f);
            Vector3 m2 = v_mul(v_add(v_add(v_sub(q[4], q[0]), v_sub(q[5], q[1])),
                                     v_add(v_sub(q[6], q[2]), v_sub(q[7], q[3]))), 0.25f);
            float len_m0 = v_length(m0);
            float len_m1 = v_length(m1);
            float len_m2 = v_length(m2);
            if (len_m0 > VGS_EPS && len_v0 > VGS_EPS && v_dot(axes[0], v_mul(m0, 1.0f / len_m0)) < hinge_cos_limit) {
                should_break = true;
                break;
            }
            if (len_m1 > VGS_EPS && len_v1 > VGS_EPS && v_dot(axes[1], v_mul(m1, 1.0f / len_m1)) < hinge_cos_limit) {
                should_break = true;
                break;
            }
            if (len_m2 > VGS_EPS && len_v2 > VGS_EPS && v_dot(axes[2], v_mul(m2, 1.0f / len_m2)) < hinge_cos_limit) {
                should_break = true;
                break;
            }
        }
    }

    if (should_break) {
        static pthread_mutex_t fracture_mutex = PTHREAD_MUTEX_INITIALIZER;
        pthread_mutex_lock(&fracture_mutex);
        if (!voxel->simulate || !voxel->vgs_active) {
            pthread_mutex_unlock(&fracture_mutex);
            return;
        }

        bool is_tethered = (voxel_idx >= 0 && voxel_idx < voxel_count && tetherTag[voxel_idx] > 0);

        if (is_tethered) {
            // The voxel the tether targets is indestructible while tethered:
            // keeps vgs_active = true, but its VGS connections to neighbors naturally disable.
            voxel->vgs_active = true;
            voxel->glueEligible = false;
        } else {
            voxel->vgs_active = false;
            voxel_table_unregister(voxel);
            table_cache_invalidate();
        }

        voxel->wake_source = true;

        for (int f = 0; f < 6; ++f) {
            if (!voxel->glued_faces[f]) continue;
            break_face_link(voxel, f);
        }

        collisionTopologyDirty = true;
        play_sfx(SFX_GLUE_BREAK);
        pthread_mutex_unlock(&fracture_mutex);
    }
}

static void evaluate_voxel_fracture_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        int v_idx = active_voxels[i];
        Voxel *voxel = &voxels[v_idx];
        evaluate_voxel_fracture(voxel);
    }
}

typedef struct {
    Vector3 gravity;
    float dt;
    float dt_sq;
    float damping;
} IntegrateParticlesJob;

static void integrate_particles_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    IntegrateParticlesJob *job = (IntegrateParticlesJob *)user;
    const Vector3 gravity = job->gravity;
    const float dt = job->dt;
    const float dt_sq = job->dt_sq;

    for (int i = start; i < end; ++i) {
        Particle *p = dynamic_particle_at(i);
        if (!p) continue;

        p->prev_pos = p->pos;
        p->predicted_pos = p->pos;

        if (p->inv_mass == 0.0f) {
            continue;
        }

        p->vel = v_mul(p->vel, job->damping);
        Vector3 step = v_mul(p->vel, dt);
        Vector3 accel = v_mul(gravity, dt_sq);
        p->predicted_pos = v_add(p->predicted_pos, v_add(step, accel));
    }
}

// Predict positions for the next step (equivalent to the GPU PredictPositions kernel).
static void integrate_particles(float dt) {
    const Vector3 gravity = { 0.0f, -GRAVITY*1.0f, 0.0f };
    const float dt_sq = dt * dt;

    IntegrateParticlesJob job = { .gravity = gravity, .dt = dt, .dt_sq = dt_sq, .damping = powf(VELOCITY_DAMPING,dt/(PBD_MAX_STEP_DT/PBD_SUBSTEPS)) };
    pbd_parallel_for(0, dynamic_particle_count(), integrate_particles_range, &job);

    int stamp = ++tether_apply_stamp;
    if (stamp == 0) {
        stamp = 1;
        tether_apply_stamp = 1;
    }

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (!voxel_is_awake_dynamic(voxel) || voxel->type != 0 || voxel->isBullet || !voxel->vgs_active) {
            continue;
        }
        if (tetherTag[i] <= 0) {
            continue;
        }

        int tether_player = tetherTag[i] - 1;
        if (tether_player < 0 || tether_player >= MAX_COMBATANTS) {
            continue;
        }
        if(weak_tether_enabled(tether_player))continue;
        Vector3 tether_delta = world_delta(tetherTargetByPlayer[tether_player],
                                     tetherComByPlayer[tether_player]);
        float tether_scale = tetherScaleByPlayer[tether_player];
        if (tether_scale <= 0.0f) {
            continue;
        }
        Vector3 tether_accel = v_mul(tether_delta, TETHER_SPRING * tether_scale);
        float tether_damp = clampf(TETHER_DAMPING * tether_scale * dt, 0.0f, 0.9f);

        int tether_face = players[tether_player].tetherFace;
        if (tether_face < 0 || tether_face >= 6) {
            Vector3 delta = world_delta(tetherTargetByPlayer[tether_player], voxel->pos);
            float best_dot = -1e9f;
            for (int f = 0; f < 6; ++f) {
                Vector3 fn = { (float)face_offsets[f][0], (float)face_offsets[f][1], (float)face_offsets[f][2] };
                float d = v_dot(delta, fn);
                if (d > best_dot) {
                    best_dot = d;
                    tether_face = f;
                }
            }
        }

        bool gold = players[tether_player].goldTetherHolding;
        for (int c = 0; c < (gold ? VOXEL_CORNER_COUNT : 4); ++c) {
            int corner_idx = gold ? c : face_corner_indices[tether_face][c];
            Particle *p = voxel->particles[corner_idx];
            if (!p || p->inv_mass <= 0.0f) {
                continue;
            }
            if (p->tether_stamp == stamp) {
                continue;
            }
            p->tether_stamp = stamp;

            p->predicted_pos = v_add(p->predicted_pos, v_mul(tether_accel, dt_sq));
            p->vel = v_add(p->vel, v_mul(tether_accel, dt));
            // PBD rebuilds vel from predicted_pos - prev_pos at step end, so
            // damping has to shrink that displacement or it is discarded.
            Vector3 disp = v_sub(p->predicted_pos, p->prev_pos);
            disp = v_mul(disp, 1.0f - tether_damp);
            p->predicted_pos = v_add(p->prev_pos, disp);
            p->vel = v_mul(p->vel, 1.0f - tether_damp);
        }
    }
    weak_tether_integrate(dt);
}

FORCE_INLINE Vector3 vgs_project(Vector3 onto, Vector3 vec) {
    float denom = v_dot(onto, onto);
    if (denom < VGS_EPS) {
        return (Vector3){ 0.0f, 0.0f, 0.0f };
    }
    float scale = v_dot(onto, vec) / denom;
    return v_mul(onto, scale);
}

static inline float fast_cbrtf(float x) {
    if (x <= 0.0f) return 0.0f;
    union {
        float f;
        uint32_t i;
    } u;
    u.f = x;
    u.i = u.i / 3 + 709921077u;
    float y = u.f;
    float y3 = y * y * y;
    y = y * (y3 + 2.0f * x) / (2.0f * y3 + x);
    y3 = y * y * y;
    y = y * (y3 + 2.0f * x) / (2.0f * y3 + x);
    return y;
}


// Voxel Gram-Schmidt shape matching (Algorithm 1 in the paper) gathers corrections for Jacobi updates.
static void gather_voxel_shape_constraints(Voxel *voxel) {
    if (!voxel->simulate || !voxel->vgs_active) {
        return;
    }
    bool has_dynamic = false;
    Vector3 p[8];
    Vector3 orig[8];
    float fit_w[8];
    float apply_w[8];

    for (int i = 0; i < 8; ++i) {
        Particle *part = voxel->particles[i]; //pointer
        p[i] = part->predicted_pos;
        orig[i] = part->predicted_pos;

        if (part->inv_mass <= 0.0f) {
            // Fixed/glued corners should influence the shape fit but not receive
            // accumulated corrections (they are not in sim_particles).
            fit_w[i] = 1.0f;
            apply_w[i] = 0.0f;
        } else {
            fit_w[i] = part->inv_mass;
            apply_w[i] = part->inv_mass;
            has_dynamic = true;
        }
    }

    if (!has_dynamic) {
        return;
    }

    const float rest_volume = voxel->rest_volume;
    const float rest_edge = voxel->rest_edge;
    const float shape_beta=voxel->golemOwned?.05f:VGS_BETA;
    Vector3 shape=voxel->rest_dimensions;
    if(shape.x<=0||shape.y<=0||shape.z<=0)shape=(Vector3){rest_edge,rest_edge,rest_edge};
    Vector3 centroid = { 0.0f, 0.0f, 0.0f };

    for (int iter = 0; iter < VGS_ITERS; ++iter) {
        centroid = (Vector3){ 0.0f, 0.0f, 0.0f };
        for (int i = 0; i < 8; ++i) {
            centroid = v_add(centroid, p[i]);
        }
        centroid = v_mul(centroid, 1.0f / 8.0f);

        Vector3 v0 = v_add(v_add(v_sub(p[1], p[0]), v_sub(p[3], p[2])),
                           v_add(v_sub(p[5], p[4]), v_sub(p[7], p[6])));
        v0 = v_mul(v0, 0.25f);

        Vector3 v1 = v_add(v_add(v_sub(p[2], p[0]), v_sub(p[3], p[1])),
                           v_add(v_sub(p[6], p[4]), v_sub(p[7], p[5])));
        v1 = v_mul(v1, 0.25f);

        Vector3 v2 = v_add(v_add(v_sub(p[4], p[0]), v_sub(p[5], p[1])),
                           v_add(v_sub(p[6], p[2]), v_sub(p[7], p[3])));
        v2 = v_mul(v2, 0.25f);

        float len_v0 = v_length(v0);
        float len_v1 = v_length(v1);
        float len_v2 = v_length(v2);

        if (iter > 0 &&
            fabsf(len_v0 - shape.x) < VGS_EARLY_OUT_EPS &&
            fabsf(len_v1 - shape.y) < VGS_EARLY_OUT_EPS &&
            fabsf(len_v2 - shape.z) < VGS_EARLY_OUT_EPS) {
            float dot01 = v_dot(v0, v1);
            float dot02 = v_dot(v0, v2);
            float dot12 = v_dot(v1, v2);
            float eps_sq = VGS_EARLY_OUT_EPS * rest_edge * rest_edge;
            if (fabsf(dot01) < eps_sq && fabsf(dot02) < eps_sq && fabsf(dot12) < eps_sq) {
                break;
            }
        }

        if (!voxel->simulate_dofs) {
            return;
        }

        Vector3 u0 = v_sub(v0, v_mul(v_add(vgs_project(v1, v0), vgs_project(v2, v0)), VGS_ALPHA));
        Vector3 u1 = v_sub(v1, v_mul(v_add(vgs_project(v2, v1), vgs_project(v0, v1)), VGS_ALPHA));
        Vector3 u2 = v_sub(v2, v_mul(v_add(vgs_project(v0, v2), vgs_project(v1, v2)), VGS_ALPHA));

        float len0 = v_length(u0);
        float len1 = v_length(u1);
        float len2 = v_length(u2);

        float target0 = ((1.0f - shape_beta) * shape.x) + (shape_beta * len_v0);
        float target1 = ((1.0f - shape_beta) * shape.y) + (shape_beta * len_v1);
        float target2 = ((1.0f - shape_beta) * shape.z) + (shape_beta * len_v2);

        if (len0 > VGS_EPS) u0 = v_mul(u0, target0 / len0);
        if (len1 > VGS_EPS) u1 = v_mul(u1, target1 / len1);
        if (len2 > VGS_EPS) u2 = v_mul(u2, target2 / len2);

        float volume = v_dot(v_cross(u0, u1), u2);
        if (fabsf(volume) > VGS_EPS) {
            float scale = rest_volume / volume;
            float root = fast_cbrtf(fabsf(scale));
            if (scale < 0.0f) {
                root = -root;
            }
            float factor = 0.5f * root;
            u0 = v_mul(u0, factor);
            u1 = v_mul(u1, factor);
            u2 = v_mul(u2, factor);
        }

        Vector3 new_p[8];
        new_p[0] = v_sub(v_sub(v_sub(centroid, u0), u1), u2);
        new_p[1] = v_sub(v_sub(v_add(centroid, u0), u1), u2);
        new_p[2] = v_sub(v_add(v_sub(centroid, u0), u1), u2);
        new_p[3] = v_sub(v_add(v_add(centroid, u0), u1), u2);
        new_p[4] = v_add(v_sub(v_sub(centroid, u0), u1), u2);
        new_p[5] = v_add(v_sub(v_add(centroid, u0), u1), u2);
        new_p[6] = v_add(v_add(v_sub(centroid, u0), u1), u2);
        new_p[7] = v_add(v_add(v_add(centroid, u0), u1), u2);

        for (int i = 0; i < 8; ++i) {
            if (fit_w[i] == 0.0f) {
                continue;
            }
            p[i] = new_p[i];
        }
    }

    for (int i = 0; i < 8; ++i) {
        if (apply_w[i] == 0.0f) {
            continue;
        }
        Vector3 delta = v_sub(p[i], orig[i]);
        Particle *part = voxel->particles[i];
        if (part && part->inv_mass > 0.0f) {
            part->jacobi_slots[i].dx = v_mul(delta, apply_w[i]);
            part->jacobi_slots[i].weight = apply_w[i];
        }
    }
}

typedef struct {
    Particle **list;
    int count;
    float half_player;
    float omega;
    float eps;
    PairCorrection *local_corrections;
    int correction_slots;
} ParticleCollisionJob;

static bool reserve_pair_correction_scratch(int count) {
    int slots = pbd_pool.thread_count + 1;
    if (slots < 1) slots = 1;
    size_t needed = (size_t)count * (size_t)slots;
    if (needed > SIZE_MAX / sizeof(PairCorrection)) return false;
    if (needed > pairCorrectionScratchCapacity || slots != pairCorrectionScratchSlots) {
        PairCorrection *next = realloc(pairCorrectionScratch, needed * sizeof(*next));
        if (!next) return false;
        pairCorrectionScratch = next;
        pairCorrectionScratchCapacity = needed;
        pairCorrectionScratchSlots = slots;
    }
    memset(pairCorrectionScratch, 0, needed * sizeof(*pairCorrectionScratch));
    return true;
}

static inline void accumulate_pair_correction(ParticleCollisionJob *job, int worker_id,
                                              int particle_index, Particle *particle,
                                              Vector3 delta, float weight) { //pointer
    if (weight <= 0.0f) return;
    if (!job->local_corrections) {
        accumulate_particle_correction(particle, delta, weight);
        return;
    }
    int slot = (worker_id >= 0 && worker_id < job->correction_slots - 1)
        ? worker_id : job->correction_slots - 1;
    PairCorrection *correction = &job->local_corrections[(size_t)slot * (size_t)job->count +
                                                         (size_t)particle_index];
    correction->x += delta.x * weight;
    correction->y += delta.y * weight;
    correction->z += delta.z * weight;
    correction->weight += weight;
}

static bool particles_are_local_structural_neighbors(const Particle *a, const Particle *b) {
    if(!a||!b)return false;
    if(a->collision_group>=MAX_VOXELS && b->collision_group>=MAX_VOXELS){
        /* Same segment, parent/child and adjacent sockets do not self-collide. */
        const int parent[19]={-1,0,1,2,2,4,5,2,7,8,1,10,11,1,13,14,2,2,3};
        int x=a->collision_group-MAX_VOXELS,y=b->collision_group-MAX_VOXELS;
        if(x<19&&y<19)return x==y||parent[x]==y||parent[y]==x||parent[x]==parent[y];
    }
    if (a->collision_group < 0 || a->collision_group != b->collision_group) {
        return false;
    }
    const float step = VOXEL_SIZE * 0.5f;
    float dx = (float)(a->rest_cell_x - b->rest_cell_x) * step;
    float dy = (float)(a->rest_cell_y - b->rest_cell_y) * step;
    float dz = (float)(a->rest_cell_z - b->rest_cell_z) * step;
    float target = a->radius + b->radius + 1e-5f;
    return dx * dx + dy * dy + dz * dz <= target * target;
}

static void gather_particle_pair_collisions_range(int start, int end, int worker_id, void *user) {
    ParticleCollisionJob *job = (ParticleCollisionJob *)user;
    const float omega = job->omega;
    const float eps = job->eps;

    Particle **list = job->list;
    int count = job->count;
    if (end > count) {
        end = count;
    }
    for (int i = start; i < end; ++i) {
        Particle *pa = list[i];
        if (!pa) {
            continue;
        }
        float wa = pa->inv_mass;
        if (wa <= 0.0f) {
            continue;
        }

        // Scene projection is gathered into the same Jacobi correction set as
        // particle pairs, avoiding a separate parallel pass/dispatch.
        Vector3 scene_pos = pa->predicted_pos;
        float scene_radius_sq = pa->radius * pa->radius;
        for (int player_idx = 0; player_idx < activePlayers; ++player_idx) {
            Player *pl = &players[player_idx];
            if (pl->respawn_timer > 0.0f || go_combat_actor(player_idx)) continue;
            BoundingBox body = combatant_bounds(player_idx, PLAYER_SIZE*.5f);
            Vector3 box_min=body.min, box_max=body.max;
            Vector3 imageOffset=v_sub(world_image(pl->pos,scene_pos),pl->pos);
            box_min=v_add(box_min,imageOffset);box_max=v_add(box_max,imageOffset);
            Vector3 nearest = { clampf(scene_pos.x, box_min.x, box_max.x),
                                clampf(scene_pos.y, box_min.y, box_max.y),
                                clampf(scene_pos.z, box_min.z, box_max.z) };
            Vector3 scene_delta = v_sub(scene_pos, nearest);
            float scene_dist_sq = v_dot(scene_delta, scene_delta);
            if (scene_dist_sq < scene_radius_sq) {
                float scene_dist = sqrtf(fmaxf(scene_dist_sq, eps));
                float penetration = pa->radius - scene_dist;
                Vector3 normal = (scene_dist > eps)
                    ? v_mul(scene_delta, 1.0f / scene_dist)
                    : (Vector3){ 0.0f, 1.0f, 0.0f };
                scene_pos = v_add(scene_pos, v_mul(normal, penetration));
            }
        }
        Vector3 scene_correction = v_sub(scene_pos, pa->predicted_pos);
        if (scene_correction.x != 0.0f || scene_correction.y != 0.0f ||
            scene_correction.z != 0.0f) {
            accumulate_pair_correction(job, worker_id, i, pa, scene_correction, 1.0f);
        }

        int ax = pa->cell_x;
        int ay = pa->cell_y;
        int az = pa->cell_z;

        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    if (dz < 0 || (dz == 0 && dy < 0) ||
                        (dz == 0 && dy == 0 && dx < 0)) continue;
                    int nx = ax + dx;
                    int ny = ay + dy;
                    int nz = az + dz;
                    int h = particle_hash(nx, ny, nz);

                    int head = atomic_load_explicit(&particle_hash_head[h], memory_order_relaxed);
                    for (int idx = head; idx != -1; idx = particle_hash_next[idx]) {
                        if (idx < 0 || idx >= count) {
                            break;
                        }
                        Particle *pb = list[idx];
                        if (!pb) {
                            continue;
                        }
                        if (pb == pa) {
                            continue;
                        }
                        if (dx == 0 && dy == 0 && dz == 0 && idx <= i) {
                            continue;
                        }
                        if (pb->cell_x != world_grid(nx) || pb->cell_y != ny || pb->cell_z != world_grid(nz)) {
                            continue;
                        }
                        if (particles_are_local_structural_neighbors(pa, pb)) continue;

                        float wb = pb->inv_mass;
                        float w_sum = wa + wb;
                        if (w_sum <= 0.0f) {
                            continue;
                        }

                        float radiusA = pa->radius;
                        float radiusB = pb->radius;
                        Vector3 delta = world_delta(pa->predicted_pos, pb->predicted_pos);
                        float dist_sq = v_dot(delta, delta);
                        float target_dist = radiusA + radiusB;

                        if (dist_sq >= (target_dist * target_dist)) {
                            continue;
                        }

                        float dist = sqrtf(fmaxf(dist_sq, eps));
                        float penetration = target_dist - dist;
                        if (penetration <= 0.0f) {
                            continue;
                        }

                        Vector3 normal = (dist > eps)
                            ? v_mul(delta, 1.0f / dist)
                            : (Vector3){ 1.0f, 0.0f, 0.0f };

                        float h_corr = 0.5f * penetration;
                        float scale = omega * h_corr / w_sum;

                        float damp_factor = 1.0f;
                        if (pa->break_timer > 0 || pb->break_timer > 0) {
                            int max_timer = (pa->break_timer > pb->break_timer) ? pa->break_timer : pb->break_timer;
                            damp_factor = clampf(1.0f - (float)max_timer / (float)BREAK_DAMP_FRAMES,
                                                 0.0f, 1.0f);
                        }

                        if (wa > 0.0f) {
                            Vector3 da = v_mul(normal, scale * wa * damp_factor);
                            accumulate_pair_correction(job, worker_id, i, pa, da, 1.0f);
                        }
                        if (wb > 0.0f) {
                            Vector3 db = v_mul(normal, -scale * wb * damp_factor);
                            accumulate_pair_correction(job, worker_id, idx, pb, db, 1.0f);
                        }
                    }
                }
            }
        }
    }
}

typedef struct {
    Particle **list;
    int count;
    PairCorrection *corrections;
    int slots;
} PairCorrectionApplyJob;

static void apply_pair_corrections_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    PairCorrectionApplyJob *job = (PairCorrectionApplyJob *)user;
    for (int i = start; i < end; ++i) {
        PairCorrection total = { 0 };
        for (int slot = 0; slot < job->slots; ++slot) {
            PairCorrection value = job->corrections[(size_t)slot * (size_t)job->count + (size_t)i];
            total.x += value.x; total.y += value.y; total.z += value.z;
            total.weight += value.weight;
        }
        Particle *particle = job->list[i]; //pointer
        if (!particle || total.weight <= 0.0f) continue;
        float scale = PBD_SOR_FACTOR / total.weight;
        particle->predicted_pos = v_add(particle->predicted_pos,
            (Vector3){ total.x * scale, total.y * scale, total.z * scale });
    }
}

// Gather collision corrections against the scene and neighbouring voxels (Jacobi form).
static void gather_particle_collisions(float dt, Particle **list, int count) {
    (void)dt;

    const float half_player = PLAYER_SIZE * 0.5f;
    const float omega = COLLISION_RELAXATION;
    const float eps = 1e-6f;
    bool use_local_corrections = reserve_pair_correction_scratch(count);
    if (!use_local_corrections) reset_particle_accumulators();

    ParticleCollisionJob job = {
        .list = list,
        .count = count,
        .half_player = half_player,
        .omega = omega,
        .eps = eps,
        .local_corrections = use_local_corrections ? pairCorrectionScratch : NULL,
        .correction_slots = use_local_corrections ? pairCorrectionScratchSlots : 0
    };
    // A fluid-only workload has no solid/fluid pairs, and PBF handles all
    // fluid/fluid separation. Avoid walking every neighbor chain just to reject it.
    if (sim_particle_count > 0) {
        pbd_parallel_for(0, count, gather_particle_pair_collisions_range, &job);
        if (use_local_corrections) {
            PairCorrectionApplyJob apply_job = {
                .list = list, .count = count, .corrections = pairCorrectionScratch,
                .slots = pairCorrectionScratchSlots
            };
            pbd_parallel_for(0, count, apply_pair_corrections_range, &apply_job);
        } else {
            apply_particle_accumulators();
        }
    }
}

static void gather_voxel_shape_constraints_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        int v_idx = active_voxels[i];
        Voxel *voxel = &voxels[v_idx];
        if (voxel->isBullet || voxel->type != 0) {
            continue;
        }
        gather_voxel_shape_constraints(voxel);
    }
}

static void rebuild_glue_constraints(void) {
    collisionTopologyDirty = true;
    for (int i = 0; i < voxel_count; ++i) {
        // Authored articulated welds are not grid-neighbor glue. Preserve live
        // links (including real cuts) when activating unrelated world terrain.
        if(voxels[i].golemOwned && voxels[i].persistentConstruction)continue;
        memset(voxels[i].glued_faces, 0, sizeof(voxels[i].glued_faces));
        for (int f = 0; f < 6; ++f) voxels[i].glued_neighbors[f] = -1;
    }
    glue_neighbor_faces();
}

static int gather_glued_neighbors(int voxel_idx, int *out, int max_out) {
    if (!out || max_out <= 0 || voxel_idx < 0 || voxel_idx >= voxel_count) {
        return 0;
    }
    Voxel *v = &voxels[voxel_idx];
    int count = 0;
    for (int face = 0; face < 6; ++face) {
        if (!v->glued_faces[face]) {
            continue;
        }
        int nidx = v->glued_neighbors[face];
        if (nidx < 0 || nidx >= voxel_count) {
            int nx = v->gx + face_offsets[face][0];
            int ny = v->gy + face_offsets[face][1];
            int nz = v->gz + face_offsets[face][2];
            nidx = table_get(nx, ny, nz);
            if (nidx >= 0 && nidx < voxel_count) {
                v->glued_neighbors[face] = nidx;
            }
        }
        if (nidx < 0 || nidx >= voxel_count) {
            continue;
        }
        if (!voxels[nidx].simulate || voxels[nidx].isBullet) {
            continue;
        }
        if (count < max_out) {
            out[count++] = nidx;
        }
    }
    return count;
}

static int gather_glued_neighbors_symmetric(int voxel_idx, int *out, int max_out) {
    if (!out || max_out <= 0 || voxel_idx < 0 || voxel_idx >= voxel_count) {
        return 0;
    }
    Voxel *v = &voxels[voxel_idx];
    int count = 0;
    for (int face = 0; face < 6; ++face) {
        if (!v->glued_faces[face]) {
            continue;
        }
        int nidx = v->glued_neighbors[face];
        if (nidx < 0 || nidx >= voxel_count) {
            int nx = v->gx + face_offsets[face][0];
            int ny = v->gy + face_offsets[face][1];
            int nz = v->gz + face_offsets[face][2];
            nidx = table_get(nx, ny, nz);
            if (nidx >= 0 && nidx < voxel_count) {
                v->glued_neighbors[face] = nidx;
            }
        }
        if (nidx < 0 || nidx >= voxel_count) {
            continue;
        }
        Voxel *neighbor = &voxels[nidx];
        if (!neighbor->simulate || neighbor->isBullet || neighbor->type != 0) {
            continue;
        }
        if (!neighbor->glued_faces[opposite_face[face]]) {
            continue;
        }
        if (count < max_out) {
            out[count++] = nidx;
        }
    }
    return count;
}


static int build_glue_cluster_indices(int start_idx, int *out_indices)
{
    if (start_idx < 0 || start_idx >= voxel_count || !out_indices) {
        return 0;
    }
    if (!voxels[start_idx].simulate || voxels[start_idx].isBullet) {
        return 0;
    }

    memset(glueClusterVisited, 0, sizeof(unsigned char) * (size_t)voxel_count);

    int head = 0;
    int tail = 0;
    out_indices[tail++] = start_idx;
    glueClusterVisited[start_idx] = 1;

    while (head < tail) {
        int idx = out_indices[head++];
        int neighbors[MAX_FACE_NEIGHBORS];
        int neighbor_count = gather_glued_neighbors(idx, neighbors, MAX_FACE_NEIGHBORS);
        for (int n = 0; n < neighbor_count; ++n) {
            int neighbor = neighbors[n];
            if (neighbor < 0 || neighbor >= voxel_count) {
                continue;
            }
             if (!voxels[neighbor].simulate || voxels[neighbor].isBullet) {
                 continue;
             }
            if (glueClusterVisited[neighbor]) {
                continue;
            }
            if (tail >= MAX_VOXELS) {
                break;
            }
            glueClusterVisited[neighbor] = 1;
            out_indices[tail++] = neighbor;
        }
        if (tail >= MAX_VOXELS) {
            break;
        }
    }

    return tail;
}

static void build_glue_cluster_ids(int *out_cluster_id)
{
    if (!out_cluster_id || voxel_count <= 0) {
        return;
    }

    static unsigned char cluster_visited[MAX_VOXELS];
    static int cluster_members[MAX_VOXELS];

    for (int i = 0; i < voxel_count; ++i) {
        out_cluster_id[i] = -1;
    }
    memset(cluster_visited, 0, sizeof(unsigned char) * (size_t)voxel_count);

    for (int i = 0; i < voxel_count; ++i) {
        if (!voxels[i].simulate || !voxels[i].glueEligible) {
            continue;
        }
        if (cluster_visited[i]) {
            continue;
        }

        int head = 0;
        int tail = 0;
        cluster_members[tail++] = i;
        cluster_visited[i] = 1;

        while (head < tail) {
            int idx = cluster_members[head++];
            int neighbors[MAX_FACE_NEIGHBORS];
            int neighbor_count = gather_glued_neighbors(idx, neighbors, MAX_FACE_NEIGHBORS);
            for (int n = 0; n < neighbor_count; ++n) {
                int neighbor = neighbors[n];
                if (neighbor < 0 || neighbor >= voxel_count) {
                    continue;
                }
                if (!voxels[neighbor].simulate || !voxels[neighbor].glueEligible) {
                    continue;
                }
                if (cluster_visited[neighbor]) {
                    continue;
                }
                if (tail >= MAX_VOXELS) {
                    break;
                }
                cluster_visited[neighbor] = 1;
                cluster_members[tail++] = neighbor;
            }
            if (tail >= MAX_VOXELS) {
                break;
            }
        }

        int rep = cluster_members[0];
        for (int m = 1; m < tail; ++m) {
            if (cluster_members[m] < rep) {
                rep = cluster_members[m];
            }
        }
        for (int m = 0; m < tail; ++m) {
            out_cluster_id[cluster_members[m]] = rep;
        }
    }
}

static bool dynamic_voxel_is_collision_shell(int voxel_index)
{
    if (voxel_index < 0 || voxel_index >= voxel_count) return true;
    const Voxel *voxel = &voxels[voxel_index];
    if (!voxel->simulate || voxel->isBullet || voxel->type != 0 || !voxel->glueEligible) {
        return true;
    }

    // Only cull a voxel when topology proves that every face is covered by a
    // reciprocal, same-resolution structural neighbour.  Mixed-resolution and
    // otherwise ambiguous joins remain shell collision geometry.
    const float edge_epsilon = VOXEL_SIZE * 0.01f;
    for (int face = 0; face < 6; ++face) {
        if (!voxel->glued_faces[face]) return true;
        int neighbor_index = voxel->glued_neighbors[face];
        if (neighbor_index < 0 || neighbor_index >= voxel_count) {
            int nx = voxel->gx + face_offsets[face][0];
            int ny = voxel->gy + face_offsets[face][1];
            int nz = voxel->gz + face_offsets[face][2];
            neighbor_index = table_get(nx, ny, nz);
        }
        if (neighbor_index < 0 || neighbor_index >= voxel_count ||
            neighbor_index == voxel_index) return true;
        const Voxel *neighbor = &voxels[neighbor_index];
        if (!neighbor->simulate || neighbor->isBullet || neighbor->type != 0 ||
            !neighbor->glueEligible ||
            !neighbor->glued_faces[opposite_face[face]] ||
            fabsf(neighbor->rest_edge - voxel->rest_edge) > edge_epsilon) return true;
    }
    return false;
}

static int compare_static_surface_faces(const void *left, const void *right)
{
    const StaticSurfaceFace *a = left;
    const StaticSurfaceFace *b = right;
    if (a->plane != b->plane) return (a->plane > b->plane) - (a->plane < b->plane);
    if (a->positive != b->positive) return (a->positive > b->positive) - (a->positive < b->positive);
    if (a->layer != b->layer) return (a->layer > b->layer) - (a->layer < b->layer);
    if (a->j != b->j) return (a->j > b->j) - (a->j < b->j);
    return (a->i > b->i) - (a->i < b->i);
}

static int compare_static_surface_refs(const void *left, const void *right)
{
    const StaticSurfaceRef *a = left;
    const StaticSurfaceRef *b = right;
    if (a->x != b->x) return (a->x > b->x) - (a->x < b->x);
    if (a->y != b->y) return (a->y > b->y) - (a->y < b->y);
    if (a->z != b->z) return (a->z > b->z) - (a->z < b->z);
    return (a->patch > b->patch) - (a->patch < b->patch);
}

static int find_static_surface_face(StaticSurfaceFace *faces, int count,
                                    int plane, bool positive, int layer, int i, int j)
{
    StaticSurfaceFace key = { .plane = plane, .layer = layer, .i = i, .j = j,
                              .positive = positive };
    int low = 0, high = count - 1;
    while (low <= high) {
        int middle = low + (high - low) / 2;
        int order = compare_static_surface_faces(&faces[middle], &key);
        if (order < 0) low = middle + 1;
        else if (order > 0) high = middle - 1;
        else return middle;
    }
    return -1;
}

static bool append_static_surface_face(StaticSurfaceFace **faces, int *count, int *capacity,
                                       int plane, bool positive, int layer, int i, int j)
{
    if (*count >= *capacity) {
        int next_capacity = *capacity ? *capacity * 2 : 4096;
        StaticSurfaceFace *next = realloc(*faces, (size_t)next_capacity * sizeof(*next));
        if (!next) return false;
        *faces = next;
        *capacity = next_capacity;
    }
    (*faces)[(*count)++] = (StaticSurfaceFace){
        .plane = plane, .layer = layer, .i = i, .j = j, .positive = positive
    };
    return true;
}

static bool append_static_surface_ref(StaticSurfaceRef **refs, int *count, int *capacity,
                                      int x, int y, int z, int patch)
{
    if (*count >= *capacity) {
        int next_capacity = *capacity ? *capacity * 2 : 4096;
        StaticSurfaceRef *next = realloc(*refs, (size_t)next_capacity * sizeof(*next));
        if (!next) return false;
        *refs = next;
        *capacity = next_capacity;
    }
    (*refs)[(*count)++] = (StaticSurfaceRef){ world_grid(x), y, world_grid(z), patch };
    return true;
}

static uint32_t static_surface_hash_coord(int x, int y, int z, int size)
{
    uint32_t h = (uint32_t)x * 73856093u;
    h ^= (uint32_t)y * 19349663u;
    h ^= (uint32_t)z * 83492791u;
    return h & (uint32_t)(size - 1);
}

static inline bool is_static_solid_cell(int x, int y, int z) {
    int idx = table_get_static_only(x, y, z);
    if (idx < 0 || idx >= voxel_count) return false;
    return !voxel_is_fluid(&voxels[idx]);
}

static bool rebuild_static_surface_cache_legacy(void)
{
    StaticSurfaceFace *faces = NULL;
    StaticSurfaceRef *refs = NULL;
    int face_count = 0, face_capacity = 0;
    int ref_count = 0, ref_capacity = 0;
    staticSurfaceOccupiedCellCount = 0;
    patchCount = 0;

    for (int voxel_index = 0; voxel_index < voxel_count; ++voxel_index) {
        const Voxel *voxel = &voxels[voxel_index];
        if (voxel->simulate || voxel_is_fluid(voxel)) continue;
        for (int z = voxel->min_gz; z <= voxel->max_gz; ++z) {
            for (int y = voxel->min_gy; y <= voxel->max_gy; ++y) {
                for (int x = voxel->min_gx; x <= voxel->max_gx; ++x) {
                    if (table_get_static_only(x, y, z) != voxel_index) continue;
                    ++staticSurfaceOccupiedCellCount;
                    if (!is_static_solid_cell(x + 1, y, z) &&
                        !append_static_surface_face(&faces, &face_count, &face_capacity, 2, true, x, y, z)) goto fail;
                    if (!is_static_solid_cell(x - 1, y, z) &&
                        !append_static_surface_face(&faces, &face_count, &face_capacity, 2, false, x, y, z)) goto fail;
                    if (!is_static_solid_cell(x, y + 1, z) &&
                        !append_static_surface_face(&faces, &face_count, &face_capacity, 1, true, y, x, z)) goto fail;
                    if (!is_static_solid_cell(x, y - 1, z) &&
                        !append_static_surface_face(&faces, &face_count, &face_capacity, 1, false, y, x, z)) goto fail;
                    if (!is_static_solid_cell(x, y, z + 1) &&
                        !append_static_surface_face(&faces, &face_count, &face_capacity, 0, true, z, x, y)) goto fail;
                    if (!is_static_solid_cell(x, y, z - 1) &&
                        !append_static_surface_face(&faces, &face_count, &face_capacity, 0, false, z, x, y)) goto fail;
                }
            }
        }
    }

    qsort(faces, (size_t)face_count, sizeof(*faces), compare_static_surface_faces);
    for (int index = 0; index < face_count; ++index) {
        StaticSurfaceFace *face = &faces[index];
        if (face->used) continue;
        int width = 1;
        for (;;) {
            int found = find_static_surface_face(faces, face_count, face->plane, face->positive,
                                                 face->layer, face->i + width, face->j);
            if (found < 0 || faces[found].used) break;
            ++width;
        }
        int height = 1;
        for (;;) {
            bool complete = true;
            for (int di = 0; di < width; ++di) {
                int found = find_static_surface_face(faces, face_count, face->plane, face->positive,
                                                     face->layer, face->i + di, face->j + height);
                if (found < 0 || faces[found].used) { complete = false; break; }
            }
            if (!complete) break;
            ++height;
        }
        for (int dj = 0; dj < height; ++dj) {
            for (int di = 0; di < width; ++di) {
                int found = find_static_surface_face(faces, face_count, face->plane, face->positive,
                                                     face->layer, face->i + di, face->j + dj);
                if (found >= 0) faces[found].used = true;
            }
        }
        if (!emit_patch(face->plane, face->layer, face->i, face->j,
                        width, height, face->positive)) goto fail;
    }

    for (int patch_index = 0; patch_index < patchCount; ++patch_index) {
        const Patch *patch = &patches[patch_index];
        for (int dj = 0; dj < patch->dj; ++dj) {
            for (int di = 0; di < patch->di; ++di) {
                int i = patch->i0 + di, j = patch->j0 + dj;
                int x, y, z;
                if (patch->plane == 0) {
                    x = i; y = j; z = patch->layer + (patch->positive ? 1 : -1);
                } else if (patch->plane == 1) {
                    x = i; y = patch->layer + (patch->positive ? 1 : -1); z = j;
                } else {
                    x = patch->layer + (patch->positive ? 1 : -1); y = i; z = j;
                }
                if (!append_static_surface_ref(&refs, &ref_count, &ref_capacity,
                                               x, y, z, patch_index)) goto fail;
            }
        }
    }
    qsort(refs, (size_t)ref_count, sizeof(*refs), compare_static_surface_refs);

    if (ref_count > staticSurfacePatchRefCapacity) {
        int *next = realloc(staticSurfacePatchRefs, (size_t)ref_count * sizeof(*next));
        if (!next) goto fail;
        staticSurfacePatchRefs = next;
        staticSurfacePatchRefCapacity = ref_count;
    }
    if (ref_count > staticSurfaceCellCapacity) {
        StaticSurfaceCell *next = realloc(staticSurfaceCells, (size_t)ref_count * sizeof(*next));
        if (!next) goto fail;
        staticSurfaceCells = next;
        staticSurfaceCellCapacity = ref_count;
    }
    staticSurfaceCellCount = 0;
    staticSurfacePatchRefCount = 0;
    for (int i = 0; i < ref_count;) {
        int start = staticSurfacePatchRefCount;
        int x = refs[i].x, y = refs[i].y, z = refs[i].z;
        do {
            staticSurfacePatchRefs[staticSurfacePatchRefCount++] = refs[i].patch;
            ++i;
        } while (i < ref_count && refs[i].x == x && refs[i].y == y && refs[i].z == z);
        staticSurfaceCells[staticSurfaceCellCount++] = (StaticSurfaceCell){
            x, y, z, start, staticSurfacePatchRefCount - start
        };
    }

    int hash_size = 1024;
    while (hash_size < staticSurfaceCellCount * 2) hash_size <<= 1;
    if (hash_size != staticSurfaceHashSize) {
        int *next = realloc(staticSurfaceHash, (size_t)hash_size * sizeof(*next));
        if (!next) goto fail;
        staticSurfaceHash = next;
        staticSurfaceHashSize = hash_size;
    }
    for (int i = 0; i < staticSurfaceHashSize; ++i) staticSurfaceHash[i] = -1;
    for (int i = 0; i < staticSurfaceCellCount; ++i) {
        StaticSurfaceCell *cell = &staticSurfaceCells[i];
        uint32_t slot = static_surface_hash_coord(cell->x, cell->y, cell->z,
                                                  staticSurfaceHashSize);
        while (staticSurfaceHash[slot] >= 0) slot = (slot + 1u) & (uint32_t)(staticSurfaceHashSize - 1);
        staticSurfaceHash[slot] = i;
    }
    staticSurfaceGeneration = staticHashGeneration;
    free(faces);
    free(refs);
    return true;

fail:
    free(faces);
    free(refs);
    return false;
}

#include "static_collision_cache.inc"

static bool ensure_static_surface_cache(void)
{
    rebuild_static_hash_if_dirty();
    return staticSurfaceGeneration == staticHashGeneration || rebuild_static_surface_cache();
}

static const StaticSurfaceCell *find_static_surface_cell(int x, int y, int z)
{
    if (staticSurfaceHashSize <= 0 || !staticSurfaceHash) return NULL;
    uint32_t slot = static_surface_hash_coord(x, y, z, staticSurfaceHashSize);
    for (int probe = 0; probe < staticSurfaceHashSize; ++probe) {
        int index = staticSurfaceHash[slot];
        if (index < 0) return NULL;
        const StaticSurfaceCell *cell = &staticSurfaceCells[index];
        if (cell->x == x && cell->y == y && cell->z == z) return cell;
        slot = (slot + 1u) & (uint32_t)(staticSurfaceHashSize - 1);
    }
    return NULL;
}

static int glue_topology_hash_lookup(int x, int y, int z)
{
    uint32_t slot = static_surface_hash_coord(x, y, z, HASH_SIZE);
    for (int probe = 0; probe < HASH_SIZE; ++probe) {
        int voxel_index = glueTopologyHashVoxel[slot];
        if (voxel_index < 0) return -1;
        if (glueTopologyHashX[slot] == x && glueTopologyHashY[slot] == y &&
            glueTopologyHashZ[slot] == z) return voxel_index;
        slot = (slot + 1u) & (HASH_SIZE - 1u);
    }
    return -1;
}

static void rebuild_glue_topology_neighbors(void)
{
    memset(glueTopologyHashVoxel, 0xff, sizeof(glueTopologyHashVoxel));
    memset(collisionVoxelGlueNeighbors, 0xff,
           (size_t)voxel_count * sizeof(collisionVoxelGlueNeighbors[0]));
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (!voxel->simulate || voxel->isBullet || voxel->type != 0) continue;
        int x = voxel->orig_min_gx;
        int y = voxel->orig_min_gy;
        int z = voxel->orig_min_gz;
        uint32_t slot = static_surface_hash_coord(x, y, z, HASH_SIZE);
        for (int probe = 0; probe < HASH_SIZE; ++probe) {
            if (glueTopologyHashVoxel[slot] < 0) {
                glueTopologyHashVoxel[slot] = i;
                glueTopologyHashX[slot] = x;
                glueTopologyHashY[slot] = y;
                glueTopologyHashZ[slot] = z;
                break;
            }
            slot = (slot + 1u) & (HASH_SIZE - 1u);
        }
    }
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        if (!voxel->simulate || voxel->isBullet || voxel->type != 0) continue;
        for (int face = 0; face < 6; ++face) {
            if (!voxel->glued_faces[face]) continue;
            int nidx = voxel->glued_neighbors[face];
            if (nidx >= 0 && nidx < voxel_count) {
                collisionVoxelGlueNeighbors[i][face] = nidx;
            } else {
                collisionVoxelGlueNeighbors[i][face] = glue_topology_hash_lookup(
                    voxel->orig_min_gx + face_offsets[face][0],
                    voxel->orig_min_gy + face_offsets[face][1],
                    voxel->orig_min_gz + face_offsets[face][2]);
            }
        }
    }
}

static void rebuild_dynamic_collision_particles(void)
{
    if (particle_pool_count > 0) {
        memset(collision_particle_structural_refs, 0,
               (size_t)particle_pool_count * sizeof(collision_particle_structural_refs[0]));
        memset(collision_particle_shell_refs, 0,
               (size_t)particle_pool_count * sizeof(collision_particle_shell_refs[0]));
    }

    for (int voxel_index = 0; voxel_index < voxel_count; ++voxel_index) {
        const Voxel *voxel = &voxels[voxel_index];
        if (!voxel->simulate || voxel->isBullet || voxel->type != 0) continue;
        bool shell = dynamic_voxel_is_collision_shell(voxel_index);
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxel->particles[corner]; //pointer
            if (!particle) continue;
            ptrdiff_t pool_index = particle - particles_pool;
            if (pool_index < 0 || pool_index >= particle_pool_count) continue;
            uint16_t *structural = &collision_particle_structural_refs[pool_index];
            if (*structural != UINT16_MAX) ++(*structural);
            if (shell) {
                uint16_t *shell_refs = &collision_particle_shell_refs[pool_index];
                if (*shell_refs != UINT16_MAX) ++(*shell_refs);
            }
        }
    }

    collision_particle_count = 0;
    for (int i = 0; i < sim_particle_count; ++i) {
        Particle *particle = sim_particles[i]; //pointer
        if (!particle) continue;
        ptrdiff_t pool_index = particle - particles_pool;
        bool include = getenv("FPS_COLLISION_DYNAMIC_LEGACY") != NULL ||
                       pool_index < 0 || pool_index >= particle_pool_count ||
                       collision_particle_structural_refs[pool_index] == 0 ||
                       collision_particle_shell_refs[pool_index] > 0;
        if (include && collision_particle_count < MAX_PARTICLES) {
            collision_particles[collision_particle_count++] = particle;
        }
    }
}

static void rebuild_particle_collision_metadata(void)
{
    if (!collisionTopologyDirty) return;
    for (int i = 0; i < sim_particle_count; ++i) {
        if (sim_particles[i]) sim_particles[i]->collision_group = -1;
    }
    rebuild_glue_topology_neighbors();
    build_glue_cluster_ids(collisionVoxelClusterIds);
    for (int voxel_index = 0; voxel_index < voxel_count; ++voxel_index) {
        Voxel *voxel = &voxels[voxel_index];
        if (!voxel->simulate || voxel->type != 0) continue;
        int group = collisionVoxelClusterIds[voxel_index];
        if (group < 0) group = voxel_index;
        for (int corner = 0; corner < 8; ++corner) {
            Particle *particle = voxel->particles[corner]; //pointer
            if (!particle || particle->sim_index < 0) continue;
            if (particle->collision_group == -1) particle->collision_group = group;
            else if (particle->collision_group != group) particle->collision_group = -2;
        }
    }
    for (int i = 0; i < sim_particle_count; ++i) {
        if (sim_particles[i] && sim_particles[i]->collision_group == -2) {
            sim_particles[i]->collision_group = -1;
        }
    }
    golem_collision_groups();
    rebuild_dynamic_collision_particles();
    ++collisionMetadataGeneration;
    if (collisionMetadataGeneration == 0) collisionMetadataGeneration = 1;
    collisionTopologyDirty = false;
}

static void log_dynamic_glue_cluster_breaks(void)
{
    if (!debugLogGlueClusters || voxel_count <= 0) {
        return;
    }

    static int currentClusterId[MAX_VOXELS];
    static int currentClusterSize[MAX_VOXELS];
    static int clusterMembers[MAX_VOXELS];
    static int oldClusterPrimary[MAX_VOXELS];
    static int oldClusterSecondary[MAX_VOXELS];
    static int oldClusterNewCount[MAX_VOXELS];
    static int oldClusterTag[MAX_VOXELS];
    static unsigned char oldClusterLogged[MAX_VOXELS];

    for (int i = 0; i < voxel_count; ++i) {
        currentClusterId[i] = -1;
        currentClusterSize[i] = 0;
    }

    for (int i = 0; i < voxel_count; ++i) {
        if (!voxels[i].simulate || !voxels[i].glueEligible) {
            continue;
        }
        if (currentClusterId[i] != -1) {
            continue;
        }

        int head = 0;
        int tail = 0;
        clusterMembers[tail++] = i;
        currentClusterId[i] = -2;

        while (head < tail) {
            int idx = clusterMembers[head++];
            int neighbors[MAX_FACE_NEIGHBORS];
            int neighbor_count = gather_glued_neighbors(idx, neighbors, MAX_FACE_NEIGHBORS);
            for (int n = 0; n < neighbor_count; ++n) {
                int neighbor = neighbors[n];
                if (neighbor < 0 || neighbor >= voxel_count) {
                    continue;
                }
                if (!voxels[neighbor].simulate || !voxels[neighbor].glueEligible) {
                    continue;
                }
                if (currentClusterId[neighbor] != -1) {
                    continue;
                }
                currentClusterId[neighbor] = -2;
                clusterMembers[tail++] = neighbor;
                if (tail >= MAX_VOXELS) {
                    break;
                }
            }
            if (tail >= MAX_VOXELS) {
                break;
            }
        }

        int rep = clusterMembers[0];
        for (int m = 1; m < tail; ++m) {
            if (clusterMembers[m] < rep) {
                rep = clusterMembers[m];
            }
        }
        for (int m = 0; m < tail; ++m) {
            currentClusterId[clusterMembers[m]] = rep;
        }
        currentClusterSize[rep] = tail;
    }

    if (dynamicGlueClustersInitialized) {
        for (int i = 0; i < voxel_count; ++i) {
            oldClusterPrimary[i] = -1;
            oldClusterSecondary[i] = -1;
            oldClusterNewCount[i] = 0;
            oldClusterTag[i] = 0;
            oldClusterLogged[i] = 0;
        }

        for (int i = 0; i < voxel_count; ++i) {
            if (!voxels[i].simulate || !voxels[i].glueEligible) {
                continue;
            }
            Voxel *voxel = &voxels[i];
            if (!voxel->prevGlueClusterValid) {
                continue;
            }
            int oldId = voxel->prevGlueClusterId;
            int newId = currentClusterId[i];
            if (oldId < 0 || newId < 0) {
                continue;
            }

            if (oldClusterTag[oldId] == 0) {
                oldClusterTag[oldId] = voxel->prevGlueClusterTag;
            }
            if (oldClusterPrimary[oldId] == -1) {
                oldClusterPrimary[oldId] = newId;
                oldClusterNewCount[oldId] = 1;
            } else if (oldClusterPrimary[oldId] != newId) {
                if (oldClusterSecondary[oldId] == -1) {
                    oldClusterSecondary[oldId] = newId;
                    oldClusterNewCount[oldId] = 2;
                } else if (oldClusterSecondary[oldId] != newId) {
                    oldClusterNewCount[oldId] = 3;
                }
            }
        }

        for (int i = 0; i < voxel_count; ++i) {
            const Voxel *voxel = &voxels[i];
            if (!voxel->prevGlueClusterValid) {
                continue;
            }
            int oldId = voxel->prevGlueClusterId;
            if (oldId < 0 || oldId >= voxel_count) {
                continue;
            }
            if (oldClusterLogged[oldId]) {
                continue;
            }
            oldClusterLogged[oldId] = 1;
            int oldSize = voxel->prevGlueClusterSize;
            if (oldSize <= 1) {
                continue;
            }
            int newCount = oldClusterNewCount[oldId];
            if (newCount > 1) {
                int primary = oldClusterPrimary[oldId];
                int secondary = oldClusterSecondary[oldId];
                int primarySize = (primary >= 0) ? currentClusterSize[primary] : 0;
                int secondarySize = (secondary >= 0) ? currentClusterSize[secondary] : 0;
                int primaryTag = (primary >= 0 && primary < voxel_count) ? voxels[primary].debugClusterTag : 0;
                int secondaryTag = (secondary >= 0 && secondary < voxel_count) ? voxels[secondary].debugClusterTag : 0;
                TraceLog(LOG_INFO,
                         "[GlueClusterBreak] cluster=%d tag=%d size=%d new_clusters=%d primary=%d tag=%d size=%d secondary=%d tag=%d size=%d",
                         oldId, oldClusterTag[oldId], oldSize, newCount,
                         primary, primaryTag, primarySize,
                         secondary, secondaryTag, secondarySize);
            }
        }
    }

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *voxel = &voxels[i];
        voxel->prevGlueClusterId = currentClusterId[i];
        if (currentClusterId[i] >= 0) {
            voxel->prevGlueClusterSize = currentClusterSize[currentClusterId[i]];
            voxel->prevGlueClusterTag = voxel->debugClusterTag;
            voxel->prevGlueClusterValid = 1;
        } else {
            voxel->prevGlueClusterSize = 0;
            voxel->prevGlueClusterTag = 0;
            voxel->prevGlueClusterValid = 0;
        }
    }
    dynamicGlueClustersInitialized = true;
}

static void set_voxel_velocity(Voxel *voxel, Vector3 vel)
{
    if (!voxel) {
        return;
    }
    voxel->vel = vel;
    for (int i = 0; i < 8; ++i) {
        Particle *p = voxel->particles[i];
        if (p->inv_mass > 0.0f) {
            p->vel = vel;
        } else {
            p->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
        }
    }
}


static bool restore_glue_cluster_to_static(const int *cluster, int cluster_count)
{
    if (!cluster || cluster_count <= 0) {
        return false;
    }

    int voxel_count_before = voxel_count;
    Voxel *snapshots = (Voxel *)malloc(sizeof(Voxel) * (size_t)cluster_count);
    int *sorted = (int *)malloc(sizeof(int) * (size_t)cluster_count);
    if (!snapshots || !sorted) {
        free(snapshots);
        free(sorted);
        return false;
    }

    for (int i = 0; i < cluster_count; ++i) {
        int idx = cluster[i];
        if (idx < 0 || idx >= voxel_count) {
            free(snapshots);
            free(sorted);
            return false;
        }
        snapshots[i] = voxels[idx];
        sorted[i] = idx;
    }

    for (int i = 0; i < cluster_count - 1; ++i) {
        for (int j = i + 1; j < cluster_count; ++j) {
            if (sorted[i] < sorted[j]) {
                int tmp = sorted[i];
                sorted[i] = sorted[j];
                sorted[j] = tmp;
            }
        }
    }

    for (int i = 0; i < cluster_count; ++i) {
        remove_voxel_index(sorted[i]);
    }
    int voxel_count_after_removal = voxel_count;
    int static_success = 0;
    bool converted = false;
    for (int i = 0; i < cluster_count; ++i) {
        if (spawn_static_covering_voxel(&snapshots[i])) {
            converted = true;
            ++static_success;
        } else {
            if (debugLogRestoreFailures) {
                TraceLog(LOG_WARNING,
                         "[RestoreFail] static restore failed voxel=%d rest=(%d..%d,%d..%d,%d..%d)",
                         i,
                         snapshots[i].rest_min_gx, snapshots[i].rest_max_gx,
                         snapshots[i].rest_min_gy, snapshots[i].rest_max_gy,
                         snapshots[i].rest_min_gz, snapshots[i].rest_max_gz);
            }
            restore_dynamic_snapshot(&snapshots[i]);
        }
    }

    if (debugLogRestoreClusters) {
        TraceLog(LOG_INFO,
                 "[RestoreCluster] count=%d voxel_count before=%d after_removal=%d after_restore=%d static_success=%d",
                 cluster_count, voxel_count_before, voxel_count_after_removal, voxel_count,
                 static_success);
    }
    if (converted) {
        int minx = INT_MAX, miny = INT_MAX, minz = INT_MAX;
        int maxx = INT_MIN, maxy = INT_MIN, maxz = INT_MIN;
        for (int i = 0; i < cluster_count; ++i) {
            const Voxel *snapshot = &snapshots[i];
            int sminx = snapshot->orig_min_gx;
            int smaxx = snapshot->orig_max_gx;
            int sminy = snapshot->orig_min_gy;
            int smaxy = snapshot->orig_max_gy;
            int sminz = snapshot->orig_min_gz;
            int smaxz = snapshot->orig_max_gz;
            if (sminx > smaxx || sminy > smaxy || sminz > smaxz) {
                voxel_grid_bounds(snapshot, &sminx, &smaxx,
                                  &sminy, &smaxy, &sminz, &smaxz);
            }
            if (sminx < minx) minx = sminx;
            if (smaxx > maxx) maxx = smaxx;
            if (sminy < miny) miny = sminy;
            if (smaxy > maxy) maxy = smaxy;
            if (sminz < minz) minz = sminz;
            if (smaxz > maxz) maxz = smaxz;
        }
        int cancelled = recycle_queue_prune_fully_restored_in_region(
            minx, maxx, miny, maxy, minz, maxz);
        if (cancelled > 0 && debugLogVoxelRecycle) {
            TraceLog(LOG_INFO,
                     "[Recycle] cancelled-restored snapshots=%d queue=%d",
                     cancelled, recycleQueueCount);
        }
    }
    free(sorted);
    free(snapshots);
    return converted;
}

static float compute_glue_relative_velocity_score(int voxel_idx, const Voxel *voxel)
{
    if (voxel_idx < 0 || voxel_idx >= voxel_count || !voxel) {
        return 0.0f;
    }
    float maxRelativeSpeed = 0.0f;
    for (int face = 0; face < 6; ++face) {
        if (!voxel->glued_faces[face]) {
            continue;
        }
        int nidx = voxel->glued_neighbors[face];
        if (nidx < 0 || nidx >= voxel_count) {
            int nx = voxel->gx + face_offsets[face][0];
            int ny = voxel->gy + face_offsets[face][1];
            int nz = voxel->gz + face_offsets[face][2];
            nidx = table_get_uncached_for_physics(nx, ny, nz);
        }
        if (nidx < 0 || nidx >= voxel_count) {
            continue;
        }
        const Voxel *neighbor = &voxels[nidx];
        if (!neighbor->simulate) {
            continue;
        }
        Vector3 rel = v_sub(voxel->vel, neighbor->vel);
        float relSpeed = v_length(rel);
        if (relSpeed > maxRelativeSpeed) {
            maxRelativeSpeed = relSpeed;
        }
    }
    return saturatef(maxRelativeSpeed / ACTIVATION_GLUE_REF_SPEED);
}

static void update_dynamic_activation_beliefs_range(int start, int end, int worker_id, void *user)
{
    (void)worker_id;
    (void)user;
    for (int i = start; i < end; ++i) {
        Voxel *voxel = &voxels[i];
        bool tethered = (tetherTag[i] > 0);
        if (voxel_is_fluid(voxel)) {
            voxel->activationBelief = 0.0f;
            voxel->activationCooldownFrames = 0;
            continue;
        }
        if (tethered) {
            voxel->activationBelief = 0.0f;
            voxel->activationCooldownFrames = 0;
            continue;
        } else if (voxel->activationCooldownFrames > 0) {
            voxel->activationCooldownFrames--;
        }
        if (!voxel->simulate) {
            voxel->activationBelief = 0.0f;
            continue;
        }
        if (voxel->isBullet) {
            voxel->activationBelief = 0.0f;
            continue;
        }
        float speed = v_length(voxel->vel);
        float velocityScore = saturatef(speed / ACTIVATION_VELOCITY_REF_SPEED);

        float strain = 0.0f;
        float shear = 0.0f;
        voxel_measure_strain(voxel, &strain, &shear);
        float strainScore = saturatef(fmaxf(strain, shear) / ACTIVATION_STRAIN_REF);

        float glueScore = compute_glue_relative_velocity_score(i, voxel);

        float weightSum = ACTIVATION_VELOCITY_WEIGHT +
                          ACTIVATION_STRAIN_WEIGHT +
                          ACTIVATION_GLUE_WEIGHT;
        if (weightSum <= 0.0f) {
            weightSum = 1.0f;
        }
        float weighted = velocityScore * ACTIVATION_VELOCITY_WEIGHT +
                         strainScore * ACTIVATION_STRAIN_WEIGHT +
                         glueScore * ACTIVATION_GLUE_WEIGHT;
        voxel->activationBelief = saturatef(weighted / weightSum);
    }
}

static void update_dynamic_activation_beliefs(void)
{
    pbd_parallel_for(0, voxel_count, update_dynamic_activation_beliefs_range, NULL);
}

static bool ranges_overlap(int minA, int maxA, int minB, int maxB) {
    if (maxA < minB) return false;
    if (maxB < minA) return false;
    return true;
}



static bool list_contains_index(const int *list, int count, int value)
{
    if (!list || count <= 0) {
        return false;
    }
    for (int i = 0; i < count; ++i) {
        if (list[i] == value) {
            return true;
        }
    }
    return false;
}

static int gather_static_voxels_near_point(Vector3 point, float radius, int *out, int max_out)
{
    (void)radius;
    if (!out || max_out <= 0) {
        return 0;
    }
    int gx = (int)floorf(point.x / VOXEL_SIZE);
    int gy = (int)floorf(point.y / VOXEL_SIZE);
    int gz = (int)floorf(point.z / VOXEL_SIZE);

    int count = 0;
    for (int z = gz - 1; z <= gz + 1; ++z) {
        for (int y = gy - 1; y <= gy + 1; ++y) {
            for (int x = gx - 1; x <= gx + 1; ++x) {
                int idx = table_get_static_only(x, y, z);
                if (idx < 0 || idx >= voxel_count) {
                    continue;
                }
                const Voxel *candidate = &voxels[idx];
                if (candidate->simulate) {
                    continue;
                }
                if (list_contains_index(out, count, idx)) {
                    continue;
                }
                if (count < max_out) {
                    out[count++] = idx;
                } else {
                    return count;
                }
            }
        }
    }
    return count;
}

static bool push_particle_out_of_static(const Voxel *static_voxel, Particle *particle, float radius) //pointer
{
    if (!static_voxel || !particle || radius <= 0.0f) {
        return false;
    }
    VoxelWorldBounds bounds;
    voxel_world_bounds(static_voxel, &bounds);
    Vector3 pos = particle->predicted_pos;
    Vector3 center={(bounds.minx+bounds.maxx)*.5f,0,(bounds.minz+bounds.maxz)*.5f};
    Vector3 offset=v_sub(world_image(center,pos),center);
    bounds.minx+=offset.x;bounds.maxx+=offset.x;bounds.minz+=offset.z;bounds.maxz+=offset.z;

    bool inside =
        (pos.x >= bounds.minx && pos.x <= bounds.maxx) &&
        (pos.y >= bounds.miny && pos.y <= bounds.maxy) &&
        (pos.z >= bounds.minz && pos.z <= bounds.maxz);

    const float eps = 1e-6f;
    if (!inside) {
        Vector3 closest = {
            clampf(pos.x, bounds.minx, bounds.maxx),
            clampf(pos.y, bounds.miny, bounds.maxy),
            clampf(pos.z, bounds.minz, bounds.maxz)
        };
        Vector3 delta = v_sub(pos, closest);
        float dist_sq = v_dot(delta, delta);
        float radius_sq = radius * radius;
        if (dist_sq >= radius_sq) {
            return false;
        }
        float dist = sqrtf(fmaxf(dist_sq, eps));
        float penetration = radius - dist;
        if (penetration <= 0.0f) {
            return false;
        }
        Vector3 normal = (dist > eps)
            ? v_mul(delta, 1.0f / dist)
            : (Vector3){ 0.0f, 1.0f, 0.0f };
        particle->predicted_pos = v_add(particle->predicted_pos,
                                        v_mul(normal, penetration));
        return true;
    } else {
        float topGap = bounds.maxy - pos.y;
        float bottomGap = pos.y - bounds.miny;
        const float verticalBias = VOXEL_SIZE * 0.25f;
        bool preferTop = (pos.y >= static_voxel->pos.y) &&
                         (topGap <= radius + verticalBias);
        bool preferBottom = (pos.y < static_voxel->pos.y) &&
                            (bottomGap <= radius + verticalBias);
        if (preferTop || preferBottom) {
            bool top = preferTop && (!preferBottom || topGap <= bottomGap);
            Vector3 normal = top ? (Vector3){ 0.0f,  1.0f, 0.0f }
                                 : (Vector3){ 0.0f, -1.0f, 0.0f };
            float gap = top ? topGap : bottomGap;
            float penetration = radius - gap;
            if (penetration < 0.0f) {
                penetration = radius;
            }
            particle->predicted_pos = v_add(particle->predicted_pos,
                                            v_mul(normal, penetration));
            return true;
        }

        float distances[6] = {
            pos.x - bounds.minx,
            bounds.maxx - pos.x,
            pos.y - bounds.miny,
            bounds.maxy - pos.y,
            pos.z - bounds.minz,
            bounds.maxz - pos.z
        };
        int min_idx = 0;
        float min_dist = distances[0];
        for (int k = 1; k < 6; ++k) {
            if (distances[k] < min_dist) {
                min_dist = distances[k];
                min_idx = k;
            }
        }
        Vector3 normal = { 0.0f, 0.0f, 0.0f };
        switch (min_idx) {
            case 0: normal.x = -1.0f; break;
            case 1: normal.x =  1.0f; break;
            case 2: normal.y = -1.0f; break;
            case 3: normal.y =  1.0f; break;
            case 4: normal.z = -1.0f; break;
            case 5: normal.z =  1.0f; break;
            default: normal.y = 1.0f; break;
        }
        float penetration = radius + min_dist;
        if (penetration <= 0.0f) {
            return false;
        }
        particle->predicted_pos = v_add(particle->predicted_pos,
                                        v_mul(normal, penetration));
        return true;
    }
}

static bool push_particle_out_of_static_patch(const Patch *patch, Particle *particle, float radius, bool edges) //pointer
{
    if (!patch || !particle || radius <= 0.0f) return false;
    Vector3 position = particle->predicted_pos;
    Vector3 closest = position;
    Vector3 normal = { 0.0f, 0.0f, 0.0f };
    float plane_position = (float)(patch->layer + (patch->positive ? 1 : 0)) * VOXEL_SIZE;
    float min_i = (float)patch->i0 * VOXEL_SIZE;
    float max_i = (float)(patch->i0 + patch->di) * VOXEL_SIZE;
    float min_j = (float)patch->j0 * VOXEL_SIZE;
    float max_j = (float)(patch->j0 + patch->dj) * VOXEL_SIZE;
    bool projected_inside = false;

    if (patch->plane == 0) {
        closest.x = clampf(position.x, min_i, max_i);
        closest.y = clampf(position.y, min_j, max_j);
        closest.z = plane_position;
        normal.z = patch->positive ? 1.0f : -1.0f;
        projected_inside = position.x >= min_i && position.x <= max_i &&
                           position.y >= min_j && position.y <= max_j;
    } else if (patch->plane == 1) {
        closest.x = clampf(position.x, min_i, max_i);
        closest.y = plane_position;
        closest.z = clampf(position.z, min_j, max_j);
        normal.y = patch->positive ? 1.0f : -1.0f;
        projected_inside = position.x >= min_i && position.x <= max_i &&
                           position.z >= min_j && position.z <= max_j;
    } else {
        closest.x = plane_position;
        closest.y = clampf(position.y, min_i, max_i);
        closest.z = clampf(position.z, min_j, max_j);
        normal.x = patch->positive ? 1.0f : -1.0f;
        projected_inside = position.y >= min_i && position.y <= max_i &&
                           position.z >= min_j && position.z <= max_j;
    }

    // Resolve face interiors before rounded edges: an internal chunk seam is
    // not a physical edge and must not impart a tangential correction.
    if (projected_inside == edges) return false;
    Vector3 from_surface = v_sub(position, closest);
    float signed_distance = v_dot(from_surface, normal);
    const float eps = 1e-6f;
    if (projected_inside && signed_distance < 0.0f && signed_distance >= -radius) {
        particle->predicted_pos = v_add(position,
            v_mul(normal, radius - signed_distance));
        return true;
    }
    if (signed_distance < 0.0f) return false;
    float distance_sq = v_dot(from_surface, from_surface);
    if (distance_sq >= radius * radius) return false;
    float distance = sqrtf(fmaxf(distance_sq, eps));
    Vector3 direction = distance > eps ? v_mul(from_surface, 1.0f / distance) : normal;
    particle->predicted_pos = v_add(position, v_mul(direction, radius - distance));
    return true;
}

static void collide_particle_with_static_surface(Particle *particle, float radius) //pointer
{
    enum { MAX_PATCH_CANDIDATES = 256 };
    int candidates[MAX_PATCH_CANDIDATES];
    int candidate_count = 0;
    Vector3 position = particle->predicted_pos;
    int gx = (int)floorf(position.x / VOXEL_SIZE);
    int gy = (int)floorf(position.y / VOXEL_SIZE);
    int gz = (int)floorf(position.z / VOXEL_SIZE);

    for (int dz = -1; dz <= 1; ++dz) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dx = -1; dx <= 1; ++dx) {
                const StaticSurfaceCell *cell = find_static_surface_cell(world_grid(gx + dx), gy + dy, world_grid(gz + dz));
                if (!cell) continue;
                for (int item = 0; item < cell->count; ++item) {
                    int patch_index = staticSurfacePatchRefs[cell->start + item];
                    bool duplicate = false;
                    for (int i = 0; i < candidate_count; ++i) {
                        if (candidates[i] == patch_index) { duplicate = true; break; }
                    }
                    if (!duplicate && candidate_count < MAX_PATCH_CANDIDATES) {
                        candidates[candidate_count++] = patch_index;
                    }
                }
            }
        }
    }
    for (int pass = 0; pass < 2; ++pass)
    for (int i = 0; i < candidate_count; ++i) {
        int patch_index = candidates[i];
        if (patch_index >= 0 && patch_index < patchCount) {
            Patch image=patches[patch_index];
            if(worldPeriodic) {
                Vector3 center=image.plane==0?(Vector3){(image.i0+image.di*.5f)*VOXEL_SIZE,(image.j0+image.dj*.5f)*VOXEL_SIZE,image.layer*VOXEL_SIZE}:
                    image.plane==1?(Vector3){(image.i0+image.di*.5f)*VOXEL_SIZE,image.layer*VOXEL_SIZE,(image.j0+image.dj*.5f)*VOXEL_SIZE}:
                    (Vector3){image.layer*VOXEL_SIZE,(image.i0+image.di*.5f)*VOXEL_SIZE,(image.j0+image.dj*.5f)*VOXEL_SIZE};
                Vector3 shift=v_sub(world_image(center,particle->predicted_pos),center);
                int dx=(int)lroundf(shift.x/VOXEL_SIZE),dz=(int)lroundf(shift.z/VOXEL_SIZE);
                if(image.plane==0){image.i0+=dx;image.layer+=dz;}
                else if(image.plane==1){image.i0+=dx;image.j0+=dz;}
                else {image.layer+=dx;image.j0+=dz;}
            }
            push_particle_out_of_static_patch(&image, particle, radius, pass != 0);
        }
    }

    // Surface patches are the normal path.  The complete occupancy table is
    // retained only to recover teleported or deeply embedded particles.
    position = particle->predicted_pos;
    gx = (int)floorf(position.x / VOXEL_SIZE);
    gy = (int)floorf(position.y / VOXEL_SIZE);
    gz = (int)floorf(position.z / VOXEL_SIZE);
    int embedded_index = table_get_static_only(gx, gy, gz);
    if (embedded_index >= 0 && embedded_index < voxel_count && !voxels[embedded_index].simulate) {
        push_particle_out_of_static(&voxels[embedded_index], particle, radius);
    }
}

static void glue_dynamic_face_to_static(Voxel *dynamic, Voxel *stat,
                                        int face_dynamic, int face_static)
{
    if (!dynamic || !stat) {
        return;
    }
    if(!periodic_align_glue((int)(dynamic-voxels),(int)(stat-voxels)))return;
    for (int c = 0; c < 4; ++c) {
        int dyn_corner = face_corner_indices[face_dynamic][c];
        int stat_corner = face_corner_indices[face_static][c];
        Particle *shared = stat->particles[stat_corner];
        Particle *old = dynamic->particles[dyn_corner];
        if (shared == old) {
            continue;
        }
        if (old) {
            particle_release(old);
        }
        particle_retain(shared);
        dynamic->particles[dyn_corner] = shared;
    }
    dynamic->glued_faces[face_dynamic] = true;
    stat->glued_faces[face_static] = true;
    int dyn_idx = (int)(dynamic - voxels);
    int stat_idx = (int)(stat - voxels);
    if (dyn_idx >= 0 && dyn_idx < voxel_count && stat_idx >= 0 && stat_idx < voxel_count) {
        dynamic->glued_neighbors[face_dynamic] = stat_idx;
        stat->glued_neighbors[face_static] = dyn_idx;
    }
    collisionTopologyDirty = true;
}

static void glue_dynamic_voxel_to_static_neighbors_for_voxel(int voxel_idx)
{
    if (voxel_idx < 0 || voxel_idx >= voxel_count) {
        return;
    }
    Voxel *dynamic = &voxels[voxel_idx];
    if (!dynamic->simulate || !dynamic->glueEligible || dynamic->cutDetached) {
        return;
    }
    int holder = tetherTag[voxel_idx] - 1;
    if (holder >= 0 && holder < MAX_COMBATANTS && players[holder].goldTetherHolding)
        return;

    for (int face = 0; face < 6; ++face) {
        int nx = dynamic->gx + face_offsets[face][0];
        int ny = dynamic->gy + face_offsets[face][1];
        int nz = dynamic->gz + face_offsets[face][2];
        int idx = table_get_static_only(nx, ny, nz);
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        Voxel *neighbor = &voxels[idx];
        if (neighbor->simulate) {
            continue;
        }
        glue_dynamic_face_to_static(dynamic, neighbor, face, opposite_face[face]);
    }
}

static void glue_dynamic_voxel_to_static_neighbors(void)
{
    for (int i = 0; i < voxel_count; ++i) {
        if (!voxels[i].simulate) {
            continue;
        }
        glue_dynamic_voxel_to_static_neighbors_for_voxel(i);
    }
}


typedef struct {
    float half_player;
} StaticCollisionJob;

static void solve_static_collision_particle(Particle *p, float half_player) {
    if (!p || p->inv_mass == 0.0f) return;
    const float eps = 1e-6f;
    float particle_radius = p->radius;
    float terrain_limit = FLOOR_SIZE - particle_radius;

    Vector3 pos = p->predicted_pos;
    float floor_offset = 0.5f * VOXEL_SIZE;
    float floor_limit = p->authored_shape?particle_radius:fmaxf(0.0f, floor_offset - particle_radius);
    if (pos.y < floor_limit) {
        pos.y = floor_limit;
    }
    if(!worldPeriodic)pos.x = clampf(pos.x, -terrain_limit, terrain_limit);
    if(!worldPeriodic)pos.z = clampf(pos.z, -terrain_limit, terrain_limit);

    for (int player_idx = 0; player_idx < activePlayers; ++player_idx) {
        Player *pl = &players[player_idx];
        if (pl->respawn_timer > 0.0f || go_combat_actor(player_idx)) continue;
        BoundingBox body = combatant_bounds(player_idx, PLAYER_SIZE*.5f);
            Vector3 box_min=body.min, box_max=body.max;
            Vector3 imageOffset=v_sub(world_image(pl->pos,pos),pl->pos);
            box_min=v_add(box_min,imageOffset);box_max=v_add(box_max,imageOffset);
        Vector3 nearest = {
            clampf(pos.x, box_min.x, box_max.x),
            clampf(pos.y, box_min.y, box_max.y),
            clampf(pos.z, box_min.z, box_max.z)
        };
        Vector3 delta = v_sub(pos, nearest);
        float dist_sq = v_dot(delta, delta);
        float radius_sq = particle_radius * particle_radius;
        if (dist_sq < radius_sq) {
            float dist = sqrtf(fmaxf(dist_sq, eps));
            float penetration = particle_radius - dist;
            Vector3 normal = (dist > eps) ? v_mul(delta, 1.0f / dist) : (Vector3){ 0.0f, 1.0f, 0.0f };
            pos = v_add(pos, v_mul(normal, penetration));
        }
    }
    p->predicted_pos = pos;

    int static_neighbors[MAX_STATIC_COLLISION_NEIGHBORS];
    int static_count = gather_static_voxels_near_point(
        p->predicted_pos, particle_radius,
        static_neighbors, MAX_STATIC_COLLISION_NEIGHBORS);
    for (int s = 0; s < static_count; ++s) {
        int static_idx = static_neighbors[s];
        if (static_idx < 0 || static_idx >= voxel_count) continue;
        Voxel *static_voxel = &voxels[static_idx];
        if (static_voxel->simulate) continue;
        if (voxel_is_fluid(static_voxel)) {
            static_voxel->wake_source = true;
        }
        push_particle_out_of_static(static_voxel, p, particle_radius);
    }
}

static void solve_static_collisions_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    StaticCollisionJob *job = (StaticCollisionJob *)user;
    float half_player = job->half_player;
    const float eps = 1e-6f;
    const float static_collision_radius = 0.25f * VOXEL_SIZE;

    for (int i = start; i < end; ++i) {
        Particle *p = collision_particles[i];
        if (!p || p->inv_mass == 0.0f) continue;

        // p->radius holds the voxel radius (0.25)
        float voxel_radius = p->radius;
        float terrain_limit = FLOOR_SIZE - voxel_radius;

        // Floor collision
        Vector3 pos = p->predicted_pos;
        float floor_offset = 0.5f * VOXEL_SIZE;
        float floor_limit = p->authored_shape?voxel_radius:fmaxf(0.0f, floor_offset - voxel_radius);
        bool floor_contact = pos.y < floor_limit;
        if (floor_contact) {
            pos.y = floor_limit;
            Vector3 travel = v_sub(pos, p->prev_pos);
            p->prev_pos.x = pos.x - travel.x * FLOOR_TANGENTIAL_VELOCITY_RETENTION;
            p->prev_pos.z = pos.z - travel.z * FLOOR_TANGENTIAL_VELOCITY_RETENTION;
            p->prev_pos.y = pos.y;
        }
        if(!worldPeriodic)pos.x = clampf(pos.x, -terrain_limit, terrain_limit);
        if(!worldPeriodic)pos.z = clampf(pos.z, -terrain_limit, terrain_limit);

        // Player collision
        for (int player_idx = 0; player_idx < activePlayers; ++player_idx) {
            Player *pl = &players[player_idx];
            if (pl->respawn_timer > 0.0f || go_combat_actor(player_idx)) {
                continue;
            }
            BoundingBox body = combatant_bounds(player_idx, PLAYER_SIZE*.5f);
            Vector3 box_min=body.min, box_max=body.max;
            Vector3 imageOffset=v_sub(world_image(pl->pos,pos),pl->pos);
            box_min=v_add(box_min,imageOffset);box_max=v_add(box_max,imageOffset);
            Vector3 nearest = {
                clampf(pos.x, box_min.x, box_max.x),
                clampf(pos.y, box_min.y, box_max.y),
                clampf(pos.z, box_min.z, box_max.z)
            };
            Vector3 delta = v_sub(pos, nearest);
            float dist_sq = v_dot(delta, delta);
            float radius_sq = voxel_radius * voxel_radius;
            if (dist_sq < radius_sq) {
                float dist = sqrtf(fmaxf(dist_sq, eps));
                float penetration = voxel_radius - dist;
                Vector3 normal = (dist > eps) ? v_mul(delta, 1.0f / dist) : (Vector3){ 0.0f, 1.0f, 0.0f };
                pos = v_add(pos, v_mul(normal, penetration));
            }
        }
        p->predicted_pos = pos;

        if (getenv("FPS_COLLISION_STATIC_LEGACY")) {
            int static_neighbors[MAX_STATIC_COLLISION_NEIGHBORS];
            int static_count = gather_static_voxels_near_point(
                p->predicted_pos, voxel_radius,
                static_neighbors, MAX_STATIC_COLLISION_NEIGHBORS);
            for (int s = 0; s < static_count; ++s) {
                int static_idx = static_neighbors[s];
                if (static_idx < 0 || static_idx >= voxel_count || voxels[static_idx].simulate) continue;
                push_particle_out_of_static(&voxels[static_idx], p, static_collision_radius);
            }
        } else {
            collide_particle_with_static_surface(p, static_collision_radius);
        }
    }
}

static void solve_fluid_static_collisions_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    StaticCollisionJob *job = (StaticCollisionJob *)user;
    for (int i = start; i < end; ++i) {
        solve_static_collision_particle(fluid_particles[i], job->half_player);
    }
}

static void solve_fluid_static_collisions(void) {
    if (active_fluid_particle_count <= 0) return;
    StaticCollisionJob job = { .half_player = PLAYER_SIZE * 0.5f };
    pbd_parallel_for(0, active_fluid_particle_count, solve_fluid_static_collisions_range, &job);
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (v->wake_source && voxel_is_fluid(v) && !v->simulate) {
            v->wake_source = false;
            activate_fluid_cluster(i);
        }
    }
}

static const int fluid_collision_face_corners[6][4] = {
    { 0, 2, 6, 4 }, { 1, 5, 7, 3 },
    { 0, 4, 5, 1 }, { 2, 3, 7, 6 },
    { 0, 1, 3, 2 }, { 4, 6, 7, 5 }
};

typedef struct {
    int voxel_index;
    Vector3 bounds_min;
    Vector3 bounds_max;
} FluidDynamicVoxelBounds;

static FluidDynamicVoxelBounds fluidDynamicVoxelBounds[MAX_VOXELS];

#define DYN_VOXEL_HASH_SIZE 4096
#define MAX_DYN_VOXEL_HASH_ENTRIES 32768
#define DYN_VOXEL_CELL_SIZE 1.0f

static int dyn_voxel_hash_head[DYN_VOXEL_HASH_SIZE];
static int dyn_voxel_hash_next[MAX_DYN_VOXEL_HASH_ENTRIES];
static int dyn_voxel_hash_list_idx[MAX_DYN_VOXEL_HASH_ENTRIES];
static int dyn_voxel_hash_entry_count = 0;

static inline int dyn_voxel_hash(int x, int y, int z) {
    uint32_t h = (uint32_t)(x * 73856093) ^ (uint32_t)(y * 19349663) ^ (uint32_t)(z * 83492791);
    return (int)(h & (DYN_VOXEL_HASH_SIZE - 1));
}

static void build_fluid_dynamic_voxel_hash(void) {
    dyn_voxel_hash_entry_count = 0;
    memset(dyn_voxel_hash_head, -1, sizeof(dyn_voxel_hash_head));
    const float cell_size = DYN_VOXEL_CELL_SIZE;
    const float inv_cell_size = 1.0f / cell_size;
    const float fluid_radius = PBF_PARTICLE_RADIUS;

    for (int i = 0; i < fluidDynamicVoxelCount; ++i) {
        int voxel_idx = fluidDynamicVoxelIndices[i];
        Voxel *solid = &voxels[voxel_idx];
        Vector3 bmin = { FLT_MAX, FLT_MAX, FLT_MAX };
        Vector3 bmax = { -FLT_MAX, -FLT_MAX, -FLT_MAX };
        bool valid = true;
        for (int corner = 0; corner < 8; ++corner) {
            Particle *cp = solid->particles[corner];
            if (!cp || !v_isfinite(cp->predicted_pos)) {
                valid = false;
                break;
            }
            Vector3 p = cp->predicted_pos;
            if (p.x < bmin.x) bmin.x = p.x;
            if (p.y < bmin.y) bmin.y = p.y;
            if (p.z < bmin.z) bmin.z = p.z;
            if (p.x > bmax.x) bmax.x = p.x;
            if (p.y > bmax.y) bmax.y = p.y;
            if (p.z > bmax.z) bmax.z = p.z;
        }
        if (!valid) {
            fluidDynamicVoxelBounds[i].voxel_index = -1;
            continue;
        }
        fluidDynamicVoxelBounds[i].voxel_index = voxel_idx;
        fluidDynamicVoxelBounds[i].bounds_min = bmin;
        fluidDynamicVoxelBounds[i].bounds_max = bmax;

        int min_gx = (int)floorf((bmin.x - fluid_radius) * inv_cell_size);
        int max_gx = (int)floorf((bmax.x + fluid_radius) * inv_cell_size);
        int min_gy = (int)floorf((bmin.y - fluid_radius - VOXEL_SIZE) * inv_cell_size);
        int max_gy = (int)floorf((bmax.y + fluid_radius) * inv_cell_size);
        int min_gz = (int)floorf((bmin.z - fluid_radius) * inv_cell_size);
        int max_gz = (int)floorf((bmax.z + fluid_radius) * inv_cell_size);

        if (max_gx - min_gx > 4 || max_gy - min_gy > 4 || max_gz - min_gz > 4) {
            continue;
        }

        for (int gz = min_gz; gz <= max_gz; ++gz) {
            for (int gy = min_gy; gy <= max_gy; ++gy) {
                for (int gx = min_gx; gx <= max_gx; ++gx) {
                    if (dyn_voxel_hash_entry_count >= MAX_DYN_VOXEL_HASH_ENTRIES) break;
                    int h = dyn_voxel_hash(gx, gy, gz);
                    int entry = dyn_voxel_hash_entry_count++;
                    dyn_voxel_hash_list_idx[entry] = i;
                    dyn_voxel_hash_next[entry] = dyn_voxel_hash_head[h];
                    dyn_voxel_hash_head[h] = entry;
                }
            }
        }
    }
}

static bool project_fluid_out_of_dynamic_voxel(Particle *fluid, Voxel *solid,
                                                const Vector3 *cached_bmin,
                                                const Vector3 *cached_bmax,
                                                bool accumulate_reaction) {
    if (!fluid || !solid || !solid->simulate || solid->isBullet ||
        solid->type != VOXEL_TYPE_SOLID) return false;

    Vector3 bounds_min, bounds_max;
    if (cached_bmin && cached_bmax) {
        bounds_min = *cached_bmin;
        bounds_max = *cached_bmax;
    } else {
        bounds_min = (Vector3){ FLT_MAX, FLT_MAX, FLT_MAX };
        bounds_max = (Vector3){ -FLT_MAX, -FLT_MAX, -FLT_MAX };
        for (int corner = 0; corner < 8; ++corner) {
            Particle *particle = solid->particles[corner];
            if (!particle || !v_isfinite(particle->predicted_pos)) return false;
            Vector3 p = particle->predicted_pos;
            if (p.x < bounds_min.x) bounds_min.x = p.x;
            if (p.y < bounds_min.y) bounds_min.y = p.y;
            if (p.z < bounds_min.z) bounds_min.z = p.z;
            if (p.x > bounds_max.x) bounds_max.x = p.x;
            if (p.y > bounds_max.y) bounds_max.y = p.y;
            if (p.z > bounds_max.z) bounds_max.z = p.z;
        }
    }
    float radius = fluid->radius;
    Vector3 position = fluid->predicted_pos;
    Vector3 previous = fluid->prev_pos;
    Vector3 expanded_min = v_sub(bounds_min, (Vector3){ radius, radius, radius });
    Vector3 expanded_max = v_add(bounds_max, (Vector3){ radius, radius, radius });

    bool recover_below =
        !solid->glued_faces[2] &&
        position.x >= expanded_min.x && position.x <= expanded_max.x &&
        position.z >= expanded_min.z && position.z <= expanded_max.z &&
        position.y < expanded_min.y &&
        position.y >= expanded_min.y - fmaxf(2.0f * radius, VOXEL_SIZE);

    if (!recover_below &&
        ((position.x < bounds_min.x - radius && previous.x < bounds_min.x - radius) ||
        (position.x > bounds_max.x + radius && previous.x > bounds_max.x + radius) ||
        (position.y < bounds_min.y - radius && previous.y < bounds_min.y - radius) ||
        (position.y > bounds_max.y + radius && previous.y > bounds_max.y + radius) ||
        (position.z < bounds_min.z - radius && previous.z < bounds_min.z - radius) ||
        (position.z > bounds_max.z + radius && previous.z > bounds_max.z + radius))) return false;

    bool current_inside = position.x >= expanded_min.x && position.x <= expanded_max.x &&
                          position.y >= expanded_min.y && position.y <= expanded_max.y &&
                          position.z >= expanded_min.z && position.z <= expanded_max.z;

    // Slab intersection remembers the side through which the swept center entered.
    int nearest_face = -1;
    float entry_t = 0.0f;
    float exit_t = 1.0f;
    Vector3 movement = v_sub(position, previous);
    bool segment_hits = true;
    float previous_axis[3] = { previous.x, previous.y, previous.z };
    float movement_axis[3] = { movement.x, movement.y, movement.z };
    float minimum_axis[3] = { expanded_min.x, expanded_min.y, expanded_min.z };
    float maximum_axis[3] = { expanded_max.x, expanded_max.y, expanded_max.z };
    for (int axis = 0; axis < 3; ++axis) {
        float origin = previous_axis[axis];
        float direction = movement_axis[axis];
        if (fabsf(direction) <= 1e-8f) {
            if (origin < minimum_axis[axis] || origin > maximum_axis[axis]) {
                segment_hits = false;
                break;
            }
            continue;
        }
        float t_min = (minimum_axis[axis] - origin) / direction;
        float t_max = (maximum_axis[axis] - origin) / direction;
        int min_face = axis * 2;
        int max_face = axis * 2 + 1;
        if (t_min > t_max) {
            float swap_t = t_min; t_min = t_max; t_max = swap_t;
            int swap_face = min_face; min_face = max_face; max_face = swap_face;
        }
        if (t_min > entry_t) {
            entry_t = t_min;
            nearest_face = min_face;
        }
        if (t_max < exit_t) exit_t = t_max;
        if (entry_t > exit_t) {
            segment_hits = false;
            break;
        }
    }

    bool previous_inside = previous.x >= expanded_min.x && previous.x <= expanded_max.x &&
                           previous.y >= expanded_min.y && previous.y <= expanded_max.y &&
                           previous.z >= expanded_min.z && previous.z <= expanded_max.z;
    if (!recover_below && !current_inside &&
        (!segment_hits || previous_inside || entry_t < 0.0f || entry_t > 1.0f)) {
        return false;
    }
    if (recover_below) {
        nearest_face = 3;
    } else if (nearest_face < 0 || previous_inside) {
        Vector3 side_sample = previous_inside ? previous : position;
        float distances[6] = {
            fabsf(side_sample.x - expanded_min.x), fabsf(expanded_max.x - side_sample.x),
            fabsf(side_sample.y - expanded_min.y), fabsf(expanded_max.y - side_sample.y),
            fabsf(side_sample.z - expanded_min.z), fabsf(expanded_max.z - side_sample.z)
        };
        float nearest = FLT_MAX;
        for (int face = 0; face < 6; ++face) {
            // Never depenetrate through a face glued to another solid voxel
            if (solid->glued_faces[face]) {
                continue;
            }
            // Depenetration must oppose penetration: do not eject out of the bottom face
            // if the particle entered from the top half or moved downwards.
            if (face == 2 && (previous.y >= (expanded_min.y + expanded_max.y) * 0.5f || movement.y <= 0.0f)) {
                continue;
            }
            if (face == 3 && (previous.y < (expanded_min.y + expanded_max.y) * 0.5f && movement.y > 0.0f)) {
                continue;
            }
            if (distances[face] < nearest) {
                nearest = distances[face];
                nearest_face = face;
            }
        }
        if (nearest_face < 0) {
            nearest_face = (movement.y <= 0.0f && !solid->glued_faces[3]) ? 3 : 2;
        }
    }
    if (nearest_face < 0) return false;
    Vector3 correction = { 0 };
    if (nearest_face == 0) correction.x = expanded_min.x - position.x - 1e-4f;
    else if (nearest_face == 1) correction.x = expanded_max.x - position.x + 1e-4f;
    else if (nearest_face == 2) correction.y = expanded_min.y - position.y - 1e-4f;
    else if (nearest_face == 3) correction.y = expanded_max.y - position.y + 1e-4f;
    else if (nearest_face == 4) correction.z = expanded_min.z - position.z - 1e-4f;
    else correction.z = expanded_max.z - position.z + 1e-4f;

    fluid->predicted_pos = v_add(fluid->predicted_pos, correction);
    // Do not turn depenetration into artificial rebound velocity.  Preserve
    // tangential motion while cancelling displacement along the contact axis.
    if (nearest_face <= 1) fluid->prev_pos.x = fluid->predicted_pos.x;
    else if (nearest_face <= 3) fluid->prev_pos.y = fluid->predicted_pos.y;
    else fluid->prev_pos.z = fluid->predicted_pos.z;
    atomic_fetch_add_explicit(&fluidDynamicCollisionCount, 1, memory_order_relaxed);
    if (accumulate_reaction) {
        Vector3 corner_reaction = v_mul(correction, -PBF_DYNAMIC_SOLID_REACTION * 0.25f);
        float max_reaction = 0.05f * VOXEL_SIZE;
        if (corner_reaction.x > max_reaction) corner_reaction.x = max_reaction;
        if (corner_reaction.x < -max_reaction) corner_reaction.x = -max_reaction;
        if (corner_reaction.y > max_reaction) corner_reaction.y = max_reaction;
        if (corner_reaction.y < -max_reaction) corner_reaction.y = -max_reaction;
        if (corner_reaction.z > max_reaction) corner_reaction.z = max_reaction;
        if (corner_reaction.z < -max_reaction) corner_reaction.z = -max_reaction;

        for (int i = 0; i < 4; ++i) {
            Particle *corner = solid->particles[fluid_collision_face_corners[nearest_face][i]];
            if (corner && corner->inv_mass > 0.0f) {
                accumulate_particle_correction(corner, corner_reaction, 1.0f);
            }
        }
    }
    return true;
}

typedef struct { bool react; } FluidDynamicCollisionJob;

static void rebuild_fluid_dynamic_voxel_list(void) {
    fluidDynamicVoxelCount = 0;
    for (int voxel_index = 0; voxel_index < voxel_count; ++voxel_index) {
        const Voxel *solid = &voxels[voxel_index];
        if (!solid->simulate || solid->isBullet || solid->type != VOXEL_TYPE_SOLID) continue;
        fluidDynamicVoxelIndices[fluidDynamicVoxelCount++] = voxel_index;
    }
}

static void solve_fluid_dynamic_collisions_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    FluidDynamicCollisionJob *job = (FluidDynamicCollisionJob *)user;
    const float inv_cell_size = 1.0f / DYN_VOXEL_CELL_SIZE;

    for (int fluid_index = start; fluid_index < end; ++fluid_index) {
        Particle *fluid = fluid_particles[fluid_index];
        if (!fluid || fluid->inv_mass <= 0.0f) continue;

        Vector3 cur = fluid->predicted_pos;
        Vector3 prev = fluid->prev_pos;
        float r = fluid->radius;

        if (!v_isfinite(cur) || !v_isfinite(prev)) continue;

        int min_gx = (int)floorf((fminf(cur.x, prev.x) - r) * inv_cell_size);
        int max_gx = (int)floorf((fmaxf(cur.x, prev.x) + r) * inv_cell_size);
        int min_gy = (int)floorf((fminf(cur.y, prev.y) - r) * inv_cell_size);
        int max_gy = (int)floorf((fmaxf(cur.y, prev.y) + r) * inv_cell_size);
        int min_gz = (int)floorf((fminf(cur.z, prev.z) - r) * inv_cell_size);
        int max_gz = (int)floorf((fmaxf(cur.z, prev.z) + r) * inv_cell_size);

        if (max_gx - min_gx > 3 || max_gy - min_gy > 3 || max_gz - min_gz > 3) {
            continue;
        }

        int candidates[32];
        int candidate_count = 0;

        for (int gz = min_gz; gz <= max_gz; ++gz) {
            for (int gy = min_gy; gy <= max_gy; ++gy) {
                for (int gx = min_gx; gx <= max_gx; ++gx) {
                    int h = dyn_voxel_hash(gx, gy, gz);
                    for (int entry = dyn_voxel_hash_head[h]; entry != -1; entry = dyn_voxel_hash_next[entry]) {
                        int list_idx = dyn_voxel_hash_list_idx[entry];
                        bool duplicate = false;
                        for (int c = 0; c < candidate_count; ++c) {
                            if (candidates[c] == list_idx) {
                                duplicate = true;
                                break;
                            }
                        }
                        if (!duplicate && candidate_count < 32) {
                            candidates[candidate_count++] = list_idx;
                        }
                    }
                }
            }
        }

        for (int c = 0; c < candidate_count; ++c) {
            int list_idx = candidates[c];
            const FluidDynamicVoxelBounds *b = &fluidDynamicVoxelBounds[list_idx];
            if (b->voxel_index < 0) continue;
            Voxel *solid = &voxels[b->voxel_index];
            project_fluid_out_of_dynamic_voxel(fluid, solid, &b->bounds_min, &b->bounds_max, job->react);
        }
    }
}

static void solve_fluid_dynamic_collisions(bool react) {
    if (active_fluid_particle_count <= 0 || fluidDynamicVoxelCount <= 0) return;
    atomic_store_explicit(&fluidDynamicCollisionCount, 0, memory_order_relaxed);
    build_fluid_dynamic_voxel_hash();
    FluidDynamicCollisionJob job = { .react = react };
    if (react) reset_particle_accumulators();
    pbd_parallel_for(0, active_fluid_particle_count, solve_fluid_dynamic_collisions_range, &job);
    if (react) apply_particle_accumulators();
}
// Resolve collisions against the scene (floor, static voxels, players).
static void solve_static_collisions(float dt) {
    (void)dt;
    if (!getenv("FPS_COLLISION_STATIC_LEGACY") && !ensure_static_surface_cache()) return;
    StaticCollisionJob job = { .half_player = PLAYER_SIZE * 0.5f };
    pbd_parallel_for(0, collision_particle_count, solve_static_collisions_range, &job);
}


typedef struct { float inv_dt; } VelocityUpdateJob;

static void update_particle_velocity_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    VelocityUpdateJob *job = (VelocityUpdateJob *)user;
    for (int i = start; i < end; ++i) {
        Particle *p = dynamic_particle_at(i);
        if (!p) continue;
        Vector3 new_pos = p->predicted_pos;
        Vector3 delta = v_sub(new_pos, p->prev_pos);

        if (p->inv_mass > 0.0f) {
            p->vel = v_mul(delta, job->inv_dt);
        } else {
            p->vel = (Vector3){ 0.0f, 0.0f, 0.0f };
        }

        p->pos = new_pos;
    }
}

static void update_voxel_velocity_range(int start, int end, int worker_id, void *user) {
    (void)worker_id;
    VelocityUpdateJob *job = (VelocityUpdateJob *)user;
    for (int i = start; i < end; ++i) {
        int v_idx = active_voxels[i];
        Voxel *voxel = &voxels[v_idx];
        if ((voxel->type != VOXEL_TYPE_SOLID && !voxel_is_fluid(voxel)) || voxel->isBullet) {
            continue;
        }
        bool skipVelocity = (voxel->skipCollisionVelocityFrames > 0);
        if (skipVelocity && voxel->skipCollisionVelocityFrames > 0) {
            voxel->skipCollisionVelocityFrames--;
        }
        Vector3 centroid = { 0.0f, 0.0f, 0.0f };
        Vector3 prev_centroid = { 0.0f, 0.0f, 0.0f };

        for (int j = 0; j < 8; ++j) {
            Particle *p = voxel->particles[j];
            centroid = v_add(centroid, p->predicted_pos);
            prev_centroid = v_add(prev_centroid, p->prev_pos);
        }

        centroid = v_mul(centroid, 1.0f / 8.0f);
        prev_centroid = v_mul(prev_centroid, 1.0f / 8.0f);
        if (!skipVelocity) {
            voxel->vel = v_mul(v_sub(centroid, prev_centroid), job->inv_dt);
        }
        voxel->pos = centroid;
    }
}

static void update_particle_velocities(float dt) {
    VelocityUpdateJob job = { .inv_dt = (dt > 0.0f) ? 1.0f / dt : 0.0f };
    pbd_parallel_for(0, dynamic_particle_count(), update_particle_velocity_range, &job);
    apply_pbf_viscosity(particle_snapshot, dynamic_particle_count());
    pbd_parallel_for(0, active_voxel_count, update_voxel_velocity_range, &job);
}

static void voxel_measure_strain(const Voxel *voxel,
                                 float *out_max_strain,
                                 float *out_max_shear)
{
    float max_strain = 0.0f;
    float max_shear = 0.0f;
    float rest_edge = voxel->rest_edge;
    if (rest_edge <= 0.0f) {
        rest_edge = VOXEL_SIZE;
    }
    float inv_rest_edge = (rest_edge > 0.0f) ? (1.0f / rest_edge) : 0.0f;

    for (int e = 0; e < 12; ++e) {
        int a_idx = voxel_edge_pairs[e][0];
        int b_idx = voxel_edge_pairs[e][1];
        Vector3 a = voxel->particles[a_idx]->predicted_pos;
        Vector3 b = voxel->particles[b_idx]->predicted_pos;
        float len = v_length(v_sub(a, b));
        int axis=(a_idx^b_idx)==1?0:(a_idx^b_idx)==2?1:2;
        float dimension=(&voxel->rest_dimensions.x)[axis];if(dimension<=0)dimension=rest_edge;
        float strain = fabsf(len - dimension) / dimension;
        if (strain > max_strain) {
            max_strain = strain;
        }
    }

    Vector3 axis_vecs[3];
    axis_vecs[0] = v_sub(voxel->particles[1]->predicted_pos,
                         voxel->particles[0]->predicted_pos);
    axis_vecs[1] = v_sub(voxel->particles[2]->predicted_pos,
                         voxel->particles[0]->predicted_pos);
    axis_vecs[2] = v_sub(voxel->particles[4]->predicted_pos,
                         voxel->particles[0]->predicted_pos);
    for (int a = 0; a < 3; ++a) {
        float len = v_length(axis_vecs[a]);
        if (len > 1e-6f) {
            axis_vecs[a] = v_mul(axis_vecs[a], 1.0f / len);
        } else {
            axis_vecs[a] = (Vector3){ 0.0f, 0.0f, 0.0f };
        }
    }
    const int shear_pairs[3][2] = { {0,1}, {0,2}, {1,2} };
    for (int s = 0; s < 3; ++s) {
        int i = shear_pairs[s][0];
        int j = shear_pairs[s][1];
        float dot_abs = fabsf(v_dot(axis_vecs[i], axis_vecs[j]));
        if (dot_abs > max_shear) {
            max_shear = dot_abs;
        }
    }

    if (out_max_strain) {
        *out_max_strain = max_strain;
    }
    if (out_max_shear) {
        *out_max_shear = max_shear;
    }
}


#include "skeleton_constraints.inc"
#include "golem_physics.inc"
static Color durability_color(float ratio) {
    Color low={255,56,45,255}, mid={255,179,52,255}, full={55,213,244,255};
    ratio=clampf(ratio,0,1);
    return ratio<.5f?ColorLerp(low,mid,ratio*2):ColorLerp(mid,full,ratio*2-1);
}
// Keep a red floor under the pulse so the depleted state reads between hits.
static Color depleted_shield_color(void) { return (Color){255,18,38,255}; }
static float depleted_shield_pulse(void) { return .5f+.5f*sinf((float)GetTime()*6); }
static void draw_depleted_box(Vector3 center, Vector3 size) {
    Color red=depleted_shield_color();
    float pulse=depleted_shield_pulse();
    DrawCubeV(center,size,Fade(red,.35f+.14f*pulse));
    DrawCubeWiresV(center,size,Fade(red,.90f+.10f*pulse));
    // A solid band stays legible at ranges where a one-pixel outline disappears.
    Vector3 band=center;
    band.y-=size.y*.33f;
    DrawCube(band,size.x*1.012f,size.y*.085f,size.z*1.012f,Fade(red,.88f));
}
#include "golem_combat.inc"
#include "tether_coupling.inc"
#include "physics_gpu_common.inc"

static void select_cpu_physics_backend(void) {
    if (physicsBackend.requested == PHYSICS_BACKEND_CPU_ST ||
        !pbd_pool.threads || pbd_pool.thread_count <= 0) {
        physicsBackend.active = PHYSICS_BACKEND_CPU_ST;
        physics_force_single_cpu = true;
    } else {
        physicsBackend.active = PHYSICS_BACKEND_CPU_MT;
        physics_force_single_cpu = false;
    }
}

static void decrement_particle_timers(void) {
    pbd_parallel_for(0, sim_particle_count, decrement_particle_timers_range, NULL);
}

static bool initialize_physics_backend(void) {
    physicsBackend.initialized = false;
    physicsBackend.sticky_fallback = false;
    physicsBackend.gpu_recovery_pending = false;
    physicsBackend.gpu_recovery_probe = false;
    physicsBackend.gpu_retry_attempts = 0;
    physicsBackend.gpu_retry_limit = 0;
    physicsBackend.gpu_retry_at = 0.0;
    physicsBackend.last_gpu_failure = PHYSICS_GPU_FAILURE_NONE;
    physicsBackend.fallback_reason[0] = '\0';
    PhysicsBackendKind native_gpu = physics_native_gpu_backend();
    if (physics_backend_is_gpu(physicsBackend.requested) &&
        physicsBackend.requested != native_gpu) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason),
                 "%s is not available in this platform build",
                 physics_backend_name(physicsBackend.requested));
        return false;
    }
    if (physicsBackend.requested == PHYSICS_BACKEND_AUTO ||
        physicsBackend.requested == native_gpu) {
        if (gpu_physics_init()) {
            physicsBackend.active = native_gpu;
            physics_force_single_cpu = false;
            physicsBackend.initialized = true;
        } else if (physicsBackend.requested == native_gpu) {
            return false;
        } else {
            physicsBackend.sticky_fallback = true;
            physicsBackend.last_gpu_failure = PHYSICS_GPU_FAILURE_PERMANENT;
        }
    }
    if (!physicsBackend.initialized) {
        select_cpu_physics_backend();
        physicsBackend.initialized = true;
    }
    if (physicsReportRequested) {
        fprintf(stderr, "physics requested=%s active=%s workers=%d gpuCompiled=%d gpuAvailable=%d%s%s\n",
                physics_backend_name(physicsBackend.requested), physics_backend_name(physicsBackend.active),
                physicsBackend.cpu_workers, physicsBackend.gpu_compiled ? 1 : 0,
                physicsBackend.gpu_available ? 1 : 0,
                physicsBackend.fallback_reason[0] ? " reason=" : "",
                physicsBackend.fallback_reason);
    }
    return true;
}

static double physics_gpu_retry_delay_seconds(int completed_attempts) {
    if (getenv("FPS_GPU_RETRY_IMMEDIATE") != NULL) return 0.0;
    static const double delays[] = { 5.0, 15.0, 60.0 };
    int index = completed_attempts;
    if (index < 0) index = 0;
    if (index >= (int)(sizeof(delays) / sizeof(delays[0])))
        index = (int)(sizeof(delays) / sizeof(delays[0])) - 1;
    return delays[index];
}

static void physics_schedule_gpu_retry(void) {
    if (physicsBackend.last_gpu_failure == PHYSICS_GPU_FAILURE_PERMANENT ||
        physicsBackend.gpu_retry_attempts >= physicsBackend.gpu_retry_limit) {
        physicsBackend.gpu_recovery_pending = false;
        fprintf(stderr, "GPU recovery disabled after %d attempt(s): %s\n",
                physicsBackend.gpu_retry_attempts, physicsBackend.fallback_reason);
        return;
    }
    double delay = physics_gpu_retry_delay_seconds(physicsBackend.gpu_retry_attempts);
    physicsBackend.gpu_retry_at = GetTime() + delay;
    physicsBackend.gpu_recovery_pending = true;
    fprintf(stderr, "GPU recovery attempt %d/%d scheduled in %.0fs: %s\n",
            physicsBackend.gpu_retry_attempts + 1, physicsBackend.gpu_retry_limit,
            delay, physicsBackend.fallback_reason);
}

static void physics_handle_gpu_runtime_failure(void) {
    PhysicsGpuFailureKind kind = gpuPhysics.step_failure_kind;
    if (kind == PHYSICS_GPU_FAILURE_NONE) kind = PHYSICS_GPU_FAILURE_TRANSIENT;
    char reason[sizeof(physicsBackend.fallback_reason)];
    snprintf(reason, sizeof(reason), "%s",
             gpuPhysics.step_failure_reason[0] ? gpuPhysics.step_failure_reason :
             "GPU dispatch/readback validation failed");
    bool failed_probe = physicsBackend.gpu_recovery_probe;
    gpu_fail(reason);
    select_cpu_physics_backend();
    physicsBackend.last_gpu_failure = kind;
    physicsBackend.gpu_recovery_probe = false;
    if (!failed_probe) {
        physicsBackend.gpu_retry_attempts = 0;
        physicsBackend.gpu_retry_limit = kind == PHYSICS_GPU_FAILURE_VALIDATION ? 1 : 3;
    } else if (kind == PHYSICS_GPU_FAILURE_VALIDATION && physicsBackend.gpu_retry_limit > 1) {
        /* A retry that exposes corrupt/invalid GPU state consumes the stricter budget. */
        physicsBackend.gpu_retry_limit = 1;
    }
    physics_schedule_gpu_retry();
}

static void physics_try_gpu_recovery(void) {
    if (!physicsBackend.gpu_recovery_pending || GetTime() < physicsBackend.gpu_retry_at) return;
    physicsBackend.gpu_recovery_pending = false;
    physicsBackend.gpu_retry_attempts++;
    if (gpu_physics_init()) {
        physicsBackend.active = physics_native_gpu_backend();
        physicsBackend.gpu_recovery_probe = true;
        physics_force_single_cpu = false;
        fprintf(stderr, "GPU recovery attempt %d/%d initialized; validating next physics step\n",
                physicsBackend.gpu_retry_attempts, physicsBackend.gpu_retry_limit);
        return;
    }
    if (gpuPhysics.step_failure_kind == PHYSICS_GPU_FAILURE_PERMANENT) {
        physicsBackend.last_gpu_failure = PHYSICS_GPU_FAILURE_PERMANENT;
    }
    gpu_physics_release_resources();
    physicsBackend.gpu_available = false;
    physicsBackend.sticky_fallback = true;
    select_cpu_physics_backend();
    physics_schedule_gpu_retry();
}

static void physics_mark_gpu_recovered(void) {
    if (!physicsBackend.gpu_recovery_probe) return;
    fprintf(stderr, "GPU recovery succeeded after %d attempt(s)\n", physicsBackend.gpu_retry_attempts);
    physicsBackend.gpu_recovery_probe = false;
    physicsBackend.gpu_recovery_pending = false;
    physicsBackend.gpu_retry_attempts = 0;
    physicsBackend.gpu_retry_limit = 0;
    physicsBackend.gpu_retry_at = 0.0;
    physicsBackend.last_gpu_failure = PHYSICS_GPU_FAILURE_NONE;
    physicsBackend.sticky_fallback = false;
    physicsBackend.fallback_reason[0] = '\0';
}


static int find_voxel_by_identity(uint64_t identity)
{
    if (identity == 0) return -1;
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].identity == identity) return i;
    }
    return -1;
}

static void track_tether_throw_ccd(Voxel *voxel)
{
    if (!voxel || voxel->identity == 0 || voxel->tetherThrowCcdFrames == 0) return;
    for (int i = 0; i < tetherThrowCcdActiveCount; ++i) {
        if (tetherThrowCcdIdentities[i] == voxel->identity) return;
    }
    if (tetherThrowCcdActiveCount < TETHER_THROW_CCD_SNAPSHOT_CAPACITY) {
        tetherThrowCcdIdentities[tetherThrowCcdActiveCount++] = voxel->identity;
    }
}

static int capture_tether_throw_ccd_snapshots(TetherThrowCcdSnapshot *snapshots,
                                              int capacity)
{
    if (!tetherThrowCcdEnabled || tetherThrowCcdActiveCount <= 0 ||
        !snapshots || capacity <= 0) return 0;
    int count = 0;
    int retained = 0;
    for (int tracked = 0; tracked < tetherThrowCcdActiveCount; ++tracked) {
        uint64_t identity = tetherThrowCcdIdentities[tracked];
        int voxel_index = find_voxel_by_identity(identity);
        if (voxel_index < 0) continue;
        Voxel *voxel = &voxels[voxel_index];
        if (!voxel_is_awake_dynamic(voxel) || voxel->isBullet ||
            voxel->tetherThrowCcdFrames == 0) continue;
        tetherThrowCcdIdentities[retained++] = identity;
        if (count >= capacity) continue;
        TetherThrowCcdSnapshot *snapshot = &snapshots[count];
        snapshot->identity = identity;
        bool valid = true;
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxel_particle_at(voxel, corner); //pointer
            if (!particle || !v_isfinite(particle->pos)) {
                valid = false;
                break;
            }
            snapshot->particle_start[corner] = particle->pos;
        }
        if (valid) ++count;
    }
    tetherThrowCcdActiveCount = retained;
    return count;
}

/* Swept corner rays must ignore the rest of their own glued projectile. */
static unsigned int tetherCcdIgnore[MAX_VOXELS],tetherCcdStamp;
static bool tetherCcdTracing;
static bool resolve_tether_throw_ccd_snapshot(const TetherThrowCcdSnapshot *snapshot,
                                              int fixed_steps)
{
    if (!snapshot) return false;
    int voxel_index = find_voxel_by_identity(snapshot->identity);
    if (voxel_index < 0) return false;
    Voxel *voxel = &voxels[voxel_index];
    if (!voxel_is_awake_dynamic(voxel) || voxel->isBullet ||
        voxel->tetherThrowCcdFrames == 0) return false;

    TetherThrowCcdSnapshot localSnapshot=*snapshot;
    for(int c=0;c<VOXEL_CORNER_COUNT;c++)if(voxel->particles[c])
        localSnapshot.particle_start[c]=world_image(snapshot->particle_start[c],voxel->particles[c]->pos);
    snapshot=&localSnapshot;

    float earliest_fraction = 2.0f;
    float earliest_path_length = 0.0f;
    Vector3 collision_normal = { 0.0f, 0.0f, 0.0f };
    VoxelHit collision_hit = { .id = -1 };
    bool collided = false;
    if(++tetherCcdStamp==0){memset(tetherCcdIgnore,0,sizeof(tetherCcdIgnore));tetherCcdStamp=1;}
    int own_count=build_glue_cluster_indices(voxel_index,glueClusterIndices);
    for(int n=0;n<own_count;n++)tetherCcdIgnore[glueClusterIndices[n]]=tetherCcdStamp;
    tetherCcdTracing=true;
    for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
        Particle *particle = voxel_particle_at(voxel, corner); //pointer
        if (!particle || !v_isfinite(particle->pos)) continue;
        Vector3 path = v_sub(particle->pos, snapshot->particle_start[corner]);
        float path_length = v_length(path);
        if (path_length <= 1e-6f) continue;
        VoxelHit hit;
        Ray ray = { snapshot->particle_start[corner], v_mul(path, 1.0f / path_length) };
        if (!first_swept_voxel_hit(ray, path_length, voxel_index, &hit)) continue;
        float fraction = clampf(hit.t / path_length, 0.0f, 1.0f);
        if (fraction < earliest_fraction) {
            earliest_fraction = fraction;
            earliest_path_length = path_length;
            collision_normal = hit.normal;
            collision_hit = hit;
            collided = true;
        }
    }

    tetherCcdTracing=false;
    int remaining = (int)voxel->tetherThrowCcdFrames - fixed_steps;
    voxel->tetherThrowCcdFrames = (uint8_t)(remaining > 0 ? remaining : 0);
    if (!collided) return false;

    if (earliest_path_length > 1e-6f) {
        earliest_fraction = fmaxf(0.0f, earliest_fraction -
            TETHER_THROW_CCD_SKIN / earliest_path_length);
    }
    if (v_length(collision_normal) <= 1e-6f) {
        Vector3 centroid_path = { 0.0f, 0.0f, 0.0f };
        for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
            Particle *particle = voxel_particle_at(voxel, corner); //pointer
            if (!particle) continue;
            centroid_path = v_add(centroid_path,
                v_sub(particle->pos, snapshot->particle_start[corner]));
        }
        collision_normal = v_mul(v_norm(centroid_path), -1.0f);
    }

    Vector3 center = { 0.0f, 0.0f, 0.0f };
    Vector3 velocity = { 0.0f, 0.0f, 0.0f };
    Vector3 incoming_velocity = { 0.0f, 0.0f, 0.0f };
    int valid_corners = 0;
    for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
        Particle *particle = voxel_particle_at(voxel, corner); //pointer
        if (!particle) continue;
        incoming_velocity = v_add(incoming_velocity, particle->vel);
        Vector3 end = particle->pos;
        Vector3 corrected = v_add(snapshot->particle_start[corner],
            v_mul(v_sub(end, snapshot->particle_start[corner]), earliest_fraction));
        float normal_speed = v_dot(particle->vel, collision_normal);
        if (normal_speed < 0.0f) {
            particle->vel = v_sub(particle->vel,
                                  v_mul(collision_normal,
                                        (1.0f + TETHER_THROW_CCD_RESTITUTION) *
                                        normal_speed));
        }
        particle->pos = corrected;
        particle->predicted_pos = corrected;
        particle->prev_pos = corrected;
        center = v_add(center, corrected);
        velocity = v_add(velocity, particle->vel);
        ++valid_corners;
    }
    if (valid_corners > 0) {
        float inverse_count = 1.0f / (float)valid_corners;
        voxel->pos = v_mul(center, inverse_count);
        voxel->vel = v_mul(velocity, inverse_count);
        incoming_velocity = v_mul(incoming_velocity, inverse_count);

        // This post-step swept correction occurs after the ordinary pair solver.
        // Retain the projectile momentum it removed and give the equal-and-opposite
        // impulse to the hit island once a static target has activation particles.
        Vector3 target_impulse = v_mul(v_sub(incoming_velocity, voxel->vel),
                                       voxel_mass_units(voxel));
        if (collision_hit.id >= 0) {
            queue_tether_impact(collision_hit.x, collision_hit.y, collision_hit.z,
                                voxel->identity, target_impulse);
            apply_pending_tether_impacts();
        }
    }
    voxel->tetherThrowCcdFrames = 0;
    voxel->skipCollisionVelocityFrames = 1;
    voxel->wake_source = true;
    voxel->wake_timer = COARSENING_WAKE_FRAMES;
    ++tetherThrowCcdHitCount;
    return true;
}

static void resolve_tether_throw_ccd_snapshots(const TetherThrowCcdSnapshot *snapshots,
                                               int count, int fixed_steps)
{
    if (!tetherThrowCcdEnabled || !snapshots || count <= 0) return;
    for (int i = 0; i < count; ++i) {
        resolve_tether_throw_ccd_snapshot(&snapshots[i], fixed_steps);
    }
}

static void periodic_wrap_particles(void) {
    if(!worldPeriodic)return;
    static Vector3 shift[MAX_PARTICLES];
    static int anchor[MAX_VOXELS];
    for(int i=0;i<voxel_count;i++)anchor[i]=-1;
    for(int i=0;i<sim_particle_count;i++) {
        Particle *p=sim_particles[i];int g=p->collision_group;
        if(g>=0 && g<voxel_count && (anchor[g]<0 || p->inv_mass==0))anchor[g]=i;
    }
    // Gather first, then apply: shared corners and anchors cannot move twice.
    for(int i=0;i<sim_particle_count;i++) {
        Particle *p=sim_particles[i];int g=p->collision_group;
        Particle *a=g>=0 && g<voxel_count?sim_particles[anchor[g]]:p;
        shift[i]=v_sub(world_wrap(a->pos),a->pos);
    }
    for(int i=0;i<sim_particle_count;i++) {
        Particle *p=sim_particles[i];p->pos=v_add(p->pos,shift[i]);
        p->prev_pos=v_add(p->prev_pos,shift[i]);p->predicted_pos=v_add(p->predicted_pos,shift[i]);
    }
}
static void simulate_voxel_pbd_cpu_steps(float sub_dt, int substeps) {
    rebuild_active_voxels();
    if (dynamic_particle_count() <= 0) {
        return;
    }
    const int constraint_iterations = PBD_CONSTRAINT_ITERS;

    for (int step = 0; step < substeps; ++step) {
        if (debugLogVoxelBlowup) {
            debugBlowupLogBudget = 32;
        }
        double t0 = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
        golem_physics_tick(sub_dt);
        periodic_wrap_particles();
        integrate_particles(sub_dt);
        if (pbdProfileEnabled) pbdCpuProfile.t_integrate_ms += pbd_time_now_ms() - t0;
        rebuild_fluid_dynamic_voxel_list();

        for (int it = 0; it < 1; ++it) {
            if (collisionTopologyDirty) {
                double tm = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
                rebuild_particle_collision_metadata();
                if (pbdProfileEnabled) pbdCpuProfile.t_metadata_ms += pbd_time_now_ms() - tm;
            }
            int snapshot_count = collision_particle_count + active_fluid_particle_count;
            if (snapshot_count > MAX_PARTICLES) {
                snapshot_count = MAX_PARTICLES;
            }
            if (collision_particle_count > 0) {
                int copy_solid = collision_particle_count;
                if (copy_solid > snapshot_count) copy_solid = snapshot_count;
                memcpy(particle_snapshot, collision_particles,
                       (size_t)copy_solid * sizeof(particle_snapshot[0]));
            }
            if (active_fluid_particle_count > 0 && collision_particle_count < snapshot_count) {
                int copy_fluid = snapshot_count - collision_particle_count;
                memcpy(particle_snapshot + collision_particle_count, fluid_particles,
                       (size_t)copy_fluid * sizeof(particle_snapshot[0]));
            }
            double th = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
            build_particle_hash(particle_snapshot, snapshot_count);
            if (pbdProfileEnabled) pbdCpuProfile.t_hash_ms += pbd_time_now_ms() - th;

            double tc = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
            gather_particle_collisions(sub_dt, particle_snapshot, snapshot_count);
            if (pbdProfileEnabled) pbdCpuProfile.t_pair_collisions_ms += pbd_time_now_ms() - tc;
            apply_particle_accumulators();
            solve_pbf_density_constraints(particle_snapshot, snapshot_count);
            solve_fluid_dynamic_collisions(true);
        }

        if (active_voxel_count > 0) {
            double tb = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
            pbd_parallel_for(0, active_voxel_count, evaluate_voxel_fracture_range, NULL);
            if (pbdProfileEnabled) pbdCpuProfile.t_break_masks_ms += pbd_time_now_ms() - tb;

            double tv = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
            reset_particle_accumulators();
            for (int it = 0; it < (skeletonConstraintCount ? 12 : constraint_iterations); ++it) {
                if(it<constraint_iterations) pbd_parallel_for(0, active_voxel_count, gather_voxel_shape_constraints_range, NULL);
                else for(int n=0;n<active_voxel_count;n++) {
                    Voxel *v=&voxels[active_voxels[n]];
                    if(v->golemOwned)gather_voxel_shape_constraints(v);
                }
                apply_particle_accumulators();
                skeleton_solve_cpu(sub_dt);
            }
            if (pbdProfileEnabled) pbdCpuProfile.t_vgs_shape_ms += pbd_time_now_ms() - tv;
        }

        double ts = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
        solve_static_collisions(sub_dt);
        if (pbdProfileEnabled) pbdCpuProfile.t_static_collisions_ms += pbd_time_now_ms() - ts;

        // Shape matching and the world/static collision pass can both move a
        // dynamic container after fluid density solving.  This must be the
        // last positional projection so the committed fluid positions cannot
        // end the substep on the wrong side of the moving solid surface.
        for (int collision_iteration = 0; collision_iteration < 3; ++collision_iteration) {
            solve_fluid_dynamic_collisions(false);
        }
        double tw = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
        update_wake_timers();
        if (pbdProfileEnabled) pbdCpuProfile.t_wake_timers_ms += pbd_time_now_ms() - tw;

        double tu = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
        decrement_particle_timers();
        update_particle_velocities(sub_dt);
        if (pbdProfileEnabled) pbdCpuProfile.t_velocities_ms += pbd_time_now_ms() - tu;
        if (debugLogVoxelBlowup && debugBlowupLogBudget > 0) {
            for (int i = 0; i < voxel_count && debugBlowupLogBudget > 0; ++i) {
                Voxel *voxel = &voxels[i];
                if (!voxel->simulate) {
                    continue;
                }
                Vector3 pos = voxel->pos;
                if (!isfinite(pos.x) || !isfinite(pos.y) || !isfinite(pos.z) ||
                    fabsf(pos.x) > 1e4f || fabsf(pos.y) > 1e4f || fabsf(pos.z) > 1e4f)
                {
                    TraceLog(LOG_WARNING,
                             "[VoxelBlowup] voxel=%d pos=(%.3f,%.3f,%.3f) vel=(%.3f,%.3f,%.3f)",
                             i,
                             pos.x, pos.y, pos.z,
                             voxel->vel.x, voxel->vel.y, voxel->vel.z);
                    --debugBlowupLogBudget;
                }
            }
        }
    }

    //log_dynamic_voxel_positions();
}

static void advance_gold_release_grace(int fixed_steps) {
    if (goldReleaseGraceActiveCount <= 0) return;
    for (int i = 0; i < voxel_count; ++i) {
        if (goldReleaseGraceFrames[i] == 0) continue;
        int remaining = (int)goldReleaseGraceFrames[i] - fixed_steps;
        if (remaining < 0) remaining = 0;
        if (remaining == 0) goldReleaseGraceActiveCount--;
        goldReleaseGraceFrames[i] = (uint8_t)remaining;
    }
}

static void simulate_voxel_pbd_steps(float dt, int fixed_steps) {
    /* Animated constraints need a committed body between fixed ticks. */
    if((trapLabCase||goActive||weak_tether_any())&&fixed_steps>1){for(int i=0;i<fixed_steps;i++)simulate_voxel_pbd_steps(dt,1);return;}
    if(fixed_steps>0 && trapLabCase)trap_lab_tick(dt);
    if (fixed_steps > 0) { go_combat_prepare(dt);foundry_traps_prepare();golem_physics_prepare(); }
    if(fixed_steps<=0)return;
    if(dynamic_particle_count()<=0){for(int fixed=0;fixed<fixed_steps;fixed++)weak_tether_prepare(dt);return;}
    if (sim_particle_count == 0 && fluid_should_skip_reduced_rate_step()) {
        return;
    }
    TetherThrowCcdSnapshot tether_ccd_snapshots[TETHER_THROW_CCD_SNAPSHOT_CAPACITY];
    int tether_ccd_snapshot_count = capture_tether_throw_ccd_snapshots(
        tether_ccd_snapshots, TETHER_THROW_CCD_SNAPSHOT_CAPACITY);
    double t_meta = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
    rebuild_particle_collision_metadata();
    if (pbdProfileEnabled) pbdCpuProfile.t_metadata_ms += pbd_time_now_ms() - t_meta;
    /* Prepare the paired impulse once, outside the GPU attempt/fallback. The
     * same immutable force is integrated on either backend; recoil cannot replay. */
    weak_tether_prepare(dt);

    double started = pbdProfileEnabled ? pbd_time_now_ms() : GetTime();
    const float sub_dt = dt / (float)PBD_SUBSTEPS;
    if (!physics_backend_is_gpu(physicsBackend.active)) physics_try_gpu_recovery();
    static bool hybrid_prefers_gpu = false;
    bool run_gpu = physics_backend_is_gpu(physicsBackend.active) && gpuPhysics.ready;
    if (physicsBackend.requested == PHYSICS_BACKEND_AUTO && !debug_run_requested() && run_gpu) {
        if (!hybrid_prefers_gpu && sim_particle_count >= 1800) {
            hybrid_prefers_gpu = true;
        } else if (hybrid_prefers_gpu && sim_particle_count < 1200) {
            hybrid_prefers_gpu = false;
        }
        if (!hybrid_prefers_gpu) {
            run_gpu = false;
        }
    }
    if(run_gpu&&!golem_checkpoint_save())run_gpu=false;
    if (run_gpu) {
        int completed_steps = gpu_physics_steps(dt, fixed_steps);
        if (completed_steps >= fixed_steps) {
            physics_mark_gpu_recovered();
            resolve_tether_throw_ccd_snapshots(tether_ccd_snapshots,
                                               tether_ccd_snapshot_count, fixed_steps);
            go_combat_commit(dt);
            fluid_note_completed_step(dt);
            advance_gold_release_grace(fixed_steps);
            physicsBackend.last_step_ms = pbdProfileEnabled ? (pbd_time_now_ms() - started) : (GetTime() - started) * 1000.0;
            return;
        }
        golem_checkpoint_restore();
        physics_handle_gpu_runtime_failure();
        for (int fixed = 0; fixed < fixed_steps; ++fixed) {
            double tm2 = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
            rebuild_particle_collision_metadata();
            if (pbdProfileEnabled) pbdCpuProfile.t_metadata_ms += pbd_time_now_ms() - tm2;
            simulate_voxel_pbd_cpu_steps(sub_dt, PBD_SUBSTEPS);
        }
        resolve_tether_throw_ccd_snapshots(tether_ccd_snapshots,
                                           tether_ccd_snapshot_count, fixed_steps);
        go_combat_commit(dt);
        fluid_note_completed_step(dt);
        advance_gold_release_grace(fixed_steps);
        double step_ms = pbdProfileEnabled ? (pbd_time_now_ms() - started) : (GetTime() - started) * 1000.0;
        physicsBackend.last_step_ms = step_ms;
        if (pbdProfileEnabled) { pbdCpuProfile.step_count += fixed_steps; pbdCpuProfile.t_total_ms += step_ms; }
        return;
    }
    physics_force_single_cpu = (physicsBackend.active == PHYSICS_BACKEND_CPU_ST) ||
                               (physicsBackend.requested == PHYSICS_BACKEND_AUTO && !debug_run_requested() && !hybrid_prefers_gpu);
    for (int fixed = 0; fixed < fixed_steps; ++fixed) {
        double tm3 = pbdProfileEnabled ? pbd_time_now_ms() : 0.0;
        rebuild_particle_collision_metadata();
        if (pbdProfileEnabled) pbdCpuProfile.t_metadata_ms += pbd_time_now_ms() - tm3;
        simulate_voxel_pbd_cpu_steps(sub_dt, PBD_SUBSTEPS);
    }
    resolve_tether_throw_ccd_snapshots(tether_ccd_snapshots,
                                       tether_ccd_snapshot_count, fixed_steps);
    go_combat_commit(dt);
    fluid_note_completed_step(dt);
    advance_gold_release_grace(fixed_steps);
    double step_ms = pbdProfileEnabled ? (pbd_time_now_ms() - started) : (GetTime() - started) * 1000.0;
    physicsBackend.last_step_ms = step_ms;
    if (pbdProfileEnabled) { pbdCpuProfile.step_count += fixed_steps; pbdCpuProfile.t_total_ms += step_ms; }
}

void simulate_voxel_pbd(float dt) { simulate_voxel_pbd_steps(dt, 1); }

/*
 * Sketch of the CPU voxel PBD loop, mirroring the paper's GPU pipeline.
 *
 * void simulate_voxel_pbd(float dt) {
 *     const int substeps = get_substep_count();
 *     const float sub_dt = dt / (float)substeps;
 *
 *     for (int step = 0; step < substeps; ++step) {
 *         // 1. Kinematics + collisions for all particles (predict positions).
 *         periodic_wrap_particles();
 *         integrate_particles(sub_dt);
 *         solve_particle_collisions(sub_dt);
 *
 *         // 2. Constraint iterations (Gauss-Seidel order).
 *         for (int it = 0; it < get_constraint_iterations(); ++it) {
 *             // 2a. Voxel Gram-Schmidt shape matching (Algorithm 1).
 *             for_each_voxel(voxel_count, [&](Voxel *v) {
 *                 solve_voxel_shape(v, sub_dt);
 *             });
 *             // Face-constraint pass removed in this CPU prototype.
 *         }
 *
 *         // 3. Velocity update from corrected positions.
 *         update_particle_velocities(sub_dt);
 *     }
 * }
 */

// Fire a voxel bullet
static bool spawn_default_projectile(int idx,Vector3 start,Vector3 dir,bool dynamic) {
    Color col = dynamic ? (Color){ 255, 210, 90, 255 } : (Color){ 80, 170, 255, 255 };
    int vix = addVoxel(start.x, start.y, start.z, false, true, col, 0);
    if (vix >= 0) {
        Voxel *shot = &voxels[vix];
        Vector3 vel = v_mul(dir, 60.0f);
        shot->vel = vel;
        shot->owner = idx;
        shot->shotOrigin=start;
        shot->activator = idx;
        shot->isBullet = !dynamic;
        shot->labImpactPending = dynamic && weapon_audio_enabled();
        shot->glueEligible = dynamic;
        shot->simulate = true;
        shot->activationBelief = dynamic ? 1.0f : ACTIVATION_TYPE0_BULLET_BELIEF;
        shot->wasTethered = dynamic;
        for (int i = 0; i < 8; ++i) {
            shot->particles[i]->vel = vel;
            shot->particles[i]->inv_mass = 1.0f;
            shot->particles[i]->base_inv_mass = 1.0f;
            shot->particles[i]->active = true;
            // sim_particles_remove(shot->particles[i]); // Keep them in sim? Or remove?
            // If we remove them, they won't collide. But bullets need to collide.
            // Original code had it commented out, but maybe because it wasn't working.
            // If simulate is true, particles should be active.
        }
    }
    return vix>=0;
}

static bool FireVoxel(int idx) {
    if(idx<MAX_COMBATANTS && (!is_player_bot(idx)||fp_carrier(idx)) && eq_gun(idx)>=EQ_SHOTGUN)return eq_fire(idx);
    if(idx<MAX_PLAYERS && equipment[idx].initialized && equipment[idx].switchTime>0)return false;
    Player *p = &players[idx];
    float now = (float)GetTime();
    if (is_player_bot(idx) ? !ai_shot_allowed(idx) : now - p->last_shot_time < BULLET_COOLDOWN_SECONDS) {
        return false;
    }
    if (p->matter < MATTER_SHOT_COST || p->isExposed) {
        return false;
    }

    float yawRad = DEG2RAD * p->yaw;
    float pitchRad = DEG2RAD * p->pitch;
    Vector3 dir = { sinf(-yawRad)*cosf(pitchRad), sinf(pitchRad), -cosf(yawRad)*cosf(pitchRad) };
    Vector3 start = v_add(p->pos, v_mul(dir, 0.8f));
    bool dynamic_shot = p->dynamicShotActive;
    int vix=spawn_default_projectile(idx,start,dir,dynamic_shot)?0:-1;
    if(vix>=0){
        p->matter=fmaxf(0,p->matter-MATTER_SHOT_COST);p->isExposed=p->matter<=0;
        if(is_player_bot(idx))ai_shot_fired(idx);
        ai_gunfire(idx,p->pos);
        if (weapon_audio_enabled())
            lab_play_voice(dynamic_shot ? LAB_VOXEL : LAB_DEFAULT,p->pos,idx);
        else play_sfx_at(SFX_FIRE,p->pos,idx,1,1);
        weapon_visual_shot(&weaponVisuals[idx], now);
    }
    if(vix>=0)p->last_shot_time = now;
    if(vix>=0 && idx<MAX_PLAYERS && !is_player_bot(idx))equipment[idx].cooldown[eq_gun(idx)]=BULLET_COOLDOWN_SECONDS;
    return vix>=0;
}

static int clamp_active_players(int count) {
    if (count < 1) {
        return 1;
    }
    if (count > MAX_PLAYERS) {
        return MAX_PLAYERS;
    }
    return count;
}

static bool keyboard_player_index(int index) {
    return index == 0 || index == 1;
}

static void get_view_layout(int player_count, int *w, int *h) {
    int sw = GetScreenWidth();
    int sh = GetScreenHeight();
    if (player_count <= 1) {
        *w = sw;
        *h = sh;
    } else if (player_count == 2) {
        *w = sw / 2;
        *h = sh;
    } else {
        *w = sw / 2;
        *h = sh / 2;
    }
}

static void get_viewport(int index, int player_count, int *x, int *y, int *w, int *h) {
    get_view_layout(player_count, w, h);
    if (player_count <= 1) {
        *x = 0;
        *y = 0;
    } else if (player_count == 2) {
        *x = index * (*w);
        *y = 0;
    } else {
        *x = (index % 2) * (*w);
        *y = (index / 2) * (*h);
    }
}

#include "periodic_visuals.inc"

static void ensure_render_targets(RenderTexture2D *screens,
                                  int *current_players,
                                  int *current_w,
                                  int *current_h,
                                  int player_count)
{
    int view_w = 0;
    int view_h = 0;
    get_view_layout(player_count, &view_w, &view_h);
    if (player_count == *current_players &&
        view_w == *current_w &&
        view_h == *current_h) {
        return;
    }

    for (int i = 0; i < *current_players; ++i) {
        if (screens[i].id != 0) {
            UnloadRenderTexture(screens[i]);
        }
        screens[i] = (RenderTexture2D){ 0 };
    }

    for (int i = 0; i < player_count; ++i) {
        screens[i] = world_render_target(view_w, view_h);
    }
    *current_players = player_count;
    *current_w = view_w;
    *current_h = view_h;
}

static float spawn_clear_half(int player_index) {
    if (player_index >= 0 && player_index < MAX_COMBATANTS) {
        if (players[player_index].enemyType == ENEMY_TYPE_GOLIATH) return PLAYER_SIZE * 0.75f;
        if (players[player_index].enemyType == ENEMY_TYPE_SWARMER) return PLAYER_SIZE * 0.25f;
    }
    return PLAYER_SIZE * 0.5f;
}

static bool spawn_aabb_blocked_for(Vector3 pos, float half,int slot) {
    BoundingBox bounds=combatant_bounds_at(slot,pos,half);
    const float eps = 1e-4f;
    int minx = (int)floorf((bounds.min.x) / VOXEL_SIZE);
    int maxx = (int)floorf((bounds.max.x - eps) / VOXEL_SIZE);
    int miny = (int)floorf((bounds.min.y) / VOXEL_SIZE);
    int maxy = (int)floorf((bounds.max.y - eps) / VOXEL_SIZE);
    int minz = (int)floorf((bounds.min.z) / VOXEL_SIZE);
    int maxz = (int)floorf((bounds.max.z - eps) / VOXEL_SIZE);
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                if (occupied(x, y, z)) {
                    return true;
                }
            }
        }
    }
    return false;
}

static bool spawn_aabb_blocked(Vector3 pos,float half) { return spawn_aabb_blocked_for(pos,half,-1); }

static bool spawn_position_clear_ex(Vector3 pos, float half, float min_dist, int ignore_player) {
    if (spawn_aabb_blocked_for(pos, half,ignore_player>=0?ignore_player:0)) {
        return false;
    }
    if (min_dist > 0.0f) {
        float min_dist_sq = min_dist * min_dist;
        for (int i = 0; i < activePlayers; ++i) {
            if (i == ignore_player) {
                continue;
            }
            if (players[i].respawn_timer > 0.0f) {
                continue;
            }
            Vector3 delta = world_delta(pos, players[i].pos);
            if (v_dot(delta, delta) < min_dist_sq) {
                return false;
            }
        }
    }
    return true;
}

static bool spawn_position_clear(Vector3 pos, float min_dist) {
    return spawn_position_clear_ex(pos, PLAYER_SIZE * 0.5f, min_dist, -1);
}

static Vector3 nudge_spawn_clear(Vector3 pos, float half, float min_dist, int ignore_player) {
    if (spawn_position_clear_ex(pos, half, min_dist, ignore_player)) {
        return pos;
    }
    for (int up = 1; up <= 16; ++up) {
        Vector3 lifted = pos;
        lifted.y += (float)up * VOXEL_SIZE;
        if (spawn_position_clear_ex(lifted, half, min_dist, ignore_player)) {
            return lifted;
        }
    }
    const int dirs[8][2] = {
        { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 },
        { 1, 1 }, { 1, -1 }, { -1, 1 }, { -1, -1 }
    };
    for (int r = 1; r <= 8; ++r) {
        for (int d = 0; d < 8; ++d) {
            for (int up = 0; up <= 10; ++up) {
                Vector3 p = {
                    pos.x + (float)dirs[d][0] * (float)r * VOXEL_SIZE,
                    pos.y + (float)up * VOXEL_SIZE,
                    pos.z + (float)dirs[d][1] * (float)r * VOXEL_SIZE
                };
                if (spawn_position_clear_ex(p, half, min_dist, ignore_player)) {
                    return p;
                }
            }
        }
    }
    return pos;
}

static Vector3 random_clear_spawn(float half, float min_dist, int ignore_player) {
    float min_pos = -FLOOR_SIZE + PLAYER_RADIUS * 2.5f;
    float max_pos = FLOOR_SIZE - PLAYER_RADIUS * 2.5f;
    for (int attempt = 0; attempt < 96; ++attempt) {
        Vector3 pos = {
            randomInRange(min_pos, max_pos),
            BASE_EYE_HEIGHT,
            randomInRange(min_pos, max_pos)
        };
        pos = nudge_spawn_clear(pos, half, min_dist, ignore_player);
        if (spawn_position_clear_ex(pos, half, min_dist, ignore_player)) {
            return pos;
        }
    }
    if (min_dist > 0.0f) {
        for (int attempt = 0; attempt < 48; ++attempt) {
            Vector3 pos = {
                randomInRange(min_pos, max_pos),
                BASE_EYE_HEIGHT,
                randomInRange(min_pos, max_pos)
            };
            pos = nudge_spawn_clear(pos, half, 0.0f, ignore_player);
            if (spawn_position_clear_ex(pos, half, 0.0f, ignore_player)) {
                return pos;
            }
        }
    }
    return nudge_spawn_clear((Vector3){ 0.0f, BASE_EYE_HEIGHT, 0.0f }, half, 0.0f, ignore_player);
}

static Vector3 sanctum_spawn_world(int spawn_index) {
    float wx = (current_sanctum_plan.spawn_points[spawn_index].pos.x + 0.5f) * VOXEL_SIZE;
    float wy = (current_sanctum_offset_y + current_sanctum_plan.spawn_points[spawn_index].pos.y + 0.5f) * VOXEL_SIZE + BASE_EYE_HEIGHT;
    float wz = (current_sanctum_plan.spawn_points[spawn_index].pos.z + 0.5f) * VOXEL_SIZE;
    return (Vector3){ wx, wy, wz };
}

static bool is_view_occluded_by_voxels(Vector3 eye_pos, Vector3 target_pos);
static Vector3 pick_player_spawn(int player_index) {
    Vector3 authored;if(cm_spawn(player_index>=MAX_PLAYERS?CM_ENTRANCE:CM_PLAYER,player_index,&authored,NULL))return nudge_spawn_clear(authored,spawn_clear_half(player_index),0,player_index);
    if(player_index>=0 && player_index<MAX_PLAYERS) {characterAnimations[player_index].initialized=false;characterSampleTime[player_index]=0;}
    if(currentWorldType==WORLD_TYPE_CROSSCUT && !useCustomMap && gameMode==GAME_MODE_DEATHMATCH) {
        float half=spawn_clear_half(player_index);
        if(crosscutInitialSpawns) {
            int sector=activePlayers==2?player_index*2:player_index;
            return nudge_spawn_clear(crosscut_spawn_point((sector%4)*2),half,2,player_index);
        }
        float best=-1;int chosen=-1;
        for(int n=0;n<8;n++) {
            int s=(crosscutSpawnCursor+n)%8;
            Vector3 p=crosscut_spawn_point(s);
            if(!spawn_position_clear_ex(p,half,3,player_index)) continue;
            float nearest=1000;bool hidden=true;
            for(int j=0;j<activePlayers;j++) if(j!=player_index && players[j].respawn_timer<=0) {
                nearest=fminf(nearest,v_length(world_delta(p,players[j].pos)));
                if(!is_view_occluded_by_voxels(players[j].pos,p)) hidden=false;
            }
            float score=(hidden?10000:0)+nearest;
            if(score>best) {best=score;chosen=s;}
        }
        if(chosen>=0) {crosscutSpawnCursor=(chosen+1)%8;return crosscut_spawn_point(chosen);}
        return random_clear_spawn(half,3,player_index);
    }
    if(gameMode==GAME_MODE_FIREFIGHT && (firefightFoundry||firefightPractice)) {
        Vector3 pos=player_index<MAX_PLAYERS ? (Vector3){(float)(player_index%2)*3-1.5f,BASE_EYE_HEIGHT+2.0f,(float)(player_index/2)*3} : (Vector3){-36,BASE_EYE_HEIGHT,(float)(player_index%5-2)*3};
        return nudge_spawn_clear(pos,spawn_clear_half(player_index),0,player_index);
    }

    float half = spawn_clear_half(player_index);
    bool is_bot = is_player_bot(player_index);
    float desired_clearance = 0.0f;
    if (gameMode == GAME_MODE_FIREFIGHT && is_bot) {
        desired_clearance = 14.0f;
    } else if (randomSpawnEnabled) {
        desired_clearance = FLOOR_SIZE * 0.5f;
    }

    if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM && current_sanctum_plan_valid && current_sanctum_plan.spawn_point_count > 0) {
        if (gameMode == GAME_MODE_FIREFIGHT) {
            if (!is_bot) {
                int player_spawns[MAX_SANCTUM_SPAWNS];
                int player_count = 0;
                for (int s = 0; s < current_sanctum_plan.spawn_point_count; ++s) {
                    if (current_sanctum_plan.spawn_points[s].is_player) {
                        player_spawns[player_count++] = s;
                    }
                }
                if (player_count > 0) {
                    int start = (player_index >= 0 ? player_index : 0) % player_count;
                    for (int n = 0; n < player_count; ++n) {
                        int s_idx = player_spawns[(start + n) % player_count];
                        Vector3 pos = nudge_spawn_clear(sanctum_spawn_world(s_idx), half, 0.0f, player_index);
                        if (spawn_position_clear_ex(pos, half, 0.0f, player_index)) {
                            return pos;
                        }
                    }
                }
            } else {
                int enemy_spawns[MAX_SANCTUM_SPAWNS];
                int enemy_count = 0;
                for (int s = 0; s < current_sanctum_plan.spawn_point_count; ++s) {
                    if (!current_sanctum_plan.spawn_points[s].is_player) {
                        enemy_spawns[enemy_count++] = s;
                    }
                }
                if (enemy_count > 0) {
                    const float clearances[] = { 14.0f, 10.0f, 6.0f, 0.0f };
                    int start = (player_index + GetRandomValue(0, 15)) % enemy_count;
                    for (int c = 0; c < 4; ++c) {
                        float clearance = clearances[c];
                        for (int n = 0; n < enemy_count; ++n) {
                            int s_idx = enemy_spawns[(start + n) % enemy_count];
                            Vector3 pos = nudge_spawn_clear(sanctum_spawn_world(s_idx), half, clearance, player_index);
                            if (spawn_position_clear_ex(pos, half, clearance, player_index)) {
                                return pos;
                            }
                        }
                    }
                }
            }
        } else {
            const float clearances[] = { desired_clearance, 10.0f, 5.0f, 0.0f };
            int start = (player_index >= 0 ? player_index : 0) % current_sanctum_plan.spawn_point_count;
            for (int c = 0; c < 4; ++c) {
                float clearance = clearances[c];
                for (int n = 0; n < current_sanctum_plan.spawn_point_count; ++n) {
                    int s_idx = (start + n) % current_sanctum_plan.spawn_point_count;
                    Vector3 pos = nudge_spawn_clear(sanctum_spawn_world(s_idx), half, clearance, player_index);
                    if (spawn_position_clear_ex(pos, half, clearance, player_index)) {
                        return pos;
                    }
                }
            }
        }
    }

    const float clearances[] = { desired_clearance, 10.0f, 5.0f, 0.0f };
    for (int c = 0; c < 4; ++c) {
        float clearance = clearances[c];
        Vector3 random_pos = random_clear_spawn(half, clearance, player_index);
        if (spawn_position_clear_ex(random_pos, half, clearance, player_index)) {
            return random_pos;
        }
    }

    if (player_index >= 0 && player_index < MAX_COMBATANTS) {
        Vector3 fallback = nudge_spawn_clear(playerSpawnPositions[player_index % MAX_PLAYERS], half, 0.0f, player_index);
        if (spawn_position_clear_ex(fallback, half, 0.0f, player_index)) {
            return fallback;
        }
    }
    Vector3 fb0 = nudge_spawn_clear(playerSpawnPositions[0], half, 0.0f, player_index);
    if (spawn_position_clear_ex(fb0, half, 0.0f, player_index)) {
        return fb0;
    }
    return random_clear_spawn(half, 0.0f, player_index);
}

static bool goliath_offset_in_use(const GoliathState *gs, Vector3 offset) {
    for (int i = 0; i < gs->count; ++i) {
        Vector3 d = v_sub(gs->voxels[i].localOffset, offset);
        if (v_dot(d, d) < 1e-6f) {
            return true;
        }
    }
    return false;
}

static void goliath_set_armor_attached(Voxel *voxel, bool attached) {
    if (!voxel) return;
    for (int corner = 0; corner < VOXEL_CORNER_COUNT; ++corner) {
        Particle *particle = voxel->particles[corner];
        if (!particle) continue;
        particle->inv_mass = attached ? 0.0f : particle->base_inv_mass;
        particle->predicted_pos = particle->pos;
        particle->prev_pos = particle->pos;
    }
    collisionTopologyDirty = true;
}

static bool try_add_goliath_armor_plate(int player_idx, int offset_index) {
    if (player_idx < 0 || player_idx >= activePlayers) return false;
    if (offset_index < 0 || offset_index >= GOLIATH_MAX_ATTACHED) return false;
    GoliathState *gs = &goliathStates[player_idx];
    if (gs->count >= GOLIATH_MAX_ATTACHED) return false;
    Player *p = &players[player_idx];
    Vector3 offset = goliathArmorOffsets[offset_index];
    if (goliath_offset_in_use(gs, offset)) return false;
    Vector3 spawn_pos = v_add(p->pos, offset);
    int gx = (int)floorf(spawn_pos.x / VOXEL_SIZE);
    int gy = (int)floorf(spawn_pos.y / VOXEL_SIZE);
    int gz = (int)floorf(spawn_pos.z / VOXEL_SIZE);
    if (occupied(gx, gy, gz)) {
        return false;
    }
    Color armorCol = (Color){ 70, 80, 95, 255 };
    int idx = addVoxel(spawn_pos.x, spawn_pos.y, spawn_pos.z, false, true, armorCol, 0);
    if (idx < 0) {
        return false;
    }
    voxels[idx].owner = player_idx;
    voxels[idx].activator = player_idx;
    voxels[idx].glueEligible = false;
    goliath_set_armor_attached(&voxels[idx], true);
    gs->voxels[gs->count].voxelIdentity = voxels[idx].identity;
    gs->voxels[gs->count].localOffset = offset;
    gs->count++;
    return true;
}

static void spawn_goliath_armor(int player_idx) {
    if (player_idx < 0 || player_idx >= activePlayers) return;
    GoliathState *gs = &goliathStates[player_idx];
    gs->count = 0;
    gs->launchTimer = 0.35f;
    gs->regenTimer = GOLIATH_ARMOR_REGEN_SECONDS;
    for (int i = 0; i < GOLIATH_MAX_ATTACHED; ++i) {
        try_add_goliath_armor_plate(player_idx, i);
    }
}

static bool goliath_try_regen_armor(int player_idx) {
    if (player_idx < 0 || player_idx >= activePlayers) return false;
    Player *p = &players[player_idx];
    GoliathState *gs = &goliathStates[player_idx];
    if (gs->count >= GOLIATH_MAX_ATTACHED) return false;
    if (p->matter < GOLIATH_ARMOR_REGEN_COST) return false;
    for (int i = 0; i < GOLIATH_MAX_ATTACHED; ++i) {
        if (try_add_goliath_armor_plate(player_idx, i)) {
            p->matter = fmaxf(0.0f, p->matter - GOLIATH_ARMOR_REGEN_COST);
            return true;
        }
    }
    return false;
}

static void update_goliath_armor_positions(int player_idx) {
    if (player_idx < 0 || player_idx >= activePlayers) return;
    GoliathState *gs = &goliathStates[player_idx];
    Player *p = &players[player_idx];
    if (p->respawn_timer > 0.0f) {
        gs->count = 0;
        return;
    }
    float half = VOXEL_SIZE * 0.5f;
    int write = 0;
    for (int i = 0; i < gs->count; ++i) {
        uint64_t ident = gs->voxels[i].voxelIdentity;
        int vix = -1;
        for (int v = 0; v < voxel_count; ++v) {
            if (voxels[v].identity == ident && voxels[v].simulate) {
                vix = v;
                break;
            }
        }
        if (vix >= 0) {
            Voxel *vox = &voxels[vix];
            Vector3 target_pos = v_add(p->pos, gs->voxels[i].localOffset);
            vox->pos = target_pos;
            vox->vel = p->vel;
            vox->sleeping = false;
            vox->sleepFrames = 0;
            vox->lifeFrames = 0;
            vox->glueEligible = false;
            vox->owner = player_idx;
            vox->activator = player_idx;
            vox->gx = (int)floorf(target_pos.x / VOXEL_SIZE);
            vox->gy = (int)floorf(target_pos.y / VOXEL_SIZE);
            vox->gz = (int)floorf(target_pos.z / VOXEL_SIZE);
            for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                if (vox->particles[c]) {
                    vox->particles[c]->pos = (Vector3){
                        target_pos.x + corner_signs[c][0] * half,
                        target_pos.y + corner_signs[c][1] * half,
                        target_pos.z + corner_signs[c][2] * half
                    };
                    vox->particles[c]->prev_pos = vox->particles[c]->pos;
                    vox->particles[c]->predicted_pos = vox->particles[c]->pos;
                    vox->particles[c]->vel = p->vel;
                }
            }
            gs->voxels[write++] = gs->voxels[i];
        }
    }
    gs->count = write;
}

static int get_goliath_owner_of_voxel(int voxel_idx) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) return -1;
    int special=enemy_equipment_owner(voxel_idx);if(special>=0) return special;
    uint64_t ident = voxels[voxel_idx].identity;
    for (int p = 0; p < activePlayers; ++p) {
        if (players[p].enemyType != ENEMY_TYPE_GOLIATH) continue;
        GoliathState *gs = &goliathStates[p];
        for (int i = 0; i < gs->count; ++i) {
            if (gs->voxels[i].voxelIdentity == ident) {
                return p;
            }
        }
    }
    return -1;
}

static void detach_goliath_armor_voxel(int voxel_idx) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) return;
    if(enemy_equipment_owner(voxel_idx)>=0) {enemy_detach(voxel_idx);return;}
    uint64_t ident = voxels[voxel_idx].identity;
    for (int p = 0; p < activePlayers; ++p) {
        if (players[p].enemyType != ENEMY_TYPE_GOLIATH) continue;
        GoliathState *gs = &goliathStates[p];
        for (int i = 0; i < gs->count; ++i) {
            if (gs->voxels[i].voxelIdentity == ident) {
                for (int k = i; k < gs->count - 1; ++k) {
                    gs->voxels[k] = gs->voxels[k + 1];
                }
                gs->count--;
                voxels[voxel_idx].glueEligible = false;
                goliath_set_armor_attached(&voxels[voxel_idx], false);
                return;
            }
        }
    }
}

static void detach_one_goliath_armor_voxel(int player_idx) {
    if (player_idx < 0 || player_idx >= activePlayers) return;
    GoliathState *gs = &goliathStates[player_idx];
    if (gs->count <= 0) return;
    int last = gs->count - 1;
    uint64_t ident = gs->voxels[last].voxelIdentity;
    gs->count--;
    for (int v = 0; v < voxel_count; ++v) {
        if (voxels[v].identity == ident) {
            goliath_set_armor_attached(&voxels[v], false);
            voxels[v].glueEligible = true;
            Vector3 pop = {
                (float)GetRandomValue(-40, 40) * 0.1f,
                (float)GetRandomValue(30, 70) * 0.1f,
                (float)GetRandomValue(-40, 40) * 0.1f
            };
            voxels[v].vel = pop;
            for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                if (voxels[v].particles[c]) {
                    voxels[v].particles[c]->vel = pop;
                }
            }
            break;
        }
    }
}

static bool goliath_has_armor(int player_idx) {
    if (player_idx < 0 || player_idx >= activePlayers) return false;
    return goliathStates[player_idx].count > 0;
}

static void goliath_launch_voxel(int bot_idx, int target_idx) {
    if (bot_idx < 0 || bot_idx >= activePlayers || target_idx < 0 || target_idx >= MAX_COMBATANTS+MAX_PLAYERS) return;
    GoliathState *gs = &goliathStates[bot_idx];
    if (gs->count <= GOLIATH_MIN_ARMOR_TO_THROW) return;

    Vector3 to_target = world_delta(ai_target_body(target_idx)->pos, players[bot_idx].pos);
    int pick = gs->count - 1;
    float best_dot = 1e9f;
    for (int i = 0; i < gs->count; ++i) {
        float d = v_dot(gs->voxels[i].localOffset, to_target);
        if (d < best_dot) {
            best_dot = d;
            pick = i;
        }
    }
    GoliathVoxelArmor chosen = gs->voxels[pick];
    gs->voxels[pick] = gs->voxels[gs->count - 1];
    gs->voxels[gs->count - 1] = chosen;
    int last = gs->count - 1;
    uint64_t ident = gs->voxels[last].voxelIdentity;
    gs->count--;

    for (int v = 0; v < voxel_count; ++v) {
        if (voxels[v].identity == ident) {
            Voxel *vox = &voxels[v];
            goliath_set_armor_attached(vox, false);
            Vector3 toTarget = world_delta(ai_target_body(target_idx)->pos, vox->pos);
            toTarget.y += 0.2f;
            Vector3 dir = v_norm(toTarget);
            float launchSpeed = 22.0f;
            vox->vel = v_mul(dir, launchSpeed);
            vox->owner = bot_idx;
            vox->activator = bot_idx;
            vox->goliathProjectile = true;
            vox->glueEligible = false;
            vox->sleeping = false;
            vox->sleepFrames = 0;
            vox->lifeFrames = 0;
            vox->tetherThrowCcdFrames = TETHER_THROW_CCD_FRAMES;
            for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                if (vox->particles[c]) {
                    vox->particles[c]->vel = vox->vel;
                }
            }
            play_sfx(SFX_TETHER);
            break;
        }
    }
}



static void explode_goliath_armor(int player_idx) {
    if (player_idx < 0 || player_idx >= activePlayers) return;
    GoliathState *gs = &goliathStates[player_idx];
    for (int i = 0; i < gs->count; ++i) {
        uint64_t ident = gs->voxels[i].voxelIdentity;
        for (int v = 0; v < voxel_count; ++v) {
            if (voxels[v].identity == ident && voxels[v].simulate) {
                goliath_set_armor_attached(&voxels[v], false);
                voxels[v].glueEligible = true;
                Vector3 blast = {
                    (float)GetRandomValue(-100, 100) * 0.1f,
                    (float)GetRandomValue(40, 120) * 0.1f,
                    (float)GetRandomValue(-100, 100) * 0.1f
                };
                voxels[v].vel = blast;
                for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                    if (voxels[v].particles[c]) {
                        voxels[v].particles[c]->vel = blast;
                    }
                }
                break;
            }
        }
    }
    gs->count = 0;
}

static void init_firefight_bot_entity(int i, EnemyType etype, InputType botDiff) {
    ai_reset(i);
    enemy_release(i);
    memset(&enemySpecial[i],0,sizeof(enemySpecial[i]));
    for(int v=0;v<voxel_count;v++) {
        if(voxels[v].owner==i) voxels[v].owner=-1;
        if(voxels[v].activator==i) voxels[v].activator=-1;
    }
    for(int n=0;n<recycleQueueCount;n++) {
        Voxel *snapshot=&recycleQueue[(recycleQueueHead+n)%MAX_VOXELS];
        if(snapshot->owner==i) snapshot->owner=-1;
        if(snapshot->activator==i) snapshot->activator=-1;
    }
    combatantLife[i]=LIFE_ALIVE;
    combatantTeam[i]=1;
    playerInput[i] = botDiff;
    memset(&botStates[i], 0, sizeof(botStates[i]));
    botStates[i].targetIndex = -1;
    Player *b = &players[i];
    memset(b,0,sizeof(*b));
    b->last_shot_time=b->last_melee_time=b->last_build_time=-1000;
    weapon_visual_reset(&weaponVisuals[i]);
    b->enemyType = etype;
    b->contactDamageTimer = 0.0f;
    b->respawn_timer = 0.0f;
    b->pos = pick_player_spawn(i);
    b->death_pos = b->pos;
    b->vel = (Vector3){ 0, 0, 0 };
    b->yaw = randomInRange(-180.0f, 180.0f);
    b->death_yaw = b->yaw;
    b->pitch = 0.0f;
    b->onGround = true;
    if (etype == ENEMY_TYPE_SWARMER) {
        b->matterMax = MATTER_MAX_DEFAULT * 0.25f;
    } else {
        b->matterMax = MATTER_MAX_DEFAULT;
    }
    b->matter = b->matterMax;
    b->isExposed = false;
    b->exposed_flash_timer = 0.0f;
    b->invuln_timer = 1.0f;
    b->tetherHolding = false;
    b->goldTetherCharged = false;
    b->goldTetherHolding = false;
    b->tetherVoxel = -1;
    b->tetherVoxelIdentity = 0;
    b->dynamicShotActive = false;

    if (etype == ENEMY_TYPE_GOLIATH) {
        spawn_goliath_armor(i);
    } else {
        goliathStates[i].count = 0;
    }

    if(etype>=ENEMY_TYPE_SCRAPPER) enemy_init(i);
    play_sfx(SFX_SHIELD);
}


#include "firefight_camp.inc"
#include "firefight_gameplay.inc"

static int brush_extent_for_voxel(const Voxel *v) {
    int base = (voxelBrushSpan < 1) ? 1 : voxelBrushSpan;
    if (!v || (v->type != 1 && v->type != 2)) {
        return base;
    }
    int owner = v->owner;
    if (owner < 0 || owner >= activePlayers) {
        return base;
    }
    float ratio = fmaxf(players[owner].kd_ratio, 0.1f);
    float scaled = (float)base / ratio;
    int extent = (int)roundf(scaled);
    if (extent < 1) {
        extent = 1;
    } else if (extent > 5) {
        extent = 5;
    }
    return extent;
}

static float player_max_matter(const Player *p) {
    if (!p) {
        return MATTER_MAX_DEFAULT;
    }
    return (p->matterMax > 0.0f) ? p->matterMax : MATTER_MAX_DEFAULT;
}

static int player_points(const Player *p) {
    if (!p) {
        return 0;
    }
    return p->kills + p->debrisKills;
}

static int player_bullet_damage(int attacker_index) {
    if (attacker_index < 0 || attacker_index >= activePlayers) {
        return VOXEL_DAMAGE;
    }
    float scale = fmaxf(players[attacker_index].kd_ratio, 1.0f);
    if (scale > BULLET_DAMAGE_SCALE_MAX) {
        scale = BULLET_DAMAGE_SCALE_MAX;
    }
    int damage = (int)roundf((float)VOXEL_DAMAGE * scale);
    return (damage < 1) ? 1 : damage;
}

static void update_points_animation(float dt) {
    if (dt <= 0.0f) {
        return;
    }
    for (int i = 0; i < activePlayers; ++i) {
        int points = player_points(&players[i]);
        if (points != players[i].last_points) {
            players[i].last_points = points;
            players[i].points_update_timer = POINTS_UPDATE_DURATION;
            players[i].points_jiggle_phase = (float)GetRandomValue(0, 628) * 0.01f;
        }
        if (players[i].points_update_timer > 0.0f) {
            players[i].points_update_timer -= dt;
            if (players[i].points_update_timer < 0.0f) {
                players[i].points_update_timer = 0.0f;
            }
        }
    }
}

static Vector3 player_forward(const Player *p) {
    float yawRad = DEG2RAD * p->yaw;
    float pitchRad = DEG2RAD * p->pitch;
    Vector3 dir = { sinf(-yawRad) * cosf(pitchRad), sinf(pitchRad), -cosf(yawRad) * cosf(pitchRad) };
    return v_norm(dir);
}

static void dir_to_yaw_pitch(Vector3 dir, float *out_yaw, float *out_pitch) {
    dir = v_norm(dir);
    if (out_yaw) {
        *out_yaw = atan2f(dir.x, dir.z) * RAD2DEG + 180.0f;
    }
    if (out_pitch) {
        *out_pitch = asinf(clampf(dir.y, -1.0f, 1.0f)) * RAD2DEG;
    }
}

static bool is_view_occluded_by_voxels(Vector3 eye_pos, Vector3 target_pos);

static bool find_aim_assist_target(int idx, Vector3 *out_dir, float *out_angle) {
    Player *p = &players[idx];
    Vector3 forward = player_forward(p);
    float max_dist = AIM_ASSIST_MAX_DISTANCE;
    float max_angle_rad = DEG2RAD * AIM_ASSIST_MAX_ANGLE_DEG;
    float cos_max = cosf(max_angle_rad);

    float best_score = 1e9f;
    Vector3 best_dir = { 0 };
    float best_angle = 0.0f;
    bool found = false;

    for (int j = 0; j < activePlayers; ++j) {
        if (j == idx) {
            continue;
        }
        Player *target = &players[j];
        if (target->respawn_timer > 0.0f) {
            continue;
        }
        if (gameMode == GAME_MODE_FIREFIGHT && is_player_bot(j) == is_player_bot(idx)) {
            continue;
        }
        float aim_height = 0.35f - (PLAYER_SIZE * 0.5f);
        Vector3 target_pos = v_add(target->pos, (Vector3){ 0.0f, aim_height, 0.0f });
        Vector3 to_target = world_delta(target_pos, p->pos);
        float dist = v_length(to_target);
        if (dist <= 0.001f || dist > max_dist) {
            continue;
        }
        Vector3 dir = v_mul(to_target, 1.0f / dist);
        float dot = v_dot(forward, dir);
        if (dot < cos_max) {
            continue;
        }
        if (is_view_occluded_by_voxels(p->pos, target->pos)) {
            continue;
        }
        float angle = acosf(clampf(dot, -1.0f, 1.0f));
        float score = angle * 1.8f + dist * 0.05f;
        if (score < best_score) {
            best_score = score;
            best_dir = dir;
            best_angle = angle;
            found = true;
        }
    }

    if (out_dir) {
        *out_dir = best_dir;
    }
    if (out_angle) {
        *out_angle = best_angle;
    }
    return found;
}

static void apply_aim_assist(int idx, float dt, float input_strength) {
    if (!aimAssistEnabled) {
        return;
    }
    if (playerInput[idx] != INPUT_TYPE_KEYBOARD &&
        playerInput[idx] != INPUT_TYPE_GAMEPAD) {
        return;
    }
    Player *p = &players[idx];
    if (p->respawn_timer > 0.0f) {
        return;
    }

    Vector3 target_dir = { 0 };
    float target_angle = 0.0f;
    if (!find_aim_assist_target(idx, &target_dir, &target_angle)) {
        aimAssistDebugHasTarget[idx] = false;
        return;
    }

    float target_yaw = 0.0f;
    float target_pitch = 0.0f;
    dir_to_yaw_pitch(target_dir, &target_yaw, &target_pitch);

    float angle_factor = 1.0f - clampf(target_angle / (DEG2RAD * AIM_ASSIST_MAX_ANGLE_DEG), 0.0f, 1.0f);
    float input_factor = (input_strength > AIM_ASSIST_MIN_INPUT) ? (0.6f + 0.4f * input_strength) : 0.35f;
    // Firefight keeps fresh-match assistance regardless of kills or deaths.
    float assist_kd = gameMode == GAME_MODE_FIREFIGHT ? 1.0f : p->kd_ratio;
    float kd_norm = clampf((assist_kd - 0.5f) / 3.0f, 0.0f, 1.0f);
    float kd_mult = mixf(AIM_ASSIST_RATE_MAX_MULT, AIM_ASSIST_RATE_MIN_MULT, kd_norm);
    float max_step = AIM_ASSIST_TURN_RATE * kd_mult * dt * angle_factor * input_factor * ct_assist(idx);
    if (max_step <= 0.0f) {
        return;
    }

    float yaw_delta = angle_diff_deg(p->yaw, target_yaw);
    float pitch_delta = target_pitch - p->pitch;
    p->yaw += clampf(yaw_delta, -max_step, max_step);
    p->pitch += clampf(pitch_delta, -max_step, max_step);
    p->pitch = clampf(p->pitch, -89.0f, 89.0f);

    aimAssistDebugTarget[idx] = v_add(p->pos, v_mul(target_dir, AIM_ASSIST_MAX_DISTANCE * 0.4f));
    aimAssistDebugHasTarget[idx] = true;
}

static Vector3 player_hand_position(const Player *p) {
    Vector3 dir = player_forward(p);
    return v_add(p->pos, v_add(v_mul(dir, 1.0f), (Vector3){ 0.0f, 0.35f, 0.0f }));
}

static Vector3 player_tether_hold_position(const Player *p) {
    if(goCombatEnabled&&p==&players[MAX_PLAYERS])return go_tether_anchor();
    if(p->enemyType==ENEMY_TYPE_LOBBER || p->enemyType==ENEMY_TYPE_FOUNDRY)return v_add(p->pos,(Vector3){0,3.5f,0});
    Vector3 forward = player_forward(p);
    Vector3 world_up = { 0.0f, 1.0f, 0.0f };
    Vector3 right = v_cross(forward, world_up);
    float right_len = v_length(right);
    if (right_len < 1e-4f) {
        right = (Vector3){ 1.0f, 0.0f, 0.0f };
    } else {
        right = v_mul(right, 1.0f / right_len);
    }
    float forward_distance = (p->goldTetherHolding || p->netGoldTetherVisualActive)
        ? GOLD_TETHER_HOLD_FORWARD : TETHER_HOLD_FORWARD;
    Vector3 pos = v_add(p->pos, v_mul(forward, forward_distance));
    pos = v_add(pos, v_mul(right, TETHER_HOLD_RIGHT));
    pos.y += TETHER_HOLD_UP;
    return pos;
}

static int find_closest_dynamic_voxel(Vector3 pos, float radius) {
    float best = radius * radius;
    int best_idx = -1;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (!v->simulate || !v->vgs_active || v->type != 0 || v->isBullet || voxel_is_fluid(v)) {
            continue;
        }
        Vector3 delta = world_delta(v->pos, pos);
        float d2 = v_dot(delta, delta);
        if (d2 <= best) {
            best = d2;
            best_idx = i;
        }
    }
    return best_idx;
}

static bool find_world_build_plane_hit(const Ray *ray,
                                       int min_g, int max_g, int max_y,
                                       int *out_anchorX, int *out_anchorY, int *out_anchorZ,
                                       int *out_nx, int *out_ny, int *out_nz)
{
    if (!ray || !out_anchorX || !out_anchorY || !out_anchorZ ||
        !out_nx || !out_ny || !out_nz) {
        return false;
    }
    float best_t = FLT_MAX;
    Vector3 best_pos = { 0 };
    int best_plane = -1;
    float wall_height = FLOOR_SIZE * 2.0f;

    if (fabsf(ray->direction.y) > 1e-6f) {
        float t = (0.0f - ray->position.y) / ray->direction.y;
        if (t > 0.0f && t < best_t) {
            Vector3 pos = v_add(ray->position, v_mul(ray->direction, t));
            if (pos.x >= -FLOOR_SIZE && pos.x <= FLOOR_SIZE &&
                pos.z >= -FLOOR_SIZE && pos.z <= FLOOR_SIZE) {
                best_t = t;
                best_pos = pos;
                best_plane = 0;
            }
        }
    }
    if (fabsf(ray->direction.x) > 1e-6f) {
        float t = (FLOOR_SIZE - ray->position.x) / ray->direction.x;
        if (t > 0.0f && t < best_t) {
            Vector3 pos = v_add(ray->position, v_mul(ray->direction, t));
            if (pos.z >= -FLOOR_SIZE && pos.z <= FLOOR_SIZE &&
                pos.y >= 0.0f && pos.y <= wall_height) {
                best_t = t;
                best_pos = pos;
                best_plane = 1;
            }
        }
        t = (-FLOOR_SIZE - ray->position.x) / ray->direction.x;
        if (t > 0.0f && t < best_t) {
            Vector3 pos = v_add(ray->position, v_mul(ray->direction, t));
            if (pos.z >= -FLOOR_SIZE && pos.z <= FLOOR_SIZE &&
                pos.y >= 0.0f && pos.y <= wall_height) {
                best_t = t;
                best_pos = pos;
                best_plane = 2;
            }
        }
    }
    if (fabsf(ray->direction.z) > 1e-6f) {
        float t = (FLOOR_SIZE - ray->position.z) / ray->direction.z;
        if (t > 0.0f && t < best_t) {
            Vector3 pos = v_add(ray->position, v_mul(ray->direction, t));
            if (pos.x >= -FLOOR_SIZE && pos.x <= FLOOR_SIZE &&
                pos.y >= 0.0f && pos.y <= wall_height) {
                best_t = t;
                best_pos = pos;
                best_plane = 3;
            }
        }
        t = (-FLOOR_SIZE - ray->position.z) / ray->direction.z;
        if (t > 0.0f && t < best_t) {
            Vector3 pos = v_add(ray->position, v_mul(ray->direction, t));
            if (pos.x >= -FLOOR_SIZE && pos.x <= FLOOR_SIZE &&
                pos.y >= 0.0f && pos.y <= wall_height) {
                best_t = t;
                best_pos = pos;
                best_plane = 4;
            }
        }
    }

    if (best_plane < 0) {
        return false;
    }

    int gx = (int)floorf(best_pos.x / VOXEL_SIZE);
    int gy = (int)floorf(best_pos.y / VOXEL_SIZE);
    int gz = (int)floorf(best_pos.z / VOXEL_SIZE);
    if (gx < min_g) gx = min_g;
    if (gx > max_g) gx = max_g;
    if (gz < min_g) gz = min_g;
    if (gz > max_g) gz = max_g;
    if (gy < 0) gy = 0;
    if (gy > max_y) gy = max_y;

    if (best_plane == 0) {
        *out_anchorX = gx;
        *out_anchorY = -1;
        *out_anchorZ = gz;
        *out_nx = 0;
        *out_ny = 1;
        *out_nz = 0;
        return true;
    }
    if (best_plane == 1) {
        *out_anchorX = max_g + 1;
        *out_nx = -1;
    } else if (best_plane == 2) {
        *out_anchorX = min_g - 1;
        *out_nx = 1;
    } else {
        *out_anchorX = gx;
        *out_nx = 0;
    }

    if (best_plane == 3) {
        *out_anchorZ = max_g + 1;
        *out_nz = -1;
    } else if (best_plane == 4) {
        *out_anchorZ = min_g - 1;
        *out_nz = 1;
    } else {
        *out_anchorZ = gz;
        *out_nz = 0;
    }

    *out_anchorY = gy;
    *out_ny = 0;
    return true;
}

static float melee_anim_progress(const Player *p, float now) {
    if (!p->meleeSwingActive) {
        return -1.0f;
    }
    int slot=-1;for(int n=0;n<MAX_COMBATANTS;n++)if(p==&players[n]){slot=n;break;}
    if(slot>=0 && slot<MAX_COMBATANTS && p->swordSwing && swordWaves[slot].active)return clampf(swordWaves[slot].age/SWORD_ANIM_SECONDS,0,1);
    float duration=slot>=0 && slot<MAX_COMBATANTS && p->swordSwing?SWORD_ANIM_SECONDS:MELEE_ANIM_DURATION_SECONDS;
    float t = (now - p->meleeSwingStartTime) / duration;
    return saturatef(t);
}

static float melee_reach_fraction(float progress) {
    progress = saturatef(progress);
    if (progress <= MELEE_ACTIVE_START_NORM) {
        float windup_t = progress / fmaxf(MELEE_ACTIVE_START_NORM, 1e-4f);
        return MELEE_BASE_REACH_FRAC * smoothstepf(windup_t);
    }
    if (progress <= MELEE_REACH_PEAK_NORM) {
        float extend_t = (progress - MELEE_ACTIVE_START_NORM) /
                         fmaxf(MELEE_REACH_PEAK_NORM - MELEE_ACTIVE_START_NORM, 1e-4f);
        float eased = smoothstepf(extend_t);
        return mixf(MELEE_BASE_REACH_FRAC, 1.0f, eased);
    }
    float retract_t = (progress - MELEE_REACH_PEAK_NORM) /
                      fmaxf(1.0f - MELEE_REACH_PEAK_NORM, 1e-4f);
    float eased = smoothstepf(retract_t);
    return mixf(1.0f, MELEE_BASE_REACH_FRAC * 0.35f, eased);
}

static bool melee_is_active_window(float progress) {
    return progress >= MELEE_ACTIVE_START_NORM && progress <= MELEE_ACTIVE_END_NORM;
}

static void melee_swing_basis(const Player *p, Vector3 *out_forward, Vector3 *out_right, Vector3 *out_up) {
    Vector3 forward = player_forward(p);
    Vector3 world_up = { 0.0f, 1.0f, 0.0f };
    Vector3 right = v_norm(v_cross(forward, world_up));
    Vector3 up = v_norm(v_cross(right, forward));
    *out_forward = forward;
    *out_right = right;
    *out_up = up;
}

static Vector3 melee_swing_origin(const Player *p, float reach_frac) {
    Vector3 forward, right, up;
    melee_swing_basis(p, &forward, &right, &up);
    Vector3 origin = player_hand_position(p);
    origin = v_add(origin, v_mul(right, 0.35f));
    origin = v_add(origin, v_mul(up, -0.15f));
    origin = v_add(origin, v_mul(forward, 0.08f * reach_frac));
    return origin;
}

static Vector3 melee_swing_direction(const Player *p, float reach_frac) {
    Vector3 forward, right, up;
    melee_swing_basis(p, &forward, &right, &up);
    Vector3 dir = forward;
    dir = v_add(dir, v_mul(right, -0.35f * reach_frac));
    dir = v_add(dir, v_mul(up, -0.25f * reach_frac));
    return v_norm(dir);
}

static bool melee_hit_players(int attacker_idx, Vector3 start, Vector3 end, Vector3 dir) {
    (void)dir;
    hologram_melee(attacker_idx,start,end);
    ducks_segment(start,end,.25f,-1);
    Vector3 attacker_pos = players[attacker_idx].pos;
    Vector3 forward = player_forward(&players[attacker_idx]);
    Vector3 body_end = v_add(attacker_pos, v_mul(forward, MELEE_RANGE));
    for (int j = 0; j < activePlayers; ++j) {
        if (j == attacker_idx || players[j].respawn_timer > 0.0f) {
            continue;
        }
        if (gameMode == GAME_MODE_FIREFIGHT && attacker_idx >= 0 && attacker_idx < activePlayers) {
            if (is_player_bot(j) == is_player_bot(attacker_idx)) {
                continue;
            }
        }
        BoundingBox hitbox=combatant_bounds_at(j,world_image(players[j].pos,attacker_pos),PLAYER_SIZE*.5f);
        Vector3 box_min=hitbox.min,box_max=hitbox.max;
        float hit_radius = PLAYER_RADIUS * 1.05f;
        float dist_sq = point_segment_distance_sq(world_image(players[j].pos,attacker_pos), start, end);
        float body_dist_sq = point_segment_distance_sq(world_image(players[j].pos,attacker_pos), attacker_pos, body_end);
        if ((player_uses_rat(j) || (dist_sq > hit_radius * hit_radius &&
            body_dist_sq > hit_radius * hit_radius)) &&
            !segment_intersects_aabb(start, end, box_min, box_max) &&
            !segment_intersects_aabb(attacker_pos, body_end, box_min, box_max)) {
            continue;
        }
        /* Cover intercepts the swing. The voxel pass can still strike the blocker. */
        Vector3 toVictim=world_delta(players[j].pos,attacker_pos);float victimDistance=v_length(toVictim);
        int blocker=first_voxel_hit((Ray){attacker_pos,v_norm(toVictim)},fmaxf(0,victimDistance-.3f),-1);
        if(blocker>=0) continue;
        Vector3 knock_dir = world_delta(players[j].pos, attacker_pos);
        knock_dir.y = 0.0f;
        float knock_len = v_length(knock_dir);
        if (knock_len > 1e-3f) {
            knock_dir = v_mul(knock_dir, 1.0f / knock_len);
        } else {
            knock_dir = (Vector3){ forward.x, 0.0f, forward.z };
            knock_len = v_length(knock_dir);
            if (knock_len > 1e-3f) {
                knock_dir = v_mul(knock_dir, 1.0f / knock_len);
            } else {
                knock_dir = (Vector3){ 0.0f, 0.0f, -1.0f };
            }
        }
        float brace=enemy_knockback_scale(j);
        players[j].vel = v_add(players[j].vel, v_mul(knock_dir, MELEE_KNOCKBACK_SPEED*brace));
        players[j].vel.y += MELEE_UPWARD_BOOST*brace;
        players[j].meleeKnockbackActive = true;
        apply_matter_damage(j, attacker_idx, MATTER_MELEE_DAMAGE);
        if (players[j].isExposed) {
            kill_player(j, attacker_idx, true, false);
        }
        play_sfx(SFX_MELEE);
        return true;
    }
    return false;
}

static bool melee_clear_overlapping_voxels(Player *p)
{
    if (!p) {
        return false;
    }
    float half = PLAYER_SIZE * 0.5f;
    if (p->enemyType == ENEMY_TYPE_GOLIATH) {
        half = PLAYER_SIZE * 0.75f;
    } else if (p->enemyType == ENEMY_TYPE_SWARMER) {
        half = PLAYER_SIZE * 0.25f;
    }
    if(!player_uses_rat((int)(p-players))) half += VOXEL_SIZE * .25f;
    BoundingBox bounds=combatant_bounds_at((int)(p-players),p->pos,half);
    const float eps = 1e-4f;
    int minx = (int)floorf((bounds.min.x) / VOXEL_SIZE);
    int maxx = (int)floorf((bounds.max.x - eps) / VOXEL_SIZE);
    int miny = (int)floorf((bounds.min.y) / VOXEL_SIZE);
    int maxy = (int)floorf((bounds.max.y - eps) / VOXEL_SIZE);
    int minz = (int)floorf((bounds.min.z) / VOXEL_SIZE);
    int maxz = (int)floorf((bounds.max.z - eps) / VOXEL_SIZE);
    bool removed_dynamic = remove_dynamic_voxels_in_region(minx, maxx, miny, maxy, minz, maxz);
    int removed_static = 0;
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                if (table_get_static_only(x, y, z) >= 0) {
                    foundry_trap_hit(table_get_static_only(x,y,z),(int)(p-players),false);
                    removed_static++;
                }
            }
        }
    }
    remove_static_voxels_in_region_recycle(minx, maxx, miny, maxy, minz, maxz);
    if (!removed_dynamic && removed_static <= 0) {
        return false;
    }
    int activator = (p >= players && p < players + activePlayers) ? (int)(p - players) : -1;
    activate_static_voxels_near_region(minx, maxx, miny, maxy, minz, maxz, activator);
    rebuild_all_voxel_surfaces();
    add_player_matter(p, ff_harvest_amount((int)(p-players)));
    if(firefightPractice && p==players && practiceStep==0) practiceStep=1;
    play_sfx_at(SFX_MELEE,p->pos,(int)(p-players),1,p->enemyType==ENEMY_TYPE_GOLIATH?.65f:1);
    return true;
}

static bool melee_hit_voxels(Player *p, Vector3 start, Vector3 dir, float reach) {
    Ray ray = { start, dir };
    int player_idx = (p >= players && p < players + activePlayers) ? (int)(p - players) : -1;
    VoxelHit melee_hit;
    int hit_id = -1;
    bool harvesting = p->enemyType == ENEMY_TYPE_GOLIATH && player_idx >= 0 &&
        goliathStates[player_idx].count < GOLIATH_MAX_ATTACHED &&
        p->matter < GOLIATH_ARMOR_REGEN_COST;
    if (harvesting) {
        float target_dist_sq = FLT_MAX;
        int target = find_goliath_harvest_voxel(p, &target_dist_sq);
        if (target >= 0) {
            Vector3 to_target = world_delta(voxels[target].pos, p->pos);
            float dist = v_length(to_target);
            if (dist > 1e-4f) {
                ray = (Ray){ p->pos, v_mul(to_target, 1.0f / dist) };
                if (first_voxel_hit_detailed_ex(ray, MELEE_RANGE, -1, true,
                                                player_idx, &melee_hit))
                    hit_id = melee_hit.id;
            }
        }
        if (hit_id < 0) {
            if (first_voxel_hit_detailed_ex((Ray){ start, dir }, MELEE_RANGE, -1, true,
                                            player_idx, &melee_hit)) {
                hit_id = melee_hit.id;
            } else {
                Vector3 forward = player_forward(p);
                if (first_voxel_hit_detailed_ex((Ray){ p->pos, forward }, MELEE_RANGE, -1, true,
                                                player_idx, &melee_hit)) {
                    hit_id = melee_hit.id;
                }
            }
        }
    } else if (first_voxel_hit_detailed_ex(ray, reach, -1, false,
               (p->enemyType == ENEMY_TYPE_GOLIATH) ? player_idx : -1,
               &melee_hit)) {
        hit_id = melee_hit.id;
    }
    if (hit_id < 0 || hit_id >= voxel_count) {
        return false;
    }
    if(go_shield_hit(hit_id,40))return true;
    if(clarity_shield_melee(hit_id,player_idx))return true;
    foundry_trap_hit(hit_id,player_idx,false);
    Voxel *hit = &voxels[hit_id];
    if (hit->simulate && hit->sleeping) {
        wake_sleeping_cluster_in_place(hit_id);
        hit = &voxels[hit_id];
    }
    int brushExtent = (voxelBrushSpan < 1) ? 1 : voxelBrushSpan;
    int halfBrush = brushExtent / 2;
    int minx = hit->gx - halfBrush;
    int maxx = minx + brushExtent - 1;
    int miny = hit->gy - halfBrush;
    int maxy = miny + brushExtent - 1;
    int minz = hit->gz - halfBrush;
    int maxz = minz + brushExtent - 1;
    remove_dynamic_voxels_in_region(minx, maxx, miny, maxy, minz, maxz);
    remove_static_voxels_in_region_recycle(minx, maxx, miny, maxy, minz, maxz);
    int activator = (p >= players && p < players + activePlayers) ? (int)(p - players) : -1;
    activate_static_voxels_near_region(minx, maxx, miny, maxy, minz, maxz, activator);
    rebuild_all_voxel_surfaces();
    add_player_matter(p, ff_harvest_amount((int)(p-players)));
    if(firefightPractice && p==players && practiceStep==0) practiceStep=1;
    play_sfx_at(SFX_MELEE,p->pos,(int)(p-players),1,p->enemyType==ENEMY_TYPE_GOLIATH?.65f:1);
    return true;
}

static void draw_melee_arm_world(int playerIdx) {
    Player *p = &players[playerIdx];
    if (p->respawn_timer > 0.0f || !p->meleeSwingActive) {
        return;
    }
    float now = (float)GetTime();
    float raw_progress = (now - p->meleeSwingStartTime) / MELEE_ANIM_DURATION_SECONDS;
    if (raw_progress < 0.0f || raw_progress > 1.0f) {
        return;
    }
    float progress = saturatef(raw_progress);
    float reach_frac = melee_reach_fraction(progress);
    float reach = MELEE_RANGE * reach_frac;
    if (reach <= 0.05f) {
        return;
    }

    Vector3 start = melee_swing_origin(p, reach_frac);
    Vector3 dir = melee_swing_direction(p, reach_frac);
    Vector3 end = v_add(start, v_mul(dir, reach));

    Color base = player_palette_color(playerIdx);
    float alpha_scale = melee_is_active_window(progress) ? 1.0f : 0.85f;
    unsigned char alpha = (unsigned char)clampf(235.0f * alpha_scale, 0.0f, 255.0f);
    Color arm_color = scale_color(base, 0.8f, alpha);

    float radius = PLAYER_RADIUS * (0.22f + 0.12f * reach_frac);
    DrawCylinderEx(start, end, radius, radius * 0.92f, 8, arm_color);
    DrawSphere(end, radius * 1.15f, Fade(arm_color, 0.9f));
}

static int meleeLungeTarget[MAX_PLAYERS];
static float meleeLungeProgress[MAX_PLAYERS];
static bool player_aabb_hits_world_ex(Vector3 pos,float half,int player_idx);

static bool melee_lunge_enemy(int slot,int target){
    if(slot==target || players[target].respawn_timer>0)return false;
    return gameMode!=GAME_MODE_FIREFIGHT ||
        (combatantLife[target]==LIFE_ALIVE && combatantTeam[target]!=combatantTeam[slot]);
}

static int melee_lunge_target(int slot){
    Player *p=&players[slot];
    if(!p->onGround || p->meleeKnockbackActive)return -1;
    Vector3 forward=player_forward(p);
    float bestDot=cosf(20*DEG2RAD),bestDistance=FLT_MAX;
    int target=-1;
    for(int j=0;j<activePlayers;j++){
        if(!melee_lunge_enemy(slot,j))continue;
        Vector3 offset=world_delta(players[j].pos,p->pos);
        float distance=v_length(offset);
        if(distance<.001f || distance>MELEE_RANGE+.6f)continue;
        Vector3 direction=v_mul(offset,1.f/distance);
        float dot=v_dot(forward,direction);
        if(dot<bestDot || (dot==bestDot && distance>=bestDistance))continue;
        if(first_voxel_hit((Ray){p->pos,direction},distance,-1)>=0)continue;
        bestDot=dot;bestDistance=distance;target=j;
    }
    return target;
}

static void update_melee_lunge(int slot,float elapsed){
    int target=meleeLungeTarget[slot];
    if(target<0 || target>=activePlayers)return;
    Player *p=&players[slot];
    if(!p->onGround || p->meleeKnockbackActive || !melee_lunge_enemy(slot,target)){
        meleeLungeTarget[slot]=-1;return;
    }
    float progress=clampf(elapsed/.10f,0,1);
    float remaining=.6f*(progress-meleeLungeProgress[slot]);
    meleeLungeProgress[slot]=progress;
    Vector3 delta=world_delta(players[target].pos,p->pos);
    delta.y=0;
    Vector3 direction=v_norm(delta);
    // Small body steps also check support between the start and destination.
    while(remaining>.00001f){
        float step=fminf(.05f,remaining);
        Vector3 next=v_add(p->pos,v_mul(direction,step)),foot=next;
        foot.y-=.01f;
        if((!worldPeriodic && (fabsf(next.x)>FLOOR_SIZE-CHARACTER_HALF_WIDTH || fabsf(next.z)>FLOOR_SIZE-CHARACTER_HALF_WIDTH)) ||
           player_aabb_hits_world_ex(next,.25f,slot) ||
           (next.y>BASE_EYE_HEIGHT+.001f && !player_aabb_hits_world_ex(foot,.25f,slot)))break;
        BoundingBox body=combatant_bounds_at(slot,next,.25f);
        bool blocked=false;
        for(int j=0;j<activePlayers;j++){
            if(j==slot || players[j].respawn_timer>0)continue;
            BoundingBox other=combatant_bounds_at(j,world_image(players[j].pos,next),PLAYER_SIZE*.5f);
            if(CheckCollisionBoxes(body,other)){blocked=true;break;}
        }
        if(blocked)break;
        p->pos=world_wrap(next);
        remaining-=step;
    }
    if(remaining>.00001f || progress>=1)meleeLungeTarget[slot]=-1;
}

static void perform_melee(int idx) {
    aim_cancel(idx);
    Player *p = &players[idx];
    if (p->respawn_timer > 0.0f || p->meleeSwingActive) {
        return;
    }
    float now = (float)GetTime();
    float min_cooldown = fmaxf(MELEE_COOLDOWN_SECONDS, MELEE_ANIM_DURATION_SECONDS);
    if (now - p->last_melee_time < min_cooldown) {
        return;
    }
    if(player_uses_rat(idx)){
        meleeLungeTarget[idx]=melee_lunge_target(idx);
        meleeLungeProgress[idx]=0;
    }
    p->swordSwing=false;
    p->last_melee_time = now;
    p->meleeSwingActive = true;
    p->meleeSwingHitApplied = false;
    p->meleeSwingStartTime = now;
}

static bool perform_sword(int idx){
    if(idx<0 || idx>=MAX_COMBATANTS || eq_gun(idx)!=EQ_BLADE)return false;
    Player *p=&players[idx];float now=(float)GetTime();
    if(p->respawn_timer>0 || p->meleeSwingActive || now-p->last_melee_time<eqSwordCycle)return false;
    if(!eq_sword(idx))return false;
    aim_cancel(idx);p->swordSwing=true;p->last_melee_time=now;p->meleeSwingActive=true;
    p->meleeSwingHitApplied=false;p->meleeSwingStartTime=now;return true;
}

static void update_melee_swings(void) {
    float now = (float)GetTime();
    for (int i = 0; i < activePlayers; ++i) {
        Player *p = &players[i];
        if (!p->meleeSwingActive) {
            continue;
        }
        if (p->respawn_timer > 0.0f) {
            p->meleeSwingActive = false;
            p->meleeSwingHitApplied = false;
            continue;
        }
        float raw_progress = i<MAX_PLAYERS && p->swordSwing ? swordWaves[i].age/SWORD_ANIM_SECONDS : (now - p->meleeSwingStartTime) / MELEE_ANIM_DURATION_SECONDS;
        if(!p->swordSwing && player_uses_rat(i) && netTransport.role!=NET_ROLE_CLIENT)update_melee_lunge(i,now-p->meleeSwingStartTime);
        if (raw_progress >= 1.0f) {
            p->meleeSwingActive = false;
            p->meleeSwingHitApplied = false;
            continue;
        }
        if(i<MAX_PLAYERS && p->swordSwing)continue;
        float progress = melee_anim_progress(p, now);
        if (progress < 0.0f || !melee_is_active_window(progress) || p->meleeSwingHitApplied) {
            continue;
        }
        float reach_frac = melee_reach_fraction(progress);
        float reach = MELEE_RANGE * reach_frac;
        if (reach <= 0.05f) {
            continue;
        }
        Vector3 dir = melee_swing_direction(p, reach_frac);
        Vector3 start = melee_swing_origin(p, reach_frac);
        Vector3 end = v_add(start, v_mul(dir, reach));
        if (melee_clear_overlapping_voxels(p)) {
            p->meleeSwingHitApplied = true;
            continue;
        }
        if (melee_hit_players(i, start, end, dir)) {
            p->meleeSwingHitApplied = true;
            continue;
        }
        if (melee_hit_voxels(p, start, dir, reach)) {
            p->meleeSwingHitApplied = true;
        }
    }
}

static void perform_build(int idx) {
    aim_cancel(idx);
    if(idx<MAX_PLAYERS && !is_player_bot(idx)){eq_build(idx);return;}
    Player *p = &players[idx];
    if (p->respawn_timer > 0.0f || p->isExposed) {
        return;
    }
    float now = (float)GetTime();
    if (now - p->last_build_time < BUILD_COOLDOWN_SECONDS) {
        return;
    }
    if (p->matter < (ff_build_cost(idx))) {
        return;
    }
    Vector3 dir = player_forward(p);
    Ray ray = { p->pos, dir };
    int hit_id = first_voxel_hit(ray, TETHER_RANGE, -1);
    int min_g = (int)ceilf((-FLOOR_SIZE / VOXEL_SIZE) - 0.5f);
    int max_g = (int)floorf((FLOOR_SIZE / VOXEL_SIZE) - 0.5f);
    int max_y = (int)floorf((FLOOR_SIZE * 2.0f) / VOXEL_SIZE - 1.0f);
    int anchorX = 0;
    int anchorY = 0;
    int anchorZ = 0;
    int nx = 0;
    int ny = 0;
    int nz = 0;
    if (hit_id >= 0 && hit_id < voxel_count) {
        Voxel *hit = &voxels[hit_id];
        anchorX = hit->gx;
        anchorY = hit->gy;
        anchorZ = hit->gz;
        Vector3 ray_dir = ray.direction;
        float ax = fabsf(ray_dir.x);
        float ay = fabsf(ray_dir.y);
        float az = fabsf(ray_dir.z);
        if (ax >= ay && ax >= az) {
            nx = (ray_dir.x >= 0.0f) ? -1 : 1;
        } else if (ay >= az) {
            ny = (ray_dir.y >= 0.0f) ? -1 : 1;
        } else {
            nz = (ray_dir.z >= 0.0f) ? -1 : 1;
        }
    } else {
        if (!find_world_build_plane_hit(&ray, min_g, max_g, max_y,
                                        &anchorX, &anchorY, &anchorZ,
                                        &nx, &ny, &nz)) {
            return;
        }
    }

    int brushExtent = (voxelBrushSpan < 1) ? 1 : voxelBrushSpan;
    int halfBrush = brushExtent / 2;
    int anchorBaseX = anchorX - halfBrush;
    int anchorBaseY = anchorY - halfBrush;
    int anchorBaseZ = anchorZ - halfBrush;
    int faceShift = halfBrush + 1;
    int targetX = anchorBaseX + (nx * faceShift);
    int targetY = anchorBaseY + (ny * faceShift);
    int targetZ = anchorBaseZ + (nz * faceShift);
    int minx = targetX;
    int maxx = targetX + brushExtent - 1;
    int miny = targetY;
    int maxy = targetY + brushExtent - 1;
    int minz = targetZ;
    int maxz = targetZ + brushExtent - 1;

    if (maxy < 0) {
        return;
    }
    if (miny < 0) {
        miny = 0;
    }
    if (!worldPeriodic && (maxx < min_g || minx > max_g || maxz < min_g || minz > max_g)) {
        return;
    }
    if (!worldPeriodic) {
        if (minx < min_g) minx = min_g;
        if (maxx > max_g) maxx = max_g;
        if (minz < min_g) minz = min_g;
        if (maxz > max_g) maxz = max_g;
    }
    if (maxy > max_y) maxy = max_y;

    int placed = 0;
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                if (occupied(x, y, z)) {
                    continue;
                }
                int idx_added = add_static_voxel_at_grid(x, y, z, player_palette_color(idx), 0);
                if (idx_added >= 0) {
                    tag_owned_static_voxel(idx_added, idx);
                    mark_surface(idx_added);
                    mark_surface_neighbors(voxels[idx_added].pos);
                    placed++;
                }
            }
        }
    }
    if (placed > 0) {
        p->matter = fmaxf(0.0f, p->matter - (ff_build_cost(idx)));
        p->last_build_time = now;
        play_sfx(SFX_SHIELD);
    }
}

static int activate_static_voxel_to_dynamic(int voxel_idx, int activator) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) return -1;
    if (voxel_is_fluid(&voxels[voxel_idx])) {
        activate_fluid_cluster(voxel_idx);
        return voxel_idx;
    }
    if (!voxels[voxel_idx].simulate &&
        voxels[voxel_idx].activationCooldownFrames > 0) return -1;
    Voxel v = voxels[voxel_idx]; // Copy data
    
    remove_voxel_index(voxel_idx);
    mark_surface_neighbors(v.pos);
    
    int new_idx = addVoxel(v.pos.x, v.pos.y, v.pos.z, false, true, v.color, v.type);
    if (new_idx >= 0) {
        voxels[new_idx].reinforced=v.reinforced;voxels[new_idx].persistentConstruction=v.persistentConstruction;
        voxels[new_idx].owner = activator;
        voxels[new_idx].activator = activator;
        voxels[new_idx].glueEligible = true;
        glue_neighbor_faces_for_voxel(new_idx);
    }
    return new_idx;
}

static int rip_single_static_voxel(int voxel_idx, int activator) {
    if (voxel_idx < 0 || voxel_idx >= voxel_count) return -1;
    if (voxel_is_fluid(&voxels[voxel_idx])) {
        activate_fluid_cluster(voxel_idx);
        return voxel_idx;
    }
    // Restored static spans deliberately reject activation for a short time.
    // Honor that protection before removing anything: removing a regenerated
    // span here and then failing the tether would make the whole span vanish.
    if (!voxels[voxel_idx].simulate &&
        voxels[voxel_idx].activationCooldownFrames > 0) return -1;
    Voxel v = voxels[voxel_idx]; // Copy data
    
    remove_voxel_index(voxel_idx);
    mark_surface_neighbors(v.pos);
    
    int new_idx = addVoxel(v.pos.x, v.pos.y, v.pos.z, false, true, v.color, v.type);
    if (new_idx >= 0) {
        voxels[new_idx].reinforced=v.reinforced;voxels[new_idx].persistentConstruction=v.persistentConstruction;
        voxels[new_idx].owner = activator;
        voxels[new_idx].activator = activator;
    }
    return new_idx;
}

// Separate a selected dynamic island from static anchors without splitting
// particles shared by its own voxels. All clones are allocated before rewiring.
static bool detach_gold_tether_static_boundary(const int *group, int count)
{
    if (!group || count <= 0) return false;
    int original_pool_count = particle_pool_count;
    Particle **replacement = (Particle **)calloc((size_t)original_pool_count, sizeof(*replacement));
    if (!replacement) return false;
    int static_stamp = ++particle_sync_stamp;
    if (static_stamp == 0) static_stamp = particle_sync_stamp = 1;
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].simulate) continue;
        for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
            Particle *p = voxels[i].particles[c];
            if (p) p->sync_stamp = static_stamp;
        }
    }

    bool ready = true;
    for (int i = 0; i < count && ready; ++i) {
        Voxel *v = &voxels[group[i]];
        for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
            Particle *p = v->particles[c];
            if (!p || p->sync_stamp != static_stamp) continue;
            ptrdiff_t pool_id = p - particles_pool;
            if (pool_id < 0 || pool_id >= original_pool_count) { ready = false; break; }
            if (replacement[pool_id]) continue;
            Particle *clone = particle_clone(p);
            if (!clone) { ready = false; break; }
            clone->inv_mass = clone->base_inv_mass = 1.0f;
            clone->vel = v->vel;
            clone->prev_pos = clone->predicted_pos = clone->pos;
            if (clone->sim_index < 0) sim_particles_add(clone);
            replacement[pool_id] = clone;
        }
    }
    if (!ready) {
        for (int i = 0; i < original_pool_count; ++i)
            if (replacement[i]) particle_release(replacement[i]);
        free(replacement);
        return false;
    }

    for (int i = 0; i < count; ++i) {
        Voxel *v = &voxels[group[i]];
        for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
            Particle *old = v->particles[c];
            if (!old || old->sync_stamp != static_stamp) continue;
            ptrdiff_t pool_id = old - particles_pool;
            Particle *clone = replacement[pool_id];
            if (!clone) continue;
            if (clone->glue_count > 0) particle_retain(clone);
            clone->glue_count++;
            if (old->glue_count > 0) old->glue_count--;
            v->particles[c] = clone;
            particle_release(old);
        }
        for (int face = 0; face < 6; ++face) {
            if (!v->glued_faces[face]) continue;
            int neighbor = v->glued_neighbors[face];
            if (neighbor < 0 || neighbor >= voxel_count || voxels[neighbor].simulate) continue;
            int opposite = opposite_face[face];
            voxels[neighbor].glued_faces[opposite] = false;
            voxels[neighbor].glued_neighbors[opposite] = -1;
            v->glued_faces[face] = false;
            v->glued_neighbors[face] = -1;
        }
        v->sleeping = false;
        v->sleepFrames = 0;
    }
    free(replacement);
    collisionTopologyDirty = true;
    dynamic_voxels_dirty = true;
    return true;
}

static bool resolve_tether_voxel(Player *player)
{
    if (!player || !player->tetherHolding || player->tetherVoxelIdentity == 0) {
        return false;
    }
    if (player->tetherVoxel >= 0 && player->tetherVoxel < voxel_count &&
        voxels[player->tetherVoxel].identity == player->tetherVoxelIdentity) {
        Voxel *v = &voxels[player->tetherVoxel];
        if (v->simulate && !v->vgs_active) {
            player->tetherHolding = false;
            player->goldTetherHolding = false;
            player->tetherVoxel = -1;
            player->tetherVoxelIdentity = 0;
            return false;
        }
        return true;
    }
    for (int i = 0; i < voxel_count; ++i) {
        if (voxels[i].identity == player->tetherVoxelIdentity) {
            Voxel *v = &voxels[i];
            if (v->simulate && !v->vgs_active) {
                break;
            }
            player->tetherVoxel = i;
            return true;
        }
    }
    player->tetherHolding = false;
    player->goldTetherHolding = false;
    player->tetherVoxel = -1;
    player->tetherVoxelIdentity = 0;
    return false;
}

static void acquire_tether_hit(int idx,int hit_id,Vector3 normal) {
    Player *p=&players[idx];
    if(p->respawn_timer>0 || p->tetherHolding || hit_id<0 || hit_id>=voxel_count)return;
    if(go_shielded(hit_id))return; // Intact golem shields still protect physical parts.
    Voxel *hit = &voxels[hit_id];
    if (hit->simulate && (!hit->vgs_active || hit->isBullet || hit->type != 0 || voxel_is_fluid(hit))) {
        return;
    }
    if (hit->simulate && hit->sleeping) {
        wake_sleeping_cluster_in_place(hit_id);
        hit = &voxels[hit_id];
    }

    int hit_face = 0;
    if (normal.x > 0.5f) hit_face = 0;
    else if (normal.x < -0.5f) hit_face = 1;
    else if (normal.y > 0.5f) hit_face = 2;
    else if (normal.y < -0.5f) hit_face = 3;
    else if (normal.z > 0.5f) hit_face = 4;
    else if (normal.z < -0.5f) hit_face = 5;

    int tether_idx = -1;
    if (!hit->simulate) {
        // Tether activates voxels just like mining or moving active voxels
        Vector3 hit_pos = hit->pos;
        int h_gx = hit->gx, h_gy = hit->gy, h_gz = hit->gz;
        if (!activate_static_voxel_for_tether(hit_id, idx, ACTIVATION_TETHER_BELIEF))
            return;
        int new_idx = table_get(h_gx, h_gy, h_gz);
        if (new_idx >= 0 && new_idx < voxel_count && voxels[new_idx].simulate &&
            voxels[new_idx].vgs_active && !voxels[new_idx].isBullet && voxels[new_idx].type == 0) {
            tether_idx = new_idx;
        } else {
            tether_idx = find_closest_dynamic_voxel(hit_pos, 2.5f);
        }
    } else {
        tether_idx = hit_id;
    }

    if (tether_idx < 0 || tether_idx >= voxel_count) {
        return;
    }
    if (voxels[tether_idx].simulate &&
        (!voxels[tether_idx].vgs_active || voxels[tether_idx].isBullet || voxels[tether_idx].type != 0 || voxel_is_fluid(&voxels[tether_idx]))) {
        return;
    }

    bool paidHuman=(idx<MAX_PLAYERS && !is_player_bot(idx)) || fp_carrier(idx);
    bool gold=p->goldTetherCharged && (!paidHuman || p->matter>=eqGoldGrabCost);
    int gold_count = 0;
    if (gold) {
        gold_count = build_glue_cluster_indices(tether_idx, glueClusterIndices);
        if (gold_count <= 0) return;
        for (int c = 0; c < gold_count; ++c) {
            int holder = tetherTag[glueClusterIndices[c]];
            if (holder > 0 && holder != idx + 1) return;
        }
        if (!detach_gold_tether_static_boundary(glueClusterIndices, gold_count)) return;
    }

    if (voxels[tether_idx].simulate) {
        detach_goliath_armor_voxel(tether_idx);
        voxels[tether_idx].owner = idx;
        voxels[tether_idx].activator = idx;
        voxels[tether_idx].wasTethered = true;
    }

    p->tetherHolding = true;
    p->goldTetherHolding = gold;
    if(gold && paidHuman){p->matter=fmaxf(0,p->matter-eqGoldGrabCost);p->isExposed=p->matter<=0;}
    p->tetherVoxel = tether_idx;
    p->tetherVoxelIdentity = voxels[tether_idx].identity;
    p->tetherFace = hit_face;
    if (p->goldTetherHolding) {
        for (int c = 0; c < gold_count; ++c) tetherTag[glueClusterIndices[c]] = idx + 1;
        tetherTargetByPlayer[idx] = player_tether_hold_position(p);
        measure_tether_cluster(idx, glueClusterIndices, gold_count);
        tetherScaleByPlayer[idx] = 1.0f;
    }
    play_sfx_at(SFX_TETHER,p->pos,idx,1,1);
}

#include "tether_drain.inc"
static bool eq_hostile(int i,int j);
static int eq_actor_ray_filtered(int owner,Ray ray,float *distance,bool hostileOnly);
static int grapple_voxel_actor(int id, bool includeArmor){
    if(goCombatEnabled && go_shield_part(id)>=0)return MAX_PLAYERS;
    if(includeArmor)return get_goliath_owner_of_voxel(id);
    if(clarity_shield_voxel(id))return -1;
    return enemy_equipment_owner(id);
}
static bool grapple_living(int i){
    return i>=0 && i<activePlayers && players[i].respawn_timer<=0 &&
        (gameMode!=GAME_MODE_FIREFIGHT || combatantLife[i]==LIFE_ALIVE);
}
static bool grapple_heavy(int i){
    return go_combat_actor(i)||players[i].enemyType==ENEMY_TYPE_GOLIATH||players[i].enemyType==ENEMY_TYPE_FOUNDRY;
}

static void start_tether(int idx) {
    aim_cancel(idx);
    Player *p=&players[idx];VoxelHit hit;
    if(p->respawn_timer>0 || p->tetherHolding || p->drainTarget)return;
    ducks_ray((Ray){p->pos,player_forward(p)},p->goldTetherCharged?GOLD_TETHER_RANGE:TETHER_RANGE,.03f,-1,false);
    Ray ray={p->pos,player_forward(p)};
    float reach=(p->goldTetherCharged && ((is_player_bot(idx)&&!fp_carrier(idx)) || p->matter>=eqGoldGrabCost))?GOLD_TETHER_RANGE:TETHER_RANGE;
    bool wall=first_voxel_hit_detailed(ray,reach,-1,false,&hit);
    if(idx<MAX_PLAYERS && !is_player_bot(idx)){
        float distance=wall?fminf(hit.t,TETHER_RANGE):TETHER_RANGE;
        int target=eq_actor_ray_filtered(idx,ray,&distance,true);
        // Let the physical grab detach exposed Goliath armor and Shieldbearer plates.
        if(target<0 && wall && hit.t<=TETHER_RANGE)target=grapple_voxel_actor(hit.id, false);
        if(grapple_living(target) && eq_hostile(idx,target)){
            p->actorGrappleTarget=target+1;
            play_sfx_at(SFX_TETHER,p->pos,idx,1,1);return;
        }
    }
    if(wall)acquire_tether_hit(idx,hit.id,hit.normal);
}

static void measure_tether_cluster(int player_idx, const int *cluster, int cluster_count)
{
    tetherScaleByPlayer[player_idx] = 1.0f;
    tetherComByPlayer[player_idx] = tetherTargetByPlayer[player_idx];
    if (!cluster || cluster_count <= 0) {
        return;
    }
    int stamp = ++particle_sync_stamp;
    if (stamp == 0) {
        stamp = 1;
        particle_sync_stamp = 1;
    }
    Vector3 com = { 0.0f, 0.0f, 0.0f };
    float mass = 0.0f;
    for (int c = 0; c < cluster_count; ++c) {
        int idx = cluster[c];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        Voxel *voxel = &voxels[idx];
        for (int k = 0; k < VOXEL_CORNER_COUNT; ++k) {
            Particle *p = voxel->particles[k];
            if (!p || p->inv_mass <= 0.0f) {
                continue;
            }
            if (p->sync_stamp == stamp) {
                continue;
            }
            p->sync_stamp = stamp;
            float m = 1.0f / p->inv_mass;
            mass += m;
            com = v_add(com, v_mul(p->pos, m));
        }
    }
    if (mass <= 1e-6f) {
        for (int c = 0; c < cluster_count; ++c) {
            int idx = cluster[c];
            if (idx < 0 || idx >= voxel_count) {
                continue;
            }
            Voxel *voxel = &voxels[idx];
            mass += 8.0f;
            com = v_add(com, v_mul(voxel->pos, 8.0f));
        }
    }
    if (mass <= 1e-6f) {
        return;
    }
    tetherComByPlayer[player_idx] = v_mul(com, 1.0f / mass);
    float scale = TETHER_REFERENCE_MASS / mass;
    if (scale > 1.0f) {
        scale = 1.0f;
    }
    tetherScaleByPlayer[player_idx] = scale;
}

static void prepare_tether_forces(void) {
    memset(tetherTag, 0, sizeof(tetherTag));
    memset(tetherHoldClusterTag, 0, sizeof(tetherHoldClusterTag));
    for (int i = 0; i < MAX_COMBATANTS; ++i) {
        tetherScaleByPlayer[i] = 1.0f;
        tetherComByPlayer[i] = tetherTargetByPlayer[i];
    }
    int count = (activePlayers > 0) ? activePlayers : MAX_COMBATANTS;
    for (int i = 0; i < count; ++i) {
        Player *p = &players[i];
        if (!p->tetherHolding) {
            continue;
        }
        if (!resolve_tether_voxel(p)) {
            continue;
        }
        Voxel *v = &voxels[p->tetherVoxel];
        if (v->simulate && (!v->vgs_active || v->isBullet || v->type != 0 || voxel_is_fluid(v))) {
            p->tetherHolding = false;
            p->goldTetherHolding = false;
            p->tetherVoxel = -1;
            p->tetherVoxelIdentity = 0;
            continue;
        }
        if (v->simulate && v->sleeping) {
            wake_sleeping_cluster_in_place(p->tetherVoxel);
            v = &voxels[p->tetherVoxel];
        }
        if (!v->simulate) {
            int h_gx = v->gx, h_gy = v->gy, h_gz = v->gz;
            activate_static_voxel_for_tether(p->tetherVoxel, i, ACTIVATION_TETHER_BELIEF);
            int new_idx = table_get(h_gx, h_gy, h_gz);
            if (new_idx >= 0 && new_idx < voxel_count && voxels[new_idx].simulate &&
                voxels[new_idx].vgs_active && !voxels[new_idx].isBullet && voxels[new_idx].type == 0) {
                p->tetherVoxel = new_idx;
                p->tetherVoxelIdentity = voxels[new_idx].identity;
                v = &voxels[new_idx];
            } else {
                p->tetherHolding = false;
                p->goldTetherHolding = false;
                p->tetherVoxel = -1;
                p->tetherVoxelIdentity = 0;
                continue;
            }
        }
        tetherTargetByPlayer[i] = player_tether_hold_position(p);
        if (p->goldTetherHolding) {
            int group_count = build_glue_cluster_indices(p->tetherVoxel, glueClusterIndices);
            if (group_count <= 0) {
                p->tetherHolding = false;
                p->goldTetherHolding = false;
                p->tetherVoxel = -1;
                p->tetherVoxelIdentity = 0;
                continue;
            }
            measure_tether_cluster(i, glueClusterIndices, group_count);
            tetherScaleByPlayer[i] = 1.0f;
            for (int c = 0; c < group_count; ++c) {
                int member_idx = glueClusterIndices[c];
                Voxel *member = &voxels[member_idx];
                member->sleeping = false;
                member->sleepFrames = 0;
                member->activationBelief = 1.0f;
                member->activationCooldownFrames = 0;
                tetherTag[member_idx] = i + 1;
                tetherHoldClusterTag[member_idx] = i + 1;
            }
        } else {
            tetherComByPlayer[i] = v->pos;
            tetherScaleByPlayer[i] = 1.0f;
            tetherTag[p->tetherVoxel] = i + 1;
            v->activationBelief = 1.0f;
            v->activationCooldownFrames = 0;
            int group_count = build_glue_cluster_indices(p->tetherVoxel, glueClusterIndices);
            if (group_count <= 0) {
                tetherHoldClusterTag[p->tetherVoxel] = i + 1;
            } else {
                for (int c = 0; c < group_count; ++c) {
                    int member_idx = glueClusterIndices[c];
                    if (member_idx >= 0 && member_idx < voxel_count) {
                        tetherHoldClusterTag[member_idx] = i + 1;
                    }
                }
            }
        }
    }
}

static void release_tether_velocity(int idx,const Vector3 *launch) {
    Player *p = &players[idx];
    p->actorGrappleTarget=0;
    p->drainTarget=0;
    go_drain_cancel(idx);
    if (!p->tetherHolding) {
        return;
    }
    if (!resolve_tether_voxel(p)) return;
    if (p->tetherVoxel >= 0 && p->tetherVoxel < voxel_count) {
        Voxel *v = &voxels[p->tetherVoxel];
        if (v->simulate && v->sleeping) {
            wake_sleeping_cluster_in_place(p->tetherVoxel);
            v = &voxels[p->tetherVoxel];
        }
        if (v->simulate) {
            Vector3 dir = player_forward(p);
            int cluster_count = build_glue_cluster_indices(p->tetherVoxel, glueClusterIndices);
            if (cluster_count <= 0) {
                glueClusterIndices[0] = p->tetherVoxel;
                cluster_count = 1;
            }
            if(!launch) {
                Vector3 center={0};
                for(int c=0;c<cluster_count;c++)center=v_add(center,voxels[glueClusterIndices[c]].pos);
                center=world_image(v_mul(center,1.0f/cluster_count),p->pos);
                /* Same center ray as the gameplay camera; skip the held group. */
                float nearest=100;
                for(int n=0;n<voxel_count;n++) {
                    if(tetherTag[n]==idx+1 || tetherHoldClusterTag[n]==idx+1 || voxels[n].isBullet)continue;
                    bool held=false;for(int c=0;c<cluster_count;c++)if(glueClusterIndices[c]==n){held=true;break;}if(held)continue;
                    VoxelWorldBounds b;if(voxels[n].simulate)voxel_particle_world_bounds(&voxels[n],&b);else voxel_world_bounds(&voxels[n],&b);
                    Vector3 middle={(b.minx+b.maxx)*.5f,(b.miny+b.maxy)*.5f,(b.minz+b.maxz)*.5f};
                    Vector3 shift=v_sub(world_image(middle,p->pos),middle);
                    RayCollision hit=GetRayCollisionBox((Ray){p->pos,dir},(BoundingBox){v_add((Vector3){b.minx,b.miny,b.minz},shift),v_add((Vector3){b.maxx,b.maxy,b.maxz},shift)});
                    if(hit.hit && hit.distance>0 && hit.distance<nearest)nearest=hit.distance;
                }
                for(int n=0;n<activePlayers;n++)if(n!=idx && players[n].respawn_timer<=0) {
                    RayCollision hit=GetRayCollisionBox((Ray){p->pos,dir},combatant_bounds_at(n,world_image(players[n].pos,p->pos),PLAYER_SIZE*.5f));
                    if(hit.hit && hit.distance>0 && hit.distance<nearest)nearest=hit.distance;
                }
                Vector3 toward=v_sub(v_add(p->pos,v_mul(dir,nearest)),center);
                if(v_dot(toward,dir)>.05f)dir=v_norm(toward);
            }
            if(go_combat_actor(idx))dir=v_norm(v_sub(go_tether_aim(),tetherComByPlayer[idx]));
            Vector3 impulse = v_mul(dir, p->goldTetherHolding
                ? TETHER_THROW_IMPULSE : TETHER_THROW_IMPULSE / (float)cluster_count);

            if(!launch) {
                Vector3 average={0};for(int c=0;c<cluster_count;c++)average=v_add(average,voxels[glueClusterIndices[c]].vel);
                /* Retain forward momentum, but discard side drift and per-corner jitter. */
                float forwardSpeed=fmaxf(0,v_dot(v_mul(average,1.0f/cluster_count),dir));
                impulse=v_add(impulse,v_mul(dir,forwardSpeed));
            }
            int stamp = ++particle_sync_stamp;
            if (stamp == 0) {
                stamp = 1;
                particle_sync_stamp = 1;
            }
            for (int c = 0; c < cluster_count; ++c) {
                int v_idx = glueClusterIndices[c];
                if (v_idx < 0 || v_idx >= voxel_count) {
                    continue;
                }
                Voxel *member = &voxels[v_idx];
                if (!member->simulate) {
                    continue;
                }
                member->owner=member->activator=idx;
                member->tetherReleaseOverlap=idx+1;
                member->vel = launch?*launch:impulse;
                if (p->goldTetherHolding) {
                    if (goldReleaseGraceFrames[v_idx] == 0) goldReleaseGraceActiveCount++;
                    goldReleaseGraceFrames[v_idx] = GOLD_TETHER_RELEASE_GRACE_STEPS;
                }
                for (int j = 0; j < VOXEL_CORNER_COUNT; ++j) {
                    Particle *particle = voxel_particle_at(member, j);
                    if (!particle || particle->inv_mass == 0.0f) {
                        continue;
                    }
                    if (particle->sync_stamp == stamp) {
                        continue;
                    }
                    particle->sync_stamp = stamp;
                    particle->vel = launch?*launch:impulse;
                }
            }
            v->tetherThrowCcdFrames =
                tetherThrowCcdEnabled && v_length(v->vel) >= TETHER_THROW_CCD_MIN_SPEED
                ? TETHER_THROW_CCD_FRAMES : 0;
            // A tether throw is an impactor, not a new structural member.  If
            // its impact wakes the target on the next frame, newly emitted
            // dynamic wall voxels must not adopt its corner particles.
            if (v->tetherThrowCcdFrames > 0) v->glueEligible = false;
            track_tether_throw_ccd(v);
            // Human upgrades persist until true death; bots retain their existing charges.
            if (p->goldTetherHolding && is_player_bot(idx)) p->goldTetherCharged = false;
        }
    }
    for (int i = 0; i < voxel_count; ++i)
        if (tetherTag[i] == idx + 1) tetherTag[i] = 0;
    play_sfx_at(SFX_TETHER,p->pos,idx,1,1);
    p->tetherHolding = false;
    p->goldTetherHolding = false;
    p->tetherVoxel = -1;
    p->tetherVoxelIdentity = 0;
}

static void release_tether(int idx) {release_tether_velocity(idx,NULL);}

static bool tether_cluster_center(int voxel_idx, Vector3 *out_center) {
    if (!out_center || voxel_idx < 0 || voxel_idx >= voxel_count) {
        return false;
    }
    int cluster_count = build_glue_cluster_indices(voxel_idx, glueClusterIndices);
    if (cluster_count <= 0) {
        *out_center = voxels[voxel_idx].pos;
        return true;
    }
    Vector3 accum = { 0.0f, 0.0f, 0.0f };
    int count = 0;
    for (int i = 0; i < cluster_count; ++i) {
        int idx = glueClusterIndices[i];
        if (idx < 0 || idx >= voxel_count) {
            continue;
        }
        accum = v_add(accum, voxels[idx].pos);
        ++count;
    }
    if (count <= 0) {
        return false;
    }
    *out_center = v_mul(accum, 1.0f / (float)count);
    return true;
}

#include "teammate_hud.inc"

static void draw_matter_slime(int x,int y,int width,float remaining){
    if(remaining<=0)return;
    float elapsed=1-clampf(remaining/EX_SUPPRESSION_SECONDS,0,1);
    // Stagger release order across the meter. Keep the final bead until recovery.
    static const int order[]={3,0,5,2,6,1,4};
    static const float centers[]={.065f,.235f,.337f,.492f,.635f,.793f,.923f};
    for(int i=0;i<7;i++){
        float end=(order[i]+1)/7.f;
        if(elapsed>=end)continue;
        float stretch=clampf((elapsed-end+.21f)/.18f,0,1);
        float fall=clampf((elapsed-end+.03f)/.03f,0,1);
        float radius=fminf(11.f,width/24.f)*(i%2?.82f:1.f);
        float cx=x+width*centers[i];
        float lean=radius*(i%2?-.32f:.24f);
        float top=y+4+(i*5)%7;
        float tip=top+radius*(.55f+.25f*(i%3)+1.4f*stretch)+7*fall*fall;
        Color slime={83,183,31,244},glint={187,241,93,255};
        if(fall<=0){
            DrawEllipse(cx-lean,top,radius*(1.25f+.2f*(i%3)),radius*.55f,slime);
            DrawEllipse(cx+radius*.7f,top+2,radius*.65f,radius*.45f,slime);
            DrawLineEx((Vector2){cx,top},(Vector2){cx+lean,tip},radius*(.85f-.58f*stretch),slime);
        }
        DrawEllipse(cx+lean,tip,radius*.66f,radius*(.63f+.16f*stretch),slime);
        DrawCircleV((Vector2){cx+lean-radius*.22f,tip-radius*.2f},radius*.18f,glint);
    }
}

static void draw_hud_bars(int player_index, const Player *p, int viewport_w, int viewport_h) {
    if (!p || viewport_w <= 0 || viewport_h <= 0) {
        return;
    }

    int max_w = viewport_w - HUD_PADDING_X * 2;
    int bar_w = HUD_BAR_WIDTH * 2;
    if (bar_w > max_w) {
        bar_w = max_w;
    }
    if (bar_w < 1) {
        bar_w = 1;
    }

    int bar_x = viewport_w - HUD_PADDING_X - bar_w;
    int bar_y = viewport_h - HUD_PADDING_Y - HUD_BAR_THICKNESS;
    float matter_ratio = clampf(p->matter / player_max_matter(p), 0.0f, 1.0f);

    Color bar_bg = (Color){ 25, 25, 25, 200 };
    Color matter_color = player_palette_color(player_index);
    if (p->isExposed) {
        matter_color = (Color){ 220, 60, 60, 230 };
    }

    DrawRectangle(bar_x, bar_y, bar_w, HUD_BAR_THICKNESS, bar_bg);
    DrawRectangle(bar_x, bar_y, (int)roundf(bar_w * matter_ratio), HUD_BAR_THICKNESS, matter_color);
    if(player_index<MAX_PLAYERS && (equipment[player_index].upgrades&EQ_SHIELD)){
        Equipment *e=&equipment[player_index];Color c=e->shieldRegenerating?SKYBLUE:Fade(SKYBLUE,.6f);
        int cap=bar_x+(int)(bar_w*eqShieldCeiling);
        if(e->shieldRegenerating){float pulse=.12f+.13f*(1+sinf((float)GetTime()*8));int start=bar_x+(int)(bar_w*fminf(matter_ratio,eqShieldCeiling));DrawRectangle(start,bar_y,cap-start,HUD_BAR_THICKNESS,Fade(SKYBLUE,pulse));}
        DrawLine(cap,bar_y-2,cap,bar_y+HUD_BAR_THICKNESS+2,c);
        eq_shield_icon(bar_x,bar_y-32,c);
        const char *status=e->shieldDelay>0?TextFormat("%.1fs",e->shieldDelay):e->shieldRegenerating?"RECHARGING":"50%";
        if(!ex_suppressed(player_index))DrawText(status,bar_x+32,bar_y-24,12,c);
    }
    DrawRectangleLines(bar_x, bar_y, bar_w, HUD_BAR_THICKNESS, BLACK);

    draw_matter_slime(bar_x,bar_y,bar_w,exSuppression[player_index]);
    const char *matter_text = TextFormat("MATTER %d/%d",
                                         (int)roundf(p->matter),
                                         (int)roundf(player_max_matter(p)));
    int text_w = MeasureText(matter_text, HUD_BAR_TEXT_SIZE);
    int text_x = bar_x + (bar_w - text_w) / 2;
    int text_y = bar_y + (HUD_BAR_THICKNESS - HUD_BAR_TEXT_SIZE) / 2;
    DrawText(matter_text, text_x, text_y, HUD_BAR_TEXT_SIZE, WHITE);

    if (p->isExposed) {
        int crack_y = bar_y + HUD_BAR_THICKNESS / 2;
        for (int i = 0; i < 5; ++i) {
            int x = bar_x + (bar_w / 6) * (i + 1);
            DrawLine(x - 6, crack_y - 6, x + 6, crack_y + 6, Fade(BLACK, 0.6f));
        }
    }
}

static int hud_radar_radius(int viewport_h) {
    // Leave room for the inventory above and Matter bar below on small views.
    return clampi((viewport_h-140)/2,32,RADAR_PIXEL_RADIUS);
}
static void draw_player_radar(int player_index, int viewport_w, int viewport_h) {
    if (player_index < 0 || player_index >= activePlayers) {
        return;
    }
    Player *p = &players[player_index];
    if (p->respawn_timer > 0.0f) {
        return;
    }
    int radius_px = hud_radar_radius(viewport_h);
    int cx = HUD_PADDING_X + radius_px + 4;
    int cy = viewport_h - HUD_PADDING_Y - radius_px - HUD_BAR_THICKNESS - 6;
    if (cy - radius_px < HUD_PADDING_Y + HUD_BAR_HEIGHT) {
        cy = HUD_PADDING_Y + HUD_BAR_HEIGHT + radius_px + 4;
    }

    Color ring = (Color){ 80, 160, 255, 200 };
    Color fill = (Color){ 30, 60, 110, 120 };
    DrawCircle(cx, cy, radius_px, fill);
    DrawCircleLines(cx, cy, radius_px, ring);
    DrawCircleLines(cx, cy, radius_px / 2, Fade(ring, 0.5f));
    float halfAngle = atanf(tanf(aim_fov(player_index)*DEG2RAD*.5f) * viewport_w / viewport_h);
    float dx = radius_px*sinf(halfAngle), dy = radius_px*cosf(halfAngle);
    for (int side=-1; side<=1; side+=2)
        DrawLineEx((Vector2){cx,cy}, (Vector2){cx+side*dx,cy-dy}, 1.5f, (Color){159,219,255,190});
    fp_radar(player_index,cx,cy,radius_px,RADAR_WORLD_RADIUS);

    Vector3 forward = player_forward(p);
    Vector2 forward_xz = { forward.x, forward.z };
    float forward_len = sqrtf(forward_xz.x * forward_xz.x + forward_xz.y * forward_xz.y);
    if (forward_len < 1e-4f) {
        forward_xz = (Vector2){ 0.0f, -1.0f };
    } else {
        forward_xz.x /= forward_len;
        forward_xz.y /= forward_len;
    }
    Vector2 right_xz = { -forward_xz.y, forward_xz.x };

    for (int j = 0; j < activePlayers; ++j) {
        if (j == player_index) {
            continue;
        }
        Player *other = &players[j];
        if (other->respawn_timer > 0.0f) {
            continue;
        }
        float speed = sqrtf(other->vel.x * other->vel.x + other->vel.z * other->vel.z);
        if (speed < RADAR_MOVE_SPEED_THRESHOLD) {
            continue;
        }
        Vector3 delta = world_delta(other->pos, p->pos);
        float dist = sqrtf(delta.x * delta.x + delta.z * delta.z);
        if (dist > RADAR_WORLD_RADIUS || dist <= 0.001f) {
            continue;
        }
        float rx = delta.x * right_xz.x + delta.z * right_xz.y;
        float ry = delta.x * forward_xz.x + delta.z * forward_xz.y;
        float nx = rx / RADAR_WORLD_RADIUS;
        float ny = ry / RADAR_WORLD_RADIUS;
        int blip_x = (int)roundf(cx + nx * radius_px);
        int blip_y = (int)roundf(cy - ny * radius_px);
        bool teammate = gameMode == GAME_MODE_FIREFIGHT && combatantTeam[player_index] == combatantTeam[j];
        Color blip_color = teammate ? (Color){ 120, 200, 255, 230 } : (Color){ 255, 80, 80, 230 };
        DrawCircle(blip_x, blip_y, 3, blip_color);
    }
    for(int j=MAX_PLAYERS;j<activePlayers;j++)if(swarmHintActive[j] && players[j].respawn_timer<=0) {
        Vector3 d=world_delta(swarmHints[j],p->pos);float distance=sqrtf(d.x*d.x+d.z*d.z);
        float scale=(radius_px-4)/fmaxf(RADAR_WORLD_RADIUS,distance);
        DrawCircle((int)(cx+(d.x*right_xz.x+d.z*right_xz.y)*scale),(int)(cy-(d.x*forward_xz.x+d.z*forward_xz.y)*scale),4,Fade(YELLOW,clampf(1-swarmPulseTimer/4,.25f,1)));
    }
}


static Color particle_velocity_color(float speed)
{
    float t = clampf(speed / PARTICLE_DEBUG_MAX_SPEED, 0.0f, 1.0f);
    float hue = 240.0f - 240.0f * t; // 240=blue (slow) to 0=red (fast)
    Color c = ColorFromHSV(hue, 0.85f, 1.0f);
    c.a = 255;
    return c;
}

static void draw_particle_debug(void)
{
    const Color baseColor = { 255, 200, 80, 255 };

    for (int i = 0; i < voxel_count; ++i) {
        const Voxel *voxel = &voxels[i];
        if (!voxel->simulate) continue;
        float baseRadius = voxel_particle_radius(voxel);
        float markerRadius = fmaxf(baseRadius * PARTICLE_DEBUG_MARKER_RADIUS, 0.02f);
        for (int j = 0; j < 8; ++j) {
            const Particle *p = voxel->particles[j];
            Color markerColor = baseColor;
            if (debugColorParticlesByVelocity && p->inv_mass > 0.0f) {
                float speed = v_length(p->vel);
                markerColor = particle_velocity_color(speed);
            }
            DrawSphere(p->pos, markerRadius, markerColor);
        }
    }
}

// Return the parametric distance t (along the ray) to the first voxel boundary
// we’ll cross on this axis.  If the ray is exactly parallel to the axis (d == 0),
// we return +INF so the DDA never steps on this axis.
static inline float ray_t_to_next_plane(float p,      // ray.position.x  (or y / z)
                                        float d,      // ray.direction.x (or y / z) – assumed normalised-ish
                                        int   cell,   // floor(p / VOXEL_SIZE)
                                        float voxel)  // VOXEL_SIZE
{
    if (d == 0.0f) return INFINITY;          // will never cross a plane on this axis

    // Which side of the voxel are we travelling toward?
    // If d > 0 we leave via the "high" face at (cell+1)*voxel,
    // else we leave via the "low" face at  cell   *voxel.
    float nextPlane = (d > 0.0f) ? (cell + 1) * voxel
                                 :  cell      * voxel;

    // Distance along the ray parameter t = (planePos - pos) / dir
    return (nextPlane - p) / d;              // d has sign, so t is positive
}

static bool go_body_ray(Ray ray,float reach,int ignore,const uint64_t *ignored,int ignoreCount,VoxelHit *out){
    if(!goActive||v_length(ray.direction)<1e-8f)return false;
    if(ignore>=0 && ignore<voxel_count && go_combat_actor(voxels[ignore].owner))return false;
    float nearest=reach;bool found=false;Vector3 dir=v_norm(ray.direction);
    uint64_t core=goCombatEnabled&&goMount[GM_CORE]>=0?goCells[goMount[GM_CORE]].id:0;
    for(int n=0;n<voxel_count;n++){
        Voxel *v=&voxels[n];if(n==ignore||!v->golemOwned||!v->vgs_active||v->identity==core)continue;
        bool skip=false;for(int k=0;k<ignoreCount;k++)if(v->identity==ignored[k])skip=true;if(skip)continue;
        if(tetherCcdTracing&&tetherCcdIgnore[n]==tetherCcdStamp)continue;
        Vector3 a=v->particles[0]->pos,axis[3];float lengths[3];
        for(int k=0;k<3;k++){axis[k]=v_sub(v->particles[1<<k]->pos,a);lengths[k]=v_length(axis[k]);axis[k]=v_norm(axis[k]);}
        Vector3 rel=v_sub(ray.position,a);Ray local={0};
        for(int k=0;k<3;k++){(&local.position.x)[k]=v_dot(rel,axis[k]);(&local.direction.x)[k]=v_dot(dir,axis[k]);}
        RayCollision h=GetRayCollisionBox(local,(BoundingBox){{-.008f,-.008f,-.008f},{lengths[0]+.008f,lengths[1]+.008f,lengths[2]+.008f}});
        if(h.hit&&h.distance>=0&&h.distance<=nearest){nearest=h.distance;Vector3 normal=v_add(v_add(v_mul(axis[0],h.normal.x),v_mul(axis[1],h.normal.y)),v_mul(axis[2],h.normal.z));*out=(VoxelHit){n,v->gx,v->gy,v->gz,nearest,normal};found=true;}
    }return found;
}

// Attached armor is positioned between grid cells. Test its actual cube bounds;
// the center-cell hash alone leaves openings through visibly solid plates.
static bool goliath_armor_ray(Ray ray,float reach,int ignore,int ignore_owner,
                              const uint64_t *ignored,int count,VoxelHit *out) {
    float nearest=reach,period=worldFloorHalfSize*2;
    int images=worldPeriodic?(int)ceilf(reach/period):0;bool found=false;
    for(int p=0;p<activePlayers;p++) {
        if(p==ignore_owner || players[p].enemyType!=ENEMY_TYPE_GOLIATH)continue;
        GoliathState *gs=&goliathStates[p];
        for(int n=0;n<gs->count;n++) {
            uint64_t identity=gs->voxels[n].voxelIdentity;bool skip=false;
            for(int k=0;k<count;k++)if(ignored[k]==identity){skip=true;break;}
            if(skip)continue;
            int id=enemy_voxel(identity);if(id<0 || id==ignore)continue;
            Voxel *v=&voxels[id];
            if(!v->simulate || !v->vgs_active || v->isBullet || v->type!=0)continue;
            if(tetherCcdTracing && tetherCcdIgnore[id]==tetherCcdStamp)continue;
            Vector3 center=world_image(v->pos,ray.position);
            // Match the default projectile's expanded actor collision volume.
            // A tiny skin keeps grazing rays stable across frame-step rounding.
            float radius=ignore>=0 && ignore<voxel_count && voxels[ignore].isBullet?VOXEL_SIZE*.5f:0;
            float h=v->rest_edge*.5f+radius+.001f;Vector3 half={h,h,h};
            for(int x=-images;x<=images;x++)for(int z=-images;z<=images;z++) {
                Vector3 at=v_add(center,(Vector3){x*period,0,z*period});
                BoundingBox bounds={v_sub(at,half),v_add(at,half)};
                RayCollision hit=GetRayCollisionBox(ray,bounds);
                bool inside=ray.position.x>=bounds.min.x && ray.position.x<=bounds.max.x &&
                    ray.position.y>=bounds.min.y && ray.position.y<=bounds.max.y &&
                    ray.position.z>=bounds.min.z && ray.position.z<=bounds.max.z;
                if(inside){hit.hit=true;hit.distance=0;hit.normal=v_mul(ray.direction,-1);}
                if(hit.hit && hit.distance>=0 && hit.distance<=nearest) {
                    nearest=hit.distance;*out=(VoxelHit){id,v->gx,v->gy,v->gz,nearest,hit.normal};found=true;
                }
            }
        }
    }
    return found;
}

static bool first_voxel_hit_filtered_owner(Ray ray, float t_max, int ignore_id,
                                        bool static_only, int ignore_goliath_owner,
                                        VoxelHit *out_hit,const uint64_t *ignored,int ignore_count,int shield_owner,bool sight)
{
    float direction_length = v_length(ray.direction);
    if (direction_length <= 1e-8f || t_max < 0.0f) return false;
    Vector3 dir = v_mul(ray.direction, 1.0f / direction_length);
    ray.direction=dir;
    VoxelHit goHit;bool hitGolem=!static_only && go_body_ray(ray,t_max,ignore_id,ignored,ignore_count,&goHit);
    if(hitGolem)t_max=fminf(t_max,goHit.t);
    VoxelHit armorHit;
    if(!static_only && goliath_armor_ray(ray,t_max,ignore_id,ignore_goliath_owner,ignored,ignore_count,&armorHit)){
        goHit=armorHit;hitGolem=true;t_max=armorHit.t;
    }

    int x = (int)floorf(ray.position.x / VOXEL_SIZE);
    int y = (int)floorf(ray.position.y / VOXEL_SIZE);
    int z = (int)floorf(ray.position.z / VOXEL_SIZE);
    int step_x = (dir.x > 0.0f) ? 1 : (dir.x < 0.0f ? -1 : 0);
    int step_y = (dir.y > 0.0f) ? 1 : (dir.y < 0.0f ? -1 : 0);
    int step_z = (dir.z > 0.0f) ? 1 : (dir.z < 0.0f ? -1 : 0);
    float delta_x = (step_x == 0) ? INFINITY : fabsf(VOXEL_SIZE / dir.x);
    float delta_y = (step_y == 0) ? INFINITY : fabsf(VOXEL_SIZE / dir.y);
    float delta_z = (step_z == 0) ? INFINITY : fabsf(VOXEL_SIZE / dir.z);
    float next_x = ray_t_to_next_plane(ray.position.x, dir.x, x, VOXEL_SIZE);
    float next_y = ray_t_to_next_plane(ray.position.y, dir.y, y, VOXEL_SIZE);
    float next_z = ray_t_to_next_plane(ray.position.z, dir.z, z, VOXEL_SIZE);
    float entry_t = 0.0f;
    Vector3 entry_normal = { 0.0f, 0.0f, 0.0f };

    while (entry_t <= t_max + 1e-6f) {
        int id = static_only ? table_get_static_only(x, y, z) : table_get(x, y, z);
        // These plates were tested precisely above, including their periodic images.
        // Fall back to terrain in this cell so armor cannot hide a static surface.
        if(!static_only && id>=0 && voxels[id].owner>=0 && voxels[id].owner<activePlayers &&
           players[voxels[id].owner].enemyType==ENEMY_TYPE_GOLIATH &&
           get_goliath_owner_of_voxel(id)==voxels[id].owner)id=table_get_static_only(x,y,z);
        if(id>=0 && shield_owner>=0 && rifle_friendly_shield(shield_owner,id))id=table_get_static_only(x,y,z);
        if (id >= 0 && ignore_goliath_owner >= 0 &&
            get_goliath_owner_of_voxel(id) == ignore_goliath_owner)
            id = table_get_static_only(x, y, z);
        if (id >= 0 && id != ignore_id && id < voxel_count && !(tetherCcdTracing && tetherCcdIgnore[id]==tetherCcdStamp)) {
            Voxel *v = &voxels[id];
            bool valid = false;
            if (static_only) {
                valid = !v->simulate;
            } else if (!v->simulate) {
                valid = true;
            } else {
                valid = (v->vgs_active && !v->isBullet && v->type == 0 && !voxel_is_fluid(v));
            }
            if(v->golemOwned || (sight && spawn_glass(id)))valid=false;
            for(int n=0;valid && n<ignore_count;n++)if(v->identity==ignored[n])valid=false;
            if (valid) {
                if (out_hit) {
                    *out_hit = (VoxelHit){ id, world_grid(x), y, world_grid(z), entry_t, entry_normal };
                }
                return true;
            }
        }

        if (next_x <= next_y && next_x <= next_z) {
            if (next_x > t_max) break;
            x += step_x;
            entry_t = next_x;
            next_x += delta_x;
            entry_normal = (Vector3){ (float)-step_x, 0.0f, 0.0f };
        } else if (next_y <= next_z) {
            if (next_y > t_max) break;
            y += step_y;
            entry_t = next_y;
            next_y += delta_y;
            entry_normal = (Vector3){ 0.0f, (float)-step_y, 0.0f };
        } else {
            if (next_z > t_max) break;
            z += step_z;
            entry_t = next_z;
            next_z += delta_z;
            entry_normal = (Vector3){ 0.0f, 0.0f, (float)-step_z };
        }
    }
    if(hitGolem){if(out_hit)*out_hit=goHit;return true;}
    return false;
}

static bool first_voxel_hit_filtered(Ray ray,float reach,int ignore,bool static_only,int ignore_owner,VoxelHit *hit,const uint64_t *ignored,int count){return first_voxel_hit_filtered_owner(ray,reach,ignore,static_only,ignore_owner,hit,ignored,count,-1,false);}
static bool rifle_shield_ray(Ray ray,float reach,int ignore,int owner,VoxelHit *hit){return first_voxel_hit_filtered_owner(ray,reach,ignore,false,-1,hit,NULL,0,owner,false);}
static bool first_voxel_hit_detailed_ex(Ray ray,float t_max,int ignore_id,bool static_only,int ignore_goliath_owner,VoxelHit *out_hit){
 int owner=ignore_id>=0 && ignore_id<voxel_count && voxels[ignore_id].isBullet?voxels[ignore_id].owner:-1;
 return first_voxel_hit_filtered_owner(ray,t_max,ignore_id,static_only,ignore_goliath_owner,out_hit,NULL,0,owner,false);
}

static bool first_voxel_hit_detailed(Ray ray, float t_max, int ignore_id,
                                     bool static_only, VoxelHit *out_hit)
{
    return first_voxel_hit_detailed_ex(ray, t_max, ignore_id, static_only, -1, out_hit);
}

static bool first_swept_voxel_hit(Ray ray, float t_max, int ignore_id,
                                  VoxelHit *out_hit)
{
    return first_voxel_hit_detailed(ray, t_max, ignore_id, false, out_hit);
}

static int first_voxel_hit(Ray ray, float t_max, int ignore_id)
{
    VoxelHit hit;
    return first_voxel_hit_detailed(ray, t_max, ignore_id, false, &hit) ? hit.id : -1;
}


// Generate a greedy mesh of all visible voxels ( i think the bug where single voxels are not drawn right is somewhere in here)
// Only one layer is drawn per voxel, this makes layers disappear on the individual voxel level


static Mesh build_mesh_from_patches(const Patch *patch_array, int count) {
    Mesh mesh = { 0 };
    if (!patch_array || count <= 0) return mesh;

    int vCount = count * 4;
    int iCount = count * 6;
    float *verts  = calloc((size_t)vCount * 3, sizeof(float));
    float *norms  = calloc((size_t)vCount * 3, sizeof(float));
    float *uvs    = calloc((size_t)vCount * 2, sizeof(float));
    unsigned char *cols = calloc((size_t)vCount * 4, sizeof(unsigned char));
    unsigned short *inds = calloc((size_t)iCount, sizeof(unsigned short));

    for (int p = 0; p < count; p++) {
        const Patch *pt = &patch_array[p];
        Vector3 origin = {0};
        Vector3 iu, ju, norm;
        switch (pt->plane) {
        case 0: // XY plane at Z=layer
            origin = (Vector3){ (pt->i0 + 0.0f)*VOXEL_SIZE,
                                (pt->j0 + 0.0f)*VOXEL_SIZE,
                                (pt->layer + (pt->positive?1:0))*VOXEL_SIZE };
            iu = (Vector3){ VOXEL_SIZE*pt->di, 0, 0 };
            ju = (Vector3){ 0, VOXEL_SIZE*pt->dj, 0 };
            norm = pt->positive? (Vector3){0,0,1} : (Vector3){0,0,-1};
            break;
        case 1: // XZ plane at Y=layer
            origin = (Vector3){ (pt->i0 + 0.0f)*VOXEL_SIZE,
                                (pt->layer + (pt->positive?1:0))*VOXEL_SIZE,
                                (pt->j0 + 0.0f)*VOXEL_SIZE };
            iu = (Vector3){ VOXEL_SIZE*pt->di, 0, 0 };
            ju = (Vector3){ 0, 0, VOXEL_SIZE*pt->dj };
            norm = pt->positive? (Vector3){0,1,0} : (Vector3){0,-1,0};
            break;
        default: // YZ plane at X=layer
            origin = (Vector3){ (pt->layer + (pt->positive?1:0))*VOXEL_SIZE,
                                (pt->i0 + 0.0f)*VOXEL_SIZE,
                                (pt->j0 + 0.0f)*VOXEL_SIZE };
            iu = (Vector3){ 0, VOXEL_SIZE*pt->di, 0 };
            ju = (Vector3){ 0, 0, VOXEL_SIZE*pt->dj };
            norm = pt->positive? (Vector3){1,0,0} : (Vector3){-1,0,0};
            break;
        }

        int vofs = p*4;
        Vector3 corners[4] = {
            origin,
            v_add(origin, iu),
            v_add(v_add(origin, iu), ju),
            v_add(origin, ju)
        };
        for (int k = 0; k < 4; k++) {
            verts[(vofs+k)*3 + 0] = corners[k].x;
            verts[(vofs+k)*3 + 1] = corners[k].y;
            verts[(vofs+k)*3 + 2] = corners[k].z;
            norms[(vofs+k)*3 + 0] = norm.x;
            norms[(vofs+k)*3 + 1] = norm.y;
            norms[(vofs+k)*3 + 2] = norm.z;
            // Repeat the dynamic cube's edge pattern once per voxel, even
            // when many coplanar faces share this single greedy quad.
            uvs[(vofs+k)*2 + 0] = (k==1||k==2) ? pt->di : 0;
            uvs[(vofs+k)*2 + 1] = (k>=2) ? pt->dj : 0;
            cols[(vofs+k)*4 + 0] = pt->col.r;
            cols[(vofs+k)*4 + 1] = pt->col.g;
            cols[(vofs+k)*4 + 2] = pt->col.b;
            cols[(vofs+k)*4 + 3] = pt->col.a;
        }
        int iofs = p*6;
        // iu x ju points toward +Z, -Y, or +X, depending on the plane.
        bool forward = pt->positive != (pt->plane == 1);
        inds[iofs + 0] = vofs + 0;
        inds[iofs + 1] = vofs + (forward ? 1 : 3);
        inds[iofs + 2] = vofs + 2;
        inds[iofs + 3] = vofs + 0;
        inds[iofs + 4] = vofs + 2;
        inds[iofs + 5] = vofs + (forward ? 3 : 1);
    }
    mesh.vertexCount   = vCount;
    mesh.triangleCount = count * 2;
    mesh.vertices      = verts;
    mesh.normals       = norms;
    mesh.texcoords     = uvs;
    mesh.colors        = cols;
    mesh.indices       = inds;
    UploadMesh(&mesh, false);

    return mesh;
}

static Mesh gen_greedy_mesh(void) {
    if (!ensure_static_surface_cache()) return (Mesh){ 0 };
    Patch *live=malloc((size_t)patchCount*sizeof(Patch));if(!live && patchCount)return (Mesh){0};
    int count=0;for(int p=0;p<patchCount;p++)if(patches[p].di>0 && patches[p].dj>0)live[count++]=patches[p];
    Mesh result=build_mesh_from_patches(live,count);free(live);return result;
}

// ----------------------------------------------------------------------------
// Chunked Static World Meshing (Chunk Size 32x32x32)
// ----------------------------------------------------------------------------
#define MAX_CHUNKS 2048

typedef struct {
    float a, b, c, d;
} FrustumPlane;

typedef struct {
    FrustumPlane planes[6];
} Frustum;

typedef struct {
    int cx, cy, cz;
    bool in_use;
    bool dirty;
    int voxel_count;
    BoundingBox bounds;
    Mesh mesh;
    bool mesh_loaded;
    Mesh glass;
} VoxelChunk;

static VoxelChunk voxel_chunks[MAX_CHUNKS];
static int voxel_chunk_count = 0;

static inline int grid_to_chunk_coord(int g) {
    return g / CHUNK_SIZE - (g < 0 && g % CHUNK_SIZE != 0);
}

static inline Frustum extract_frustum_from_matrix(Matrix m) {
    Frustum f;
    f.planes[0] = (FrustumPlane){ m.m3 + m.m0, m.m7 + m.m4, m.m11 + m.m8, m.m15 + m.m12 };
    f.planes[1] = (FrustumPlane){ m.m3 - m.m0, m.m7 - m.m4, m.m11 - m.m8, m.m15 - m.m12 };
    f.planes[2] = (FrustumPlane){ m.m3 + m.m1, m.m7 + m.m5, m.m11 + m.m9, m.m15 + m.m13 };
    f.planes[3] = (FrustumPlane){ m.m3 - m.m1, m.m7 - m.m5, m.m11 - m.m9, m.m15 - m.m13 };
    f.planes[4] = (FrustumPlane){ m.m3 + m.m2, m.m7 + m.m6, m.m11 + m.m10, m.m15 + m.m14 };
    f.planes[5] = (FrustumPlane){ m.m3 - m.m2, m.m7 - m.m6, m.m11 - m.m10, m.m15 - m.m14 };

    for (int i = 0; i < 6; ++i) {
        float len = sqrtf(f.planes[i].a * f.planes[i].a +
                          f.planes[i].b * f.planes[i].b +
                          f.planes[i].c * f.planes[i].c);
        if (len > 1e-6f) {
            float inv = 1.0f / len;
            f.planes[i].a *= inv;
            f.planes[i].b *= inv;
            f.planes[i].c *= inv;
            f.planes[i].d *= inv;
        }
    }
    return f;
}

static inline bool aabb_in_frustum(BoundingBox box, const Frustum *f) {
    for (int i = 0; i < 6; ++i) {
        float px = (f->planes[i].a > 0.0f) ? box.max.x : box.min.x;
        float py = (f->planes[i].b > 0.0f) ? box.max.y : box.min.y;
        float pz = (f->planes[i].c > 0.0f) ? box.max.z : box.min.z;
        if (f->planes[i].a * px + f->planes[i].b * py + f->planes[i].c * pz + f->planes[i].d < 0.0f) {
            return false;
        }
    }
    return true;
}

static VoxelChunk *get_or_create_chunk(int cx, int cy, int cz) {
    for (int i = 0; i < voxel_chunk_count; ++i) {
        if (voxel_chunks[i].in_use &&
            voxel_chunks[i].cx == cx &&
            voxel_chunks[i].cy == cy &&
            voxel_chunks[i].cz == cz) {
            return &voxel_chunks[i];
        }
    }
    if (voxel_chunk_count < MAX_CHUNKS) {
        int idx = voxel_chunk_count++;
        voxel_chunks[idx] = (VoxelChunk){
            .cx = cx, .cy = cy, .cz = cz,
            .in_use = true,
            .dirty = true,
            .voxel_count = 0,
            .bounds = (BoundingBox){
                .min = (Vector3){ (float)(cx * CHUNK_SIZE) * VOXEL_SIZE,
                                  (float)(cy * CHUNK_SIZE) * VOXEL_SIZE,
                                  (float)(cz * CHUNK_SIZE) * VOXEL_SIZE },
                .max = (Vector3){ (float)((cx + 1) * CHUNK_SIZE) * VOXEL_SIZE,
                                  (float)((cy + 1) * CHUNK_SIZE) * VOXEL_SIZE,
                                  (float)((cz + 1) * CHUNK_SIZE) * VOXEL_SIZE }
            },
            .mesh = (Mesh){ 0 },
            .mesh_loaded = false
        };
        return &voxel_chunks[idx];
    }
    return NULL;
}

static void mark_chunks_dirty_for_region_local(int minx,int maxx,int miny,int maxy,int minz,int maxz) {
    /* Existing meshes only: an empty neighboring chunk has no faces to expose.
       Diagonally adjacent chunks cannot share a face with the edited region. */
    int lowx=grid_to_chunk_coord(minx),highx=grid_to_chunk_coord(maxx);
    int lowy=grid_to_chunk_coord(miny),highy=grid_to_chunk_coord(maxy);
    int lowz=grid_to_chunk_coord(minz),highz=grid_to_chunk_coord(maxz);
    int exlow=grid_to_chunk_coord(minx-1),exhigh=grid_to_chunk_coord(maxx+1);
    int eylow=grid_to_chunk_coord(miny-1),eyhigh=grid_to_chunk_coord(maxy+1);
    int ezlow=grid_to_chunk_coord(minz-1),ezhigh=grid_to_chunk_coord(maxz+1);
    for(int i=0;i<voxel_chunk_count;i++) {
        VoxelChunk *c=&voxel_chunks[i];
        if(!c->in_use || c->cx<exlow || c->cx>exhigh || c->cy<eylow || c->cy>eyhigh || c->cz<ezlow || c->cz>ezhigh)continue;
        int outside=(c->cx<lowx || c->cx>highx)+(c->cy<lowy || c->cy>highy)+(c->cz<lowz || c->cz>highz);
        if(outside<=1)c->dirty=true;
    }
}

static void mark_chunks_dirty_for_region(int minx,int maxx,int miny,int maxy,int minz,int maxz) {
    int n=worldPeriodic?1:0,period=(int)lroundf(2*FLOOR_SIZE/VOXEL_SIZE);
    for(int z=-n;z<=n;z++)for(int x=-n;x<=n;x++)
        mark_chunks_dirty_for_region_local(minx+x*period,maxx+x*period,miny,maxy,minz+z*period,maxz+z*period);
}
static void mark_chunk_dirty_for_grid(int gx, int gy, int gz) {
    VoxelChunk *c=get_or_create_chunk(grid_to_chunk_coord(gx),grid_to_chunk_coord(gy),grid_to_chunk_coord(gz));
    if(c)c->dirty=true;
    mark_chunks_dirty_for_region(gx,gx,gy,gy,gz,gz);
}

static void mark_all_chunks_dirty(void) {
    for (int i = 0; i < voxel_chunk_count; ++i) {
        if (voxel_chunks[i].in_use) {
            voxel_chunks[i].dirty = true;
        }
    }
    for (int i = 0; i < voxel_count; ++i) {
        if (!voxels[i].simulate) {
            int cx = grid_to_chunk_coord(voxels[i].gx);
            int cy = grid_to_chunk_coord(voxels[i].gy);
            int cz = grid_to_chunk_coord(voxels[i].gz);
            VoxelChunk *c = get_or_create_chunk(cx, cy, cz);
            if (c) c->dirty = true;
        }
    }
}

static void clear_all_chunks(void) {
    for (int i = 0; i < voxel_chunk_count; ++i) {
        if (voxel_chunks[i].in_use) {
            if (voxel_chunks[i].mesh_loaded && voxel_chunks[i].mesh.vertices) {
                UnloadMesh(voxel_chunks[i].mesh);
            }
            if(voxel_chunks[i].glass.vertexCount)UnloadMesh(voxel_chunks[i].glass);
            voxel_chunks[i].glass=(Mesh){0};
            voxel_chunks[i].mesh = (Mesh){ 0 };
            voxel_chunks[i].mesh_loaded = false;
            voxel_chunks[i].in_use = false;
        }
    }
    voxel_chunk_count = 0;
}

static uint32_t chunk_face_color(uint32_t colors[CHUNK_SIZE][CHUNK_SIZE][CHUNK_SIZE],int plane,int layer,int i,int j) {
    return plane==0?colors[layer][j][i]:plane==1?colors[j][layer][i]:colors[j][i][layer];
}

static bool chunk_face_visible(int id,int neighbor) {
    return neighbor<0 || (spawn_glass(neighbor) && !spawn_glass(id));
}
static void rebuild_chunk(VoxelChunk *chunk) {
    if(!chunk || !chunk->dirty)return;
    const int minx=chunk->cx*CHUNK_SIZE,miny=chunk->cy*CHUNK_SIZE,minz=chunk->cz*CHUNK_SIZE;
    /* Render-thread scratch: one hash lookup per cell, then direct neighbor reads.
       Each face row is a bitset, replacing face sorting and repeated binary searches. */
    static int cells[CHUNK_SIZE][CHUNK_SIZE][CHUNK_SIZE];
    static uint32_t colors[CHUNK_SIZE][CHUNK_SIZE][CHUNK_SIZE];
    uint32_t faces[6][CHUNK_SIZE][CHUNK_SIZE]={0};
    int occupied_count=0;
    for(int z=0;z<CHUNK_SIZE;z++)for(int y=0;y<CHUNK_SIZE;y++)for(int x=0;x<CHUNK_SIZE;x++) {
        cells[z][y][x]=table_get_static_only(minx+x,miny+y,minz+z);
        colors[z][y][x]=cells[z][y][x]>=0?ColorToInt(voxel_display_color(&voxels[cells[z][y][x]])):0;
        occupied_count+=cells[z][y][x]>=0 && world_grid(minx+x)==minx+x && world_grid(minz+z)==minz+z;
    }
    if(occupied_count)for(int z=0;z<CHUNK_SIZE;z++)for(int y=0;y<CHUNK_SIZE;y++)for(int x=0;x<CHUNK_SIZE;x++) {
        /* Wrapped neighbors hide seam faces, but only canonical cells own geometry. */
        if(cells[z][y][x]<0 || world_grid(minx+x)!=minx+x || world_grid(minz+z)!=minz+z)continue;
        if(chunk_face_visible(cells[z][y][x],z>0?cells[z-1][y][x]:table_get_static_only(minx+x,miny+y,minz-1)))faces[0][z][y]|=1u<<x;
        if(chunk_face_visible(cells[z][y][x],z<CHUNK_MASK?cells[z+1][y][x]:table_get_static_only(minx+x,miny+y,minz+CHUNK_SIZE)))faces[1][z][y]|=1u<<x;
        if(chunk_face_visible(cells[z][y][x],y>0?cells[z][y-1][x]:table_get_static_only(minx+x,miny-1,minz+z)))faces[2][y][z]|=1u<<x;
        if(chunk_face_visible(cells[z][y][x],y<CHUNK_MASK?cells[z][y+1][x]:table_get_static_only(minx+x,miny+CHUNK_SIZE,minz+z)))faces[3][y][z]|=1u<<x;
        if(chunk_face_visible(cells[z][y][x],x>0?cells[z][y][x-1]:table_get_static_only(minx-1,miny+y,minz+z)))faces[4][x][z]|=1u<<y;
        if(chunk_face_visible(cells[z][y][x],x<CHUNK_MASK?cells[z][y][x+1]:table_get_static_only(minx+CHUNK_SIZE,miny+y,minz+z)))faces[5][x][z]|=1u<<y;
    }
    Patch *result=NULL;int count=0,capacity=0;
    for(int face=0;face<6;face++)for(int layer=0;layer<CHUNK_SIZE;layer++)for(int j=0;j<CHUNK_SIZE;j++) {
        uint32_t *rows=faces[face][layer];
        while(rows[j]) {
            int i=0,width=1;while(!(rows[j]&(1u<<i)))i++;
            uint32_t material=chunk_face_color(colors,face/2,layer,i,j);
            while(i+width<CHUNK_SIZE && (rows[j]&(1u<<(i+width))) && chunk_face_color(colors,face/2,layer,i+width,j)==material)width++;
            uint32_t run=(UINT32_MAX>>(CHUNK_SIZE-width))<<i;
            int height=1;
            while(j+height<CHUNK_SIZE && (rows[j+height]&run)==run){
                bool same=true;
                for(int dx=0;dx<width;dx++)if(chunk_face_color(colors,face/2,layer,i+dx,j+height)!=material){same=false;break;}
                if(!same)break;
                height++;
            }
            for(int row=j;row<j+height;row++)rows[row]&=~run;
            if(count==capacity) {
                int next_capacity=capacity?capacity*2:128;
                Patch *next=realloc(result,(size_t)next_capacity*sizeof(*next));
                if(!next){free(result);return;} /* Retain previous mesh and retry next frame. */
                result=next;capacity=next_capacity;
            }
            int plane=face/2;
            int voxel=plane==0?cells[layer][j][i]:plane==1?cells[j][layer][i]:cells[j][i][layer];
            result[count++]=(Patch){.plane=plane,.positive=(face&1)!=0,
                .layer=layer+(plane==0?minz:plane==1?miny:minx),
                .i0=i+(plane==2?miny:minx),.j0=j+(plane==0?miny:minz),
                .di=width,.dj=height,.col=voxel_display_color(&voxels[voxel]),.voxelIndex=voxel};
        }
    }
    int opaque=0;
    for(int n=0;n<count;n++) {
        if(spawn_glass(result[n].voxelIndex)){
            // Keep the serialized material swatch stable; tint only the visible pane.
            result[n].col=(Color){58,179,220,106};
            continue;
        }
        Patch tmp=result[opaque];result[opaque++]=result[n];result[n]=tmp;
    }
    Mesh replacement=opaque?build_mesh_from_patches(result,opaque):(Mesh){0};
    if(chunk->glass.vertexCount)UnloadMesh(chunk->glass);
    chunk->glass=count>opaque?build_mesh_from_patches(result+opaque,count-opaque):(Mesh){0};
    free(result);
    if(chunk->mesh_loaded)UnloadMesh(chunk->mesh);
    chunk->mesh=replacement;chunk->mesh_loaded=replacement.vertexCount>0;
    chunk->voxel_count=occupied_count;
    chunk->bounds=(BoundingBox){.min={minx*VOXEL_SIZE,miny*VOXEL_SIZE,minz*VOXEL_SIZE},
        .max={(minx+CHUNK_SIZE)*VOXEL_SIZE,(miny+CHUNK_SIZE)*VOXEL_SIZE,(minz+CHUNK_SIZE)*VOXEL_SIZE}};
    chunk->dirty=false;
}

#include "chunk_regeneration_render.inc"

static uint64_t voxel_render_frame = 1;
static uint64_t dynamic_transforms_cached_frame = 0;
static uint64_t static_patch_colors_cached_frame = 0;
static int bullet_voxel_indices[MAX_VOXELS];
static int bullet_voxel_count = 0;

static void update_static_patch_colors(void)
{
    if (!greedyMesh.vertices || !greedyMesh.colors || patchCount <= 0) {
        return;
    }
    if (static_patch_colors_cached_frame == voxel_render_frame && voxel_render_frame > 0) {
        return;
    }
    static_patch_colors_cached_frame = voxel_render_frame;

    bool anyChange = false;
    unsigned char *colorBuffer = (unsigned char *)greedyMesh.colors;
    int liveIndex=0;
    for (int p = 0; p < patchCount; ++p) {
        Patch *pt = &patches[p];
        if(pt->di<=0 || pt->dj<=0)continue;
        pt->voxelIndex=pt->plane==0?table_get_static_only(pt->i0,pt->j0,pt->layer):pt->plane==1?table_get_static_only(pt->i0,pt->layer,pt->j0):table_get_static_only(pt->layer,pt->i0,pt->j0);
        Color newColor = pt->col;
        if (pt->voxelIndex >= 0 && pt->voxelIndex < voxel_count) {
            newColor = voxel_display_color(&voxels[pt->voxelIndex]);
        }
        if (newColor.r != pt->col.r || newColor.g != pt->col.g ||
            newColor.b != pt->col.b || newColor.a != pt->col.a) {
            pt->col = newColor;
            anyChange = true;
        }

        int vofs = liveIndex++ * 4;
        for (int k = 0; k < 4; ++k) {
            unsigned char *dst = &colorBuffer[(vofs + k) * 4];
            dst[0] = pt->col.r;
            dst[1] = pt->col.g;
            dst[2] = pt->col.b;
            dst[3] = pt->col.a;
        }
    }

    if (anyChange) {
        UpdateMeshBuffer(greedyMesh, 3, greedyMesh.colors,
                         greedyMesh.vertexCount * 4 * sizeof(unsigned char), 0);
    }
}

// Instancing Globals
static Mesh voxelMesh = { 0 };
static Material instancedMaterial = { 0 };
static Shader instancedShader = { 0 };
static Shader orbShader = { 0 };
static Shader fluidShader = { 0 };
static Shader fluidHullShader = { 0 };
static Mesh sphereMesh = { 0 };
static Mesh fluidHullMesh = { 0 };
static Material fluidMaterial = { 0 };
static Material fluidHullMaterial = { 0 };
static Matrix *fluidInstanceTransforms = NULL;
static int fluidInstanceCapacity = 0;
static int fluidSurfaceModeLocation = -1;
static uint64_t fluidHullSignature = 0;
static bool fluidHullSignatureValid = false;
static uint64_t fluidHullParticleSignature = 0;
static bool fluidHullParticleSignatureValid = false;

static Mesh particleSphereMesh = { 0 };
static Material particleMatteMaterial = { 0 };
static Shader particleMatteShader = { 0 };
static Vector4 *particlePosRadius = NULL;
static int particlePosRadiusCount = 0;
static int particlePosRadiusCapacity = 0;
static unsigned int particleInstanceVboId = 0;
static int particlePosRadiusLoc = -1;
static int particleColorLoc = -1;
typedef struct {
    uint64_t identity;
    Quaternion rotation[8];
    Vector3 angular_velocity[8];
    Vector3 size[8];
} ShardVoxelState;
static ShardVoxelState *shardStates = NULL;
static ShardVoxelState *shardNextStates = NULL;
static int shardStateCount = 0;
static int shardStateCapacity = 0;
static float16 *shardTransforms = NULL;
static int shardTransformCount = 0;
static uint32_t *shardParticleStamp = NULL;
static uint32_t *vgsParticleStamp = NULL;
static uint64_t shardCachedFrame = 0;
static unsigned int shardInstanceVboId = 0;
static Shader shardShader = { 0 };
static float16 *instanceTransforms = NULL;
static int instanceTransformsCount = 0;
static int instanceTransformsCapacity = 0;
static bool instancingInitialized = false;

static void DrawParticlesInstancedFast(Mesh mesh, Material material, const Vector4 *posRadius, int count, Color color) {
    if (count <= 0 || mesh.vaoId == 0 || particleInstanceVboId == 0) return;

    rlEnableShader(material.shader.id);

    Matrix matView = rlGetMatrixModelview();
    Matrix matProjection = rlGetMatrixProjection();
    if (material.shader.locs[SHADER_LOC_MATRIX_VIEW] != -1)
        rlSetUniformMatrix(material.shader.locs[SHADER_LOC_MATRIX_VIEW], matView);
    if (material.shader.locs[SHADER_LOC_MATRIX_PROJECTION] != -1)
        rlSetUniformMatrix(material.shader.locs[SHADER_LOC_MATRIX_PROJECTION], matProjection);
    if (particleColorLoc != -1) {
        float c[4] = { (float)color.r / 255.0f, (float)color.g / 255.0f, (float)color.b / 255.0f, (float)color.a / 255.0f };
        rlSetUniform(particleColorLoc, c, SHADER_UNIFORM_VEC4, 1);
    }

    rlUpdateVertexBuffer(particleInstanceVboId, posRadius, count * (int)sizeof(Vector4), 0);

    rlEnableVertexArray(mesh.vaoId);
    rlEnableVertexBuffer(particleInstanceVboId);
    if (particlePosRadiusLoc != -1) {
        rlEnableVertexAttribute(particlePosRadiusLoc);
        rlSetVertexAttribute(particlePosRadiusLoc, 4, RL_FLOAT, 0, (int)sizeof(Vector4), 0);
        rlSetVertexAttributeDivisor(particlePosRadiusLoc, 1);
    }

    if (mesh.indices != NULL) {
        rlEnableVertexBufferElement(mesh.vboId[RL_DEFAULT_SHADER_ATTRIB_LOCATION_INDICES]);
        rlDrawVertexArrayElementsInstanced(0, mesh.triangleCount * 3, 0, count);
    } else {
        rlDrawVertexArrayInstanced(0, mesh.vertexCount, count);
    }

    if (particlePosRadiusLoc != -1) {
        rlDisableVertexAttribute(particlePosRadiusLoc);
    }
    rlDisableVertexBuffer();
    rlDisableVertexArray();
    rlDisableShader();
}

#include "voxel_ca.inc"

static unsigned int voxelInstanceVboId = 0;
static uint64_t voxel_transforms_vbo_cached_frame = 0;

static void InitInstancing(void) {
    if (instancingInitialized) return;
    voxelMesh = GenMeshCube(1.0f, 1.0f, 1.0f);
    instancedShader = LoadShader("shaders/instanced_voxel_hack.vert", "shaders/instanced_voxel_hack.frag");
    shardShader = LoadShader("shaders/shard_instanced.vert", "shaders/shard_instanced.frag");
    
    orbShader = LoadShader("shaders/orb.vert", "shaders/orb.frag");
    fluidShader = LoadShader("shaders/fluid_instanced.vert", "shaders/fluid_instanced.frag");
    fluidHullShader = LoadShader("shaders/fluid_hull.vert", "shaders/fluid_hull.frag");
    // Fluid instances dominate this mesh's draw count. The interpolated normals
    // retain a round appearance while using one sixth as many triangles.
    sphereMesh = GenMeshSphere(VOXEL_SIZE * 0.25f,
                               PBF_RENDER_SPHERE_RINGS,
                               PBF_RENDER_SPHERE_SLICES);

    particleSphereMesh = GenMeshSphere(1.0f, 6, 8);
    particleMatteShader = LoadShader("shaders/particle_matte.vert", "shaders/particle_matte.frag");
    if (particleMatteShader.id != 0) {
        particleMatteShader.locs[SHADER_LOC_MATRIX_VIEW] = GetShaderLocation(particleMatteShader, "matView");
        particleMatteShader.locs[SHADER_LOC_MATRIX_PROJECTION] = GetShaderLocation(particleMatteShader, "matProjection");
        particlePosRadiusLoc = GetShaderLocationAttrib(particleMatteShader, "instancePosRadius");
        particleColorLoc = GetShaderLocation(particleMatteShader, "particleColor");

        particleMatteMaterial = LoadMaterialDefault();
        particleMatteMaterial.shader = particleMatteShader;
    }
    particlePosRadiusCapacity = MAX_PARTICLES;
    particlePosRadius = (Vector4*)RL_MALLOC(particlePosRadiusCapacity * sizeof(Vector4));
    particleInstanceVboId = rlLoadVertexBuffer(NULL, particlePosRadiusCapacity * sizeof(Vector4), true);

    // Get shader locations
    instancedShader.locs[SHADER_LOC_MATRIX_MVP] = GetShaderLocation(instancedShader, "mvp");
    instancedShader.locs[SHADER_LOC_VECTOR_VIEW] = GetShaderLocation(instancedShader, "viewPos");
    instancedShader.locs[SHADER_LOC_MATRIX_MODEL] = GetShaderLocationAttrib(instancedShader, "instanceTransform");
    instancedShader.locs[SHADER_LOC_MATRIX_VIEW] = GetShaderLocation(instancedShader, "matView");
    instancedShader.locs[SHADER_LOC_MATRIX_PROJECTION] = GetShaderLocation(instancedShader, "matProjection");

    instancedMaterial = LoadMaterialDefault();
    instancedMaterial.shader = instancedShader;
    shardShader.locs[SHADER_LOC_MATRIX_MODEL] = GetShaderLocationAttrib(shardShader, "instanceTransform");
    shardShader.locs[SHADER_LOC_MATRIX_VIEW] = GetShaderLocation(shardShader, "matView");
    shardShader.locs[SHADER_LOC_MATRIX_PROJECTION] = GetShaderLocation(shardShader, "matProjection");
    shardParticleStamp = (uint32_t *)RL_CALLOC(MAX_PARTICLES, sizeof(uint32_t));
    vgsParticleStamp = (uint32_t *)RL_CALLOC(MAX_PARTICLES, sizeof(uint32_t));
    fluidMaterial = LoadMaterialDefault();
    fluidMaterial.shader = fluidShader;
    fluidHullMaterial = LoadMaterialDefault();
    fluidHullMaterial.shader = fluidHullShader;
    fluidShader.locs[SHADER_LOC_VECTOR_VIEW] = GetShaderLocation(fluidShader, "viewPos");
    fluidShader.locs[SHADER_LOC_MATRIX_VIEW] = GetShaderLocation(fluidShader, "matView");
    fluidShader.locs[SHADER_LOC_MATRIX_PROJECTION] = GetShaderLocation(fluidShader, "matProjection");
    fluidSurfaceModeLocation = GetShaderLocation(fluidShader, "uSurfaceMode");
    
    instanceTransformsCapacity = MAX_VOXELS;
    instanceTransforms = (float16*)RL_MALLOC(instanceTransformsCapacity * sizeof(float16));
    voxelInstanceVboId = rlLoadVertexBuffer(NULL, instanceTransformsCapacity * (int)sizeof(float16), true);
    instancingInitialized = true;
}

static void DrawVoxelsInstancedFast(Mesh mesh, Material material, const float16 *transforms, int count) {
    if (count <= 0 || mesh.vaoId == 0 || voxelInstanceVboId == 0) return;

    voxel_ca_bind(material.shader);
    rlActiveTextureSlot(0);rlEnableTexture(voxel_ca_texture().id);
    rlEnableShader(material.shader.id);

    Matrix matView = rlGetMatrixModelview();
    Matrix matProjection = rlGetMatrixProjection();
    if (material.shader.locs[SHADER_LOC_MATRIX_VIEW] != -1)
        rlSetUniformMatrix(material.shader.locs[SHADER_LOC_MATRIX_VIEW], matView);
    if (material.shader.locs[SHADER_LOC_MATRIX_PROJECTION] != -1)
        rlSetUniformMatrix(material.shader.locs[SHADER_LOC_MATRIX_PROJECTION], matProjection);

    if (voxel_transforms_vbo_cached_frame != voxel_render_frame) {
        rlUpdateVertexBuffer(voxelInstanceVboId, transforms, count * (int)sizeof(float16), 0);
        voxel_transforms_vbo_cached_frame = voxel_render_frame;
    }

    rlEnableVertexArray(mesh.vaoId);
    rlEnableVertexBuffer(voxelInstanceVboId);

    int loc = material.shader.locs[SHADER_LOC_MATRIX_MODEL];
    if (loc != -1) {
        for (unsigned int i = 0; i < 4; ++i) {
            rlEnableVertexAttribute(loc + i);
            rlSetVertexAttribute(loc + i, 4, RL_FLOAT, 0, (int)sizeof(float16), (int)(i * sizeof(Vector4)));
            rlSetVertexAttributeDivisor(loc + i, 1);
        }
    }

    if (mesh.indices != NULL) rlEnableVertexBufferElement(mesh.vboId[RL_DEFAULT_SHADER_ATTRIB_LOCATION_INDICES]);

    rlDrawVertexArrayElementsInstanced(0, mesh.triangleCount * 3, 0, count);

    if (loc != -1) {
        for (unsigned int i = 0; i < 4; ++i) {
            rlDisableVertexAttribute(loc + i);
        }
    }
    rlDisableVertexBuffer();
    rlDisableVertexArray();
    rlDisableShader();
}

static void DrawShardsInstanced(void) {
    if (shardTransformCount <= 0 || voxelMesh.vaoId == 0 || shardInstanceVboId == 0 || shardShader.id == 0) return;
    rlEnableShader(shardShader.id);
    rlSetUniformMatrix(shardShader.locs[SHADER_LOC_MATRIX_VIEW], rlGetMatrixModelview());
    rlSetUniformMatrix(shardShader.locs[SHADER_LOC_MATRIX_PROJECTION], rlGetMatrixProjection());
    rlEnableVertexArray(voxelMesh.vaoId);
    rlEnableVertexBuffer(shardInstanceVboId);
    int loc = shardShader.locs[SHADER_LOC_MATRIX_MODEL];
    if (loc != -1) {
        for (int i = 0; i < 4; ++i) {
            rlEnableVertexAttribute(loc + i);
            rlSetVertexAttribute(loc + i, 4, RL_FLOAT, 0, (int)sizeof(float16), i * (int)sizeof(Vector4));
            rlSetVertexAttributeDivisor(loc + i, 1);
        }
    }
    if (voxelMesh.indices) rlEnableVertexBufferElement(voxelMesh.vboId[RL_DEFAULT_SHADER_ATTRIB_LOCATION_INDICES]);
    rlDrawVertexArrayElementsInstanced(0, voxelMesh.triangleCount * 3, 0, shardTransformCount);
    if (loc != -1) {
        for (int i = 0; i < 4; ++i) rlDisableVertexAttribute(loc + i);
    }
    rlDisableVertexBuffer();
    rlDisableVertexArray();
    rlDisableShader();
}

static void shutdown_shard_rendering(void) {
    if (shardInstanceVboId) rlUnloadVertexBuffer(shardInstanceVboId);
    if (shardShader.id) UnloadShader(shardShader);
    RL_FREE(shardStates);
    RL_FREE(shardNextStates);
    RL_FREE(shardTransforms);
    RL_FREE(shardParticleStamp);
    RL_FREE(vgsParticleStamp);
    shardInstanceVboId = 0;
    shardShader = (Shader){ 0 };
    shardStates = NULL;
    shardNextStates = NULL;
    shardTransforms = NULL;
    shardParticleStamp = NULL;
    vgsParticleStamp = NULL;
    shardStateCount = 0;
    shardStateCapacity = 0;
    shardTransformCount = 0;
    shardCachedFrame = 0;
}

static bool ensure_fluid_instance_capacity(int needed) {
    if (needed <= fluidInstanceCapacity) return true;
    int capacity = fluidInstanceCapacity > 0 ? fluidInstanceCapacity : 256;
    while (capacity < needed) {
        if (capacity > MAX_PARTICLES / 2) {
            capacity = MAX_PARTICLES;
            break;
        }
        capacity *= 2;
    }
    Matrix *next = (Matrix *)RL_REALLOC(fluidInstanceTransforms,
                                        (size_t)capacity * sizeof(Matrix));
    if (!next) return false;
    fluidInstanceTransforms = next;
    fluidInstanceCapacity = capacity;
    return true;
}

typedef struct {
    int x, y, z;
    unsigned char occupied;
} FluidHullCell;

static FluidHullCell *fluidHullCells = NULL;
static int fluidHullCellCapacity = 0;
static int fluidHullCellCount = 0;

static uint64_t fluid_hull_cell_hash(int x, int y, int z) {
    uint64_t h = (uint32_t)x * UINT64_C(0x9e3779b185ebca87);
    h ^= (uint32_t)y * UINT64_C(0xc2b2ae3d27d4eb4f);
    h ^= (uint32_t)z * UINT64_C(0x165667b19e3779f9);
    h ^= h >> 29;
    h *= UINT64_C(0xbf58476d1ce4e5b9);
    return h ^ (h >> 32);
}

static bool ensure_fluid_hull_cell_capacity(int particle_count) {
    int needed = 16;
    while (needed < particle_count * 2 && needed < (1 << 29)) needed <<= 1;
    if (needed <= fluidHullCellCapacity) return true;
    FluidHullCell *next = (FluidHullCell *)RL_REALLOC(
        fluidHullCells, (size_t)needed * sizeof(FluidHullCell));
    if (!next) return false;
    fluidHullCells = next;
    fluidHullCellCapacity = needed;
    return true;
}

static FluidHullCell *fluid_hull_find_cell(int x, int y, int z, bool insert) {
    if (!fluidHullCells || fluidHullCellCapacity <= 0) return NULL;
    int mask = fluidHullCellCapacity - 1;
    int slot = (int)(fluid_hull_cell_hash(x, y, z) & (uint64_t)mask);
    for (int probe = 0; probe < fluidHullCellCapacity; ++probe) {
        FluidHullCell *cell = &fluidHullCells[slot];
        if (!cell->occupied) {
            if (!insert) return NULL;
            cell->x = x;
            cell->y = y;
            cell->z = z;
            cell->occupied = 1;
            fluidHullCellCount++;
            return cell;
        }
        if (cell->x == x && cell->y == y && cell->z == z) return cell;
        slot = (slot + 1) & mask;
    }
    return NULL;
}

static bool fluid_hull_has_cell(int x, int y, int z) {
    return fluid_hull_find_cell(x, y, z, false) != NULL;
}

typedef struct {
    float *vertices;
    float *normals;
    int vertex_count;
    int vertex_capacity;
    bool failed;
} FluidHullBuilder;

static bool fluid_hull_builder_reserve(FluidHullBuilder *builder, int additional) {
    if (!builder || builder->failed) return false;
    int needed = builder->vertex_count + additional;
    if (needed <= builder->vertex_capacity) return true;
    int capacity = builder->vertex_capacity > 0 ? builder->vertex_capacity : 1536;
    while (capacity < needed) {
        if (capacity > INT_MAX / 2) {
            builder->failed = true;
            return false;
        }
        capacity *= 2;
    }
    float *vertices = (float *)RL_REALLOC(
        builder->vertices, (size_t)capacity * 3 * sizeof(float));
    if (!vertices) {
        builder->failed = true;
        return false;
    }
    builder->vertices = vertices;
    float *normals = (float *)RL_REALLOC(
        builder->normals, (size_t)capacity * 3 * sizeof(float));
    if (!normals) {
        builder->failed = true;
        return false;
    }
    builder->normals = normals;
    builder->vertex_capacity = capacity;
    return true;
}

static void fluid_hull_emit_triangle(FluidHullBuilder *builder,
                                     Vector3 a, Vector3 b, Vector3 c,
                                     Vector3 outward_hint) {
    Vector3 normal = v_cross(v_sub(b, a), v_sub(c, a));
    float normal_length = v_length(normal);
    if (normal_length <= 1e-7f || !fluid_hull_builder_reserve(builder, 3)) return;
    if (v_dot(normal, outward_hint) < 0.0f) {
        Vector3 swap = b;
        b = c;
        c = swap;
        normal = v_mul(normal, -1.0f);
    }
    normal = v_mul(normal, 1.0f / normal_length);
    Vector3 points[3] = { a, b, c };
    for (int i = 0; i < 3; ++i) {
        int vertex = builder->vertex_count++;
        builder->vertices[vertex * 3 + 0] = points[i].x;
        builder->vertices[vertex * 3 + 1] = points[i].y;
        builder->vertices[vertex * 3 + 2] = points[i].z;
        builder->normals[vertex * 3 + 0] = normal.x;
        builder->normals[vertex * 3 + 1] = normal.y;
        builder->normals[vertex * 3 + 2] = normal.z;
    }
}

static Vector3 fluid_hull_edge_intersection(Vector3 a, Vector3 b,
                                            float value_a, float value_b) {
    float denominator = value_b - value_a;
    float t = fabsf(denominator) > 1e-6f
        ? (PBF_HULL_ISO_LEVEL - value_a) / denominator : 0.5f;
    return v_add(a, v_mul(v_sub(b, a), clampf(t, 0.0f, 1.0f)));
}

static void fluid_hull_emit_quad(FluidHullBuilder *builder,
                                 Vector3 a, Vector3 b, Vector3 c, Vector3 d,
                                 Vector3 outward_hint) {
    fluid_hull_emit_triangle(builder, a, b, c, outward_hint);
    fluid_hull_emit_triangle(builder, a, c, d, outward_hint);
}

static float fluid_hull_scalar(int grid_x, int grid_y, int grid_z) {
    float value = 0.0f;
    for (int dz = -1; dz <= 0; ++dz) {
        for (int dy = -1; dy <= 0; ++dy) {
            for (int dx = -1; dx <= 0; ++dx) {
                if (fluid_hull_has_cell(grid_x + dx, grid_y + dy, grid_z + dz)) {
                    value += 1.0f;
                }
            }
        }
    }
    return value;
}

static void rebuild_fluid_hull(void) {
    uint64_t particle_signature = (uint64_t)fluid_particle_count * UINT64_C(0x94d049bb133111eb);
    int renderable_particles = 0;
    for (int i = 0; i < fluid_particle_count; ++i) {
        const Particle *particle = fluid_particles[i];
        if (!particle || !particle->active || !v_isfinite(particle->pos)) continue;
        int x = (int)floorf(particle->pos.x / PBF_HULL_CELL_SIZE);
        int y = (int)floorf(particle->pos.y / PBF_HULL_CELL_SIZE);
        int z = (int)floorf(particle->pos.z / PBF_HULL_CELL_SIZE);
        uint64_t cell_hash = fluid_hull_cell_hash(x, y, z);
        particle_signature += cell_hash;
        particle_signature ^= (cell_hash << (i & 15)) | (cell_hash >> ((64 - (i & 15)) & 63));
        renderable_particles++;
    }
    particle_signature ^= (uint64_t)renderable_particles * UINT64_C(0xbf58476d1ce4e5b9);
    if (fluidHullParticleSignatureValid && particle_signature == fluidHullParticleSignature) return;
    fluidHullParticleSignature = particle_signature;
    fluidHullParticleSignatureValid = true;

    if (!ensure_fluid_hull_cell_capacity(fluid_particle_count)) return;
    memset(fluidHullCells, 0, (size_t)fluidHullCellCapacity * sizeof(FluidHullCell));
    fluidHullCellCount = 0;

    for (int i = 0; i < fluid_particle_count; ++i) {
        const Particle *particle = fluid_particles[i];
        if (!particle || !particle->active || !v_isfinite(particle->pos)) continue;
        int x = (int)floorf(particle->pos.x / PBF_HULL_CELL_SIZE);
        int y = (int)floorf(particle->pos.y / PBF_HULL_CELL_SIZE);
        int z = (int)floorf(particle->pos.z / PBF_HULL_CELL_SIZE);
        fluid_hull_find_cell(x, y, z, true);
    }

    uint64_t signature = (uint64_t)fluidHullCellCount * UINT64_C(0x9e3779b185ebca87);
    int min_x = INT_MAX, min_y = INT_MAX, min_z = INT_MAX;
    int max_x = INT_MIN, max_y = INT_MIN, max_z = INT_MIN;
    for (int i = 0; i < fluidHullCellCapacity; ++i) {
        FluidHullCell *cell = &fluidHullCells[i];
        if (!cell->occupied) continue;
        signature ^= fluid_hull_cell_hash(cell->x, cell->y, cell->z);
        if (cell->x < min_x) min_x = cell->x;
        if (cell->y < min_y) min_y = cell->y;
        if (cell->z < min_z) min_z = cell->z;
        if (cell->x > max_x) max_x = cell->x;
        if (cell->y > max_y) max_y = cell->y;
        if (cell->z > max_z) max_z = cell->z;
    }
    if (fluidHullSignatureValid && signature == fluidHullSignature) return;
    fluidHullSignature = signature;
    fluidHullSignatureValid = true;

    FluidHullBuilder builder = { 0 };
    if (fluidHullCellCount > 0) {
        static const int corner_offset[8][3] = {
            { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 },
            { 0, 0, 1 }, { 1, 0, 1 }, { 0, 1, 1 }, { 1, 1, 1 }
        };
        static const int cube_edges[12][2] = {
            { 0, 1 }, { 2, 3 }, { 4, 5 }, { 6, 7 },
            { 0, 2 }, { 1, 3 }, { 4, 6 }, { 5, 7 },
            { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 }
        };
        int cube_min_x = min_x - 1, cube_max_x = max_x + 1;
        int cube_min_y = min_y - 1, cube_max_y = max_y + 1;
        int cube_min_z = min_z - 1, cube_max_z = max_z + 1;
        int net_x = cube_max_x - cube_min_x + 1;
        int net_y = cube_max_y - cube_min_y + 1;
        int net_z = cube_max_z - cube_min_z + 1;
        size_t net_count = (size_t)net_x * (size_t)net_y * (size_t)net_z;
        Vector3 *net_vertex = (Vector3 *)RL_CALLOC(net_count, sizeof(Vector3));
        unsigned char *net_active = (unsigned char *)RL_CALLOC(net_count, 1);
        if (!net_vertex || !net_active) builder.failed = true;

#define FLUID_NET_INDEX(x, y, z) \
    (((size_t)((z) - cube_min_z) * (size_t)net_y + (size_t)((y) - cube_min_y)) * \
     (size_t)net_x + (size_t)((x) - cube_min_x))

        for (int z = cube_min_z; z <= cube_max_z && !builder.failed; ++z) {
            for (int y = cube_min_y; y <= cube_max_y && !builder.failed; ++y) {
                for (int x = cube_min_x; x <= cube_max_x && !builder.failed; ++x) {
                    Vector3 cube_position[8];
                    float cube_value[8];
                    float minimum = FLT_MAX;
                    float maximum = -FLT_MAX;
                    for (int corner = 0; corner < 8; ++corner) {
                        int gx = x + corner_offset[corner][0];
                        int gy = y + corner_offset[corner][1];
                        int gz = z + corner_offset[corner][2];
                        cube_position[corner] = (Vector3){
                            (float)gx * PBF_HULL_CELL_SIZE,
                            (float)gy * PBF_HULL_CELL_SIZE,
                            (float)gz * PBF_HULL_CELL_SIZE
                        };
                        cube_value[corner] = fluid_hull_scalar(gx, gy, gz);
                        if (cube_value[corner] < minimum) minimum = cube_value[corner];
                        if (cube_value[corner] > maximum) maximum = cube_value[corner];
                    }
                    if (minimum >= PBF_HULL_ISO_LEVEL || maximum < PBF_HULL_ISO_LEVEL) continue;
                    Vector3 average = { 0 };
                    int intersection_count = 0;
                    for (int edge = 0; edge < 12; ++edge) {
                        int a = cube_edges[edge][0];
                        int b = cube_edges[edge][1];
                        bool inside_a = cube_value[a] >= PBF_HULL_ISO_LEVEL;
                        bool inside_b = cube_value[b] >= PBF_HULL_ISO_LEVEL;
                        if (inside_a != inside_b) {
                            average = v_add(average, fluid_hull_edge_intersection(
                                cube_position[a], cube_position[b], cube_value[a], cube_value[b]));
                            intersection_count++;
                        }
                    }
                    if (intersection_count > 0) {
                        size_t index = FLUID_NET_INDEX(x, y, z);
                        net_vertex[index] = v_mul(average, 1.0f / (float)intersection_count);
                        net_active[index] = 1;
                    }
                }
            }
        }

        // A sign-changing scalar-grid edge is surrounded by four surface cells.
        // Connect their averaged vertices into a quad, yielding two triangles.
        for (int z = cube_min_z + 1; z <= cube_max_z; ++z) {
            for (int y = cube_min_y + 1; y <= cube_max_y; ++y) {
                for (int x = cube_min_x; x <= cube_max_x; ++x) {
                    float a = fluid_hull_scalar(x, y, z);
                    float b = fluid_hull_scalar(x + 1, y, z);
                    if ((a >= PBF_HULL_ISO_LEVEL) == (b >= PBF_HULL_ISO_LEVEL)) continue;
                    size_t ia = FLUID_NET_INDEX(x, y - 1, z - 1);
                    size_t ib = FLUID_NET_INDEX(x, y, z - 1);
                    size_t ic = FLUID_NET_INDEX(x, y, z);
                    size_t id = FLUID_NET_INDEX(x, y - 1, z);
                    if (net_active[ia] && net_active[ib] && net_active[ic] && net_active[id]) {
                        Vector3 outward = { a >= PBF_HULL_ISO_LEVEL ? 1.0f : -1.0f, 0, 0 };
                        fluid_hull_emit_quad(&builder, net_vertex[ia], net_vertex[ib],
                                             net_vertex[ic], net_vertex[id], outward);
                    }
                }
            }
        }
        for (int z = cube_min_z + 1; z <= cube_max_z; ++z) {
            for (int y = cube_min_y; y <= cube_max_y; ++y) {
                for (int x = cube_min_x + 1; x <= cube_max_x; ++x) {
                    float a = fluid_hull_scalar(x, y, z);
                    float b = fluid_hull_scalar(x, y + 1, z);
                    if ((a >= PBF_HULL_ISO_LEVEL) == (b >= PBF_HULL_ISO_LEVEL)) continue;
                    size_t ia = FLUID_NET_INDEX(x - 1, y, z - 1);
                    size_t ib = FLUID_NET_INDEX(x, y, z - 1);
                    size_t ic = FLUID_NET_INDEX(x, y, z);
                    size_t id = FLUID_NET_INDEX(x - 1, y, z);
                    if (net_active[ia] && net_active[ib] && net_active[ic] && net_active[id]) {
                        Vector3 outward = { 0, a >= PBF_HULL_ISO_LEVEL ? 1.0f : -1.0f, 0 };
                        fluid_hull_emit_quad(&builder, net_vertex[ia], net_vertex[ib],
                                             net_vertex[ic], net_vertex[id], outward);
                    }
                }
            }
        }
        for (int z = cube_min_z; z <= cube_max_z; ++z) {
            for (int y = cube_min_y + 1; y <= cube_max_y; ++y) {
                for (int x = cube_min_x + 1; x <= cube_max_x; ++x) {
                    float a = fluid_hull_scalar(x, y, z);
                    float b = fluid_hull_scalar(x, y, z + 1);
                    if ((a >= PBF_HULL_ISO_LEVEL) == (b >= PBF_HULL_ISO_LEVEL)) continue;
                    size_t ia = FLUID_NET_INDEX(x - 1, y - 1, z);
                    size_t ib = FLUID_NET_INDEX(x, y - 1, z);
                    size_t ic = FLUID_NET_INDEX(x, y, z);
                    size_t id = FLUID_NET_INDEX(x - 1, y, z);
                    if (net_active[ia] && net_active[ib] && net_active[ic] && net_active[id]) {
                        Vector3 outward = { 0, 0, a >= PBF_HULL_ISO_LEVEL ? 1.0f : -1.0f };
                        fluid_hull_emit_quad(&builder, net_vertex[ia], net_vertex[ib],
                                             net_vertex[ic], net_vertex[id], outward);
                    }
                }
            }
        }

#undef FLUID_NET_INDEX
        RL_FREE(net_vertex);
        RL_FREE(net_active);
    }

    if (builder.failed) {
        RL_FREE(builder.vertices);
        RL_FREE(builder.normals);
        return;
    }
    if (fluidHullMesh.vertices) {
        UnloadMesh(fluidHullMesh);
        fluidHullMesh = (Mesh){ 0 };
    }
    if (builder.vertex_count <= 0) {
        RL_FREE(builder.vertices);
        RL_FREE(builder.normals);
        return;
    }
    fluidHullMesh.vertexCount = builder.vertex_count;
    fluidHullMesh.triangleCount = builder.vertex_count / 3;
    fluidHullMesh.vertices = builder.vertices;
    fluidHullMesh.normals = builder.normals;
    UploadMesh(&fluidHullMesh, false);
}

static void draw_fluid_particles(Camera3D camera) {
    if (fluid_particle_count <= 0) return;
    if (fluidRenderMode == FLUID_RENDER_SURFACE) {
        if (physicsBackend.active == PHYSICS_BACKEND_GPU_GL43 && gpu_fluid_hull_draw(fluidHullMaterial)) return;
        rebuild_fluid_hull();
        if (fluidHullMesh.vertices && fluidHullMesh.vertexCount > 0) {
            rlDisableBackfaceCulling();
            DrawMesh(fluidHullMesh, fluidHullMaterial, MatrixIdentity());
            rlEnableBackfaceCulling();
            return;
        }
    }
    if (!ensure_fluid_instance_capacity(fluid_particle_count)) return;
    float desired_radius = PBF_PARTICLE_RADIUS;
    float mesh_radius = VOXEL_SIZE * 0.25f;
    float scale = desired_radius / mesh_radius;
    int count = 0;
    for (int i = 0; i < fluid_particle_count; ++i) {
        const Particle *particle = fluid_particles[i];
        if (!particle || !particle->active || !v_isfinite(particle->pos)) continue;
        Matrix transform = MatrixIdentity();
        transform.m0 = scale;
        transform.m5 = scale;
        transform.m10 = scale;
        transform.m12 = particle->pos.x;
        transform.m13 = particle->pos.y;
        transform.m14 = particle->pos.z;
        fluidInstanceTransforms[count++] = transform;
    }
    if (count <= 0) return;
    int surface_mode = 0;
    SetShaderValue(fluidShader, fluidSurfaceModeLocation, &surface_mode, SHADER_UNIFORM_INT);
    SetShaderValue(fluidShader, fluidShader.locs[SHADER_LOC_VECTOR_VIEW],
                   &camera.position, SHADER_UNIFORM_VEC3);
    DrawMeshInstanced(sphereMesh, fluidMaterial, fluidInstanceTransforms, count);
}

static int shard_state_compare(const void *left, const void *right) {
    uint64_t a = ((const ShardVoxelState *)left)->identity;
    uint64_t b = ((const ShardVoxelState *)right)->identity;
    return (a > b) - (a < b);
}

static uint32_t shard_hash(uint64_t identity, int corner) {
    uint64_t x = identity ^ ((uint64_t)(corner + 1) * UINT64_C(0x9e3779b97f4a7c15));
    x ^= x >> 30;
    x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    return (uint32_t)(x ^ (x >> 31));
}

static Quaternion shard_voxel_rotation(const Voxel *voxel) {
    Vector3 x = v_sub(voxel->particles[1]->pos, voxel->particles[0]->pos);
    Vector3 y = v_sub(voxel->particles[2]->pos, voxel->particles[0]->pos);
    if (v_length(x) < VGS_EPS || v_length(y) < VGS_EPS) return (Quaternion){ 0, 0, 0, 1 };
    x = v_norm(x);
    y = v_sub(y, v_mul(x, v_dot(x, y)));
    if (v_length(y) < VGS_EPS) return (Quaternion){ 0, 0, 0, 1 };
    y = v_norm(y);
    Vector3 z = Vector3CrossProduct(x, y);
    Matrix rotation = MatrixIdentity();
    rotation.m0 = x.x; rotation.m1 = x.y; rotation.m2 = x.z;
    rotation.m4 = y.x; rotation.m5 = y.y; rotation.m6 = y.z;
    rotation.m8 = z.x; rotation.m9 = z.y; rotation.m10 = z.z;
    return QuaternionNormalize(QuaternionFromMatrix(rotation));
}

static Vector3 shard_voxel_angular_velocity(const Voxel *voxel) {
    Vector3 center = { 0 }, mean_velocity = { 0 };
    for (int i = 0; i < 8; ++i) {
        center = v_add(center, voxel->particles[i]->pos);
        mean_velocity = v_add(mean_velocity, voxel->particles[i]->vel);
    }
    center = v_mul(center, 0.125f);
    mean_velocity = v_mul(mean_velocity, 0.125f);
    Vector3 momentum = { 0 };
    float isotropic_inertia = 0.0f;
    for (int i = 0; i < 8; ++i) {
        Vector3 r = v_sub(voxel->particles[i]->pos, center);
        Vector3 relative_velocity = v_sub(voxel->particles[i]->vel, mean_velocity);
        momentum = v_add(momentum, Vector3CrossProduct(r, relative_velocity));
        isotropic_inertia += (2.0f / 3.0f) * v_dot(r, r);
    }
    return (isotropic_inertia > VGS_EPS) ? v_mul(momentum, 1.0f / isotropic_inertia) : (Vector3){ 0 };
}

static bool ensure_shard_capacity(int voxel_capacity) {
    if (voxel_capacity <= shardStateCapacity) return true;
    int capacity = shardStateCapacity ? shardStateCapacity : 64;
    while (capacity < voxel_capacity) capacity *= 2;
    ShardVoxelState *states = (ShardVoxelState *)RL_REALLOC(shardStates, (size_t)capacity * sizeof(*states));
    if (!states) return false;
    shardStates = states;
    ShardVoxelState *next = (ShardVoxelState *)RL_REALLOC(shardNextStates, (size_t)capacity * sizeof(*next));
    if (!next) return false;
    shardNextStates = next;
    float16 *transforms = (float16 *)RL_REALLOC(shardTransforms, (size_t)capacity * 8 * sizeof(*transforms));
    if (!transforms) return false;
    shardTransforms = transforms;
    if (shardInstanceVboId) rlUnloadVertexBuffer(shardInstanceVboId);
    shardInstanceVboId = rlLoadVertexBuffer(NULL, capacity * 8 * (int)sizeof(float16), true);
    shardStateCapacity = capacity;
    return shardInstanceVboId != 0;
}

static void prepare_shard_transforms(void) {
    if (shardCachedFrame == voxel_render_frame) return;
    shardCachedFrame = voxel_render_frame;
    shardTransformCount = 0;
    ensure_dynamic_voxels();
    if (!vgsParticleStamp) return;
    // A broken voxel can still share corner particles with another voxel whose
    // VGS constraint is active. Those corners remain part of the intact shape.
    for (int i = 0; i < dynamic_voxel_count; ++i) {
        const Voxel *v = &voxels[dynamic_voxels[i]];
        if (!v->simulate || !v->vgs_active) continue;
        for (int corner = 0; corner < 8; ++corner) {
            const Particle *particle = v->particles[corner];
            if (!particle || !particle->active) continue;
            ptrdiff_t pool_index = particle - particles_pool;
            if (pool_index >= 0 && pool_index < MAX_PARTICLES)
                vgsParticleStamp[pool_index] = (uint32_t)voxel_render_frame;
        }
    }
    int broken_count = 0;
    for (int i = 0; i < dynamic_voxel_count; ++i) {
        const Voxel *v = &voxels[dynamic_voxels[i]];
        if (v->simulate && !v->vgs_active && !v->isBullet && v->type == 0 && !voxel_is_fluid(v)) ++broken_count;
    }
    if (!ensure_shard_capacity(broken_count)) return;
    int next_count = 0;
    float dt = clampf(GetFrameTime(), 0.0f, 0.05f);
    float spin_decay = powf(0.985f, dt * 60.0f);
    for (int i = 0; i < dynamic_voxel_count; ++i) {
        const Voxel *v = &voxels[dynamic_voxels[i]];
        if (!v->simulate || v->vgs_active || v->isBullet || v->type != 0 || voxel_is_fluid(v)) continue;
        bool valid = true;
        for (int corner = 0; corner < 8; ++corner) valid &= v->particles[corner] && v->particles[corner]->active;
        if (!valid) continue;
        ShardVoxelState key = { .identity = v->identity };
        const ShardVoxelState *previous = shardStateCount > 0
            ? (const ShardVoxelState *)bsearch(&key, shardStates, (size_t)shardStateCount,
                                                sizeof(*shardStates), shard_state_compare) : NULL;
        ShardVoxelState *state = &shardNextStates[next_count++];
        if (previous) {
            *state = *previous;
        } else {
            state->identity = v->identity;
            Quaternion parent_rotation = shard_voxel_rotation(v);
            Vector3 parent_spin = shard_voxel_angular_velocity(v);
            for (int corner = 0; corner < 8; ++corner) {
                uint32_t h = shard_hash(v->identity, corner);
                float size_variation = 0.88f + (float)(h & 255u) * (0.14f / 255.0f);
                float edge = v->rest_edge * 0.48f * size_variation;
                state->size[corner] = (Vector3){ edge, edge * (0.94f + (float)((h >> 8) & 15u) * 0.008f), edge };
                state->rotation[corner] = parent_rotation;
                Vector3 fan = { (float)corner_signs[corner][0], (float)corner_signs[corner][1],
                                (float)corner_signs[corner][2] };
                fan = v_norm(v_add(fan, (Vector3){ (float)((h >> 16) & 7u) * 0.06f,
                                                    (float)((h >> 20) & 7u) * 0.06f,
                                                    (float)((h >> 24) & 7u) * 0.06f }));
                state->angular_velocity[corner] = v_add(parent_spin, v_mul(fan, 2.0f + (float)((h >> 12) & 15u) * 0.35f));
            }
        }
        Color color = voxel_display_color(v);
        for (int corner = 0; corner < 8; ++corner) {
            Particle *particle = v->particles[corner];
            if (particle->inv_mass <= 0.0f) continue;
            ptrdiff_t pool_index = particle - particles_pool;
            if (pool_index >= 0 && pool_index < MAX_PARTICLES &&
                vgsParticleStamp[pool_index] == (uint32_t)voxel_render_frame) continue;
            Vector3 omega = state->angular_velocity[corner];
            float speed = v_length(omega);
            if (speed > VGS_EPS && dt > 0.0f) {
                Quaternion delta = QuaternionFromAxisAngle(v_mul(omega, 1.0f / speed), speed * dt);
                state->rotation[corner] = QuaternionNormalize(QuaternionMultiply(delta, state->rotation[corner]));
            }
            state->angular_velocity[corner] = v_mul(omega, spin_decay);
            Quaternion q = state->rotation[corner];
            Vector3 offset = { -corner_signs[corner][0] * v->rest_edge * 0.25f,
                               -corner_signs[corner][1] * v->rest_edge * 0.25f,
                               -corner_signs[corner][2] * v->rest_edge * 0.25f };
            Vector3 position = v_add(particle->pos, Vector3RotateByQuaternion(offset, q));
            Matrix rotation = QuaternionToMatrix(q);
            Vector3 size = state->size[corner];
            float16 *t = &shardTransforms[shardTransformCount++];
            t->v[0] = rotation.m0 * size.x; t->v[1] = rotation.m1 * size.x; t->v[2] = rotation.m2 * size.x; t->v[3] = color.r / 255.0f;
            t->v[4] = rotation.m4 * size.y; t->v[5] = rotation.m5 * size.y; t->v[6] = rotation.m6 * size.y; t->v[7] = color.g / 255.0f;
            t->v[8] = rotation.m8 * size.z; t->v[9] = rotation.m9 * size.z; t->v[10] = rotation.m10 * size.z; t->v[11] = color.b / 255.0f;
            t->v[12] = position.x; t->v[13] = position.y; t->v[14] = position.z; t->v[15] = 1.0f;
            if (shardParticleStamp) {
                if (pool_index >= 0 && pool_index < MAX_PARTICLES) shardParticleStamp[pool_index] = (uint32_t)voxel_render_frame;
            }
        }
    }
    if (next_count > 1) qsort(shardNextStates, (size_t)next_count, sizeof(*shardNextStates), shard_state_compare);
    ShardVoxelState *swap = shardStates;
    shardStates = shardNextStates;
    shardNextStates = swap;
    shardStateCount = next_count;
    if (shardTransformCount > 0 && shardInstanceVboId) {
        rlUpdateVertexBuffer(shardInstanceVboId, shardTransforms, shardTransformCount * (int)sizeof(float16), 0);
    }
}

// Exact 24-bit integer transport in the unused homogeneous instance component.
// Match voxelPatternKey in voxel_simple.frag; original grid coordinates survive motion.
static float voxel_pattern_key(int x,int y,int z) {
    return (float)(((uint32_t)x*73856093u ^ (uint32_t)y*19349663u ^ (uint32_t)z*83492791u)&0xffffffu);
}
static void prepare_dynamic_voxel_transforms(void) {
    if (dynamic_transforms_cached_frame == voxel_render_frame && voxel_render_frame > 0) {
        return;
    }
    dynamic_transforms_cached_frame = voxel_render_frame;

    if (!instancingInitialized) {
        InitInstancing();
    }

    instanceTransformsCount = 0;
    bullet_voxel_count = 0;

    ensure_dynamic_voxels();

    for (int d = 0; d < dynamic_voxel_count; ++d) {
        int i = dynamic_voxels[d];
        Voxel *v = &voxels[i];
        if (!v->simulate || voxel_is_fluid(v)) {
            continue;
        }

        if(clarity_shield_voxel(i))continue;
        // Collect Bullet with Orb Shader
        if (v->isBullet && v->type == 0) {
            if (bullet_voxel_count < MAX_VOXELS) {
                bullet_voxel_indices[bullet_voxel_count++] = i;
            }
            continue;
        }

        if (!v->vgs_active) {
            continue;
        }

        // Use the correct display color (handles beliefs/debug colors)
        Color displayColor = voxel_display_color(v);
        float r = (float)displayColor.r / 255.0f;
        float g = (float)displayColor.g / 255.0f;
        float b = (float)displayColor.b / 255.0f;

        Vector3 p0 = v->particles[0]->pos;
        Vector3 p1 = v->particles[1]->pos; // +X
        Vector3 p2 = v->particles[2]->pos; // +Y
        Vector3 p4 = v->particles[4]->pos; // +Z

        Vector3 xAxis = v_sub(p1, p0);
        Vector3 yAxis = v_sub(p2, p0);
        Vector3 zAxis = v_sub(p4, p0);

        if(v->golemReclaimStart>0){
            float remaining=Clamp(1-(goClock-v->golemReclaimStart)/.25f,0,1);
            xAxis=v_mul(xAxis,remaining);yAxis=v_mul(yAxis,remaining);zAxis=v_mul(zAxis,remaining);
            r=Lerp(.2f,r,remaining);g=Lerp(.9f,g,remaining);b=Lerp(1.f,b,remaining);
        }

        Vector3 center = {0};
        for(int k=0; k<8; ++k) center = v_add(center, v->particles[k]->pos);
        center = v_mul(center, 0.125f);

        if (instanceTransformsCount < instanceTransformsCapacity) {
            float16 *t = &instanceTransforms[instanceTransformsCount++];
            // Column 0: X axis (x, y, z) + Red color
            t->v[0] = xAxis.x;
            t->v[1] = xAxis.y;
            t->v[2] = xAxis.z;
            t->v[3] = r;

            // Column 1: Y axis (x, y, z) + Green color
            t->v[4] = yAxis.x;
            t->v[5] = yAxis.y;
            t->v[6] = yAxis.z;
            t->v[7] = g;

            // Column 2: Z axis (x, y, z) + Blue color
            t->v[8] = zAxis.x;
            t->v[9] = zAxis.y;
            t->v[10] = zAxis.z;
            t->v[11] = b;

            // Column 3: Center position (x, y, z) + 1.0
            t->v[12] = center.x;
            t->v[13] = center.y;
            t->v[14] = center.z;
            t->v[15] = voxel_pattern_key(v->orig_min_gx,v->orig_min_gy,v->orig_min_gz);
        }
    }

    if (netTransport.role == NET_ROLE_CLIENT && netVoxelProxies) {
        for (int i = 0; i < netVoxelProxyCount && instanceTransformsCount < instanceTransformsCapacity; ++i) {
            NetVoxelProxy *proxy = &netVoxelProxies[i];
            float16 *t = &instanceTransforms[instanceTransformsCount++];
            t->v[0] = proxy->x_axis.x;
            t->v[1] = proxy->x_axis.y;
            t->v[2] = proxy->x_axis.z;
            t->v[3] = (float)proxy->color.r / 255.0f;

            t->v[4] = proxy->y_axis.x;
            t->v[5] = proxy->y_axis.y;
            t->v[6] = proxy->y_axis.z;
            t->v[7] = (float)proxy->color.g / 255.0f;

            t->v[8] = proxy->z_axis.x;
            t->v[9] = proxy->z_axis.y;
            t->v[10] = proxy->z_axis.z;
            t->v[11] = (float)proxy->color.b / 255.0f;

            t->v[12] = proxy->center.x;
            t->v[13] = proxy->center.y;
            t->v[14] = proxy->center.z;
            // Remote cosmetic identity stays stable across pose updates.
            t->v[15] = (float)(net_identity_hash(proxy->identity)&0xffffffu);
        }
    }
}

// Draw all voxels via greedy mesh instead of per-voxel raycasting
static void draw_spawn_glass(void) {
    rlDrawRenderBatchActive();
    rlDisableDepthMask();
    for (int c=0;c<voxel_chunk_count;c++) {
        VoxelChunk *chunk=&voxel_chunks[c];
        if (chunk->in_use && chunk->glass.vertexCount)
            DrawMesh(chunk->glass,greedyMaterial,MatrixIdentity());
    }
    rlEnableDepthMask();
}

static void DrawVoxels(Camera3D cam) {
    if (!instancingInitialized) {
        InitInstancing();
    }

    if (meshDirty || (voxel_chunk_count == 0 && voxel_count > 0)) {
        mark_all_chunks_dirty();
        meshDirty = false;
    }
    if (!greedyMaterialInit) {
        greedyMaterial = LoadMaterialDefault();
        greedyMaterial.shader = LoadShader("shaders/voxel_simple.vert", "shaders/voxel_simple.frag");
        greedyMaterialInit = true;
    }

    voxel_ca_bind(greedyMaterial.shader);
    greedyMaterial.maps[MATERIAL_MAP_DIFFUSE].texture=voxel_ca_texture();
    rlDisableBackfaceCulling();

    Matrix matView = rlGetMatrixModelview();
    Matrix matProj = rlGetMatrixProjection();
    Frustum frustum = extract_frustum_from_matrix(MatrixMultiply(matView, matProj));

    for (int c = 0; c < voxel_chunk_count; ++c) {
        VoxelChunk *chunk = &voxel_chunks[c];
        if (!chunk->in_use) continue;
        if (chunk->dirty) rebuild_chunk(chunk);
        if (!chunk->mesh_loaded || chunk->mesh.vertexCount <= 0) continue;
        if (!aabb_in_frustum(chunk->bounds, &frustum)) continue;
        if(worldPeriodic) {
            Vector3 nearest={clampf(cam.position.x,chunk->bounds.min.x,chunk->bounds.max.x),clampf(cam.position.y,chunk->bounds.min.y,chunk->bounds.max.y),clampf(cam.position.z,chunk->bounds.min.z,chunk->bounds.max.z)};
            if(Vector3DistanceSqr(nearest,cam.position)>56*56)continue;
        }
        DrawMesh(chunk->mesh, greedyMaterial, MatrixIdentity());
    }

    // Instanced drawing for dynamic voxels
    prepare_dynamic_voxel_transforms();

    // Draw Bullet with Orb Shader
    for (int b = 0; b < bullet_voxel_count; ++b) {
        int i = bullet_voxel_indices[b];
        Voxel *v = &voxels[i];
        Vector3 center = {0};
        for(int k=0; k<8; ++k) center = v_add(center, v->particles[k]->pos);
        center = v_mul(center, 0.125f);

        Matrix matModel = MatrixTranslate(center.x, center.y, center.z);
        Material mat = LoadMaterialDefault();
        mat.shader = orbShader;
        DrawMesh(sphereMesh, mat, matModel);
    }
    
    if (instanceTransformsCount > 0) {
        DrawVoxelsInstancedFast(voxelMesh, instancedMaterial, instanceTransforms, instanceTransformsCount);
    }
    prepare_shard_transforms();
    DrawShardsInstanced();

    // Add glow shells for type-0 bullets so they read as blue orbs.
    for (int b = 0; b < bullet_voxel_count; ++b) {
        int i = bullet_voxel_indices[b];
        Voxel *v = &voxels[i];
        Vector3 center = { 0 };
        for (int k = 0; k < 8; ++k) {
            center = v_add(center, v->particles[k]->pos);
        }
        center = v_mul(center, 0.125f);
        float core_radius = 0.35f * VOXEL_SIZE;
        float glow_radius = core_radius * 2.2f;
        DrawSphere(center, glow_radius, (Color){ 80, 170, 255, 80 });
        DrawSphere(center, core_radius, (Color){ 120, 200, 255, 220 });
    }

    // Render unglued particles ("no glue") as 3D matte spheres
    particlePosRadiusCount = 0;
    if(debugDrawParticles) {
    Color particleColor = (Color){ 255, 160, 40, 255 };

    for (int i = 0; i < active_particle_count; ++i) {
        Particle *p = active_particles[i];
        if (!p || !p->active || p->inv_mass <= 0.0f || p->glue_count > 0 ||
            (shardParticleStamp && shardParticleStamp[p - particles_pool] == (uint32_t)voxel_render_frame)) {
            continue;
        }
        float radius = (p->radius > 0.0f) ? p->radius : (VOXEL_SIZE * 0.25f);
        if (particlePosRadius && particlePosRadiusCount < particlePosRadiusCapacity) {
            particlePosRadius[particlePosRadiusCount++] = (Vector4){ p->pos.x, p->pos.y, p->pos.z, radius };
        } else {
            DrawSphere(p->pos, radius, particleColor);
        }
    }

    if (particlePosRadiusCount > 0 && particleSphereMesh.vertexCount > 0) {
        DrawParticlesInstancedFast(particleSphereMesh, particleMatteMaterial, particlePosRadius, particlePosRadiusCount, particleColor);
    }

    } // Loose spheres are diagnostic geometry only.
    draw_fluid_particles(cam);

    rlEnableBackfaceCulling();

    if (debugDrawParticles) {
        draw_particle_debug();
    }
    regeneration_draw();
    golem_lab_draw();
}

static Color scale_color(Color c, float scale, unsigned char alpha) {
    Color out = {
        (unsigned char)clampf(c.r * scale, 0.0f, 255.0f),
        (unsigned char)clampf(c.g * scale, 0.0f, 255.0f),
        (unsigned char)clampf(c.b * scale, 0.0f, 255.0f),
        alpha
    };
    return out;
}

static Texture2D worldFloorTexture = { 0 };
static Texture2D worldWallTexture = { 0 };
static Texture2D worldSpaceTexture = { 0 };
static Model worldFloorModel = { 0 };
static Model worldWallModel = { 0 };
static Model worldCeilingModel = { 0 };
static bool worldVisualsReady = false;

static void draw_crack_branch(Image *img, Color crack, int size,
                              float x, float y, float angle, float len, int depth) {
    if (!img || depth <= 0 || len < 1.0f) {
        return;
    }
    int steps = (int)fmaxf(3.0f, len / 2.0f);
    for (int s = 0; s < steps; ++s) {
        float seg_len = fmaxf(1.0f, len * 0.12f);
        float jitter = ((float)GetRandomValue(-30, 30)) * DEG2RAD;
        float ang = angle + jitter;
        float jag = (float)GetRandomValue(-2, 2);
        int x2 = (int)roundf(x + cosf(ang) * seg_len + jag);
        int y2 = (int)roundf(y + sinf(ang) * seg_len - jag);
        if (x2 < 0) x2 = 0;
        if (y2 < 0) y2 = 0;
        if (x2 > size - 1) x2 = size - 1;
        if (y2 > size - 1) y2 = size - 1;
        ImageDrawLine(img, (int)x, (int)y, x2, y2, crack);

        if (depth > 1 && GetRandomValue(0, 100) < 35) {
            float branch_angle = angle + ((GetRandomValue(0, 1) == 0) ? 1.0f : -1.0f) * 0.9f;
            float branch_len = len * 0.5f;
            draw_crack_branch(img, crack, size,
                              (float)x2, (float)y2, branch_angle, branch_len, depth - 1);
        }

        x = (float)x2;
        y = (float)y2;
        angle += ((float)GetRandomValue(-45, 45)) * DEG2RAD;
    }
}

static Image make_floor_cracked_grid_image(int size, float world_units_per_texture) {
    Image img = GenImageColor(size, size, (Color){ 170, 170, 170, 255 });
    int grid_px = (int)roundf((VOXEL_SIZE / world_units_per_texture) * (float)size);
    if (grid_px < 2) {
        grid_px = 2;
    }
    Color grid = (Color){ 25, 25, 25, 255 };
    for (int x = 0; x < size; x += grid_px) {
        ImageDrawLine(&img, x, 0, x, size - 1, grid);
    }
    for (int y = 0; y < size; y += grid_px) {
        ImageDrawLine(&img, 0, y, size - 1, y, grid);
    }

    Color crack = (Color){ 15, 15, 15, 255 };
    int crack_count = size / 24;
    if (crack_count < 8) {
        crack_count = 8;
    }
    for (int c = 0; c < crack_count; ++c) {
        float angle = (float)GetRandomValue(0, 359) * DEG2RAD;
        float x = (float)GetRandomValue(0, size - 1);
        float y = (float)GetRandomValue(0, size - 1);
        float base_len = (float)GetRandomValue(size / 10, size / 6);
        draw_crack_branch(&img, crack, size, x, y, angle, base_len, 4);
    }
    return img;
}

static Image make_space_image(int size) {
    Image img = GenImageColor(size, size, (Color){ 6, 8, 16, 255 });
    int star_count = (size * size) / 700;
    if (star_count < 200) {
        star_count = 200;
    }
    for (int i = 0; i < star_count; ++i) {
        int x = GetRandomValue(0, size - 1);
        int y = GetRandomValue(0, size - 1);
        int r = GetRandomValue(1, 2);
        unsigned char bright = (unsigned char)GetRandomValue(160, 255);
        Color star = (Color){ bright, bright, (unsigned char)(bright + 5), 255 };
        ImageDrawCircle(&img, x, y, r, star);
        if (GetRandomValue(0, 100) < 20) {
            Color glow = (Color){ bright, bright, 255, 90 };
            ImageDrawCircle(&img, x, y, r + 2, glow);
        }
    }

    int nebula_count = 4;
    for (int n = 0; n < nebula_count; ++n) {
        int cx = GetRandomValue(0, size - 1);
        int cy = GetRandomValue(0, size - 1);
        int radius = GetRandomValue(size / 22, size / 14);
        Color base = (Color){ 35, (unsigned char)GetRandomValue(60, 110), 150, 100 };
        for (int r = radius; r > 0; r -= 4) {
            float t = (float)r / (float)radius;
            Color c = base;
            c.a = (unsigned char)roundf((float)base.a * t * 0.28f);
            ImageDrawCircle(&img, cx, cy, r, c);
        }
    }

    int galaxy_count = 4;
    for (int g = 0; g < galaxy_count; ++g) {
        float angle = (float)GetRandomValue(0, 359) * DEG2RAD;
        int cx = GetRandomValue(0, size - 1);
        int cy = GetRandomValue(0, size - 1);
        int steps = GetRandomValue(size / 6, size / 3);
        for (int s = 0; s < steps; ++s) {
            float t = (float)s / (float)steps;
            float radius = t * (float)(size / 4);
            float swirl = angle + t * 6.0f;
            int x = (int)roundf((float)cx + cosf(swirl) * radius);
            int y = (int)roundf((float)cy + sinf(swirl) * radius);
            if (x < 0 || x >= size || y < 0 || y >= size) {
                continue;
            }
            Color dust = (Color){ 120, 140, 200, (unsigned char)roundf(140.0f * (1.0f - t)) };
            ImageDrawCircle(&img, x, y, 2, dust);
        }
    }

    return img;
}

static void scale_mesh_texcoords(Mesh *mesh, float scale_u, float scale_v) {
    if (!mesh || !mesh->texcoords) {
        return;
    }
    for (int i = 0; i < mesh->vertexCount; ++i) {
        mesh->texcoords[i * 2 + 0] *= scale_u;
        mesh->texcoords[i * 2 + 1] *= scale_v;
    }
}

static float worldVisualsHalfSize=20.0f;
static void init_world_visuals(void) {
    if (worldVisualsReady) {
        return;
    }
    worldVisualsHalfSize=FLOOR_SIZE;
    float floor_span = FLOOR_SIZE * 2.0f;
    float floor_repeat = 12.0f;
    float world_units_per_texture = floor_span / floor_repeat;
    Image floor_img = make_floor_cracked_grid_image(512, world_units_per_texture);
    worldFloorTexture = LoadTextureFromImage(floor_img);
    UnloadImage(floor_img);
    SetTextureWrap(worldFloorTexture, TEXTURE_WRAP_REPEAT);

    Image space_img = make_space_image(512);
    worldSpaceTexture = LoadTextureFromImage(space_img);
    UnloadImage(space_img);
    SetTextureWrap(worldSpaceTexture, TEXTURE_WRAP_REPEAT);

    Image grid = GenImageChecked(256, 256, 16, 16,
                                 (Color){ 70, 70, 70, 255 },
                                 (Color){ 90, 90, 90, 255 });
    worldWallTexture = LoadTextureFromImage(grid);
    UnloadImage(grid);
    SetTextureWrap(worldWallTexture, TEXTURE_WRAP_REPEAT);

    Mesh floor_mesh = GenMeshPlane(floor_span, floor_span, 10, 10);
    scale_mesh_texcoords(&floor_mesh, floor_repeat, floor_repeat);
    UploadMesh(&floor_mesh, false);
    worldFloorModel = LoadModelFromMesh(floor_mesh);
    worldFloorModel.materials[0].maps[MATERIAL_MAP_DIFFUSE].texture = worldFloorTexture;

    float wall_height = FLOOR_SIZE * 2.0f;
    Mesh wall_mesh = GenMeshPlane(floor_span, wall_height, 10, 10);
    scale_mesh_texcoords(&wall_mesh, 12.0f, 8.0f);
    UploadMesh(&wall_mesh, false);
    worldWallModel = LoadModelFromMesh(wall_mesh);
    worldWallModel.materials[0].maps[MATERIAL_MAP_DIFFUSE].texture = worldWallTexture;

    Mesh ceiling_mesh = GenMeshPlane(floor_span, floor_span, 10, 10);
    scale_mesh_texcoords(&ceiling_mesh, floor_repeat, floor_repeat);
    UploadMesh(&ceiling_mesh, false);
    worldCeilingModel = LoadModelFromMesh(ceiling_mesh);
    worldCeilingModel.materials[0].maps[MATERIAL_MAP_DIFFUSE].texture = worldSpaceTexture;

    worldVisualsReady = true;
}

// Share the original generated stars, nebulae and galaxies with the distant sky.
static Texture2D generated_space_texture(void) {
    init_world_visuals();
    return worldSpaceTexture;
}

static void draw_world_surfaces(void) {
    init_world_visuals();
    float scale=FLOOR_SIZE/worldVisualsHalfSize;
    DrawModel(worldFloorModel, (Vector3){ 0.0f, 0.0f, 0.0f }, scale, WHITE);

    if(worldPeriodic)return;
    float wall_height = FLOOR_SIZE * 2.0f;
    float wall_y = wall_height * 0.5f;
    float wall_offset = FLOOR_SIZE;
    DrawModelEx(worldWallModel, (Vector3){ 0.0f, wall_y, wall_offset },
                (Vector3){ 1.0f, 0.0f, 0.0f }, -90.0f, (Vector3){ scale, scale, scale }, WHITE);
    DrawModelEx(worldWallModel, (Vector3){ 0.0f, wall_y, -wall_offset },
                (Vector3){ 1.0f, 0.0f, 0.0f }, 90.0f, (Vector3){ scale, scale, scale }, WHITE);
    DrawModelEx(worldWallModel, (Vector3){ wall_offset, wall_y, 0.0f },
                (Vector3){ 0.0f, 0.0f, 1.0f }, 90.0f, (Vector3){ scale, scale, scale }, WHITE);
    DrawModelEx(worldWallModel, (Vector3){ -wall_offset, wall_y, 0.0f },
                (Vector3){ 0.0f, 0.0f, 1.0f }, -90.0f, (Vector3){ scale, scale, scale }, WHITE);

    DrawModelEx(worldCeilingModel, (Vector3){ 0.0f, wall_height, 0.0f },
                (Vector3){ 1.0f, 0.0f, 0.0f }, 180.0f, (Vector3){ scale, scale, scale }, WHITE);
}

static void shutdown_world_visuals(void) {
    camp_shutdown();
    duck_renderer_shutdown();
    aim_shutdown();
    periodic_visuals_shutdown();
    voxel_ca_shutdown();
    if (!worldVisualsReady) {
        return;
    }
    UnloadModel(worldFloorModel);
    UnloadModel(worldWallModel);
    UnloadModel(worldCeilingModel);
    UnloadTexture(worldFloorTexture);
    UnloadTexture(worldWallTexture);
    UnloadTexture(worldSpaceTexture);
    worldFloorModel = (Model){ 0 };
    worldWallModel = (Model){ 0 };
    worldCeilingModel = (Model){ 0 };
    worldFloorTexture = (Texture2D){ 0 };
    worldWallTexture = (Texture2D){ 0 };
    worldSpaceTexture = (Texture2D){ 0 };
    worldVisualsReady = false;
}

static Color player_palette_color(int index) {
    static const Color palette[MAX_PLAYERS] = {
        { 255, 70, 70, 255 },
        { 70, 235, 120, 255 },
        { 70, 160, 255, 255 },
        { 255, 210, 70, 255 }
    };
    if (index < 0 || index >= MAX_PLAYERS) {
        return (Color){ 200, 200, 200, 255 };
    }
    return palette[index];
}

static bool player_tether_visual_target(int player_index, Vector3 *out_target) {
    if (!out_target || player_index < 0 || player_index >= activePlayers) return false;
    Player *p = &players[player_index];
    if (netTransport.role == NET_ROLE_CLIENT) {
        if (!p->netTetherVisualActive) return false;
        *out_target = p->netTetherVisualTarget;
        *out_target=world_image(*out_target,p->pos);return true;
    }
    if(p->actorGrappleTarget>0 && p->actorGrappleTarget<=activePlayers){*out_target=world_image(players[p->actorGrappleTarget-1].pos,p->pos);return true;}
    if(goCombatEnabled&&player_index<MAX_PLAYERS&&goDrainPart[player_index]>=0){*out_target=go_part_center(goDrainPart[player_index]);return true;}
    if(p->drainTarget>0 && p->drainTarget<=activePlayers){*out_target=world_image(players[p->drainTarget-1].pos,p->pos);return true;}
    if (!p->tetherHolding || !resolve_tether_voxel(p)) return false;
    if (p->tetherVoxel < 0 || p->tetherVoxel >= voxel_count) return false;
    if (p->goldTetherHolding) {
        *out_target = tetherComByPlayer[player_index];
        *out_target=world_image(*out_target,p->pos);return true;
    }
    Voxel *v = &voxels[p->tetherVoxel];
    int face = p->tetherFace;
    if (face >= 0 && face < 6) {
        Vector3 face_center = { 0.0f, 0.0f, 0.0f };
        int count = 0;
        for (int c = 0; c < 4; ++c) {
            int corner = face_corner_indices[face][c];
            if (v->particles[corner]) {
                face_center = v_add(face_center, v->particles[corner]->pos);
                count++;
            }
        }
        if (count == 4) {
            *out_target = v_mul(face_center, 0.25f);
            *out_target=world_image(*out_target,p->pos);return true;
        }
    }
    *out_target = v->pos;
    *out_target=world_image(*out_target,p->pos);return true;
}

#include "tether_grapple.inc"

static int drawViewPlayerIndex = -1;
static float weaponViewAspect = 1.0f;
static bool drawWeaponModels;
static bool weaponFrameSampled;
static float weaponFrameTime;
static WeaponMeleePose weaponMeleeSamples[MAX_COMBATANTS];
static WeaponKind weaponKindSamples[MAX_COMBATANTS];

static WeaponKind player_weapon_kind(const Player *p) {
    int i=-1;for(int n=0;n<MAX_COMBATANTS;n++)if(p==&players[n]){i=n;break;}
    if(fp_carrier(i))return (WeaponKind)fp_carrier_visual(i);
    if(i>=0 && i<MAX_PLAYERS && equipment[i].initialized && !is_player_bot(i)){
        if(eq_gun(i)==EQ_BLADE && p->meleeSwingActive)return WEAPON_SWORD;
        if(equipment[i].buildHeld || equipment[i].buildTime>0 || weaponVisuals[i].deployment>0)return WEAPON_REINFORCED_BUILDER;
        return eqGuns[eq_gun(i)].visual;
    }
    return p->dynamicShotActive ? WEAPON_DYNAMIC_LAUNCHER : WEAPON_STANDARD;
}

static WeaponMeleePose player_weapon_melee_sample(const Player *p, float now) {
    float progress = p->respawn_timer > 0 ? -1 : melee_anim_progress(p, now);
    int slot=-1;for(int n=0;n<MAX_COMBATANTS;n++)if(p==&players[n]){slot=n;break;}
    WeaponMeleePose sample = { .progress = progress,.sword_direction=slot>=0&&slot<MAX_COMBATANTS?swordDirection[slot]:0 };
    if (progress >= 0 && progress <= 1) {
        float fraction = melee_reach_fraction(progress);
        sample.strike_endpoint = v_add(melee_swing_origin(p, fraction),
            v_mul(melee_swing_direction(p, fraction), MELEE_RANGE * fraction));
    }
    return sample;
}

static WeaponPose player_weapon_pose(int player_index, bool first_person) {
    Player *p = &players[player_index];
    Vector3 forward = player_forward(p);
    Vector3 right = v_norm(v_cross(forward, (Vector3){0,1,0}));
    Vector3 up = v_norm(v_cross(right, forward));
    float now = weaponFrameSampled ? weaponFrameTime : (float)GetTime();
    WeaponMeleePose melee = weaponFrameSampled ? weaponMeleeSamples[player_index] :
                                               player_weapon_melee_sample(p, now);
    WeaponKind kind = weaponFrameSampled ? weaponKindSamples[player_index] : player_weapon_kind(p);
    WeaponPose pose=weapon_pose(kind, p->pos, forward, right, up, first_person, weaponViewAspect, &melee,
                       weapon_shot_amount(&weaponVisuals[player_index], now));
    if(!first_person && player_uses_rat(player_index)) {
        // Fit the authored gun to the small rat. Gameplay rays and held-voxel targets
        // never use this display transform; melee keeps its actual strike endpoint.
        Vector3 originalHeel=pose.grip_heel;
        Matrix scale=MatrixMultiply(MatrixTranslate(-p->pos.x,-p->pos.y,-p->pos.z),MatrixScale(.42f*CHARACTER_MODEL_SCALE,.42f*CHARACTER_MODEL_SCALE,.42f*CHARACTER_MODEL_SCALE));
        scale=MatrixMultiply(scale,MatrixTranslate(p->pos.x,p->pos.y,p->pos.z));
        pose.transform=MatrixMultiply(pose.transform,scale);
        pose.muzzle=Vector3Transform(pose.muzzle,scale);
        pose.grip_heel=Vector3Transform(pose.grip_heel,scale);
        if(kind!=WEAPON_SWORD && melee.progress>=0 && melee.progress<=1) {
            float enter=clampf(melee.progress/WEAPON_MELEE_ACTIVE_START,0,1);
            float exit=clampf((1-melee.progress)/(1-WEAPON_MELEE_ACTIVE_END),0,1);
            float amount=enter*enter*(3-2*enter)*exit*exit*(3-2*exit);
            Vector3 correction=v_mul(v_sub(originalHeel,pose.grip_heel),amount);
            pose.transform.m12+=correction.x;pose.transform.m13+=correction.y;pose.transform.m14+=correction.z;
            pose.muzzle=v_add(pose.muzzle,correction);pose.grip_heel=v_add(pose.grip_heel,correction);
        }
    }
    if(player_index<MAX_PLAYERS && aimStates[player_index].blend>0){
        float a=aimStates[player_index].blend;
        Vector3 offset=v_add(v_mul(right,-.10f*a),v_mul(up,.035f*a));
        if(first_person && eq_gun(player_index)==EQ_RAIL)offset=v_add(offset,v_mul(up,-1.5f*a*a));
        pose.transform.m12+=offset.x;pose.transform.m13+=offset.y;pose.transform.m14+=offset.z;pose.muzzle=v_add(pose.muzzle,offset);pose.grip_heel=v_add(pose.grip_heel,offset);
    }
    if(player_index<MAX_PLAYERS && equipment[player_index].switchTime>0){
        Vector3 dip=v_mul(up,-.45f*sinf(PI*equipment[player_index].switchTime/eqSwitchSeconds));
        pose.transform.m12+=dip.x;pose.transform.m13+=dip.y;pose.transform.m14+=dip.z;
        pose.muzzle=v_add(pose.muzzle,dip);pose.grip_heel=v_add(pose.grip_heel,dip);
    }
    // Beams render with the world camera while the gun keeps its 60-degree
    // projection. Reproject the cosmetic muzzle so both meet on screen.
    if(first_person && player_index<MAX_PLAYERS){
        Vector3 delta=v_sub(pose.muzzle,p->pos);
        Vector3 axial=v_mul(forward,v_dot(delta,forward));
        pose.muzzle=v_add(p->pos,v_add(axial,v_mul(v_sub(delta,axial),aim_scale(player_index))));
    }
    return pose;
}

static bool player_has_gun(int player_index) {
    if(fp_carrier(player_index) && players[player_index].respawn_timer<=0)return true;
    return players[player_index].respawn_timer <= 0 &&
           players[player_index].enemyType == ENEMY_TYPE_STANDARD;
}

static void draw_player_weapon(int player_index, Vector3 eye, bool first_person, WeaponRenderPass pass) {
    if (go_combat_actor(player_index) || !player_has_gun(player_index)) return;
    Player *p = &players[player_index];
    weapon_draw(player_weapon_pose(player_index, first_person), &weaponVisuals[player_index],
                eye, weaponFrameSampled ? weaponFrameTime : (float)GetTime(),
                p->goldTetherCharged || p->goldTetherHolding || p->netGoldTetherVisualActive, pass);
}

static void draw_remote_weapon_glass(int view_player, Vector3 eye) {
    int order[MAX_COMBATANTS], count = 0;
    float distances[MAX_COMBATANTS];
    for (int p = 0; p < activePlayers; ++p) {
        if (p == view_player || !player_has_gun(p) || !periodic_visible(players[p].pos,3)) continue;
        WeaponPose pose = player_weapon_pose(p, false);
        if (pose.kind != WEAPON_DYNAMIC_LAUNCHER) continue;
        Vector3 chamber = Vector3Transform((Vector3){0,.23f,.20f}, pose.transform);
        float distance = v_dot(v_sub(chamber, eye), v_sub(chamber, eye));
        int at = count++;
        while (at > 0 && distances[at-1] < distance) {
            order[at] = order[at-1]; distances[at] = distances[at-1]; --at;
        }
        order[at] = p; distances[at] = distance;
    }
    for (int at = 0; at < count; ++at) draw_player_weapon(order[at], eye, false, WEAPON_GLASS);
}

static void draw_player_tether_world(int player_index) {
    Vector3 center;
    if (!player_tether_visual_target(player_index, &center)) return;
    Vector3 hand = player_tether_hold_position(&players[player_index]);
    if (drawWeaponModels && player_has_gun(player_index)) {
        hand = player_weapon_pose(player_index, player_index == drawViewPlayerIndex).muzzle;
    }
    float tether_radius = 0.05f;
    if(players[player_index].drainTarget || players[player_index].netDrainVisualActive){
        int target=players[player_index].drainTarget-1;
        bool idle=goCombatEnabled&&player_index<MAX_PLAYERS&&goDrainPart[player_index]>=0?goShields[goDrainPart[player_index]].value<=0:target>=0&&target<activePlayers?(players[target].matter<=(players[target].enemyType==ENEMY_TYPE_FOUNDRY?1:0)):players[player_index].netDrainIdle;
        weapon_draw_drain_state(hand,center,weaponFrameTime,!idle);return;
    }
    bool gold = players[player_index].goldTetherHolding ||
                players[player_index].netGoldTetherVisualActive;
    DrawCylinderEx(hand, center, tether_radius * 1.6f, tether_radius * 1.6f, 6,
                   gold ? (Color){ 255, 185, 35, 100 } : (Color){ 80, 170, 255, 80 });
    DrawCylinderEx(hand, center, tether_radius, tether_radius, 6,
                   gold ? (Color){ 255, 220, 85, 240 } : (Color){ 120, 200, 255, 220 });
    DrawSphere(center, 0.08f,
               gold ? (Color){ 255, 205, 55, 210 } : (Color){ 80, 170, 255, 180 });
}

static Color player_face_contrast_color(Color base)
{
    float lum = 0.299f * (float)base.r + 0.587f * (float)base.g + 0.114f * (float)base.b;
    return (lum > 110.0f) ? (Color){ 20, 16, 14, 255 } : (Color){ 245, 236, 210, 255 };
}

static void draw_player_face(const Player *p, Vector3 render_pos, float body_size, Color base)
{
    Vector3 forward = player_forward(p);
    forward.y = 0.0f;
    if (v_length(forward) < 1e-3f) {
        forward = (Vector3){ 0.0f, 0.0f, -1.0f };
    } else {
        forward = v_norm(forward);
    }
    Vector3 right = v_cross(forward, (Vector3){ 0.0f, 1.0f, 0.0f });
    if (v_length(right) < 1e-3f) {
        right = (Vector3){ 1.0f, 0.0f, 0.0f };
    } else {
        right = v_norm(right);
    }
    float s = body_size;
    float half = s * 0.5f;
    Color fc = player_face_contrast_color(base);
    float face_out = half * 1.42f + 0.05f * s;
    Vector3 face = v_add(render_pos, v_mul(forward, face_out));
    Vector3 eye_l = v_add(face, v_add(v_mul(right, -0.16f * s), (Vector3){ 0.0f, 0.12f * s, 0.0f }));
    Vector3 eye_r = v_add(face, v_add(v_mul(right, 0.16f * s), (Vector3){ 0.0f, 0.12f * s, 0.0f }));
    rlPushMatrix();
    rlTranslatef(eye_l.x, eye_l.y, eye_l.z);
    rlRotatef(p->yaw, 0.0f, 1.0f, 0.0f);
    DrawCube((Vector3){ 0 }, 0.16f * s, 0.035f * s, 0.03f * s, fc);
    rlPopMatrix();
    rlPushMatrix();
    rlTranslatef(eye_r.x, eye_r.y, eye_r.z);
    rlRotatef(p->yaw, 0.0f, 1.0f, 0.0f);
    DrawCube((Vector3){ 0 }, 0.16f * s, 0.035f * s, 0.03f * s, fc);
    rlPopMatrix();
    Vector3 mouth = v_add(face, (Vector3){ 0.0f, -0.10f * s, 0.0f });
    rlPushMatrix();
    rlTranslatef(mouth.x, mouth.y, mouth.z);
    rlRotatef(p->yaw, 0.0f, 1.0f, 0.0f);
    DrawCube((Vector3){ 0.0f, 0.06f * s, 0.0f }, 0.18f * s, 0.035f * s, 0.03f * s, fc);
    DrawCube((Vector3){ -0.072f * s, -0.02f * s, 0.0f }, 0.035f * s, 0.12f * s, 0.03f * s, fc);
    DrawCube((Vector3){ 0.072f * s, -0.02f * s, 0.0f }, 0.035f * s, 0.12f * s, 0.03f * s, fc);
    rlPopMatrix();
}

static CharacterPose characterSamples[MAX_COMBATANTS];
static CharacterSupport character_ground_query(Vector3 sole,void *context) {
    int slot=(int)(intptr_t)context;
    CharacterSupport support={0};
    if((worldPeriodic || (fabsf(sole.x)<=FLOOR_SIZE && fabsf(sole.z)<=FLOOR_SIZE)) && fabsf(sole.y)<=.125f)
        support=(CharacterSupport){.valid=true,.height=0};
    Ray ray={{sole.x,sole.y+.125f,sole.z},{0,-1,0}};VoxelHit hit;
    if(first_voxel_hit_detailed_ex(ray,.25f,-1,false,slot,&hit) && hit.normal.y>.5f) {
        float height=ray.position.y-hit.t;
        if(!support.valid || height>support.height) support=(CharacterSupport){true,height,voxels[hit.id].identity,world_image(voxels[hit.id].pos,sole)};
    }
    return support;
}

static void sample_character(int i,float now) {
    Player *p=&players[i];
    bool down=gameMode==GAME_MODE_FIREFIGHT && combatantLife[i]==LIFE_DOWNED;
    CharacterPose pose=character_pose(down?p->death_pos:p->pos,p->yaw,p->pitch,
        sqrtf(p->vel.x*p->vel.x+p->vel.z*p->vel.z),p->onGround,down,player_palette_color(i),now);
    if(player_uses_rat(i)) {
        float dt=characterSampleTime[i]>0?fmaxf(0,now-characterSampleTime[i]):0;
        if(p->respawn_timer>0 || down)characterAnimations[i].initialized=false;
        CharacterAnimation *animation=&characterAnimations[i];
        if(worldPeriodic && animation->initialized) {
            Vector3 shift=v_sub(world_image(animation->previous,pose.position),animation->previous);
            animation->previous=v_add(animation->previous,shift);
            for(int foot=0;foot<2;foot++) {
                animation->soles[foot]=v_add(animation->soles[foot],shift);
                animation->swingStart[foot]=v_add(animation->swingStart[foot],shift);
                animation->landingStart[foot]=v_add(animation->landingStart[foot],shift);
                animation->support[foot].origin=v_add(animation->support[foot].origin,shift);
            }
        }
        character_animate(animation,&pose,dt,character_ground_query,(void*)(intptr_t)i);
        characterSampleTime[i]=now;
        if(down) {
            Ray ray={{p->death_pos.x,p->death_pos.y+.1f,p->death_pos.z},{0,-1,0}};VoxelHit hit;
            float surface=0;
            if(first_voxel_hit_detailed_ex(ray,2,-1,false,i,&hit) && hit.normal.y>.5f)surface=ray.position.y-hit.t;
            pose.position.y=surface+BASE_EYE_HEIGHT;
        }
    }
    if(p->isExposed) {pose.effect=RED;pose.effectAmount=.45f+.2f*sinf(now*6);}
    else if(p->invuln_timer>0 || p->dynamicShotActive) {pose.effect=GOLD;pose.effectAmount=.3f+.15f*sinf(now*6);}
    else if(p->matter_flash_timer>0) {pose.effect=pose.gear;pose.effectAmount=clampf(p->matter_flash_timer/.2f,0,1);}
    if(i<MAX_PLAYERS && equipment[i].shieldRegenerating && !down && p->respawn_timer<=0 && p->matter_flash_timer<=0 && p->invuln_timer<=0){pose.effect=SKYBLUE;pose.effectAmount=.12f+.08f*sinf(now*7);}
    characterSamples[i]=pose;
}
static void draw_rat_world(int i,bool emission) {
    if(!weaponFrameSampled) sample_character(i,(float)GetTime());
    character_draw(characterSamples[i],emission);
    if(characterSamples[i].downed) return;
    if(drawWeaponModels && player_has_gun(i)) {
        WeaponPose weapon=player_weapon_pose(i,false);
        character_draw_paws(weapon,player_palette_color(i),emission);
        if(!emission) for(int side=-1;side<=1;side+=2) {
            Vector3 f=player_forward(&players[i]);f.y=0;f=v_norm(f);
            Vector3 right=v_cross(f,(Vector3){0,1,0});
            Vector3 shoulder=Vector3Transform((Vector3){side*.17f,.11f,0},character_body_transform(characterSamples[i]));
            Vector3 hand=Vector3Transform(weapon.kind==WEAPON_SWORD?(side>0?(Vector3){.09f,0,.43f}:(Vector3){-.09f,0,.68f}):side>0?(Vector3){.17f,-.67f,.40f}:
                (Vector3){-.36f,-.33f,weapon.kind==WEAPON_DYNAMIC_LAUNCHER?-.55f:-.30f},weapon.transform);
            character_draw_arm(shoulder,hand,player_palette_color(i));
        }
    } else if(!emission) {
        for(int side=-1;side<=1;side+=2) {
            Matrix root=character_body_transform(characterSamples[i]);
            Vector3 shoulder=Vector3Transform((Vector3){side*.17f,.11f,0},root);
            Vector3 hand=Vector3Transform((Vector3){side*.18f,.02f,-.16f},root);
            if(side>0 && players[i].meleeSwingActive) hand=weaponMeleeSamples[i].strike_endpoint;
            character_draw_arm(shoulder,hand,player_palette_color(i));
        }
    }
}
static void draw_rat_visors(int viewPlayer,Vector3 eye) {
    int order[MAX_PLAYERS],count=0;float distances[MAX_PLAYERS];
    for(int i=0;i<activePlayers;i++) {
        if(!periodic_visible(players[i].pos,3) || i==viewPlayer || !player_uses_rat(i) || (players[i].respawn_timer>0 && !characterSamples[i].downed)) continue;
        float distance=Vector3DistanceSqr(characterSamples[i].position,eye);int at=count++;
        while(at>0 && distances[at-1]<distance) {order[at]=order[at-1];distances[at]=distances[at-1];at--;}
        order[at]=i;distances[at]=distance;
    }
    for(int i=0;i<count;i++) character_draw_visor(characterSamples[order[i]]);
}
static void draw_players(void) {
    enemy_draw();
    for (int i = 0; i < activePlayers; i++) {
        if(go_combat_actor(i))continue;
        Player *p = &players[i];
        if(!periodic_visible(p->respawn_timer>0?p->death_pos:p->pos,4))continue;
        if(gameMode==GAME_MODE_FIREFIGHT && i<firefightHumans && combatantLife[i]==LIFE_DOWNED) {
            if(player_uses_rat(i)) { if(i!=drawViewPlayerIndex) draw_rat_world(i,false); }
            else DrawCube(p->death_pos,.9f,.3f,.9f,GOLD);
            DrawCubeWires(v_add(p->death_pos,(Vector3){0,1,0}),.4f,.4f,.4f,GOLD);
        }
        if(gameMode==GAME_MODE_FIREFIGHT && i>=MAX_PLAYERS && p->respawn_timer<=0 && firefightWaveEnemiesRemaining<=3 && ffCleanupTimer>=20)
            DrawCubeWires(v_add(p->pos,(Vector3){0,1.5f,0}),.5f,.5f,.5f,GOLD);
        if (p->respawn_timer > 0.0f) {
            continue;
        }
        if(player_uses_rat(i)) {
            if(i!=drawViewPlayerIndex) {
                draw_rat_world(i,false);
                if(drawWeaponModels) draw_player_weapon(i,players[i].pos,false,WEAPON_COLOR);
            }
            if(i==drawViewPlayerIndex && !drawWeaponModels && p->meleeSwingActive) {
                float progress=melee_anim_progress(p,weaponFrameTime);
                if(progress>=0 && progress<=1) {
                    float reach=melee_reach_fraction(progress);
                    Vector3 start=melee_swing_origin(p,reach);
                    character_draw_arm(start,v_add(start,v_mul(melee_swing_direction(p,reach),MELEE_RANGE*reach)),player_palette_color(i));
                }
            }
            draw_player_tether_world(i);
            continue;
        }
        float body_size = p->enemyType==ENEMY_TYPE_FOUNDRY?1.5f:(p->enemyType == ENEMY_TYPE_SWARMER) ? (PLAYER_SIZE * 0.5f) : PLAYER_SIZE;
        Color base = player_palette_color(i);
        if(enemy_is_special(i)) base=enemy_color(p->enemyType);
        if (p->enemyType == ENEMY_TYPE_SWARMER) {
            base = (Color){ 235, 70, 45, 255 };
            DrawCube(v_add(p->pos,(Vector3){0,.25f,0}),.55f,.08f,.55f,YELLOW);
        } else if (p->enemyType == ENEMY_TYPE_GOLIATH) {
            base = (Color){ 35, 38, 48, 255 };
        }
        Color base_dark = scale_color(base, 0.75f, 255);
        Vector3 render_pos = p->pos;
        if (p->enemyType == ENEMY_TYPE_SWARMER) {
            render_pos.y += sinf((float)GetTime() * 22.0f) * 0.03f;
        }
        DrawCube(render_pos, body_size, body_size, body_size, base);
        DrawCubeWires(render_pos, body_size, body_size, body_size, base_dark);
        if (drawWeaponModels && i != drawViewPlayerIndex && !enemy_is_special(i)) {
            Vector3 eye = drawViewPlayerIndex >= 0 ? players[drawViewPlayerIndex].pos : p->pos;
            draw_player_weapon(i, eye, false, WEAPON_COLOR);
        }
        if (i != drawViewPlayerIndex) {
            draw_player_face(p, render_pos, body_size, base);
        }
        if (p->enemyType == ENEMY_TYPE_GOLIATH) {
            float pulse = 0.5f + 0.5f * sinf((float)GetTime() * 5.0f);
            Color coreEnergy = (Color){ 255, 90, 30, (unsigned char)(140 + 80 * pulse) };
            DrawCubeWires(render_pos, body_size * 0.8f, body_size * 0.8f, body_size * 0.8f, coreEnergy);
        }
        if (p->enemyType != ENEMY_TYPE_SWARMER) {
            if (!drawWeaponModels || !player_has_gun(i)) draw_melee_arm_world(i);
            draw_player_tether_world(i);
        }
        bool enemyShell=gameMode==GAME_MODE_FIREFIGHT && i>=MAX_PLAYERS;
        if(enemyShell) {
            float ratio=p->matter/player_max_matter(p);
            if(p->enemyType==ENEMY_TYPE_FOUNDRY && enemySpecial[i].coreMax>0) {
                EnemySpecialState *boss=&enemySpecial[i];
                ratio=enemy_core_open(i)?boss->coreHealth/boss->coreMax:(boss->lostMask?.5f:1);
            }
            bool depleted=p->isExposed || ratio<=0;
            if(p->enemyType==ENEMY_TYPE_FOUNDRY && enemySpecial[i].coreMax>0)
                depleted=enemy_core_open(i);
            float hit=clampf(p->matter_flash_timer/.2f,0,1);
            Vector3 extent={body_size+.12f,body_size+.12f,body_size+.12f};
            Vector3 shellCenter=render_pos;
            // Extend the body shell over each chassis' distinctive silhouette.
            if(p->enemyType==ENEMY_TYPE_SCRAPPER){extent.z+=.24f;shellCenter.z+=.12f;}
            if(p->enemyType==ENEMY_TYPE_SAPPER || p->enemyType==ENEMY_TYPE_LOBBER){
                extent.y+=.4f;shellCenter.y+=.2f;
            }
            if(p->enemyType==ENEMY_TYPE_ANCHOR){extent.y+=.65f;shellCenter.y+=.325f;}
            rlDrawRenderBatchActive();rlDisableDepthMask();
            if(depleted) draw_depleted_box(shellCenter,extent);
            else {
                Color tint=durability_color(ratio);
                DrawCubeV(shellCenter,extent,Fade(tint,.09f));
                DrawCubeWiresV(shellCenter,extent,Fade(tint,.32f+.45f*hit));
            }
            rlDrawRenderBatchActive();rlEnableDepthMask();
        }
        if (!enemyShell && p->matter_flash_timer > 0.0f && !p->isExposed && p->matter > 0.0f) {
            float flash = clampf(p->matter_flash_timer / 0.2f, 0.0f, 1.0f);
            float pulse = 0.5f + 0.5f * sinf((float)GetTime() * 8.0f);
            unsigned char alpha = (unsigned char)clampf(80.0f + 120.0f * flash * pulse, 60.0f, 210.0f);
            Color shield_color = base;
            shield_color.a = alpha;
            DrawCube(render_pos, body_size + 0.2f, body_size + 0.2f, body_size + 0.2f, shield_color);
            DrawCubeWires(render_pos, body_size + 0.2f, body_size + 0.2f, body_size + 0.2f,
                          Fade(shield_color, 0.8f));
        }
        if (!enemyShell && p->isExposed) {
            float pulse = 0.5f + 0.5f * sinf((float)GetTime() * 6.0f);
            unsigned char alpha = (unsigned char)clampf(120.0f + 80.0f * pulse, 90.0f, 220.0f);
            Color exposed_color = (Color){ 220, 60, 60, alpha };
            DrawCube(render_pos, body_size + 0.25f, body_size + 0.25f, body_size + 0.25f, exposed_color);
            DrawCubeWires(render_pos, body_size + 0.25f, body_size + 0.25f, body_size + 0.25f, Fade(exposed_color, 0.8f));
        }
        if (p->dynamicShotActive) {
            float pulse = 0.5f + 0.5f * sinf((float)GetTime() * 7.0f);
            unsigned char alpha = (unsigned char)clampf(140.0f + 80.0f * pulse, 120.0f, 220.0f);
            Color glow = (Color){ 255, 215, 90, alpha };
            DrawCube(render_pos, body_size + 0.30f, body_size + 0.30f, body_size + 0.30f, glow);
            DrawCubeWires(render_pos, body_size + 0.30f, body_size + 0.30f, body_size + 0.30f, Fade(glow, 0.8f));
        }
        if (p->invuln_timer > 0.0f) {
            float pulse = 0.6f + 0.4f * sinf((float)GetTime() * 6.0f);
            unsigned char alpha = (unsigned char)clampf(120.0f + 80.0f * pulse, 90.0f, 220.0f);
            Color invuln_color = (Color){ 235, 200, 70, alpha };
            DrawCube(render_pos, body_size + 0.35f, body_size + 0.35f, body_size + 0.35f, invuln_color);
            DrawCubeWires(render_pos, body_size + 0.35f, body_size + 0.35f, body_size + 0.35f, Fade(invuln_color, 0.8f));
        }
        if (aimAssistDebugDraw && aimAssistDebugHasTarget[i]) {
            Vector3 hand = player_hand_position(p);
            Vector3 target = aimAssistDebugTarget[i];
            DrawLine3D(hand, target, (Color){ 255, 220, 120, 180 });
            DrawSphere(target, 0.12f, (Color){ 255, 200, 120, 120 });
        }
    }
    clarity_draw();
    hologram_draw(false);
    combat_ui_world();
    eq_world();
    foundry_traps_draw();
    if(trapLabCase)trap_lab_draw();
    ducks_draw();
    if(creativeModeActive)ce_world(drawViewPlayerIndex);
}

static void HandleKeyboardInput(int i, float dt) {
    ct_move(i,dt);
}

static void HandleGamepadInput(int i, float dt) {
    ct_move(i,dt);
}

static float net_axis_value(int16_t value) {
    return clampf((float)value / 32767.0f, -1.0f, 1.0f);
}

/* Shared by the authoritative host and client-side prediction.  World-changing
   actions are deliberately not handled here. */
static void net_apply_movement_command(Player *p, const NetInputCommand *command, float dt) {
    p->grappleInputHeld=(command->held&NET_INPUT_TETHER)!=0 && !(command->pressed&NET_INPUT_TETHER_CANCEL);
    int slot=(int)(p-players);
    bool lockLook=rail_spinning(slot)||(command->held&NET_INPUT_RAIL_SPIN);
    if(!lockLook && command->mouse_look){p->yaw=command->aim_yaw;p->pitch=command->aim_pitch;p->yaw_vel=p->pitch_vel=0;}
    if(!lockLook && !command->mouse_look){
    float yaw_accel = -net_axis_value(command->look_x) * (TURN_ACCELERATION*aim_player_scale(p));
    float pitch_accel = -net_axis_value(command->look_y) * (TURN_ACCELERATION*aim_player_scale(p));
    if (fabsf(yaw_accel) > 0.01f) p->yaw_vel += yaw_accel * dt;
    else if (p->yaw_vel > 0.0f) p->yaw_vel = fmaxf(0.0f, p->yaw_vel - TURN_FRICTION * dt);
    else p->yaw_vel = fminf(0.0f, p->yaw_vel + TURN_FRICTION * dt);
    if (fabsf(pitch_accel) > 0.01f) p->pitch_vel += pitch_accel * dt;
    else if (p->pitch_vel > 0.0f) p->pitch_vel = fmaxf(0.0f, p->pitch_vel - TURN_FRICTION * dt);
    else p->pitch_vel = fminf(0.0f, p->pitch_vel + TURN_FRICTION * dt);
    p->yaw_vel = clampf(p->yaw_vel, -(TURN_SPEED*aim_player_scale(p)), (TURN_SPEED*aim_player_scale(p)));
    p->pitch_vel = clampf(p->pitch_vel, -(TURN_SPEED*aim_player_scale(p)), (TURN_SPEED*aim_player_scale(p)));
    p->yaw += p->yaw_vel * dt;
    p->pitch = clampf(p->pitch + p->pitch_vel * dt, -89.0f, 89.0f);

    }
    if (!p->onGround) return;
    float yr = DEG2RAD * (rail_spinning(slot)?railSpins[slot].startYaw:p->yaw);
    Vector3 forward = { sinf(-yr), 0.0f, -cosf(yr) };
    Vector3 right = { -forward.z, 0.0f, forward.x };
    float move_x = net_axis_value(command->move_x);
    float move_y = net_axis_value(command->move_y);
    Vector3 accel = v_add(v_mul(right, move_x), v_mul(forward, move_y));
    float accel_len = sqrtf(accel.x * accel.x + accel.z * accel.z);
    if (accel_len > 1.0f) accel = v_mul(accel, 1.0f / accel_len);
    if (command->pressed & NET_INPUT_JUMP) {
        // Sample the stick once at liftoff. A running jump carries its existing velocity.
        if (!p->meleeKnockbackActive && accel_len > 0.01f && hypotf(p->vel.x, p->vel.z) < 0.01f) {
            float launch_speed = MOVE_SPEED * combat_walk_scale(slot);
            p->vel.x = accel.x * launch_speed;
            p->vel.z = accel.z * launch_speed;
        }
        p->vel.y = JUMP_SPEED;
        p->onGround = false;
        return;
    }
    if (!p->meleeKnockbackActive && accel_len > 0.01f) {
        player_walk_accelerate(p, accel, dt);
    } else if (!p->meleeKnockbackActive && !ex_in_field((int)(p-players)) && !tether_grapple_airborne((int)(p-players))) {
        float speed = sqrtf(p->vel.x * p->vel.x + p->vel.z * p->vel.z);
        if (speed > 0.0f) {
            float next = fmaxf(0.0f, speed - tether_grapple_ground_friction((int)(p-players)) * dt);
            p->vel.x *= next / speed;
            p->vel.z *= next / speed;
        }
    }
}

static float player_collision_half(const Player *p) {
    if (!p) return PLAYER_SIZE * 0.5f;
    if (p->enemyType == ENEMY_TYPE_SWARMER) return PLAYER_SIZE * 0.25f;
    if (p->enemyType == ENEMY_TYPE_GOLIATH) return PLAYER_SIZE * 0.75f;
    return PLAYER_SIZE * 0.5f;
}

static bool player_aabb_hits_world_ex(Vector3 pos, float half, int player_idx) {
    BoundingBox bounds=combatant_bounds_at(player_idx,pos,half);
    const float eps = 1e-4f;
    int minx = (int)floorf((bounds.min.x) / VOXEL_SIZE);
    int maxx = (int)floorf((bounds.max.x - eps) / VOXEL_SIZE);
    int miny = (int)floorf((bounds.min.y) / VOXEL_SIZE);
    int maxy = (int)floorf((bounds.max.y - eps) / VOXEL_SIZE);
    int minz = (int)floorf((bounds.min.z) / VOXEL_SIZE);
    int maxz = (int)floorf((bounds.max.z - eps) / VOXEL_SIZE);
    for (int x = minx; x <= maxx; ++x) {
        for (int y = miny; y <= maxy; ++y) {
            for (int z = minz; z <= maxz; ++z) {
                int voxel_idx = table_get(x, y, z);
                if (voxel_idx >= 0 && voxel_idx < voxel_count) {
                    if (player_idx < 0 || (get_goliath_owner_of_voxel(voxel_idx) != player_idx && enemy_equipment_owner(voxel_idx) != player_idx))
                        return true;
                    if (table_get_static_only(x, y, z) >= 0) return true;
                }
            }
        }
    }
    return false;
}

static bool player_aabb_hits_world(Vector3 pos, float half) {
    return player_aabb_hits_world_ex(pos, half, -1);
}

/* Sweep one axis against collision grid cells. No stair assistance or tunneling. */
static bool human_body_sweep(Player *p,int slot,int axis,float delta) {
    if(fabsf(delta)<1e-8f) return false;
    BoundingBox b=combatant_bounds_at(slot,p->pos,.25f),swept=b;
    float *lo=&swept.min.x,*hi=&swept.max.x;
    if(delta<0)lo[axis]+=delta;else hi[axis]+=delta;
    int mins[3],maxs[3];
    for(int a=0;a<3;a++){mins[a]=(int)floorf(lo[a]/VOXEL_SIZE);maxs[a]=(int)floorf((hi[a]-1e-5f)/VOXEL_SIZE);}
    /* Dynamic centers can lie in the neighboring cell while their rotated or
     * deformed top surface crosses the downward sweep. */
    if(axis==1 && delta<0){for(int a=0;a<3;a++){mins[a]--;maxs[a]++;}}
    float move=delta;
    /* The grid holds only one voxel per cell and excludes loose cells without
     * an active VGS shape. Sweep physical surfaces so neither can be fallen through. */
    if(axis==1 && delta<0){
        ensure_dynamic_voxels();
        for(int n=0;n<dynamic_voxel_count;n++){
            int id=dynamic_voxels[n];Voxel *v=&voxels[id];
            if(v->isBullet || !v->glueEligible || voxel_is_fluid(v))continue;
            VoxelWorldBounds surface;voxel_particle_world_bounds(v,&surface);
            Vector3 shift=v_sub(world_image(v->pos,p->pos),v->pos);
            float top=surface.maxy+shift.y;
            if(surface.maxx+shift.x<=b.min.x || surface.minx+shift.x>=b.max.x ||
               surface.maxz+shift.z<=b.min.z || surface.minz+shift.z>=b.max.z || top>b.min.y+1e-4f)continue;
            float limited=fmaxf(move,fminf(0,top-b.min.y));
            if(limited>move){move=limited;playerSupport[slot].index=id;playerSupport[slot].identity=v->identity;playerSupport[slot].normal=(Vector3){0,1,0};}
        }
    }
    for(int x=mins[0];x<=maxs[0];x++)for(int y=mins[1];y<=maxs[1];y++)for(int z=mins[2];z<=maxs[2];z++) {
        int id=table_get(x,y,z);
        if(id<0 || id>=voxel_count)continue;
        if(get_goliath_owner_of_voxel(id)==slot && table_get_static_only(x,y,z)<0)continue;
        float cellMin[3]={x*VOXEL_SIZE,y*VOXEL_SIZE,z*VOXEL_SIZE};
        float cellMax[3]={(x+1)*VOXEL_SIZE,(y+1)*VOXEL_SIZE,(z+1)*VOXEL_SIZE};
        if(axis==1 && delta<0 && voxels[id].simulate && !voxels[id].isBullet && voxels[id].glueEligible){
            VoxelWorldBounds physical;voxel_particle_world_bounds(&voxels[id],&physical);
            Vector3 shift=v_sub(world_image(voxels[id].pos,p->pos),voxels[id].pos);
            cellMin[0]=physical.minx+shift.x;cellMin[1]=physical.miny+shift.y;cellMin[2]=physical.minz+shift.z;
            cellMax[0]=physical.maxx+shift.x;cellMax[1]=physical.maxy+shift.y;cellMax[2]=physical.maxz+shift.z;
        }
        float *bmin=&b.min.x,*bmax=&b.max.x;bool overlap=true;
        for(int a=0;a<3;a++)if(a!=axis && (bmax[a]<=cellMin[a]+1e-5f || bmin[a]>=cellMax[a]-1e-5f))overlap=false;
        if(!overlap)continue;
        if(delta>0 && bmax[axis]<=cellMin[axis]+1e-4f) move=fminf(move,fmaxf(0,cellMin[axis]-bmax[axis]));
        if(delta<0 && bmin[axis]>=cellMax[axis]-1e-4f) {
            float limited=fmaxf(move,fminf(0,cellMax[axis]-bmin[axis]));
            if(axis==1 && limited>move){playerSupport[slot].index=id;playerSupport[slot].identity=voxels[id].identity;playerSupport[slot].normal=(Vector3){0,1,0};}
            move=limited;
        }
    }
    if(axis==1 && delta<0)move=fmaxf(move,BASE_EYE_HEIGHT-p->pos.y);
    (&p->pos.x)[axis]+=move;
    bool hit=fabsf(move-delta)>1e-6f;
    if(hit)(&p->vel.x)[axis]=0;
    return hit;
}
static void integrate_human_body(int slot,float dt,bool query_world) {
    Player *p=&players[slot];
    if(!p->onGround || p->vel.y>0)p->vel.y-=GRAVITY*dt;
    bool collided=false;
    if(query_world) {
        collided|=human_body_sweep(p,slot,0,p->vel.x*dt);
        collided|=human_body_sweep(p,slot,1,p->vel.y*dt);
        collided|=human_body_sweep(p,slot,2,p->vel.z*dt);
    } else p->pos=v_add(p->pos,v_mul(p->vel,dt));
    if(p->pos.y<BASE_EYE_HEIGHT){p->pos.y=BASE_EYE_HEIGHT;p->vel.y=0;collided=true;}
    Player probe=*p;
    bool supported=query_world && p->vel.y<=0 && human_body_sweep(&probe,slot,1,-.02f);
    p->onGround=p->vel.y<=0 && (p->pos.y<=BASE_EYE_HEIGHT+.0001f || supported);
    if(p->onGround){p->vel.y=0;p->grappleAirborne=false;}
    float x=worldPeriodic?p->pos.x:clampf(p->pos.x,-FLOOR_SIZE+CHARACTER_HALF_WIDTH,FLOOR_SIZE-CHARACTER_HALF_WIDTH);
    float z=worldPeriodic?p->pos.z:clampf(p->pos.z,-FLOOR_SIZE+CHARACTER_HALF_WIDTH,FLOOR_SIZE-CHARACTER_HALF_WIDTH);
    collided|=x!=p->pos.x || z!=p->pos.z;p->pos.x=x;p->pos.z=z;
    p->pos=world_wrap(p->pos);
    if(collided)p->meleeKnockbackActive=false;
}
static void net_integrate_player(Player *p, float dt, bool query_world) {
    int player_idx = (int)(p - players);
    if(player_idx>=0 && player_idx<MAX_COMBATANTS)playerSupport[player_idx]=(PlayerSupportContact){.start=p->pos,.moved=true};
    if (player_idx < 0 || player_idx >= MAX_COMBATANTS || &players[player_idx] != p) {
        player_idx = -1;
    }
    float half = player_collision_half(p);
    float max_speed = MOVE_SPEED;
    if (p->enemyType == ENEMY_TYPE_SWARMER) max_speed = MOVE_SPEED * 1.35f;
    else if (p->enemyType == ENEMY_TYPE_GOLIATH) max_speed = MOVE_SPEED * 0.85f;
    max_speed*=combat_walk_scale(player_idx);
    if(ex_in_field(player_idx) || tether_grapple_active(player_idx) || tether_grapple_airborne(player_idx))max_speed+=TETHER_GRAPPLE_MAX_APPROACH;
    float speed = sqrtf(p->vel.x * p->vel.x + p->vel.z * p->vel.z);
    if (!p->meleeKnockbackActive && speed > max_speed) {
        p->vel.x *= max_speed / speed;
        p->vel.z *= max_speed / speed;
    }
    ex_actor_pull(player_idx,dt);
    tether_grapple_pull(player_idx,dt);
    actor_grapple_pull(player_idx,dt);
    if(player_uses_rat(player_idx)) {float previousZ=p->pos.z;integrate_human_body(player_idx,dt,query_world);playerSupport[player_idx].position=p->pos;if(trapLabCase==LAB_PIT || trapLabCase==LAB_LOGS)trap_lab_ramp(p,previousZ);return;}
    bool collided = false;
    if (query_world && player_idx >= 0) {
        Vector3 try_x = { p->pos.x + p->vel.x * dt, p->pos.y, p->pos.z };
        if (p->vel.x != 0.0f && player_aabb_hits_world_ex(try_x, half, player_idx)) {
            p->vel.x = 0.0f;
            collided = true;
        }
        Vector3 try_y = { p->pos.x, p->pos.y + p->vel.y * dt, p->pos.z };
        if (p->vel.y != 0.0f && player_aabb_hits_world_ex(try_y, half, player_idx)) {
            p->vel.y = 0.0f;
            collided = true;
        }
        Vector3 try_z = { p->pos.x, p->pos.y, p->pos.z + p->vel.z * dt };
        if (p->vel.z != 0.0f && player_aabb_hits_world_ex(try_z, half, player_idx)) {
            p->vel.z = 0.0f;
            collided = true;
        }
        Vector3 ground_probe = { p->pos.x, p->pos.y - 0.02f, p->pos.z };
        bool grounded = player_aabb_hits_world_ex(ground_probe, half, player_idx);
        if (!grounded) {
            p->vel.y -= GRAVITY * dt;
            p->onGround = false;
        } else {
            p->onGround = true;
        }
    }
    p->pos = v_add(p->pos, v_mul(p->vel, dt));
    if (p->pos.y <= BASE_EYE_HEIGHT) {
        p->pos.y = BASE_EYE_HEIGHT;
        p->vel.y = 0.0f;
        p->onGround = true;
        collided = true;
    }
    float x = worldPeriodic?p->pos.x:clampf(p->pos.x, -FLOOR_SIZE + PLAYER_RADIUS, FLOOR_SIZE - PLAYER_RADIUS);
    float z = worldPeriodic?p->pos.z:clampf(p->pos.z, -FLOOR_SIZE + PLAYER_RADIUS, FLOOR_SIZE - PLAYER_RADIUS);
    if (x != p->pos.x || z != p->pos.z) collided = true;
    p->pos.x = x;
    p->pos.z = z;
    p->pos=world_wrap(p->pos);
    if (p->meleeKnockbackActive && collided) p->meleeKnockbackActive = false;
}

static int16_t net_quantize_axis(float value) {
    value = clampf(value, -1.0f, 1.0f);
    return (int16_t)lrintf(value * 32767.0f);
}

static NetInputCommand net_sample_local_input(int local_index, int player_slot, float dt) {
    NetInputCommand command=ct_command(local_index,player_slot,dt);
    command.sequence=++netInputSequence[player_slot];command.client_tick=netServerTick;
    if(netTransport.role==NET_ROLE_CLIENT)eq_build_command(player_slot,&command);
    return command;
}

static void net_apply_creative_command(Player *p, const NetInputCommand *command, float dt) {
    if(command->mouse_look){p->yaw=command->aim_yaw;p->pitch=command->aim_pitch;p->yaw_vel=p->pitch_vel=0;}
    if(!command->mouse_look){
    float yaw_accel = -net_axis_value(command->look_x) * TURN_ACCELERATION;
    float pitch_accel = -net_axis_value(command->look_y) * TURN_ACCELERATION;
    p->yaw_vel = clampf(p->yaw_vel + yaw_accel * dt, -TURN_SPEED, TURN_SPEED);
    p->pitch_vel = clampf(p->pitch_vel + pitch_accel * dt, -TURN_SPEED, TURN_SPEED);
    if (fabsf(yaw_accel) < 0.01f) p->yaw_vel *= fmaxf(0.0f, 1.0f - 12.0f * dt);
    if (fabsf(pitch_accel) < 0.01f) p->pitch_vel *= fmaxf(0.0f, 1.0f - 12.0f * dt);
    p->yaw += p->yaw_vel * dt;
    p->pitch = clampf(p->pitch + p->pitch_vel * dt, -89.0f, 89.0f);
    }
    Vector3 forward = player_forward(p);
    Vector3 right = v_norm(v_cross(forward, (Vector3){ 0.0f, 1.0f, 0.0f }));
    Vector3 move = v_add(v_mul(right, net_axis_value(command->move_x)),
                         v_mul(forward, net_axis_value(command->move_y)));
    if (command->held & NET_INPUT_CREATIVE_UP) move.y += 1.0f;
    if (command->held & NET_INPUT_CREATIVE_DOWN) move.y -= 1.0f;
    float length = v_length(move);
    if (length > 1.0f) move = v_mul(move, 1.0f / length);
    p->pos = v_add(p->pos, v_mul(move, CREATIVE_FLY_SPEED * dt));
    p->vel = (Vector3){ 0 };
    clarity_draw();
    hologram_draw(false);
    combat_ui_world();
    eq_world();
}

static void HandleKeyboardInput(int i, float dt);
static void HandleGamepadInput(int i, float dt);

typedef enum {
    BOT_INTENT_WANDER = 0,
    BOT_INTENT_HARVEST,
    BOT_INTENT_COMBAT,
    BOT_INTENT_FLEE
} BotIntent;

#define SWARMER_HOP_INTERVAL 5.0f
#define SWARMER_WANDER_MAX_STEP 5.0f
#define SWARMER_WANDER_MAX_PAUSE 0.8f
#define SWARMER_WANDER_TURN_SPEED 270.0f
#define SWARMER_WANDER_STUCK_SECONDS 0.5f

enum {
    SWARMER_WANDER_NEW = 0,
    SWARMER_WANDER_PAUSE,
    SWARMER_WANDER_TURN,
    SWARMER_WANDER_MOVE
};

static float swarmer_levy_step_length(void) {
    float u = clampf(randomInRange(0.0f, 1.0f), 0.0f, 0.9999f);
    float distance = 1.8f + 1.2f * (powf(1.0f - u, -2.0f / 3.0f) - 1.0f);
    return clampf(distance, 1.5f, SWARMER_WANDER_MAX_STEP);
}

static void swarmer_begin_wander_pause(BotState *state) {
    state->swarmerWanderPhase = SWARMER_WANDER_PAUSE;
    state->swarmerWanderTimer = randomInRange(0.2f, SWARMER_WANDER_MAX_PAUSE);
    state->swarmerWanderRemaining = 0.0f;
    state->swarmerWanderStuckTime = 0.0f;
}

// Traverse voxel grid with DDA, ignoring transparent non-occluders like bullets
static bool ray_hit_solid_voxel(Ray ray, float t_max) {
    float direction_length = v_length(ray.direction);
    if (direction_length <= 1e-8f || t_max <= 0.0f) return false;
    Vector3 dir = v_mul(ray.direction, 1.0f / direction_length);

    int x = (int)floorf(ray.position.x / VOXEL_SIZE);
    int y = (int)floorf(ray.position.y / VOXEL_SIZE);
    int z = (int)floorf(ray.position.z / VOXEL_SIZE);
    int step_x = (dir.x > 0.0f) ? 1 : (dir.x < 0.0f ? -1 : 0);
    int step_y = (dir.y > 0.0f) ? 1 : (dir.y < 0.0f ? -1 : 0);
    int step_z = (dir.z > 0.0f) ? 1 : (dir.z < 0.0f ? -1 : 0);
    float delta_x = (step_x == 0) ? INFINITY : fabsf(VOXEL_SIZE / dir.x);
    float delta_y = (step_y == 0) ? INFINITY : fabsf(VOXEL_SIZE / dir.y);
    float delta_z = (step_z == 0) ? INFINITY : fabsf(VOXEL_SIZE / dir.z);
    float next_x = ray_t_to_next_plane(ray.position.x, dir.x, x, VOXEL_SIZE);
    float next_y = ray_t_to_next_plane(ray.position.y, dir.y, y, VOXEL_SIZE);
    float next_z = ray_t_to_next_plane(ray.position.z, dir.z, z, VOXEL_SIZE);
    float entry_t = 0.0f;

    while (entry_t <= t_max + 1e-6f) {
        int id = table_get(x, y, z);
        if (id >= 0 && id < voxel_count) {
            Voxel *v = &voxels[id];
            bool solid = (!v->simulate || (v->vgs_active && !v->isBullet && v->type == 0 && !voxel_is_fluid(v)));
            if (solid && !spawn_glass(id) && get_goliath_owner_of_voxel(id) < 0 && tetherTag[id] <= 0) {
                return true;
            }
        }

        if (next_x <= next_y && next_x <= next_z) {
            if (next_x > t_max) break;
            x += step_x;
            entry_t = next_x;
            next_x += delta_x;
        } else if (next_y <= next_z) {
            if (next_y > t_max) break;
            y += step_y;
            entry_t = next_y;
            next_y += delta_y;
        } else {
            if (next_z > t_max) break;
            z += step_z;
            entry_t = next_z;
            next_z += delta_z;
        }
    }
    return false;
}

// Ray trace to measure if the line of sight between two positions is occluded by solid voxels
static bool is_view_occluded_by_voxels(Vector3 eye_pos, Vector3 target_pos) {
    Vector3 diff = world_delta(target_pos, eye_pos);
    float dist = v_length(diff);
    if (dist <= 0.3f) {
        return false; // Point-blank proximity, cannot be occluded
    }
    Vector3 dir = v_mul(diff, 1.0f / dist);

    // Primary ray: eye to eye (nudged by 0.2f away from eye and ending 0.2f before target to prevent self-intersection)
    Ray ray;
    ray.position = v_add(eye_pos, v_mul(dir, 0.2f));
    ray.direction = dir;
    float max_t = dist - 0.4f;
    if (max_t <= 0.0f) {
        return false;
    }

    if (ray_hit_solid_voxel(ray, max_t)) {
        // Primary ray occluded. Check secondary ray towards chest (target_pos.y - 0.4f)
        // in case the head is behind a low doorway lintel or beam
        Vector3 chest_pos = (Vector3){ target_pos.x, target_pos.y - 0.4f, target_pos.z };
        Vector3 chest_diff = world_delta(chest_pos, eye_pos);
        float chest_dist = v_length(chest_diff);
        if (chest_dist > 0.4f) {
            Vector3 chest_dir = v_mul(chest_diff, 1.0f / chest_dist);
            Ray chest_ray;
            chest_ray.position = v_add(eye_pos, v_mul(chest_dir, 0.2f));
            chest_ray.direction = chest_dir;
            float chest_max_t = chest_dist - 0.4f;
            if (ray_hit_solid_voxel(chest_ray, chest_max_t)) {
                return true; // Both eye and chest are occluded by solid voxels
            }
        } else {
            return true;
        }
    }
    return false; // Direct line of sight is clear
}

// AI Awareness Check:
// 1. Check distance to player
// 2. Check dot product of AI view to direction to player (view cone)
// 3. Ray trace to measure if view is occluded
static bool check_ai_awareness_of_player(int botIdx, int targetIdx, float *out_dist) {
    if (botIdx < 0 || botIdx >= activePlayers || targetIdx < 0 || (targetIdx >= activePlayers && !target_is_hologram(targetIdx))) {
        return false;
    }
    if (botIdx == targetIdx) {
        return false;
    }
    if (ai_target_body(targetIdx)->respawn_timer > 0.0f || (target_is_hologram(targetIdx) && holograms[targetIdx-MAX_COMBATANTS].life<=0)) {
        return false;
    }
    if (gameMode == GAME_MODE_FIREFIGHT && (target_is_hologram(targetIdx)?false:is_player_bot(targetIdx)) == is_player_bot(botIdx)) {
        return false;
    }

    Player *bot = &players[botIdx];
    Player *target = ai_target_body(targetIdx);

    Vector3 to_target = world_delta(target->pos, bot->pos);
    float dist = v_length(to_target);
    if (out_dist) {
        *out_dist = dist;
    }

    // 1. FIRST CHECK: Distance to player
    float maxDist = AI_MAX_AWARENESS_DIST;
    if (bot->enemyType == ENEMY_TYPE_SWARMER) {
        maxDist = 22.0f;
    } else if (bot->enemyType == ENEMY_TYPE_GOLIATH) {
        maxDist = 28.0f;
    } else if (playerInput[botIdx] == INPUT_TYPE_BOT_EASY) {
        maxDist = 24.0f;
    } else if (playerInput[botIdx] == INPUT_TYPE_BOT_HARD) {
        maxDist = 42.0f;
    }

    if(tower_stationed(botIdx))maxDist=50;
    if (dist > maxDist) {
        return false; // Beyond awareness distance
    }

    if (dist < 1e-4f) {
        return true; // Co-located
    }

    Vector3 dir_to_target = v_mul(to_target, 1.0f / dist);

    // 2. SECOND CHECK: Dot product of AI view to dir to player (view cone)
    float yr = DEG2RAD * bot->yaw;
    float pr = DEG2RAD * bot->pitch;
    Vector3 ai_view = (Vector3){
        sinf(-yr) * cosf(pr),
        sinf(pr),
        -cosf(yr) * cosf(pr)
    };

    float dot = v_dot(ai_view, dir_to_target);

    // Specific remembered threats bypass the view cone, never line of sight.
    bool recentlyDamaged = aiCombat[botIdx].target==targetIdx && aiCombat[botIdx].memory>0;
    bool inViewCone = (dot >= AI_FOV_DOT_THRESHOLD);

    if (!inViewCone && !recentlyDamaged) {
        return false; // Outside view direction
    }

    // 3. THIRD CHECK: Ray trace to measure if view is occluded by voxels
    if ((shield_rifle_eligible(botIdx)||bot->enemyType==ENEMY_TYPE_SHIELDBEARER)?rifle_view_blocked(botIdx,target->pos):is_view_occluded_by_voxels(bot->pos,target->pos)) {
        return false; // Occluded by terrain or wall
    }

    return true; // All 3 checks passed! AI is aware of player
}

static void ai_sighting_audio(int i,bool seen,float dt) {
    float *hold=&aiCombat[i].sightGrowlHold;
    if(seen && *hold<=0)combat_audio_event(CLARITY_SIGHT_GROWL,i);
    *hold=seen?3:fmaxf(0,*hold-dt);
}
static int find_nearest_aware_enemy(int playerIdx, float *out_dist_sq,bool *seenHuman) {
    int bestEnemy = -1;
    float minDistSq = FLT_MAX;
    for (int i = 0; i < activePlayers; i++) {
        float dist = 0.0f;
        if (check_ai_awareness_of_player(playerIdx, i, &dist)) {
            if(seenHuman && player_uses_rat(i) && combatantLife[i]==LIFE_ALIVE &&
               v_dot(player_forward(&players[playerIdx]),v_norm(world_delta(players[i].pos,players[playerIdx].pos)))>=AI_FOV_DOT_THRESHOLD)
                *seenHuman=true;
            float d2 = dist * dist;
            if (d2 < minDistSq) {
                minDistSq = d2;
                bestEnemy = i;
            }
        }
    }
    if (out_dist_sq) {
        *out_dist_sq = minDistSq;
    }
    return bestEnemy;
}

static int find_nearest_enemy(int playerIdx, float *out_dist_sq) {
    int bestEnemy = -1;
    float minDistSq = FLT_MAX;
    for (int i = 0; i < activePlayers; i++) {
        if (i == playerIdx) {
            continue;
        }
        if (gameMode == GAME_MODE_FIREFIGHT && is_player_bot(i) == is_player_bot(playerIdx)) {
            continue;
        }
        if (players[i].respawn_timer > 0.0f) {
            continue;
        }
        float dx = players[i].pos.x - players[playerIdx].pos.x;
        float dy = players[i].pos.y - players[playerIdx].pos.y;
        float dz = players[i].pos.z - players[playerIdx].pos.z;
        float d2 = dx*dx + dy*dy + dz*dz;
        if (d2 < minDistSq) {
            minDistSq = d2;
            bestEnemy = i;
        }
    }
    if (out_dist_sq) {
        *out_dist_sq = minDistSq;
    }
    return bestEnemy;
}

static int find_nearest_static_voxel(const Vector3 *pos, float *out_dist_sq) {
    int best = -1;
    float minDistSq = FLT_MAX;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (v->simulate || v->isBullet) {
            continue;
        }
        if (v->type != 0 || v->pendingActivation || v->towerTag) {
            continue;
        }
        float dx = v->pos.x - pos->x;
        float dy = v->pos.y - pos->y;
        float dz = v->pos.z - pos->z;
        float d2 = dx*dx + dy*dy + dz*dz;
        if (d2 < minDistSq) {
            minDistSq = d2;
            best = i;
        }
    }
    if (out_dist_sq) {
        *out_dist_sq = minDistSq;
    }
    return best;
}

static int find_goliath_harvest_voxel(const Player *bot, float *out_dist_sq) {
    int best = -1;
    float best_dist_sq = FLT_MAX;
    for (int i = 0; i < voxel_count; ++i) {
        const Voxel *voxel = &voxels[i];
        if (voxel->simulate || voxel->isBullet || voxel->type != 0 ||
            voxel->pendingActivation) continue;
        /* Underfoot floor cells are close to the eye but outside the melee arc. */
        if (voxel->pos.y + VOXEL_SIZE * 0.5f < bot->pos.y - 0.25f)
            continue;
        /* Cells too high to reach with melee */
        float ground_y = bot->onGround ? bot->pos.y : BASE_EYE_HEIGHT;
        if (voxel->pos.y - ground_y > MELEE_RANGE * 0.95f)
            continue;
        Vector3 delta = world_delta(voxel->pos, bot->pos);
        float xz_sq = delta.x * delta.x + delta.z * delta.z;
        float distance_sq = v_dot(delta, delta);
        if (xz_sq < 0.2f * 0.2f && distance_sq > (MELEE_RANGE * 0.9f) * (MELEE_RANGE * 0.9f)) {
            continue;
        }
        if (distance_sq < best_dist_sq) {
            best = i;
            best_dist_sq = distance_sq;
        }
    }
    if (out_dist_sq) *out_dist_sq = best_dist_sq;
    return best;
}

static int find_nearest_dynamic_voxel(const Vector3 *pos, float max_dist_sq, float *out_dist_sq) {
    int best = -1;
    float minDistSq = max_dist_sq;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (!v->simulate || v->isBullet || voxel_is_fluid(v)) {
            continue;
        }
        float dx = v->pos.x - pos->x;
        float dy = v->pos.y - pos->y;
        float dz = v->pos.z - pos->z;
        float d2 = dx*dx + dy*dy + dz*dz;
        if (d2 < minDistSq) {
            minDistSq = d2;
            best = i;
        }
    }
    if (out_dist_sq) {
        *out_dist_sq = minDistSq;
    }
    return best;
}

static float CalculateUtility_Harvest(const Player *bot, int harvestVoxelIdx) {
    if (!bot || harvestVoxelIdx < 0) {
        return 0.0f;
    }
    float ratio = clampf(bot->matter / fmaxf(1.0f, bot->matterMax), 0.0f, 1.0f);
    return 1.0f - ratio;
}

static float CalculateUtility_Combat(const Player *bot, int enemyIdx) {
    if (!bot || enemyIdx < 0) {
        return 0.0f;
    }
    return bot->isExposed ? 0.0f : 0.75f;
}

static float CalculateUtility_Flee(const Player *bot, int enemyIdx) {
    if (!bot || enemyIdx < 0) {
        return 0.0f;
    }
    return bot->isExposed ? 1.0f : 0.35f;
}

/* Fan out only during the visible final approach. A fixed heading per slot
 * avoids random frame-to-frame zigzags; inward pressure never drops to zero. */
static Vector3 swarmer_approach(int index,int target,Vector3 destination,bool visible) {
    Vector3 inward=world_delta(destination,players[index].pos);inward.y=0;
    float distance=v_length(inward);
    if(!visible || distance<.85f || distance>=12)return inward;
    Vector3 radial=v_mul(inward,1/distance);
    Vector3 tangent={radial.z,0,-radial.x};
    float separation=0;bool pack=false;
    for(int j=0;j<activePlayers;j++){
        if(j==index || players[j].enemyType!=ENEMY_TYPE_SWARMER || players[j].respawn_timer>0 || aiCombat[j].target!=target)continue;
        Vector3 away=world_delta(players[index].pos,players[j].pos);away.y=0;
        float d=v_length(away);if(d<8)pack=true;
        if(d>.001f && d<2)separation+=(away.x*tangent.x+away.z*tangent.z)/d*(1-d/2);
        else if(d<=.001f)separation+=index>j?1:-1;
    }
    if(!pack)return inward;
    float heading=atan2f(-radial.z,-radial.x)*RAD2DEG;
    float preferred=fmodf(index*137.50776f,360.f);
    float turn=clampf(angle_diff_deg(heading,preferred)/60.f,-1,1);
    float blend=clampf((12-distance)/4,0,1)*clampf((distance-.85f)/.8f,0,1);
    return v_add(radial,v_mul(tangent,blend*clampf(turn*1.4f+separation*.7f,-1.8f,1.8f)));
}

#include "ai_navigation.inc"

static void bot_apply_move(Player *bot, BotState *bs, Vector3 desired_dir, float speed, float dt)
{
    desired_dir=ai_navigation_direction(bot,desired_dir,dt);
    desired_dir.y = 0.0f;
    float len = v_length(desired_dir);
    float half = player_collision_half(bot);
    int player_idx = (int)(bot - players);
    if (player_idx < 0 || player_idx >= MAX_COMBATANTS || &players[player_idx] != bot) {
        player_idx = -1;
    }
    speed*=combat_walk_scale(player_idx);
    if(player_idx>=0 && aiNavigation[player_idx].count && dt>0)speed=fminf(speed,len/dt);
    float probe = speed * fmaxf(dt, 1.0f / 60.0f) + 0.2f;
    if (len < 1e-3f) {
        bot->vel.x = 0.0f;
        bot->vel.z = 0.0f;
        return;
    }
    desired_dir = v_mul(desired_dir, 1.0f / len);
    Vector3 ahead = bot->pos;
    ahead.x += desired_dir.x * probe;
    ahead.z += desired_dir.z * probe;
    if (!player_aabb_hits_world_ex(ahead, half, player_idx)) {
        bot->vel.x = desired_dir.x * speed;
        bot->vel.z = desired_dir.z * speed;
        bs->botStuckTime = 0.0f;
        return;
    }
    if (bs->botStrafeSign == 0.0f) {
        bs->botStrafeSign = (GetRandomValue(0, 1) == 0) ? 1.0f : -1.0f;
    }
    Vector3 right = { desired_dir.z, 0.0f, -desired_dir.x };
    Vector3 first = v_mul(right, bs->botStrafeSign);
    Vector3 second = v_mul(right, -bs->botStrafeSign);
    Vector3 try1 = bot->pos;
    try1.x += first.x * probe;
    try1.z += first.z * probe;
    if (!player_aabb_hits_world_ex(try1, half, player_idx)) {
        bot->vel.x = first.x * speed;
        bot->vel.z = first.z * speed;
        bs->botStuckTime += dt;
        return;
    }
    Vector3 try2 = bot->pos;
    try2.x += second.x * probe;
    try2.z += second.z * probe;
    if (!player_aabb_hits_world_ex(try2, half, player_idx)) {
        bs->botStrafeSign = -bs->botStrafeSign;
        bot->vel.x = second.x * speed;
        bot->vel.z = second.z * speed;
        bs->botStuckTime += dt;
        return;
    }
    bot->vel.x = 0.0f;
    bot->vel.z = 0.0f;
    bs->botStuckTime += dt;
    if (bot->onGround && bs->botStuckTime > 0.2f) {
        bot->vel.y = JUMP_SPEED;
        bot->onGround = false;
        bs->botStrafeSign = -bs->botStrafeSign;
        bs->botStuckTime = 0.0f;
    }
}

#include "ai_combat.inc"
#include "enemy_specialists.inc"
#include "foundry_traps.inc"
#include "combat_clarity.inc"
#include "combat_clarity_net.inc"
#include "hologram.inc"
#include "duck_gameplay.inc"
#include "combat_ui.inc"
#include "equipment.inc"
#include "shield_regeneration.inc"
#include "builder_towers.inc"
#include "firefight_progression.inc"
#include "shield_escort.inc"
#include "sapper_ai.inc"
#include "chunk_regeneration_net.inc"
static int enemyLabFixture=-1;
static void enemy_lab_fixture(int which);
static void UpdateBot(int playerIdx, float dt) {
    if(enemyLab && enemyLabFixture==15)return;
    if(trapLabCase){
        // The pit target follows a player who approaches its end of the walkway.
        if(trapLabCase==LAB_PIT && playerIdx==MAX_PLAYERS){
            Player *bot=&players[playerIdx];Vector3 offset=v_sub(players[0].pos,bot->pos);offset.y=0;
            if(v_length(offset)<3)botStates[playerIdx].hasTarget=true;
            if(botStates[playerIdx].hasTarget){
                Vector3 step=v_mul(v_norm(offset),fminf(2,v_length(offset)*3));
                bot->vel.x=step.x;bot->vel.z=step.z;
            }
        }
        return;
    }
    if(go_combat_actor(playerIdx))return;
    players[playerIdx].vel=v_sub(players[playerIdx].vel,exBotApplied[playerIdx]);exBotApplied[playerIdx]=(Vector3){0};
    if(enemyLab && enemyLabPaused && !enemyLabStep) return;
    if(netTransport.role==NET_ROLE_CLIENT)return;
    if(players[playerIdx].enemyType==ENEMY_TYPE_SAPPER){sapper_update(playerIdx,dt);return;}
    if(players[playerIdx].enemyType==ENEMY_TYPE_BUILDER){tower_builder(playerIdx,dt);return;}
    if(shield_escort_default(playerIdx,dt))return;
    if(!fp_carrier(playerIdx) && tower_rifle(playerIdx,dt))return;
    if(fp_carrier(playerIdx)){fp_update_carrier(playerIdx,dt);return;}
    if(enemy_is_special(playerIdx)) {enemy_update(playerIdx,dt);return;}
    ai_tick(playerIdx,dt);
    if(clarity_evade(playerIdx,dt)){ai_cancel_burst(playerIdx);aiCombat[playerIdx].intentTime=0;return;}
    Player *bot = &players[playerIdx];
    BotState *bs = &botStates[playerIdx];

    // Difficulty Settings
    float reactionTime = 0.5f;
    bool canBuild = false;
    bool aggressive = false;

    if (playerInput[playerIdx] == INPUT_TYPE_BOT_EASY) {
        reactionTime = 1.0f;
        canBuild = false;
        aggressive = false;
    } else if (playerInput[playerIdx] == INPUT_TYPE_BOT_MEDIUM) {
        reactionTime = 0.5f;
        canBuild = true;
        aggressive = false;
    } else if (playerInput[playerIdx] == INPUT_TYPE_BOT_HARD) {
        reactionTime = 0.1f;
        canBuild = true;
        aggressive = true;
    }

    bs->reactionTimer -= dt;
    bs->pathTimer -= dt;
    bs->stateTimer -= dt;

    AiCombat *aw=&aiCombat[playerIdx];
    int enemyIdx=aw->target;
    bool isDirectlyVisible=aw->visible,hasEnemy=enemyIdx>=0;
    float enemyDist=hasEnemy?v_length(world_delta(aw->known,bot->pos)):FLT_MAX;
    float enemyDistSq=enemyDist*enemyDist;

    float harvestDistSq = FLT_MAX;
    int harvestVoxelIdx = find_nearest_static_voxel(&bot->pos, &harvestDistSq);
    float harvestDist = (harvestVoxelIdx >= 0) ? sqrtf(harvestDistSq) : FLT_MAX;

    if (bot->enemyType == ENEMY_TYPE_SWARMER) {
        if (isDirectlyVisible || hasEnemy) {
            bs->swarmerWanderPhase = SWARMER_WANDER_NEW;
            Vector3 targetDest = isDirectlyVisible ? ai_target_body(enemyIdx)->pos : bs->lastKnownTargetPos;
            Vector3 toEnemy = world_delta(targetDest, bot->pos);
            toEnemy.y = 0.0f;
            float len = v_length(toEnemy);
            if (len > 0.05f) {
                float swarmerSpeed = MOVE_SPEED * 1.35f;
                bot_apply_move(bot, bs, swarmer_approach(playerIdx,enemyIdx,targetDest,isDirectlyVisible), swarmerSpeed, dt);
                float targetYaw, targetPitch;
                dir_to_yaw_pitch(toEnemy, &targetYaw, &targetPitch);
                bot->yaw += angle_diff_deg(bot->yaw, targetYaw) * fminf(1.0f, 12.0f * dt);
            } else {
                bot->vel.x = 0.0f;
                bot->vel.z = 0.0f;
            }
            if (bot->onGround) {
                float hop_chance = dt / SWARMER_HOP_INTERVAL;
                if (hop_chance > 1.0f) hop_chance = 1.0f;
                if ((float)GetRandomValue(0, 9999) < hop_chance * 10000.0f) {
                    bot->vel.y = JUMP_SPEED * 0.9f;
                    bot->onGround = false;
                }
            }
        } else {
            bs->targetIndex = -1;
            bs->hasTarget = false;
            bs->lostTrackTimer = 0.0f;
            if (bs->swarmerWanderPhase == SWARMER_WANDER_NEW)
                swarmer_begin_wander_pause(bs);
            if (bs->swarmerWanderPhase == SWARMER_WANDER_PAUSE) {
                bot->vel.x = 0.0f;
                bot->vel.z = 0.0f;
                bs->swarmerWanderTimer -= dt;
                if (bs->swarmerWanderTimer <= 0.0f) {
                    float angle = randomInRange(0.0f, 180.0f);
                    if (GetRandomValue(0, 1) == 0) angle = -angle;
                    bs->swarmerWanderYaw = bot->yaw + angle;
                    bs->swarmerWanderRemaining = swarmer_levy_step_length();
                    bs->swarmerWanderPhase = SWARMER_WANDER_TURN;
                }
            } else if (bs->swarmerWanderPhase == SWARMER_WANDER_TURN) {
                bot->vel.x = 0.0f;
                bot->vel.z = 0.0f;
                float delta = angle_diff_deg(bot->yaw, bs->swarmerWanderYaw);
                float turn = SWARMER_WANDER_TURN_SPEED * dt;
                bot->yaw += clampf(delta, -turn, turn);
                if (fabsf(angle_diff_deg(bot->yaw, bs->swarmerWanderYaw)) <= 0.1f) {
                    bot->yaw = bs->swarmerWanderYaw;
                    bs->swarmerWanderLastPos = bot->pos;
                    bs->swarmerWanderStuckTime = 0.0f;
                    bs->swarmerWanderPhase = SWARMER_WANDER_MOVE;
                }
            } else if (bs->swarmerWanderPhase == SWARMER_WANDER_MOVE) {
                Vector3 traveled = world_delta(bot->pos, bs->swarmerWanderLastPos);
                traveled.y = 0.0f;
                float progress = v_length(traveled);
                bs->swarmerWanderRemaining -= progress;
                bs->swarmerWanderLastPos = bot->pos;
                bs->swarmerWanderStuckTime = progress < 0.005f
                    ? bs->swarmerWanderStuckTime + dt : 0.0f;
                if (bs->swarmerWanderRemaining <= 0.0f ||
                    bs->swarmerWanderStuckTime >= SWARMER_WANDER_STUCK_SECONDS) {
                    bot->vel.x = 0.0f;
                    bot->vel.z = 0.0f;
                    swarmer_begin_wander_pause(bs);
                } else {
                    float heading = bs->swarmerWanderYaw * DEG2RAD;
                    float speed = fminf(MOVE_SPEED * 1.35f,
                                        bs->swarmerWanderRemaining / fmaxf(dt, 1e-4f));
                    Vector3 wanderDir = { -sinf(heading), 0.0f, -cosf(heading) };
                    bot_apply_move(bot, bs, wanderDir, speed, dt);
                    bot->yaw = bs->swarmerWanderYaw;
                    bot->pitch = 0.0f;
                }
            }
        }
        return;
    }

    if (bot->enemyType == ENEMY_TYPE_GOLIATH) {
        GoliathState *gs = &goliathStates[playerIdx];
        if (gs->launchTimer > 0.0f) gs->launchTimer -= dt;
        if (gs->regenTimer > 0.0f) gs->regenTimer -= dt;

        bool needArmor = (gs->count < GOLIATH_MAX_ATTACHED);
        bool needMatter = needArmor && (bot->matter < GOLIATH_ARMOR_REGEN_COST);
        if (needMatter) {
            harvestVoxelIdx = find_goliath_harvest_voxel(bot, &harvestDistSq);
            harvestDist = harvestVoxelIdx >= 0 ? sqrtf(harvestDistSq) : FLT_MAX;
        }
        if (needArmor && gs->regenTimer <= 0.0f && goliath_try_regen_armor(playerIdx)) {
            gs->regenTimer = GOLIATH_ARMOR_REGEN_SECONDS;
            play_sfx_at(SFX_SHIELD,bot->pos,playerIdx,2,.7f);
        }

        bool mineNow = needMatter && harvestVoxelIdx >= 0 &&
            (gs->count <= 0 || !hasEnemy || harvestDist <= MELEE_RANGE * 1.5f || bs->botStuckTime > 0.4f);
        float goliathSpeed = MOVE_SPEED * 0.85f;
        if (mineNow) {
            Vector3 lookDir = world_delta(voxels[harvestVoxelIdx].pos, bot->pos);
            float targetYaw, targetPitch;
            dir_to_yaw_pitch(lookDir, &targetYaw, &targetPitch);
            bot->yaw += angle_diff_deg(bot->yaw, targetYaw) * fminf(1.0f, 12.0f * dt);
            bot->pitch += (targetPitch - bot->pitch) * fminf(1.0f, 12.0f * dt);

            bool canMine = (harvestDist <= MELEE_RANGE * 0.95f);
            if (!canMine) {
                VoxelHit probe_hit;
                float dir_len = v_length(lookDir);
                if (dir_len > 1e-4f) {
                    Vector3 dir_norm = v_mul(lookDir, 1.0f / dir_len);
                    if (first_voxel_hit_detailed_ex((Ray){ bot->pos, dir_norm }, MELEE_RANGE * 0.95f, -1, true, playerIdx, &probe_hit)) {
                        canMine = true;
                    }
                }
                if (!canMine) {
                    Vector3 forward = player_forward(bot);
                    if (first_voxel_hit_detailed_ex((Ray){ bot->pos, forward }, MELEE_RANGE * 0.95f, -1, true, playerIdx, &probe_hit)) {
                        canMine = true;
                    }
                }
            }
            if (canMine) {
                perform_melee(playerIdx);
                bot->vel.x = 0.0f;
                bot->vel.z = 0.0f;
                bs->botStuckTime = 0.0f;
            } else {
                if (bs->botStuckTime > 0.3f) {
                    perform_melee(playerIdx);
                }
                bot_apply_move(bot, bs, lookDir, goliathSpeed, dt);
            }
        } else if (hasEnemy) {
            Vector3 targetDest = isDirectlyVisible ? ai_target_body(enemyIdx)->pos : bs->lastKnownTargetPos;
            Vector3 toEnemy = world_delta(targetDest, bot->pos);
            toEnemy.y = 0.0f;
            float len = v_length(toEnemy);
            if (len > 0.8f) {
                bot_apply_move(bot, bs, toEnemy, goliathSpeed, dt);
            } else {
                bot->vel.x = 0.0f;
                bot->vel.z = 0.0f;
            }
            float targetYaw = atan2f(toEnemy.x, toEnemy.z) * RAD2DEG + 180.0f;
            bot->yaw += (targetYaw - bot->yaw) * 6.0f * dt;
            if (bot->onGround && aw->stuck>=.6f && aw->jumpDelay<=0) {
                aw->stuck=0;aw->jumpDelay=1;
                bot->vel.y = JUMP_SPEED;
                bot->onGround = false;
            }
            if (isDirectlyVisible && gs->count > GOLIATH_MIN_ARMOR_TO_THROW &&
                enemyDist < 25.0f && gs->launchTimer <= 0.0f) {
                goliath_launch_voxel(playerIdx, enemyIdx);
                gs->launchTimer = (enemyDist < 10.0f) ? 0.55f : 0.9f;
            }
        } else if (needMatter && harvestVoxelIdx >= 0) {
            bot_apply_move(bot, bs, world_delta(voxels[harvestVoxelIdx].pos, bot->pos),
                               goliathSpeed, dt);
        } else {
            if (bs->pathTimer <= 0.0f || v_length(world_delta(bs->moveTarget, bot->pos)) < 1.0f || bs->botStuckTime > 1.0f) {
                bs->moveTarget = (Vector3){
                    (float)GetRandomValue((int)(-FLOOR_SIZE * 0.7f), (int)(FLOOR_SIZE * 0.7f)),
                    bot->pos.y,
                    (float)GetRandomValue((int)(-FLOOR_SIZE * 0.7f), (int)(FLOOR_SIZE * 0.7f))
                };
                bs->pathTimer = randomInRange(3.0f, 6.0f);
            }
            Vector3 wanderDir = world_delta(bs->moveTarget, bot->pos);
            wanderDir.y = 0.0f;
            bot_apply_move(bot, bs, wanderDir, goliathSpeed * 0.75f, dt);
            float targetYaw, targetPitch;
            dir_to_yaw_pitch(wanderDir, &targetYaw, &targetPitch);
            bot->yaw += angle_diff_deg(bot->yaw, targetYaw) * fminf(1.0f, 5.0f * dt);
        }
        return;
    }

    bool needMatter = (bot->matter < bot->matterMax * 0.25f) ||
                      (bot->matter < MATTER_SHOT_COST * 5.0f);

    float utilityHarvest = CalculateUtility_Harvest(bot, harvestVoxelIdx);
    float utilityCombat = CalculateUtility_Combat(bot, enemyIdx);
    float utilityFlee = CalculateUtility_Flee(bot, enemyIdx);

    BotIntent intent = BOT_INTENT_WANDER;
    if (bot->isExposed) {
        if (utilityFlee > 0.0f) {
            intent = BOT_INTENT_FLEE;
        }
    } else if (needMatter && harvestVoxelIdx >= 0 && utilityHarvest >= utilityCombat) {
        intent = BOT_INTENT_HARVEST;
    } else if (hasEnemy) {
        intent = BOT_INTENT_COMBAT;
    }

    bool invalidIntent=(aw->intent==BOT_INTENT_HARVEST && harvestVoxelIdx<0) ||
        (aw->intent==BOT_INTENT_COMBAT && !hasEnemy) || aw->stuck>.6f;
    if(aw->intentTime>0 && !invalidIntent && !bot->isExposed && !(aw->intent==BOT_INTENT_WANDER && hasEnemy))intent=(BotIntent)aw->intent;
    else {aw->intent=intent;aw->intentTime=1;}

    Vector3 lookTarget = bot->pos;
    Vector3 moveDir = (Vector3){ 0.0f, 0.0f, 0.0f };
    bool moving = false;
    bool aimingAtEnemy = false;
    bool doMelee = false;
    bool doShoot = false;
    bool doBuild = false;
    bool doStartTether = false;
    bool doReleaseTether = false;

    if (intent == BOT_INTENT_WANDER) {
        if (bs->pathTimer <= 0.0f) {
            bs->moveTarget = (Vector3){
                (ai_random(playerIdx)*2-1)*FLOOR_SIZE,
                bot->pos.y,
                (ai_random(playerIdx)*2-1)*FLOOR_SIZE
            };
            bs->pathTimer = 5.0f;
        }
        lookTarget = bs->moveTarget;
        moveDir = world_delta(bs->moveTarget, bot->pos);
        moveDir.y = 0.0f;
        moving = true;
    } else if (intent == BOT_INTENT_HARVEST && harvestVoxelIdx >= 0) {
        lookTarget = voxels[harvestVoxelIdx].pos;
        moveDir = world_delta(lookTarget, bot->pos);
        moveDir.y = 0.0f;
        moving = (harvestDist > MELEE_RANGE * 0.85f);
        if (harvestDist <= MELEE_RANGE * 0.95f && bs->reactionTimer <= 0.0f) {
            doMelee = true;
        }
    } else if (intent == BOT_INTENT_FLEE && hasEnemy) {
        Vector3 away = world_delta(bot->pos, aw->known);
        away.y = 0.0f;
        if (v_length(away) > 1e-3f) {
            moveDir = v_norm(away);
        }
        lookTarget = aw->known;
        moving = true;

        if (harvestVoxelIdx >= 0 && harvestDist <= 8.0f) {
            lookTarget = voxels[harvestVoxelIdx].pos;
            moveDir = world_delta(lookTarget, bot->pos);
            moveDir.y = 0.0f;
            moving = true;
            if (harvestDist <= MELEE_RANGE * 0.95f && bs->reactionTimer <= 0.0f) {
                doMelee = true;
            }
        }

        if (canBuild && bot->matter >= MATTER_BUILD_COST && !bs->justBuilt) {
            if (!bot->isExposed && ai_random(playerIdx)<fminf(1,dt*2)) {
                doBuild = true;
            }
        }
    } else if (intent == BOT_INTENT_COMBAT && hasEnemy) {
        Player *target = ai_target_body(enemyIdx);
        aimingAtEnemy = true;
        Vector3 targetDest = isDirectlyVisible ? target->pos : bs->lastKnownTargetPos;
        lookTarget = targetDest;

        if (!isDirectlyVisible) {
            moveDir = world_delta(targetDest, bot->pos);
            moveDir.y = 0;
            moving = v_length(moveDir) > 1;
        } else if (target->isExposed) {
            moveDir = world_delta(targetDest, bot->pos);
            moveDir.y = 0.0f;
            moving = (enemyDist > MELEE_RANGE * 0.85f);

            if (aggressive && !bot->tetherHolding && enemyDist > MELEE_RANGE * 1.25f && isDirectlyVisible) {
                float debrisDistSq = FLT_MAX;
                int debrisIdx = find_nearest_dynamic_voxel(&bot->pos,
                                                          TETHER_RANGE * TETHER_RANGE,
                                                          &debrisDistSq);
                if (debrisIdx >= 0 && bs->reactionTimer <= 0.0f) {
                    lookTarget = voxels[debrisIdx].pos;
                    aimingAtEnemy = false;
                    doStartTether = true;
                }
            } else if (bot->tetherHolding && bs->reactionTimer <= 0.0f && enemyDist < TETHER_RANGE && isDirectlyVisible) {
                doReleaseTether = true;
            }

            if (enemyDist <= MELEE_RANGE * 0.95f && bs->reactionTimer <= 0.0f) {
                doMelee = true;
            }
        } else {
            const float desiredMin = 5.0f;
            const float desiredMax = 9.0f;
            if (enemyDist < desiredMin) {
                moveDir = world_delta(bot->pos, targetDest);
                moveDir.y = 0.0f;
                moving = true;
            } else if (enemyDist > desiredMax) {
                moveDir = world_delta(targetDest, bot->pos);
                moveDir.y = 0.0f;
                moving = true;
            } else {
                moving = false;
            }

            float reserve = fmaxf(MATTER_SHOT_COST * 3.0f, bot->matterMax * 0.2f);
            bool criticalMatter = bot->matter < reserve;
            // Only shoot if target is directly visible (not through walls)
            if (!criticalMatter && isDirectlyVisible && ai_ready_to_fire(playerIdx)) {
                doShoot = true;
            }
        }
    }

    if (bs->stateTimer <= 0.0f) {
        bs->justBuilt = false;
    }

    bot_apply_move(bot,bs,moving?moveDir:(Vector3){0},MOVE_SPEED,dt);

    if(aimingAtEnemy)ai_aim(playerIdx,lookTarget,dt);
    else {
        Vector3 direction=(moving && v_length(moveDir)>.01f)?moveDir:world_delta(lookTarget,bot->pos);
        if(v_length(direction)>.01f){float yaw,pitch;dir_to_yaw_pitch(direction,&yaw,&pitch);
            bot->yaw+=clampf(angle_diff_deg(bot->yaw,yaw),-180*dt,180*dt);
            bot->pitch+=clampf(pitch-bot->pitch,-120*dt,120*dt);}
    }

    if (doMelee) {
        perform_melee(playerIdx);
        bs->reactionTimer = reactionTime;
    }
    if (doShoot) {
        if(ai_ready_to_fire(playerIdx))FireVoxel(playerIdx);
    }
    if (doBuild) {
        perform_build(playerIdx);
        bs->justBuilt = true;
        bs->stateTimer = 1.5f;
    }
    if (doStartTether) {
        start_tether(playerIdx);
        bs->reactionTimer = reactionTime;
    }
    if (doReleaseTether) {
        release_tether(playerIdx);
        bs->reactionTimer = reactionTime;
    }

    // Jump if stuck (simple)
    if (moving && bot->onGround && aw->stuck>=.6f && aw->jumpDelay<=0) {
        aw->jumpDelay=1;aw->stuck=0;
        bot->vel.y = JUMP_SPEED;
        bot->onGround = false;
    }
}

#include "creative_net.inc"
static void net_send_world_to(int slot) {
    uint8_t packet[FPS_NET_MAX_PACKET];
    NetWriter writer;
    int static_count = 0;
    for (int i = 0; i < voxel_count; ++i)
        if (!voxels[i].simulate && !voxels[i].isBullet) ++static_count;
    net_writer_init(&writer, packet, sizeof(packet));
    net_write_header(&writer, NET_MSG_WORLD_BEGIN, 0, netTransport.session_id, netServerTick);
    net_write_u32(&writer, (uint32_t)static_count);
    net_write_u8(&writer, netRequestedCreative ? 1 : 0);
    net_write_f32(&writer, worldFloorHalfSize);
    net_write_u8(&writer, worldPeriodic ? 1 : 0);
    net_write_u8(&writer, useCustomMap ? 1 : 0);
    net_transport_send(&netTransport, slot, FPS_NET_CHANNEL_WORLD, packet, writer.length, true);

    int cursor = 0;
    while (cursor < voxel_count) {
        net_writer_init(&writer, packet, sizeof(packet));
        net_write_header(&writer, NET_MSG_WORLD_STATIC, 0, netTransport.session_id, netServerTick);
        size_t count_offset = writer.length;
        net_write_u16(&writer, 0);
        uint16_t count = 0;
        while (cursor < voxel_count && writer.length + 30 <= writer.capacity) {
            Voxel *v = &voxels[cursor++];
            if (v->simulate || v->isBullet) continue;
            net_write_u64(&writer, v->identity);
            net_write_i32(&writer, v->gx);
            net_write_i32(&writer, v->gy);
            net_write_i32(&writer, v->gz);
            net_write_u8(&writer, v->color.r);
            net_write_u8(&writer, v->color.g);
            net_write_u8(&writer, v->color.b);
            net_write_u8(&writer, v->color.a);
            net_write_u8(&writer, (uint8_t)v->type);
            net_write_u8(&writer, v->reinforced?1:0);
            ++count;
        }
        packet[count_offset] = (uint8_t)(count >> 8);
        packet[count_offset + 1] = (uint8_t)count;
        if (count) net_transport_send(&netTransport, slot, FPS_NET_CHANNEL_WORLD, packet, writer.length, true);
    }
    cm_net_send(slot);
    ex_pickup_snapshot(slot);
    net_writer_init(&writer, packet, sizeof(packet));
    clarity_net_snapshot(slot);
    hologram_net_snapshot(slot);combat_ui_snapshot(slot);eq_snapshot(slot);ex_snapshot(slot);fp_snapshot(slot);ducks_snapshot(slot);
    net_write_header(&writer, NET_MSG_WORLD_END, 0, netTransport.session_id, netServerTick);
    net_transport_send(&netTransport, slot, FPS_NET_CHANNEL_WORLD, packet, writer.length, true);
    regeneration_net_send(slot, true);
}

static void net_send_hello(void) {
    uint8_t packet[64];
    NetWriter writer;
    net_writer_init(&writer, packet, sizeof(packet));
    net_write_header(&writer, NET_MSG_HELLO, 0, 0, 0);
    net_write_u16(&writer, FPS_NET_PROTOCOL_VERSION);
    net_write_u8(&writer, netRequestedCreative ? 1 : 0);
    net_write_u8(&writer, (uint8_t)netRequestedLocalPlayers);
    net_transport_send(&netTransport, 0, FPS_NET_CHANNEL_CONTROL, packet, writer.length, true);
}

static void net_broadcast_lobby_state(void) {
    if (netTransport.role != NET_ROLE_HOST) return;
    uint8_t packet[96];
    NetWriter writer;
    net_writer_init(&writer, packet, sizeof(packet));
    net_write_header(&writer, NET_MSG_SESSION_STATE, 0, netTransport.session_id, netServerTick);
    net_write_u8(&writer, netRequestedCreative ? 1 : 0);
    net_write_u8(&writer, netLobbyStarted ? 1 : 0);
    net_write_u8(&writer,gameMode);net_write_u8(&writer,firefightCheckpoints);
    for (int i = 0; i < MAX_PLAYERS; ++i) {
        net_write_u8(&writer, netPlayerPresent[i] ? 1 : 0);
        net_write_u8(&writer, netPlayerReady[i] ? 1 : 0);
    }
    net_transport_broadcast(&netTransport, FPS_NET_CHANNEL_CONTROL, packet, writer.length, true);
}

static void net_send_ready(bool ready) {
    if (netTransport.role != NET_ROLE_CLIENT || netTransport.local_player_slot < 0) return;
    uint8_t packet[48];
    NetWriter writer;
    net_writer_init(&writer, packet, sizeof(packet));
    net_write_header(&writer, NET_MSG_READY, 0, netTransport.session_id, netServerTick);
    net_write_u8(&writer, ready ? 1 : 0);
    net_transport_send(&netTransport, 0, FPS_NET_CHANNEL_CONTROL, packet, writer.length, true);
}

static bool net_lobby_can_start(void) {
    for (int i = 1; i < MAX_PLAYERS; ++i)
        if (netPlayerPresent[i] && !netPlayerReady[i]) return false;
    return true;
}

static void net_host_start_match(void) {
    if (netTransport.role != NET_ROLE_HOST || netLobbyStarted) return;
    netLobbyStarted = true;
    if(netRequestedCreative){fprintf(stderr,"LAN editing is not supported by the arena editor\n");return;}
    if(useCustomMap&&cmSelectedPath[0]&&!ce_validate_selected(gameMode==GAME_MODE_FIREFIGHT))return;
    ResetGame();
    activePlayers = 1;
    for (int i = 1; i < MAX_PLAYERS; ++i) {
        if (netPlayerPresent[i]) activePlayers = i + 1;
    }
    if(gameMode==GAME_MODE_FIREFIGHT)activePlayers=MAX_COMBATANTS;
    uint8_t packet[48];
    NetWriter writer;
    net_writer_init(&writer, packet, sizeof(packet));
    net_write_header(&writer, NET_MSG_START, 0, netTransport.session_id, netServerTick);
    net_write_u8(&writer, netRequestedCreative ? 1 : 0);
    net_transport_broadcast(&netTransport, FPS_NET_CHANNEL_CONTROL, packet, writer.length, true);
    for (int slot = 1; slot < MAX_PLAYERS; ++slot) {
        if (netTransport.peers[slot].welcomed) net_send_world_to(slot);
    }
    netLastStaticGenerationSent = staticHashGeneration;
    gameState = netRequestedCreative ? GAME_STATE_CREATIVE : GAME_STATE_PLAYING;
}

static void net_write_player_state(NetWriter *writer, int slot) {
    Player *p = &players[slot];
    NetPlayerVisualState visual = { 0 };
    if(slot<MAX_PLAYERS && p->meleeSwingActive && p->swordSwing){visual.flags|=NET_PLAYER_VISUAL_SWORD;if(swordDirection[slot])visual.flags|=NET_PLAYER_VISUAL_SWORD_REVERSE;}
    visual.shot_sequence = weaponVisuals[slot].shot_sequence;
    if (p->dynamicShotActive) visual.flags |= NET_PLAYER_VISUAL_POWERED_SHOT;
    float shot_age = (float)GetTime() - weaponVisuals[slot].shot_time;
    visual.shot_age_ms = shot_age >= 0 && shot_age < WEAPON_SHOT_SECONDS
        ? (uint8_t)fminf(119, floorf(shot_age * 1000)) : 255;
    float melee_progress = melee_anim_progress(p, (float)GetTime());
    if (melee_progress >= 0.0f && melee_progress < 1.0f) {
        visual.flags |= NET_PLAYER_VISUAL_MELEE;
        visual.melee_progress = (uint8_t)lrintf(saturatef(melee_progress) * 255.0f);
    }
    if (p->tetherHolding && p->tetherVoxel >= 0 && p->tetherVoxel < voxel_count &&
        voxels[p->tetherVoxel].identity == p->tetherVoxelIdentity &&
        (!voxels[p->tetherVoxel].simulate || voxels[p->tetherVoxel].vgs_active)) {
        visual.flags |= NET_PLAYER_VISUAL_TETHER;
        if (p->goldTetherHolding) visual.flags |= NET_PLAYER_VISUAL_GOLD_TETHER;
        Vector3 target;
        if (player_tether_visual_target(slot, &target)) {
            visual.tether_x = target.x;
            visual.tether_y = target.y;
            visual.tether_z = target.z;
        } else {
            visual.tether_x = voxels[p->tetherVoxel].pos.x;
            visual.tether_y = voxels[p->tetherVoxel].pos.y;
            visual.tether_z = voxels[p->tetherVoxel].pos.z;
        }
    }
    if(p->drainTarget>0 && p->drainTarget<=activePlayers){
        visual.flags|=NET_PLAYER_VISUAL_TETHER|NET_PLAYER_VISUAL_DRAIN;
        int targetSlot=p->drainTarget-1;
        if(targetSlot>=0 && players[targetSlot].matter<=(players[targetSlot].enemyType==ENEMY_TYPE_FOUNDRY?1:0))visual.flags|=NET_PLAYER_VISUAL_DRAIN_IDLE;
        Vector3 target=players[p->drainTarget-1].pos;
        visual.tether_x=target.x;visual.tether_y=target.y;visual.tether_z=target.z;
    }
    if(p->actorGrappleTarget>0 && p->actorGrappleTarget<=activePlayers){
        Vector3 point=players[p->actorGrappleTarget-1].pos;
        visual.flags|=NET_PLAYER_VISUAL_TETHER;visual.actor_target=p->actorGrappleTarget;
        visual.tether_x=point.x;visual.tether_y=point.y;visual.tether_z=point.z;
    }
    if((visual.flags&NET_PLAYER_VISUAL_TETHER)&&!(visual.flags&(NET_PLAYER_VISUAL_GOLD_TETHER|NET_PLAYER_VISUAL_DRAIN))&&slot<MAX_PLAYERS){
        WeakTetherCoupling c=weakTethers[slot];
        if(weak_tether_sample(slot,&c)){
            visual.tether_x=c.target.x;visual.tether_y=c.target.y;visual.tether_z=c.target.z;
            visual.tether_identity=c.identity;visual.tether_vx=c.velocity.x;visual.tether_vy=c.velocity.y;visual.tether_vz=c.velocity.z;
            visual.tether_inverse_mass=c.anchored?0:1/fmaxf(c.mass,TETHER_REFERENCE_MASS);
        }
    }
    net_write_u8(writer, (uint8_t)slot);
    net_write_u32(writer, netLastProcessedInput[slot]);
    net_write_f32(writer, p->pos.x); net_write_f32(writer, p->pos.y); net_write_f32(writer, p->pos.z);
    net_write_f32(writer, p->vel.x); net_write_f32(writer, p->vel.y); net_write_f32(writer, p->vel.z);
    net_write_f32(writer, p->yaw); net_write_f32(writer, p->pitch);
    net_write_f32(writer, p->yaw_vel); net_write_f32(writer, p->pitch_vel);
    net_write_f32(writer, p->matter); net_write_f32(writer, p->respawn_timer);
    net_write_i16(writer, (int16_t)p->kills); net_write_i16(writer, (int16_t)p->deaths);
    net_write_i16(writer, (int16_t)p->debrisKills);
    net_write_u8(writer, (p->onGround ? 1u : 0u) | (p->isExposed ? 2u : 0u) |
                        (p->goldTetherCharged ? NET_PLAYER_STATE_GOLD_TETHER_CHARGED : 0u) |
                        (p->grappleAirborne ? NET_PLAYER_STATE_GRAPPLE_CARRY : 0u));
    net_write_u8(writer,grenadeInventory[slot]);
    net_write_player_visual(writer, &visual);
}

static bool net_read_player_state(NetReader *reader, int *slot_out, NetPlayerWireState *state) {
    int slot = net_read_u8(reader);
    state->acknowledged_input = net_read_u32(reader);
    state->pos = (Vector3){ net_read_f32(reader), net_read_f32(reader), net_read_f32(reader) };
    state->vel = (Vector3){ net_read_f32(reader), net_read_f32(reader), net_read_f32(reader) };
    state->yaw = net_read_f32(reader); state->pitch = net_read_f32(reader);
    state->yaw_vel = net_read_f32(reader); state->pitch_vel = net_read_f32(reader);
    state->matter = net_read_f32(reader); state->respawn_timer = net_read_f32(reader);
    state->kills = net_read_i16(reader); state->deaths = net_read_i16(reader);
    state->debris_kills = net_read_i16(reader); state->flags = net_read_u8(reader);
    state->grenades=net_read_u8(reader);if(state->grenades>2)return false;
    if (!net_read_player_visual(reader, &state->visual)) return false;
    *slot_out = slot;
    return !reader->failed && slot >= 0 && slot < MAX_PLAYERS;
}

static void net_reconcile_local(int slot, const NetPlayerWireState *state) {
    Player *p = &players[slot];
    p->pos = state->pos; p->vel = state->vel;
    p->onGround=(state->flags&1u)!=0;p->grappleAirborne=(state->flags&NET_PLAYER_STATE_GRAPPLE_CARRY)!=0;
    p->yaw = state->yaw; p->pitch = state->pitch;
    p->yaw_vel = state->yaw_vel; p->pitch_vel = state->pitch_vel;
    if(fp_active()&&(ff_input_blocked(slot)||p->respawn_timer>0)){netPredictionCount[slot]=netPredictionHead[slot]=0;return;}
    int kept = 0;
    NetPredictedCommand replay[NET_PREDICTION_HISTORY];
    for (int i = 0; i < netPredictionCount[slot]; ++i) {
        NetPredictedCommand item = netPredictionHistory[slot][(netPredictionHead[slot] + i) % NET_PREDICTION_HISTORY];
        if (item.command.sequence > state->acknowledged_input) replay[kept++] = item;
    }
    netPredictionHead[slot] = 0; netPredictionCount[slot] = kept;
    for (int i = 0; i < kept; ++i) {
        netPredictionHistory[slot][i] = replay[i];
        if (netRequestedCreative) net_apply_creative_command(p, &replay[i].command, replay[i].dt);
        else {
            net_apply_movement_command(p, &replay[i].command, replay[i].dt);
            net_integrate_player(p, replay[i].dt, true);
        }
    }
}

static void net_on_connect(NetTransport *transport, int slot, bool connected, void *user) {
    (void)user;
    if (transport->role == NET_ROLE_CLIENT && connected) net_send_hello();
    if (transport->role == NET_ROLE_HOST && !connected && slot >= 1 && slot < MAX_PLAYERS) {
        uint8_t owned = netPeerPlayerMask[slot];
        for (int player_slot = 0; player_slot < MAX_PLAYERS; ++player_slot) {
            if (!(owned & (1u << player_slot))) continue;
            fp_death(player_slot,players[player_slot].pos);
            ex_reset_player(player_slot);exLastCycleInput[player_slot]=0;
            for(int n=0;n<EX_GLOBS;n++)if(exGlobs[n].owner==player_slot)exGlobs[n].id=0;
            for(int n=0;n<EX_FIELDS;n++)if(exFields[n].owner==player_slot)exFields[n].owner=-1;
            netPlayerPresent[player_slot] = false;
            if(players[player_slot].tetherHolding)release_tether(player_slot);
            players[player_slot].actorGrappleTarget=0;players[player_slot].drainTarget=0;
            players[player_slot].respawn_timer=9999;combatantLife[player_slot]=LIFE_UNUSED;prepReady[player_slot]=true;prepChoices[player_slot]=-1;
            netPlayerReady[player_slot] = false;
            netHasPendingInput[player_slot] = false;
            for(int n=0;n<CLARITY_GRENADES;n++)if(grenades[n].id && grenades[n].owner==player_slot)grenades[n].owner=-1;
            for(int v=0;v<voxel_count;v++)if(voxels[v].explosionUntil>clarityClock && voxels[v].owner==player_slot)voxels[v].owner=-1;
        }
        netPeerPlayerMask[slot] = 0;
        if(gameMode!=GAME_MODE_FIREFIGHT)while (activePlayers > 1 && !netPlayerPresent[activePlayers - 1]) --activePlayers;
        net_broadcast_lobby_state();
    }
}

static void net_on_receive(NetTransport *transport, int peer_slot, uint8_t channel,
                           const uint8_t *data, size_t length, void *user) {
    (void)channel; (void)user;
    NetReader reader;
    NetPacketHeader header;
    net_reader_init(&reader, data, length);
    if (!net_read_header(&reader, &header)) {
        NetReader probe;net_reader_init(&probe,data,length);
        uint32_t magic=net_read_u32(&probe);uint16_t version=net_read_u16(&probe);
        if(!probe.failed && magic==FPS_NET_MAGIC && version!=FPS_NET_PROTOCOL_VERSION) {
            snprintf(transport->last_error,sizeof(transport->last_error),"Incompatible LAN protocol %u (expected %u). Use the same game build.",version,FPS_NET_PROTOCOL_VERSION);
            fprintf(stderr,"%s\n",transport->last_error);
            if(transport->role==NET_ROLE_HOST && peer_slot>0) {
                uint8_t reply[32];NetWriter w;net_writer_init(&w,reply,sizeof(reply));
                net_write_header(&w,NET_MSG_REJECT,0,transport->session_id,0);
                net_transport_send(transport,peer_slot,FPS_NET_CHANNEL_CONTROL,reply,w.length,true);
                enet_peer_disconnect_later(transport->peers[peer_slot].peer,FPS_NET_PROTOCOL_VERSION);
            }
        }
        return;
    }
    if (transport->role == NET_ROLE_HOST && header.type == NET_MSG_HELLO) {
        uint16_t version = net_read_u16(&reader);
        bool creative = net_read_u8(&reader) != 0;
        int requested_players = net_read_u8(&reader);
        if (reader.failed || version != FPS_NET_PROTOCOL_VERSION || creative != netRequestedCreative ||
            requested_players < 1 || requested_players > MAX_PLAYERS || peer_slot<1 || transport->peers[peer_slot].welcomed) return;
        uint8_t assigned_mask = 0;
        for (int player_slot = 0; player_slot < MAX_PLAYERS && requested_players > 0; ++player_slot) {
            if (netPlayerPresent[player_slot]) continue;
            assigned_mask |= (uint8_t)(1u << player_slot);
            --requested_players;
        }
        if (requested_players > 0) return;
        transport->peers[peer_slot].welcomed = true;
        netPeerPlayerMask[peer_slot] = assigned_mask;
        uint8_t assigned_count = 0;
        for (int player_slot = 0; player_slot < MAX_PLAYERS; ++player_slot) {
            if (!(assigned_mask & (1u << player_slot))) continue;
            ++assigned_count;
            netPlayerPresent[player_slot] = true;
            netPlayerReady[player_slot] = false;
            eq_reset(player_slot);
            ex_reset_player(player_slot);players[player_slot].goldTetherCharged=false;
            grenadeInventory[player_slot]=fp_active()?0:1;grenadeCooldown[player_slot]=0;netLastGrenadeInput[player_slot]=0;
            players[player_slot].respawn_timer=0;players[player_slot].invuln_timer=2;
            players[player_slot].matter=players[player_slot].matterMax=MATTER_MAX_DEFAULT;players[player_slot].isExposed=false;
            combatantLife[player_slot]=LIFE_ALIVE;
            if(gameMode==GAME_MODE_FIREFIGHT){combatantTeam[player_slot]=0;playerInput[player_slot]=INPUT_TYPE_KEYBOARD;firefightHumans=firefightHumans>player_slot?firefightHumans:player_slot+1;
                if(fpCheckpoint.valid){fpCheckpoint.humans[player_slot]=players[player_slot];fpCheckpoint.equipment[player_slot]=equipment[player_slot];fpCheckpoint.grenades[player_slot]=0;fpCheckpoint.selected[player_slot]=0;memset(fpCheckpoint.special[player_slot],0,sizeof(fpCheckpoint.special[player_slot]));}
            }
            players[player_slot].pos = pick_player_spawn(player_slot);
            if (player_slot + 1 > activePlayers) activePlayers = player_slot + 1;
        }
        uint8_t packet[64]; NetWriter writer;
        net_writer_init(&writer, packet, sizeof(packet));
        net_write_header(&writer, NET_MSG_WELCOME, 0, transport->session_id, netServerTick);
        net_write_u8(&writer, assigned_count);
        for (int player_slot = 0; player_slot < MAX_PLAYERS; ++player_slot)
            if (assigned_mask & (1u << player_slot)) net_write_u8(&writer, (uint8_t)player_slot);
        net_write_u8(&writer, creative ? 1 : 0);
        net_write_u8(&writer, netLobbyStarted ? 1 : 0);
        net_write_u8(&writer,gameMode);net_write_u8(&writer,firefightCheckpoints);
        net_transport_send(transport, peer_slot, FPS_NET_CHANNEL_CONTROL, packet, writer.length, true);
        if (netStatsEnabled) {
            fprintf(stderr, "[net] peer=%d assigned player mask=0x%02x\n", peer_slot, assigned_mask);
        }
        net_broadcast_lobby_state();
        return;
    }
    if (transport->role == NET_ROLE_HOST && header.type == NET_MSG_READY && peer_slot >= 1) {
        if (header.session_id != transport->session_id || !transport->peers[peer_slot].welcomed) return;
        bool ready = net_read_u8(&reader) != 0;
        for (int slot = 0; slot < MAX_PLAYERS; ++slot)
            if (netPeerPlayerMask[peer_slot] & (1u << slot)) netPlayerReady[slot] = ready;
        if (!reader.failed) {net_broadcast_lobby_state();if(netLobbyStarted && ready)net_send_world_to(peer_slot);}
        return;
    }
    if (transport->role == NET_ROLE_HOST && header.type == NET_MSG_INPUT && peer_slot >= 1) {
        NetInputCommand command;
        int player_slot = net_read_u8(&reader);
        if (header.session_id == transport->session_id && player_slot >= 0 && player_slot < MAX_PLAYERS &&
            (netPeerPlayerMask[peer_slot] & (1u << player_slot)) && net_read_input(&reader, &command)) {
            if(command.pressed & NET_INPUT_GRENADE_CYCLE){if(command.sequence<=exLastCycleInput[player_slot] || command.sequence<=netLastProcessedInput[player_slot])command.pressed&=~NET_INPUT_GRENADE_CYCLE;else exLastCycleInput[player_slot]=command.sequence;}
            if(command.pressed & NET_INPUT_AIM){if((command.sequence<=netLastAimInput[player_slot] || command.sequence<=netLastProcessedInput[player_slot]))command.pressed&=~NET_INPUT_AIM;else netLastAimInput[player_slot]=command.sequence;}
            if(command.pressed & NET_INPUT_HOLOGRAM){if(command.sequence<=netLastHologramInput[player_slot])command.pressed&=~NET_INPUT_HOLOGRAM;else netLastHologramInput[player_slot]=command.sequence;}
            if(command.pressed & NET_INPUT_GRENADE){if(command.sequence<=netLastGrenadeInput[player_slot])command.pressed&=~NET_INPUT_GRENADE;else netLastGrenadeInput[player_slot]=command.sequence;}
            uint32_t accumulated_pressed = netHasPendingInput[player_slot] ? netPendingInput[player_slot].pressed : 0;
            uint32_t aimToggle=(accumulated_pressed^command.pressed)&NET_INPUT_AIM;
            accumulated_pressed=((accumulated_pressed|command.pressed)&~NET_INPUT_AIM)|aimToggle;
            if (command.sequence > netLastProcessedInput[player_slot] &&
                (!netHasPendingInput[player_slot] || command.sequence >= netPendingInput[player_slot].sequence)) {
                netPendingInput[player_slot] = command;
            }
            netPendingInput[player_slot].pressed=accumulated_pressed;
            if (accumulated_pressed) {
                if (netPendingInput[player_slot].sequence < netLastProcessedInput[player_slot])
                    netPendingInput[player_slot].sequence = netLastProcessedInput[player_slot];
                netHasPendingInput[player_slot] = true;
            } else if (command.sequence > netLastProcessedInput[player_slot]) {
                netHasPendingInput[player_slot] = true;
            }
        }
        return;
    }
    if (transport->role != NET_ROLE_CLIENT) return;
    if (header.type == NET_MSG_WELCOME) {
        ducks_reset();
        fp_new_run();fpStateTick=fpReceivedRevision=0;memset(fpActorTick,0,sizeof(fpActorTick));free(fpIncoming);fpIncoming=NULL;fpIncomingNext=fpIncomingCount=0;
        clarity_net_reset();
        memset(holograms,0,sizeof(holograms));hologramReceiveTick=0;
        regeneration_reset();regeneration.serial=0;
        transport->session_id = header.session_id;
        netLocalPlayerCount = net_read_u8(&reader);
        if (netLocalPlayerCount < 1 || netLocalPlayerCount > MAX_PLAYERS) return;
        for (int i = 0; i < MAX_PLAYERS; ++i) netLocalPlayerSlots[i] = -1;
        uint8_t local_mask = 0;
        for (int i = 0; i < netLocalPlayerCount; ++i) {
            int local_slot = net_read_u8(&reader);
            if (local_slot < 0 || local_slot >= MAX_PLAYERS || (local_mask & (1u << local_slot))) return;
            local_mask |= (uint8_t)(1u << local_slot);
            netLocalPlayerSlots[i] = local_slot;
        }
        transport->local_player_slot = netLocalPlayerSlots[0];
        netRequestedCreative = net_read_u8(&reader) != 0;
        bool joiningMatch=net_read_u8(&reader)!=0;
        gameMode=(GameMode)net_read_u8(&reader);firefightCheckpoints=net_read_u8(&reader)!=0;
        if (reader.failed) return;
        activePlayers = clamp_active_players(netLocalPlayerSlots[netLocalPlayerCount - 1] + 1);
        if (netStatsEnabled) {
            fprintf(stderr, "[net] assigned %d local player(s), first slot=%d\n",
                    netLocalPlayerCount, transport->local_player_slot);
        }
        gameState = GAME_STATE_LOBBY;
        if(joiningMatch){netLobbyStarted=true;netWorldReady=false;net_send_ready(true);}
        return;
    }
    if (header.session_id != transport->session_id) return;
    if(fp_receive((NetMessageType)header.type,&reader,header.server_tick))return;
    if(regeneration_net_receive((NetMessageType)header.type,&reader))return;
    if(ex_receive((NetMessageType)header.type,&reader,header.server_tick))return;
    if(eq_receive((NetMessageType)header.type,&reader,header.server_tick))return;
    if(combat_ui_receive((NetMessageType)header.type,&reader,header.server_tick))return;
    if(hologram_net_receive((NetMessageType)header.type,&reader,header.server_tick))return;
    if(ducks_receive((NetMessageType)header.type,&reader,header.server_tick))return;
    if(clarity_net_receive((NetMessageType)header.type,&reader,header.server_tick))return;
    if (header.type == NET_MSG_SESSION_STATE) {
        netRequestedCreative = net_read_u8(&reader) != 0;
        netLobbyStarted = net_read_u8(&reader) != 0;
        gameMode=(GameMode)net_read_u8(&reader);firefightCheckpoints=net_read_u8(&reader)!=0;
        activePlayers = 1;
        for (int i = 0; i < MAX_PLAYERS; ++i) {
            netPlayerPresent[i] = net_read_u8(&reader) != 0;
            netPlayerReady[i] = net_read_u8(&reader) != 0;
            if (netPlayerPresent[i]) activePlayers = i + 1;
        }
        if(netLobbyStarted && gameMode==GAME_MODE_FIREFIGHT)activePlayers=MAX_COMBATANTS;
        if (!netLobbyStarted) gameState = GAME_STATE_LOBBY;
    } else if (header.type == NET_MSG_START) {
        for (int i = 0; i < MAX_PLAYERS; ++i) weapon_visual_reset(&weaponVisuals[i]);
        netLobbyStarted = true;
        netRequestedCreative = net_read_u8(&reader) != 0;
        netWorldReady = false;
    } else if (header.type == NET_MSG_WORLD_BEGIN) {
        (void)net_read_u32(&reader); netRequestedCreative = net_read_u8(&reader) != 0;
        float extent=net_read_f32(&reader);int periodic=net_read_u8(&reader);
        if(reader.failed || !isfinite(extent) || extent<20 || extent>128 || periodic>1) return;
        int custom=net_read_u8(&reader);if(reader.failed||custom>1)return;useCustomMap=custom!=0;
        worldFloorHalfSize=extent;worldPeriodic=periodic!=0;
        clear_world_voxels(); clear_pickups(); net_proxy_map_clear(); netWorldReady = false;
    } else if (header.type == NET_MSG_WORLD_STATIC) {
        uint16_t count = net_read_u16(&reader);
        for (uint16_t i = 0; i < count && !reader.failed; ++i) {
            uint64_t identity = net_read_u64(&reader);
            int gx = net_read_i32(&reader), gy = net_read_i32(&reader), gz = net_read_i32(&reader);
            Color color = { net_read_u8(&reader), net_read_u8(&reader), net_read_u8(&reader), net_read_u8(&reader) };
            int type = net_read_u8(&reader),reinforced=net_read_u8(&reader);
            if(reader.failed||reinforced>1||type>1||gx< -512||gx>512||gy<0||gy>512||gz< -512||gz>512)return;
            int index = add_static_voxel_at_grid(gx, gy, gz, color, type);
            if (index >= 0) {
                voxels[index].reinforced=reinforced!=0;
                voxels[index].identity = identity;
                if (identity >= nextVoxelIdentity) nextVoxelIdentity = identity + 1;
            }
        }
    } else if (header.type == NET_MSG_MAP_METADATA) {
        cm_net_receive(&reader);
    } else if (header.type == NET_MSG_WORLD_END) {
        rebuild_all_voxel_surfaces(); init_static_hash(); meshDirty = true; netWorldReady = true;
        gameState = netRequestedCreative ? GAME_STATE_CREATIVE : GAME_STATE_PLAYING;
    } else if (header.type == NET_MSG_WORLD_PICKUPS) {
        int start=net_read_u8(&reader),count=net_read_u8(&reader);
        if(start+count>MAX_PICKUPS || count>48)return;
        for (int i=start; i<start+count && !reader.failed; ++i) {
            pickups[i].pos = (Vector3){ net_read_f32(&reader), net_read_f32(&reader), net_read_f32(&reader) };
            pickups[i].respawnTimer = net_read_f32(&reader);
            pickups[i].type = (PickupType)(net_read_u8(&reader) % PICKUP_TYPE_COUNT);
            pickups[i].active = net_read_u8(&reader) != 0;
        }
    } else if (header.type == NET_MSG_PLAYER_STATE) {
        uint8_t count = net_read_u8(&reader);
        netServerTick = header.server_tick;
        for (uint8_t i = 0; i < count; ++i) {
            int slot; NetPlayerWireState state;
            if (!net_read_player_state(&reader, &slot, &state)) break;
            netPlayerPresent[slot] = true;
            if (slot + 1 > activePlayers) activePlayers = slot + 1;
            players[slot].actorGrappleTarget=state.visual.actor_target<=MAX_COMBATANTS?state.visual.actor_target:0;
            tether_grapple_receive(slot,state.visual.flags,
                (Vector3){state.visual.tether_x,state.visual.tether_y,state.visual.tether_z},
                (Vector3){state.visual.tether_vx,state.visual.tether_vy,state.visual.tether_vz},state.visual.tether_inverse_mass,header.server_tick);
            players[slot].respawn_timer=state.respawn_timer;
            if (net_local_index_for_slot(slot) >= 0) net_reconcile_local(slot, &state);
            else {
                Player *p = &players[slot];
                p->pos = state.pos; p->vel = state.vel; p->yaw = state.yaw; p->pitch = state.pitch;
                p->yaw_vel = state.yaw_vel; p->pitch_vel = state.pitch_vel;
                p->onGround=(state.flags&1u)!=0;p->grappleAirborne=(state.flags&NET_PLAYER_STATE_GRAPPLE_CARRY)!=0;
            }
            Player *p = &players[slot];
            grenadeInventory[slot]=state.grenades;
            p->matter = state.matter; p->respawn_timer = state.respawn_timer;
            p->kills = state.kills; p->deaths = state.deaths; p->debrisKills = state.debris_kills;
            p->isExposed = (state.flags & 2u) != 0;
            bool authoritative_melee = (state.visual.flags & NET_PLAYER_VISUAL_MELEE) != 0;
            bool local_slot = net_local_index_for_slot(slot) >= 0;
            bool pending_local_melee = local_slot &&
                                       netPredictedMeleeSequence[slot] != 0 &&
                                       state.acknowledged_input < netPredictedMeleeSequence[slot];
            if (authoritative_melee) {
                float progress = (float)state.visual.melee_progress / 255.0f;
                p->meleeSwingActive = true;
                p->swordSwing=(state.visual.flags&NET_PLAYER_VISUAL_SWORD)!=0;
                p->meleeSwingStartTime = (float)GetTime() - progress * ((state.visual.flags&NET_PLAYER_VISUAL_SWORD)?SWORD_ANIM_SECONDS:MELEE_ANIM_DURATION_SECONDS);
                if(state.visual.flags&NET_PLAYER_VISUAL_SWORD)swordDirection[slot]=(state.visual.flags&NET_PLAYER_VISUAL_SWORD_REVERSE)!=0;
                if (local_slot && state.acknowledged_input >= netPredictedMeleeSequence[slot]) {
                    netPredictedMeleeSequence[slot] = 0;
                }
            } else if (!pending_local_melee) {
                p->meleeSwingActive = false;
                p->meleeSwingHitApplied = false;
                if (local_slot && state.acknowledged_input >= netPredictedMeleeSequence[slot]) {
                    netPredictedMeleeSequence[slot] = 0;
                }
            }
            p->netTetherVisualActive = (state.visual.flags & NET_PLAYER_VISUAL_TETHER) != 0;
            p->netDrainVisualActive = (state.visual.flags & NET_PLAYER_VISUAL_DRAIN) != 0;
            p->netDrainIdle=(state.visual.flags & NET_PLAYER_VISUAL_DRAIN_IDLE)!=0;
            p->dynamicShotActive = (state.visual.flags & NET_PLAYER_VISUAL_POWERED_SHOT) != 0;
            p->goldTetherCharged = (state.flags & NET_PLAYER_STATE_GOLD_TETHER_CHARGED) != 0;
            weapon_visual_receive(&weaponVisuals[slot], state.visual.shot_sequence,
                                  state.visual.shot_age_ms, (float)GetTime());
            p->netGoldTetherVisualActive = (state.visual.flags & NET_PLAYER_VISUAL_GOLD_TETHER) != 0;
            if (p->netTetherVisualActive) {
                p->netTetherVisualTarget = (Vector3){ state.visual.tether_x,
                                                      state.visual.tether_y,
                                                      state.visual.tether_z };
            }
        }
        net_proxy_expire(netServerTick);
    } else if (header.type == NET_MSG_DYNAMIC_POSES) {
        uint16_t count = net_read_u16(&reader);
        for (uint16_t i = 0; i < count && !reader.failed; ++i) {
            NetVoxelProxy proxy = { 0 };
            proxy.identity = net_read_u64(&reader);
            proxy.center = (Vector3){ net_read_f32(&reader), net_read_f32(&reader), net_read_f32(&reader) };
            proxy.x_axis = (Vector3){ net_read_f32(&reader), net_read_f32(&reader), net_read_f32(&reader) };
            proxy.y_axis = (Vector3){ net_read_f32(&reader), net_read_f32(&reader), net_read_f32(&reader) };
            proxy.z_axis = (Vector3){ net_read_f32(&reader), net_read_f32(&reader), net_read_f32(&reader) };
            proxy.color = (Color){ net_read_u8(&reader), net_read_u8(&reader), net_read_u8(&reader), 255 };
            proxy.is_bullet = net_read_u8(&reader) != 0;
            proxy.last_tick = header.server_tick;
            if (!reader.failed) net_proxy_upsert(proxy);
        }
    }
}

static void net_host_send_dynamic_poses(void) {
    if (net_transport_connected_clients(&netTransport) <= 0 || voxel_count <= 0) return;
    enum { POSE_BUDGET = 192 };
    int sent = 0, visited = 0;
    uint8_t packet[FPS_NET_MAX_PACKET];
    while (sent < POSE_BUDGET && visited < voxel_count) {
        NetWriter writer; net_writer_init(&writer, packet, sizeof(packet));
        net_write_header(&writer, NET_MSG_DYNAMIC_POSES, 0, netTransport.session_id, netServerTick);
        size_t count_offset = writer.length; net_write_u16(&writer, 0);
        uint16_t count = 0;
        while (sent < POSE_BUDGET && visited < voxel_count && writer.length + 60 <= writer.capacity) {
            if (netDynamicSendCursor >= voxel_count) netDynamicSendCursor = 0;
            Voxel *v = &voxels[netDynamicSendCursor++];
            ++visited;
            if (!v->simulate || !v->particles[0] || !v->particles[1] || !v->particles[2] || !v->particles[4]) continue;
            Vector3 center = { 0 };
            for (int k = 0; k < 8; ++k) center = v_add(center, v->particles[k]->pos);
            center = v_mul(center, 0.125f);
            Vector3 x_axis = v_sub(v->particles[1]->pos, v->particles[0]->pos);
            Vector3 y_axis = v_sub(v->particles[2]->pos, v->particles[0]->pos);
            Vector3 z_axis = v_sub(v->particles[4]->pos, v->particles[0]->pos);
            Color color = voxel_display_color(v);
            net_write_u64(&writer, v->identity);
            net_write_f32(&writer, center.x); net_write_f32(&writer, center.y); net_write_f32(&writer, center.z);
            net_write_f32(&writer, x_axis.x); net_write_f32(&writer, x_axis.y); net_write_f32(&writer, x_axis.z);
            net_write_f32(&writer, y_axis.x); net_write_f32(&writer, y_axis.y); net_write_f32(&writer, y_axis.z);
            net_write_f32(&writer, z_axis.x); net_write_f32(&writer, z_axis.y); net_write_f32(&writer, z_axis.z);
            net_write_u8(&writer, color.r); net_write_u8(&writer, color.g); net_write_u8(&writer, color.b);
            net_write_u8(&writer, v->isBullet ? 1 : 0);
            ++count; ++sent;
        }
        packet[count_offset] = (uint8_t)(count >> 8); packet[count_offset + 1] = (uint8_t)count;
        if (!count) break;
        net_transport_broadcast(&netTransport, FPS_NET_CHANNEL_SNAPSHOT, packet, writer.length, false);
    }
}

static void net_host_tick(void) {
    ++netServerTick;
    if (!netLobbyStarted) {
        if ((netServerTick % 15u) == 0u) net_broadcast_lobby_state();
        return;
    }
    for (int slot = 1; slot < MAX_PLAYERS; ++slot) {
        if (!netPlayerPresent[slot] || !netHasPendingInput[slot]) continue;
        if(gameState==GAME_STATE_GAMEOVER){netHasPendingInput[slot]=false;continue;}
        NetInputCommand command = netPendingInput[slot];
        netHasPendingInput[slot] = false;
        if(gameMode==GAME_MODE_FIREFIGHT && firefightWaveState==FIREFIGHT_STATE_LOOT && (command.pressed&NET_INPUT_PREP_READY))prepReady[slot]=!prepReady[slot];
        if(gameMode==GAME_MODE_FIREFIGHT && firefightWaveState==FIREFIGHT_STATE_INTERMISSION){
            if(command.pressed&NET_INPUT_PREP_MENU)prepMenuOpen[slot]=!prepMenuOpen[slot];
            if(prepMenuOpen[slot]){
                if(command.pressed&(NET_INPUT_PREP_LEFT|NET_INPUT_PREP_RIGHT)){prepChoices[slot]=ff_upgrade_choice(slot,prepChoices[slot],command.pressed&NET_INPUT_PREP_LEFT?-1:1);prepReady[slot]=false;}
                if(command.pressed&NET_INPUT_PREP_READY)prepReady[slot]=!prepReady[slot];
            }
        }
        if(gameMode==GAME_MODE_FIREFIGHT && (players[slot].respawn_timer>0 || ff_input_blocked(slot))){netLastProcessedInput[slot]=command.sequence;continue;}
        if (netRequestedCreative) {
            creativeBrushSpan[slot] = clampi(command.creative_brush, CREATIVE_BRUSH_MIN, CREATIVE_BRUSH_MAX);
            creativeBlockColorIndex[slot] = command.creative_color;
            creativePickupType[slot] = command.creative_pickup % PICKUP_TYPE_COUNT;
            net_apply_creative_command(&players[slot], &command, 1.0f / FPS_NET_TICK_RATE);
            if (command.pressed & NET_INPUT_CREATIVE_PLACE) creative_place_voxels(slot);
            if (command.pressed & NET_INPUT_CREATIVE_REMOVE) creative_remove_voxels(slot);
            if (command.pressed & NET_INPUT_CREATIVE_PICKUP) creative_place_pickup(slot);
            if (command.pressed & NET_INPUT_CREATIVE_REMOVE_PICKUP) creative_remove_pickup(slot);
            if (command.pressed & NET_INPUT_CREATIVE_ACTIVATE) creative_activate_structure(slot);
        } else {
            net_apply_movement_command(&players[slot], &command, 1.0f / FPS_NET_TICK_RATE);
            if(command.pressed & NET_INPUT_TETHER_CANCEL){Vector3 zero={0};release_tether_velocity(slot,&zero);}
            else if ((command.held & NET_INPUT_TETHER) && !(netPreviousHeld[slot] & NET_INPUT_TETHER)) start_tether(slot);
            if (!(command.pressed & NET_INPUT_TETHER_CANCEL) && !(command.held & NET_INPUT_TETHER) && (netPreviousHeld[slot] & NET_INPUT_TETHER)) release_tether(slot);
            net_integrate_player(&players[slot], 1.0f / FPS_NET_TICK_RATE, true);
            eq_command(slot,&command,1.0f/FPS_NET_TICK_RATE);
            if(command.pressed & NET_INPUT_GRENADE)clarity_throw(slot);
            if(command.pressed & NET_INPUT_HOLOGRAM)hologram_deploy(slot);


            if (command.pressed & NET_INPUT_MELEE) perform_melee(slot);

        }
        netPreviousHeld[slot] = command.held;
        netLastProcessedInput[slot] = command.sequence;
    }
    uint8_t packet[FPS_NET_MAX_PACKET]; NetWriter writer;
    net_writer_init(&writer, packet, sizeof(packet));
    net_write_header(&writer, NET_MSG_PLAYER_STATE, 0, netTransport.session_id, netServerTick);
    uint8_t count = 0;
    for (int i = 0; i < MAX_PLAYERS; ++i) if (netPlayerPresent[i]) ++count;
    net_write_u8(&writer, count);
    for (int i = 0; i < MAX_PLAYERS; ++i) if (netPlayerPresent[i]) net_write_player_state(&writer, i);
    net_transport_broadcast(&netTransport, FPS_NET_CHANNEL_SNAPSHOT, packet, writer.length, false);
    net_host_send_dynamic_poses();
    if(netServerTick%3u==0){clarity_net_snapshot(-1);hologram_net_snapshot(-1);combat_ui_snapshot(-1);eq_snapshot(-1);ex_snapshot(-1);fp_snapshot(-1);ducks_snapshot(-1);}
    if ((netServerTick % 6u) == 0u) {
        ex_pickup_snapshot(-1);
    }
    if (netLastStaticGenerationSent != staticHashGeneration) {
        netLastStaticGenerationSent = staticHashGeneration;
        for (int slot = 1; slot < MAX_PLAYERS; ++slot)
            if (netTransport.peers[slot].welcomed) net_send_world_to(slot);
    }
}

static void net_client_update(float dt) {
    if (!netTransport.connected || netTransport.local_player_slot < 0 || !netWorldReady) return;
    for (int local_index = 0; local_index < netLocalPlayerCount; ++local_index) {
        int player_slot = netLocalPlayerSlots[local_index];
        if (player_slot < 0 || player_slot >= MAX_PLAYERS) continue;
        NetInputCommand command = net_sample_local_input(local_index, player_slot, dt);
        if(!netRequestedCreative)aim_command(player_slot,&command);
        uint8_t packet[128]; NetWriter writer;
        net_writer_init(&writer, packet, sizeof(packet));
        net_write_header(&writer, NET_MSG_INPUT, 0, netTransport.session_id, netServerTick);
        net_write_u8(&writer, (uint8_t)player_slot);
        net_write_input(&writer, &command);
        net_transport_send(&netTransport, 0, FPS_NET_CHANNEL_INPUT, packet, writer.length, command.pressed != 0);
        if(fp_active()&&(ff_input_blocked(player_slot)||players[player_slot].respawn_timer>0))continue;
        int insert = (netPredictionHead[player_slot] + netPredictionCount[player_slot]) % NET_PREDICTION_HISTORY;
        if (netPredictionCount[player_slot] == NET_PREDICTION_HISTORY) {
            netPredictionHead[player_slot] = (netPredictionHead[player_slot] + 1) % NET_PREDICTION_HISTORY;
            insert = (netPredictionHead[player_slot] + netPredictionCount[player_slot] - 1) % NET_PREDICTION_HISTORY;
        } else ++netPredictionCount[player_slot];
        netPredictionHistory[player_slot][insert] = (NetPredictedCommand){ command, dt };
        Player *local = &players[player_slot];
        if (!netRequestedCreative && (command.pressed & NET_INPUT_MELEE)) {
            /* Cosmetic prediction only.  The host remains authoritative for hits. */
            perform_melee(player_slot);
            netPredictedMeleeSequence[player_slot] = command.sequence;
        }
        if (netRequestedCreative) net_apply_creative_command(local, &command, dt);
        else {
            net_apply_movement_command(local, &command, dt);
            net_integrate_player(local, dt, true);
        }
    }
}

#define DEBUG_CONSOLE_INPUT_MAX 256
#define DEBUG_CONSOLE_LINE_MAX 72
#define DEBUG_CONSOLE_LINE_LEN 256
#define DEBUG_CONSOLE_HISTORY_MAX 24

static char debugConsoleInput[DEBUG_CONSOLE_INPUT_MAX];
static char debugConsoleLines[DEBUG_CONSOLE_LINE_MAX][DEBUG_CONSOLE_LINE_LEN];
static int debugConsoleLineCount = 0;
static char debugConsoleHistory[DEBUG_CONSOLE_HISTORY_MAX][DEBUG_CONSOLE_INPUT_MAX];
static int debugConsoleHistoryCount = 0;
static int debugConsoleHistoryIndex = -1;

static void debug_console_print(const char *text)
{
    if (!text) {
        return;
    }
    if (debugConsoleLineCount < DEBUG_CONSOLE_LINE_MAX) {
        snprintf(debugConsoleLines[debugConsoleLineCount++], DEBUG_CONSOLE_LINE_LEN, "%s", text);
        return;
    }
    memmove(debugConsoleLines[0], debugConsoleLines[1],
            (DEBUG_CONSOLE_LINE_MAX - 1) * DEBUG_CONSOLE_LINE_LEN);
    snprintf(debugConsoleLines[DEBUG_CONSOLE_LINE_MAX - 1], DEBUG_CONSOLE_LINE_LEN, "%s", text);
}

static void debug_console_printf(const char *fmt, ...)
{
    char buf[DEBUG_CONSOLE_LINE_LEN];
    va_list args;
    va_start(args, fmt);
    vsnprintf(buf, sizeof(buf), fmt, args);
    va_end(args);
    debug_console_print(buf);
}

static int debug_console_local_player(void)
{
    if (netTransport.role != NET_ROLE_OFFLINE) {
        for (int i = 0; i < netLocalPlayerCount; ++i) {
            int slot = netLocalPlayerSlots[i];
            if (slot >= 0 && slot < activePlayers) {
                return slot;
            }
        }
    }
    for (int i = 0; i < activePlayers; ++i) {
        if (!is_player_bot(i)) {
            return i;
        }
    }
    return 0;
}

static void debug_console_exec(const char *line)
{
    char buf[DEBUG_CONSOLE_INPUT_MAX];
    snprintf(buf, sizeof(buf), "%s", line ? line : "");
    char *cmd = strtok(buf, " \t");
    if (!cmd || !cmd[0]) {
        return;
    }
    int local = debug_console_local_player();
    if(!strcmp(cmd,"give")){
        if(netTransport.role!=NET_ROLE_OFFLINE){debug_console_print("give: offline lab only");return;}
        const char *name=strtok(NULL," \t");
        if(name && (!strcmp(name,"gravity")||!strcmp(name,"igloo"))){int kind=!strcmp(name,"gravity")?1:2;exGrenades[local][kind-1]=2;exSelectedGrenade[local]=kind;debug_console_printf("2 %s grenades",name);return;}
        if(name && !strcmp(name,"shield")){
            if(fp_active() && !(equipment[local].upgrades&EQ_SHIELD)){
                if(fp_reserve(fpCount+1)){size_t n=fpCount++;fpItems[n]=(FfItem){.id=fpNextId++,.type=PICKUP_SHIELD_REGEN,.owner=-1,.slot=-1,.pos=players[local].pos};++fpRevision;fp_collect(local,n,false);}
            }else eq_pickup(local,PICKUP_SHIELD_REGEN,false);
            debug_console_print("Shield Regenerator: 5s delay, 10 Matter/s, 50% cap");return;
        }
        for(int g=0;name && g<EQ_GUN_COUNT;g++)if(!strcasecmp(name,eqGuns[g].name)){equipment[local].gun[equipment[local].selected]=g;equipment[local].switchTime=eqSwitchSeconds;aim_cancel(local);debug_console_printf("Equipped %s",eqGuns[g].name);return;}
        debug_console_print("give shield|glob|glock|dmr|gravity|igloo (or existing gun name)");return;
    }
    if (!strcmp(cmd,"weaponaudio")) {
        const char *mode = strtok(NULL," \t");
        if (!lab_audio_available()) debug_console_print("Open the offline Weapon Lab first.");
        else if (mode && (!strcmp(mode,"original") || !strcmp(mode,"prototype"))) {
            labPrototype = !strcmp(mode,"prototype");
            lab_update_audio();
            debug_console_printf("Weapon Lab audio: %s",mode);
        } else debug_console_print("weaponaudio original|prototype");
        return;
    }
    if(!strcmp(cmd,"traplab")){
        const char *name=strtok(NULL," \t");
        if(netTransport.role!=NET_ROLE_OFFLINE){debug_console_print("Trap Lab requires offline play");return;}
        if(name && !strcmp(name,"reset") && trapLabCase){trap_lab_start(trapLabCase);return;}
        for(int n=LAB_LOGS;n<=LAB_FOREST;n++)if(name && !strcmp(name,trapLabNames[n])){trap_lab_start(n);return;}
        debug_console_print("traplab logs | swing | pit | tower | forest | reset");return;
    }
    if (strcmp(cmd, "weaponlab") == 0) {eq_lab();debug_console_print("Weapon lab: pickups on left, targets ahead, panels on right. Compare with weaponaudio original.");return;}
    if (strcmp(cmd,"controls")==0){debugConsoleOpen=false;ct_open();return;}
    if (strcmp(cmd, "help") == 0) {
        debug_console_print("give shield|glob|glock|dmr|gravity|igloo; cycle grenades: D-pad Down / Tab / ;");
        debug_console_print("help | controls | traplab | weaponlab | clear | god [on|off] | matter [n] | exposed");
        debug_console_print("kill | pos | tp x y z | players | particles | belief | smush");
        debug_console_print("wave n | nextwave | lives n | armor | spawn swarmer|goliath|standard");
        return;
    }
    if (strcmp(cmd, "clear") == 0) {
        debugConsoleLineCount = 0;
        return;
    }
    if (strcmp(cmd, "god") == 0) {
        const char *arg = strtok(NULL, " \t");
        bool on = (arg == NULL) ? (players[local].invuln_timer <= 0.0f)
                                : (strcmp(arg, "on") == 0 || strcmp(arg, "1") == 0);
        players[local].invuln_timer = on ? 1.0e6f : 0.0f;
        debug_console_printf("god %s (p%d)", on ? "on" : "off", local);
        return;
    }
    if (strcmp(cmd, "matter") == 0) {
        const char *arg = strtok(NULL, " \t");
        float value = arg ? (float)atof(arg) : players[local].matterMax;
        players[local].matter = clampf(value, 0.0f, players[local].matterMax);
        players[local].isExposed = (players[local].matter <= 0.0f);
        debug_console_printf("p%d matter=%.1f", local, players[local].matter);
        return;
    }
    if (strcmp(cmd, "exposed") == 0) {
        players[local].matter = 0.0f;
        players[local].isExposed = true;
        debug_console_printf("p%d exposed", local);
        return;
    }
    if (strcmp(cmd, "kill") == 0) {
        const char *arg = strtok(NULL, " \t");
        int idx = arg ? atoi(arg) : local;
        if (idx >= 0 && idx < activePlayers) {
            kill_player(idx, -1, false, false);
            debug_console_printf("killed p%d", idx);
        } else {
            debug_console_print("kill: bad player index");
        }
        return;
    }
    if (strcmp(cmd, "pos") == 0) {
        Player *p = &players[local];
        debug_console_printf("p%d pos=(%.2f, %.2f, %.2f) yaw=%.1f",
                             local, p->pos.x, p->pos.y, p->pos.z, p->yaw);
        return;
    }
    if (strcmp(cmd, "tp") == 0) {
        const char *xs = strtok(NULL, " \t");
        const char *ys = strtok(NULL, " \t");
        const char *zs = strtok(NULL, " \t");
        if (!xs || !ys || !zs) {
            debug_console_print("usage: tp x y z");
            return;
        }
        players[local].pos = (Vector3){ (float)atof(xs), (float)atof(ys), (float)atof(zs) };
        players[local].vel = (Vector3){ 0, 0, 0 };
        debug_console_printf("teleported p%d", local);
        return;
    }
    if (strcmp(cmd, "players") == 0) {
        for (int i = 0; i < activePlayers; ++i) {
            debug_console_printf("p%d %s type=%d matter=%.0f pos=(%.1f,%.1f,%.1f)",
                                 i, is_player_bot(i) ? "bot" : "human",
                                 players[i].enemyType, players[i].matter,
                                 players[i].pos.x, players[i].pos.y, players[i].pos.z);
        }
        return;
    }
    if (strcmp(cmd, "particles") == 0) {
        debugDrawParticles = !debugDrawParticles;
        debug_console_printf("particles %s", debugDrawParticles ? "on" : "off");
        return;
    }
    if (strcmp(cmd, "belief") == 0) {
        debugShowBeliefColors = !debugShowBeliefColors;
        debug_console_printf("belief colors %s", debugShowBeliefColors ? "on" : "off");
        return;
    }
    if (strcmp(cmd, "smush") == 0) {
        debugLogSmush = !debugLogSmush;
        debugLogSmushHits = debugLogSmush;
        debug_console_printf("smush log %s", debugLogSmush ? "on" : "off");
        return;
    }
    if (strcmp(cmd, "wave") == 0) {
        const char *arg = strtok(NULL, " \t");
        if (!arg || gameMode != GAME_MODE_FIREFIGHT) {
            debug_console_print("usage: wave n  (firefight only)");
            return;
        }
        if(netTransport.role==NET_ROLE_CLIENT){debug_console_print("wave: host only");return;}
        int wave=atoi(arg);
        fp_unlock_previous_waves(wave);
        start_firefight_wave(wave);
        debug_console_printf("started wave %d", firefightWave);
        return;
    }
    if (strcmp(cmd, "nextwave") == 0) {
        if (gameMode != GAME_MODE_FIREFIGHT) {
            debug_console_print("nextwave: firefight only");
            return;
        }
        if(netTransport.role==NET_ROLE_CLIENT){debug_console_print("nextwave: host only");return;}
        fp_unlock_previous_waves(firefightWave + 1);
        start_firefight_wave(firefightWave + 1);
        debug_console_printf("started wave %d", firefightWave);
        return;
    }
    if (strcmp(cmd, "lives") == 0) {
        const char *arg = strtok(NULL, " \t");
        if (!arg) {
            debug_console_printf("lives=%d", firefightTeamLives);
            return;
        }
        firefightTeamLives = atoi(arg);
        if (firefightTeamLives < 0) {
            firefightTeamLives = 0;
        }
        debug_console_printf("lives=%d", firefightTeamLives);
        return;
    }
    if (strcmp(cmd, "armor") == 0) {
        if (players[local].enemyType != ENEMY_TYPE_GOLIATH) {
            debug_console_print("armor: local player is not a goliath");
            return;
        }
        spawn_goliath_armor(local);
        debug_console_printf("goliath armor count=%d", goliathStates[local].count);
        return;
    }
    if (strcmp(cmd, "spawn") == 0) {
        if(netTransport.role!=NET_ROLE_OFFLINE || gameMode!=GAME_MODE_FIREFIGHT) {
            debug_console_print("spawn: use offline Firefight or Enemy Lab");return;
        }
        const char *arg=strtok(NULL," \t");int type=ENEMY_TYPE_STANDARD;
        if(arg) {type=-1;for(int t=0;t<ENEMY_TYPE_COUNT;t++) if(!strcmp(arg,enemy_names[t]) || (t==0&&!strcmp(arg,"standard"))) type=t;}
        if(type==ENEMY_TYPE_SCRAPPER)type=ENEMY_TYPE_GOLIATH;
        if(type<0) {debug_console_print("spawn normal|swarmer|goliath|shieldbearer|sapper|lobber|builder|anchor|foundry");return;}
        int slot=-1;for(int i=MAX_PLAYERS;i<MAX_COMBATANTS;i++) if(players[i].respawn_timer>0) {slot=i;break;}
        if(slot<0) {debug_console_print("spawn: no free enemy slot");return;}
        init_firefight_bot_entity(slot,(EnemyType)type,INPUT_TYPE_BOT_MEDIUM);
        players[slot].pos=nudge_spawn_clear(v_add(players[local].pos,v_mul(player_forward(&players[local]),8)),spawn_clear_half(slot),2,slot);
        clarity_spawn(slot);
        if(!enemyLab) {firefightWaveEnemiesTotal++;firefightWaveEnemiesRemaining++;firefightEnemiesSpawned++;}
        debug_console_printf("spawned %s in enemy slot %d",enemy_names[type],slot);return;
    }
    debug_console_printf("unknown command: %s  (try help)", cmd);
}

static void debug_console_submit(void)
{
    if (!debugConsoleInput[0]) {
        return;
    }
    debug_console_printf("> %s", debugConsoleInput);
    if (debugConsoleHistoryCount == 0 ||
        strcmp(debugConsoleHistory[debugConsoleHistoryCount - 1], debugConsoleInput) != 0) {
        if (debugConsoleHistoryCount < DEBUG_CONSOLE_HISTORY_MAX) {
            snprintf(debugConsoleHistory[debugConsoleHistoryCount++],
                     DEBUG_CONSOLE_INPUT_MAX, "%s", debugConsoleInput);
        } else {
            memmove(debugConsoleHistory[0], debugConsoleHistory[1],
                    (DEBUG_CONSOLE_HISTORY_MAX - 1) * DEBUG_CONSOLE_INPUT_MAX);
            snprintf(debugConsoleHistory[DEBUG_CONSOLE_HISTORY_MAX - 1],
                     DEBUG_CONSOLE_INPUT_MAX, "%s", debugConsoleInput);
        }
    }
    debugConsoleHistoryIndex = -1;
    debug_console_exec(debugConsoleInput);
    debugConsoleInput[0] = '\0';
}

static void debug_console_handle_input(void)
{
    int key = GetCharPressed();
    while (key > 0) {
        if (key >= 32 && key < 127 && key != '`' && key != '~') {
            size_t len = strlen(debugConsoleInput);
            if (len + 1 < DEBUG_CONSOLE_INPUT_MAX) {
                debugConsoleInput[len] = (char)key;
                debugConsoleInput[len + 1] = '\0';
            }
        }
        key = GetCharPressed();
    }
    if (IsKeyPressed(KEY_BACKSPACE)) {
        size_t len = strlen(debugConsoleInput);
        if (len > 0) {
            debugConsoleInput[len - 1] = '\0';
        }
    }
    if (IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_KP_ENTER)) {
        debug_console_submit();
    }
    if (IsKeyPressed(KEY_UP) && debugConsoleHistoryCount > 0) {
        if (debugConsoleHistoryIndex < 0) {
            debugConsoleHistoryIndex = debugConsoleHistoryCount - 1;
        } else if (debugConsoleHistoryIndex > 0) {
            debugConsoleHistoryIndex--;
        }
        snprintf(debugConsoleInput, DEBUG_CONSOLE_INPUT_MAX, "%s",
                 debugConsoleHistory[debugConsoleHistoryIndex]);
    }
    if (IsKeyPressed(KEY_DOWN) && debugConsoleHistoryCount > 0) {
        if (debugConsoleHistoryIndex < 0) {
            /* keep empty */
        } else if (debugConsoleHistoryIndex + 1 >= debugConsoleHistoryCount) {
            debugConsoleHistoryIndex = -1;
            debugConsoleInput[0] = '\0';
        } else {
            debugConsoleHistoryIndex++;
            snprintf(debugConsoleInput, DEBUG_CONSOLE_INPUT_MAX, "%s",
                     debugConsoleHistory[debugConsoleHistoryIndex]);
        }
    }
}

static void debug_console_update(void)
{
    if (ct_pressed(0,CT_CONSOLE) || (debugConsoleOpen&&IsKeyPressed(KEY_GRAVE))) {
        debugConsoleOpen = !debugConsoleOpen;
        debugConsoleHistoryIndex = -1;
        while (GetCharPressed() != 0) {
        }
        if (debugConsoleOpen && debugConsoleLineCount == 0) {
            debug_console_print("debug console  (~ to close, help for commands)");
        }
        return;
    }
    if (debugConsoleOpen && IsKeyPressed(KEY_ESCAPE)) {
        debugConsoleOpen = false;
        return;
    }
    if (debugConsoleOpen) {
        debug_console_handle_input();
    }
}

static void debug_console_draw(void)
{
    if (!debugConsoleOpen) {
        return;
    }
    int w = GetScreenWidth();
    int h = GetScreenHeight();
    int panel_h = h / 3;
    if (panel_h < 180) {
        panel_h = 180;
    }
    DrawRectangle(0, 0, w, panel_h, Fade(BLACK, 0.78f));
    DrawRectangleLines(0, 0, w, panel_h, (Color){ 80, 170, 255, 180 });
    int font = 16;
    int y = panel_h - 28 - font - 6;
    int shown = 0;
    int max_lines = (panel_h - 40) / (font + 2);
    for (int i = debugConsoleLineCount - 1; i >= 0 && shown < max_lines; --i) {
        DrawText(debugConsoleLines[i], 10, y, font, RAYWHITE);
        y -= font + 2;
        shown++;
    }
    DrawRectangle(0, panel_h - 28, w, 28, Fade((Color){ 20, 30, 50, 255 }, 0.95f));
    const char *prompt = TextFormat("> %s", debugConsoleInput);
    DrawText(prompt, 10, panel_h - 22, font, (Color){ 180, 230, 255, 255 });
    if (((int)(GetTime() * 2.0) & 1) == 0) {
        int pw = MeasureText(prompt, font);
        DrawText("_", 10 + pw, panel_h - 22, font, (Color){ 180, 230, 255, 255 });
    }
}

static void draw_rail_heat(int viewer,Camera3D camera){
    if(eq_gun(viewer)!=EQ_RAIL || !aimStates[viewer].active || !grapple_living(viewer))return;
    float period=2*worldFloorHalfSize,reach=eqGuns[EQ_RAIL].range;
    int images=worldPeriodic?(int)ceilf(reach/period):0;
    Vector3 forward=v_norm(v_sub(camera.target,camera.position));
    BeginMode3D(camera);rlDrawRenderBatchActive();rlDisableDepthTest();rlDisableDepthMask();
    for(int j=0;j<activePlayers;j++)if(eq_hostile(viewer,j)&&grapple_living(j)){
        Vector3 nearest=world_image(players[j].pos,camera.position);
        for(int x=-images;x<=images;x++)for(int z=-images;z<=images;z++){
            Vector3 at=v_add(nearest,(Vector3){x*period,0,z*period});
            Vector3 offset=v_sub(at,camera.position);
            if(v_dot(offset,forward)<=0 || v_dot(offset,offset)>reach*reach)continue;
            BoundingBox body=combatant_bounds_at(j,at,player_collision_half(&players[j]));
            Vector3 size=v_sub(body.max,body.min),center=v_mul(v_add(body.max,body.min),.5f);
            Vector3 end={0,size.y*.22f,0};
            DrawCapsule(v_add(center,end),v_sub(center,end),fminf(size.x*.48f,size.y*.28f),8,4,(Color){255,118,48,172});
        }
    }
    rlDrawRenderBatchActive();rlEnableDepthMask();rlEnableDepthTest();EndMode3D();
}

static void render_gameplay_view(RenderTexture2D *screens,
                                 int *renderPlayers,
                                 int *renderW,
                                 int *renderH,
                                 bool creative_mode) {
    voxel_render_frame++;
    nightSkyTime=GetTime();
    if(camp.active && !camp_visible())camp_end();
    activePlayers = (gameMode == GAME_MODE_FIREFIGHT && !creative_mode) ? MAX_COMBATANTS : clamp_active_players(activePlayers);
    int viewCount = netTransport.role == NET_ROLE_OFFLINE ? activePlayers : netLocalPlayerCount;
    int humanPlayerSlots[MAX_PLAYERS];
    int humanCount = 0;
    if (!creative_mode && gameMode == GAME_MODE_FIREFIGHT && netTransport.role == NET_ROLE_OFFLINE) {
        for (int p = 0; p < activePlayers; ++p) {
            if (p < firefightHumans) {
                humanPlayerSlots[humanCount++] = p;
            }
        }
        if (humanCount == 0) {
            humanPlayerSlots[0] = 0;
            humanCount = 1;
        }
        viewCount = humanCount;
    }
    ensure_render_targets(screens, renderPlayers, renderW, renderH, viewCount);
    Rectangle screenRec = { 0, 0, (float)(*renderW), (float)-(*renderH) };

    Camera3D cams[MAX_PLAYERS] = { 0 };
    for (int view = 0; view < viewCount; ++view) {
        int i;
        if (netTransport.role == NET_ROLE_OFFLINE) {
            i = (gameMode == GAME_MODE_FIREFIGHT && !creative_mode) ? humanPlayerSlots[view] : view;
        } else {
            i = netLocalPlayerSlots[view];
        }
        cams[i].up = (Vector3){0,1,0};
        cams[i].fovy = aim_fov(i);
        cams[i].projection = CAMERA_PERSPECTIVE;
        if (players[i].respawn_timer > 0.0f) {
            float yr = DEG2RAD * players[i].death_yaw;
            Vector3 forward = { sinf(-yr), 0.0f, -cosf(yr) };
            Vector3 cam_offset = v_mul(forward, -DEATH_CAM_DISTANCE);
            cams[i].position = v_add(players[i].death_pos,
                                     v_add(cam_offset, (Vector3){ 0.0f, DEATH_CAM_HEIGHT, 0.0f }));
            cams[i].target = v_add(players[i].death_pos, (Vector3){ 0.0f, 0.6f, 0.0f });
        } else {
            cams[i].position = players[i].pos;
            float yr = DEG2RAD*players[i].yaw, pr = DEG2RAD*players[i].pitch;
            cams[i].target = v_add(players[i].pos, (Vector3){ sinf(-yr)*cosf(pr), sinf(pr), -cosf(yr)*cosf(pr) });
        }
    }

    prepare_dynamic_voxel_transforms();

    drawWeaponModels = weaponRenderingReady && !creative_mode;
    // All viewports, color/mask passes and tether origins use one animation sample.
    weaponFrameTime = (float)GetTime();
    weaponFrameSampled = true;
    for (int p = 0; p < activePlayers; ++p) {
        weaponMeleeSamples[p] = player_weapon_melee_sample(&players[p], weaponFrameTime);
        weaponKindSamples[p] = player_weapon_kind(&players[p]);
        sample_character(p,weaponFrameTime);
        Vector3 target;
        bool tether = drawWeaponModels && player_has_gun(p) && player_tether_visual_target(p, &target);
        weapon_visual_update(&weaponVisuals[p], tether, GetFrameTime());
        if (players[p].respawn_timer > 0) weaponVisuals[p].shot_time = -1000;
    }
    for (int view = viewCount; view < MAX_PLAYERS; ++view) weapon_bloom_unload(&weaponBlooms[view]);

    for (int view = 0; view < viewCount; ++view) {
        int i;
        if (netTransport.role == NET_ROLE_OFFLINE) {
            i = (gameMode == GAME_MODE_FIREFIGHT && !creative_mode) ? humanPlayerSlots[view] : view;
        } else {
            i = netLocalPlayerSlots[view];
        }
        weaponViewAspect = periodicAspect = (float)(*renderW) / (float)(*renderH);
        bool bloom = drawWeaponModels && weaponBloomEnabled &&
                     weapon_bloom_resize(&weaponBlooms[view], *renderW, *renderH);
        if (!drawWeaponModels || !weaponBloomEnabled) weapon_bloom_unload(&weaponBlooms[view]);
        BeginTextureMode(screens[view]);
            ClearBackground(worldPeriodic?periodicSky:SKYBLUE);
            periodic_skyline(cams[i]);
            for(int image=0;image<(worldPeriodic?9:1);image++) {
                Camera3D imageCam;if(!periodic_camera(cams[i],image,&imageCam))continue;
            BeginMode3D(imageCam);
                drawViewPlayerIndex = i;
                draw_world_surfaces();
                DrawVoxels(imageCam);
                draw_pickups(imageCam);
                draw_players();
                if (drawWeaponModels) draw_remote_weapon_glass(i, imageCam.position);
                draw_rat_visors(i,imageCam.position);
                draw_spawn_glass();
                draw_pickup_models(imageCam,WEAPON_GLASS);fp_draw(WEAPON_GLASS);
                camp_draw(imageCam,false);
                drawViewPlayerIndex = -1;
            EndMode3D();
            }
            periodic_fog(screens[view],cams[i],false,screens[view].depth);
            draw_rail_heat(i,cams[i]);
            // Preserve world depth for the remote-gun mask before drawing the viewmodel.
            if (bloom) {
                EndTextureMode();
                weapon_bloom_begin(&weaponBlooms[view], screens[view]);
                for(int image=0;image<(worldPeriodic?9:1);image++) {
                Camera3D imageCam;if(!periodic_camera(cams[i],image,&imageCam))continue;
                BeginMode3D(imageCam);
                draw_pickup_models(imageCam,WEAPON_EMISSION);
                drawViewPlayerIndex=i;
                for (int p = 0; p < activePlayers; ++p) {
                    if(players[p].drainTarget || players[p].netDrainVisualActive)draw_player_tether_world(p);
                    if (p != i && periodic_visible(players[p].pos,3)) {
                        if(player_uses_rat(p) && (players[p].respawn_timer<=0 || characterSamples[p].downed)) draw_rat_world(p,true);
                        draw_player_weapon(p, imageCam.position, false, WEAPON_EMISSION);
                    }
                }
                equipmentEmission=true;eq_world();clarity_grenades_draw(WEAPON_EMISSION);golem_emission();equipmentEmission=false;
                hologram_draw(true);
                camp_draw(imageCam,true);
                drawViewPlayerIndex=-1;
                EndMode3D();
                }
                periodic_fog(weaponBlooms[view].emission,cams[i],true,screens[view].depth);
                if (players[i].respawn_timer <= 0) {
                    weapon_clear_depth();
                    float viewHide=eq_gun(i)==EQ_RAIL?aimStates[i].blend:0;weapon_view_hide(viewHide);character_view_hide(viewHide);
                    Camera3D handsCam=cams[i];handsCam.fovy=60;BeginMode3D(handsCam);
                    draw_player_weapon(i, cams[i].position, true, WEAPON_EMISSION);
                    if(player_uses_rat(i)) character_draw_paws(player_weapon_pose(i,true),player_palette_color(i),true);
                    EndMode3D();weapon_view_hide(0);character_view_hide(0);
                }
                weapon_bloom_composite(&weaponBlooms[view], screens[view]);
            }
            if (drawWeaponModels && players[i].respawn_timer <= 0) {
                weapon_clear_depth();
                float viewHide=eq_gun(i)==EQ_RAIL?aimStates[i].blend:0;weapon_view_hide(viewHide);character_view_hide(viewHide);
                    Camera3D handsCam=cams[i];handsCam.fovy=60;BeginMode3D(handsCam);
                draw_player_weapon(i, cams[i].position, true, WEAPON_COLOR);
                if(player_uses_rat(i)) character_draw_paws(player_weapon_pose(i,true),player_palette_color(i),false);
                draw_player_weapon(i, cams[i].position, true, WEAPON_GLASS);
                EndMode3D();weapon_view_hide(0);character_view_hide(0);
            }
            int view_x = 0, view_y = 0, view_w = 0, view_h = 0;
            get_viewport(view, viewCount, &view_x, &view_y, &view_w, &view_h);
            float depleted=equipment[i].depleted;
            if(!creative_mode && depleted>.001f){float t=(float)GetTime();float flicker=.025f*sinf(t*13.7f)*sinf(t*7.3f);float onset=.18f*(equipment[i].depletionPulse/.45f)*(.7f+.3f*sinf(t*24));DrawRectangle(0,0,view_w,view_h,Fade(BLACK,depleted*(.20f+flicker)+onset));}
            aim_overlay(i,view_w,view_h);
            draw_teammate_markers(i,cams[i],view_w,view_h);
            int hudFont=view_w<700?12:HUD_FONT_SIZE;
            DrawRectangle(0, 0, view_w, HUD_BAR_HEIGHT, Fade(BLACK, 0.5f));
            if (creative_mode) {
                ce_hud(i,view_w,view_h);
            } else if(enemyLab) {
                int living=0;for(int e=MAX_PLAYERS;e<activePlayers;e++) living+=players[e].respawn_timer<=0;
                DrawText(TextFormat("P%d | ENEMY LAB | %d active enemies",i+1,living),HUD_PADDING_X,HUD_PADDING_Y,hudFont,WHITE);
            } else if (gameMode == GAME_MODE_FIREFIGHT) {
                DrawText(TextFormat(view_w<700?"P%d L%d S%d K%d":"P%d | LIVES: %d | SCORE: %d | KILLS: %d",
                                    i + 1, firefightTeamLives, firefightScore, firefightKillsTotal),
                         HUD_PADDING_X, HUD_PADDING_Y, hudFont, WHITE);
                {
                    const char *wave_text = TextFormat(view_w<700?"W%d HOSTILES %d/%d":"WAVE %d | HOSTILES: %d/%d",
                                                       firefightWave, firefightWaveEnemiesRemaining, firefightWaveEnemiesTotal);
                    if(ff_rounds(firefightWave)>1 && !firefightPractice)wave_text=TextFormat("W%d R%d/3 | HOSTILES %d/%d",firefightWave,firefightRound,firefightWaveEnemiesRemaining,firefightWaveEnemiesTotal);
                    int wave_w = MeasureText(wave_text, hudFont);
                    int wave_x = view_w - HUD_PADDING_X - wave_w;
                    int wave_y = HUD_PADDING_Y;
                    DrawText(wave_text, wave_x, wave_y, hudFont, (firefightWaveEnemiesRemaining <= 1) ? RED : ORANGE);
                }
                if((goCombatEnabled && !goCombatDead)||(goRemoteActive && !goRemoteDead)){
                    float shield=goRemoteActive?goRemoteShield:goFight.shield,health=goRemoteActive?goRemoteHealth:goFight.health;
                    int font=view_w<700?12:18;
                    const char *boss=TextFormat("GOLEM | SHIELD %.0f | CORE %.0f",shield,health);
                    DrawText(boss,(view_w-MeasureText(boss,font))/2,HUD_PADDING_Y+hudFont+8,font,SKYBLUE);
                }
                if (firefightWaveBannerTimer > 0.0f) {
                    int banner_size = view_w<700?24:48;
                    float alpha = clampf(firefightWaveBannerTimer / 1.0f, 0.0f, 1.0f);
                    Color banner_color = Fade((firefightWave >= 3) ? RED : GOLD, 0.9f * alpha);
                    const char *banner_text = ff_rounds(firefightWave)>1 && !firefightPractice ? TextFormat("WAVE %d - ROUND %d/3",firefightWave,firefightRound) : TextFormat("WAVE %d - INCOMING!", firefightWave);
                    int banner_w = MeasureText(banner_text, banner_size);
                    int banner_x = (view_w - banner_w) / 2;
                    int banner_y = (view_h / 4);
                    DrawText(banner_text, banner_x, banner_y, banner_size, banner_color);
                } else if (firefightWaveState == FIREFIGHT_STATE_LOOT) {
                    int size=view_w<700?12:20;
                    const char *line=TextFormat("WAVE %d CLEARED | COLLECT LOOT | REGROUP IN %.1fs",firefightWave,fmaxf(0,firefightIntermissionTimer));
                    DrawText(line,(view_w-MeasureText(line,size))/2,44,size,GREEN);
                } else if (firefightWaveState == FIREFIGHT_STATE_INTERMISSION) {
                    int size=view_w<700?12:20;
                    const char *line=TextFormat("WAVE %d CLEARED | NEXT IN %.1fs",firefightWave,firefightIntermissionTimer);
                    DrawText(line,(view_w-MeasureText(line,size))/2,44,size,GREEN);
                }
            } else {
                DrawText(TextFormat("P%d | Shmush: %d | Kills: %d Deaths: %d",
                                    i + 1, players[i].debrisKills, players[i].kills, players[i].deaths),
                         HUD_PADDING_X, HUD_PADDING_Y, hudFont, WHITE);
                {
                    int points = player_points(&players[i]);
                    const char *points_text = TextFormat("PTS %d/%d", points, winningScore);
                    int points_w = MeasureText(points_text, hudFont);
                    float anim = players[i].points_update_timer / POINTS_UPDATE_DURATION;
                    int jiggle = 0;
                    if (anim > 0.0f) {
                        jiggle = (int)roundf(sinf((float)GetTime() * 12.0f + players[i].points_jiggle_phase) * 3.0f * anim);
                    }
                    int points_x = view_w - HUD_PADDING_X - points_w + jiggle;
                    int points_y = HUD_PADDING_Y + jiggle;
                    if (anim > 0.0f) {
                        Color glow = Fade(GOLD, 0.4f + 0.6f * anim);
                        DrawText(points_text, points_x + 1, points_y + 1, hudFont, glow);
                    }
                    DrawText(points_text, points_x, points_y, hudFont, GOLD);
                }
                if (smushBannerTimer > 0.0f) {
                    int banner_size = view_w<700?24:48;
                    float alpha = clampf(smushBannerTimer / 1.0f, 0.0f, 1.0f);
                    Color banner_color = Fade(RED, 0.8f * alpha);
                    const char *banner_text = "SMUSH!!!";
                    int banner_w = MeasureText(banner_text, banner_size);
                    int banner_x = (view_w - banner_w) / 2;
                    int banner_y = (view_h / 5);
                    DrawText(banner_text, banner_x, banner_y, banner_size, banner_color);
                }
            }
            if(!creative_mode){
            clarity_hud(i,view_w,view_h);
            ff_draw_hud(i, view_w, view_h);
            draw_hud_bars(i, &players[i], view_w, view_h);
            draw_player_radar(i, view_w, view_h);
            combat_ui_abilities(i,view_w,view_h);
            combat_ui_hud(i,cams[i],view_w,view_h);
            eq_hud(i,view_w,view_h);
            if (players[i].matter_flash_timer > 0.0f &&
                !players[i].isExposed && players[i].matter > 0.0f) {
                float alpha = clampf(players[i].matter_flash_timer / 0.2f, 0.0f, 1.0f);
                Color flash = player_palette_color(i);
                flash.a = 255;
                DrawRectangle(0, 0, view_w, view_h, Fade(flash, 0.25f * alpha));
            }
            if (players[i].exposed_flash_timer > 0.0f) {
                float alpha = clampf(players[i].exposed_flash_timer / 0.35f, 0.0f, 1.0f);
                DrawRectangle(0, 0, view_w, view_h, Fade(RED, 0.25f * alpha));
            }
            }
            if (!creative_mode && players[i].respawn_timer > 0.0f && combatantLife[i]!=LIFE_DOWNED) {
                if (gameMode == GAME_MODE_FIREFIGHT && firefightTeamLives <= 0) {
                    const char *dead_text = "OUT OF LIVES - AWAITING WAVE VICTORY";
                    int font_size = 32;
                    int text_w = MeasureText(dead_text, font_size);
                    int text_x = (view_w - text_w) / 2;
                    int text_y = (view_h / 2) - (font_size / 2);
                    DrawText(dead_text, text_x, text_y, font_size, RED);
                } else {
                    int seconds_left = (int)ceilf(players[i].respawn_timer);
                    const char *respawn_text = TextFormat("RESPAWNING IN %d", seconds_left);
                    int font_size = 36;
                    int text_w = MeasureText(respawn_text, font_size);
                    int text_x = (view_w - text_w) / 2;
                    int text_y = (view_h / 2) - (font_size / 2);
                    DrawText(respawn_text, text_x, text_y, font_size, WHITE);
                }
            } else {
                int cx = view_w / 2;
                int cy = view_h / 2;
                int cross = 9;
                Color cross_color = Fade(WHITE,1.0f);
                if(aimStates[i].blend<.02f)DrawLine(cx - cross, cy, cx + cross, cy, cross_color);
                if(aimStates[i].blend<.02f)DrawLine(cx, cy - cross, cx, cy + cross, cross_color);
            }
        EndTextureMode();
    }

    BeginDrawing();
        ClearBackground(BLACK);
        for (int view = 0; view < viewCount; ++view) {
            int view_x = 0, view_y = 0, view_w = 0, view_h = 0;
            get_viewport(view, viewCount, &view_x, &view_y, &view_w, &view_h);
            DrawTextureRec(screens[view].texture, screenRec, (Vector2){(float)view_x, (float)view_y}, WHITE);
        }
        if (viewCount == 2) {
            DrawRectangle(GetScreenWidth()/2-2, 0, 4, GetScreenHeight(), LIGHTGRAY);
        } else if (viewCount > 2) {
            DrawRectangle(GetScreenWidth()/2-2, 0, 4, GetScreenHeight(), LIGHTGRAY);
            DrawRectangle(0, GetScreenHeight()/2-2, GetScreenWidth(), 4, LIGHTGRAY);
        }
        if(!creative_mode){
            const int fps_font = 18;
            const int fps_pad = 20;
            const char *physics_note = physicsBackend.gpu_recovery_probe ? " (GPU validating)" :
                                       physicsBackend.gpu_recovery_pending ? " (GPU retry pending)" :
                                       physicsBackend.sticky_fallback ? " (fallback)" : "";
            const char *fps_text = TextFormat("FPS %d | PHYS %s %.2fms%s%s",
                                              GetFPS(),
                                              physics_backend_name(physicsBackend.active),
                                              physicsBackend.last_step_ms, physics_note,
                                              fluidReducedRate ? " | FLUID 1/4" : "");
            int text_w = MeasureText(fps_text, fps_font);
            int box_w = text_w + fps_pad * 2;
            int box_h = fps_font + fps_pad * 2 - 2;
            int box_x = (GetScreenWidth() - box_w) / 2;
            int box_y = 6;
            DrawRectangle(box_x, box_y, box_w, box_h, Fade(BLACK, 0.6f));
            DrawText(fps_text, box_x + fps_pad, box_y + fps_pad - 2, fps_font, RAYWHITE);
            if (netTransport.role != NET_ROLE_OFFLINE) {
                const char *net_text = TextFormat("LAN %s | slot %d | RTT %ums | %llu/%llu KB",
                    netTransport.role == NET_ROLE_HOST ? "HOST" : (netWorldReady ? "CLIENT" : "CONNECTING"),
                    netTransport.local_player_slot + 1, net_transport_rtt_ms(&netTransport),
                    (unsigned long long)(netTransport.bytes_received / 1024u),
                    (unsigned long long)(netTransport.bytes_sent / 1024u));
                DrawText(net_text, 12, GetScreenHeight() - 28, 18, RAYWHITE);
            }
        }
        debug_console_draw();
        ce_overlay();
    EndDrawing();
    weaponFrameSampled = false;
}

static bool run_physics_smoke_test(int steps) {
    int side = 1;
    while (side * side * side < physicsSmokeVoxels) ++side;
    int first = -1;
    int created = 0;
    for (int y = 0; y < side && created < physicsSmokeVoxels; ++y) {
        for (int z = 0; z < side && created < physicsSmokeVoxels; ++z) {
            for (int x = 0; x < side && created < physicsSmokeVoxels; ++x) {
                float px = ((float)x - 0.5f * (float)(side - 1)) * VOXEL_SIZE;
                float py = 8.0f + (float)y * VOXEL_SIZE;
                float pz = ((float)z - 0.5f * (float)(side - 1)) * VOXEL_SIZE;
                Color color = ((x + y + z) & 1) ? BLUE : RED;
                int idx = addVoxel(px, py, pz, false, true, color, 0);
                if (idx < 0) {
                    fprintf(stderr, "physics-smoke: unable to create test voxel %d/%d\n",
                            created + 1, physicsSmokeVoxels);
                    return false;
                }
                if (first < 0) first = idx;
                ++created;
            }
        }
    }
    if (first < 0) {
        fprintf(stderr, "physics-smoke: unable to create test voxels\n");
        return false;
    }
    for (int i = first; i < first + created; ++i) glue_neighbor_faces_for_voxel(i);
    rebuild_voxel_hash();
    rebuild_static_hash_if_dirty();
    double started = GetTime();
    for (int i = 0; i < steps;) {
        int batch = physicsSmokeBatchSize;
        if (batch > steps - i) batch = steps - i;
        prepare_tether_forces();
        simulate_voxel_pbd_steps(PBD_MAX_STEP_DT, batch);
        for (int p = 0; p < sim_particle_count; ++p) {
            Particle *particle = sim_particles[p];
            if (!particle || !v_isfinite(particle->pos) || !v_isfinite(particle->vel)) {
                fprintf(stderr, "physics-smoke: invalid particle at step=%d index=%d\n", i + batch, p);
                return false;
            }
        }
        i += batch;
    }
    if (physics_backend_is_gpu(physicsBackend.requested) &&
        physicsBackend.active != physicsBackend.requested) {
        fprintf(stderr, "physics-smoke: forced GPU fell back: %s\n", physicsBackend.fallback_reason);
        return false;
    }
    double elapsed_ms = (GetTime() - started) * 1000.0;
    int glued_faces = 0;
    for (int i = first; i < first + created && i < voxel_count; ++i) {
        for (int face = 0; face < 6; ++face) glued_faces += voxels[i].glued_faces[face] ? 1 : 0;
    }
    fprintf(stderr, "physics-smoke backend=%s steps=%d testVoxels=%d simParticles=%d voxels=%d gluedFaces=%d y=%.6f msPerStep=%.4f fallback=%d\n",
            physics_backend_name(physicsBackend.active), steps, created, sim_particle_count, voxel_count, glued_faces,
            voxels[first].pos.y, elapsed_ms / (double)steps, physicsBackend.sticky_fallback ? 1 : 0);

    if (pbdProfileEnabled && pbdCpuProfile.step_count > 0) {
        double s = (double)pbdCpuProfile.step_count;
        fprintf(stderr,
            "\n================ [PBD CPU/MCPU PROFILE BREAKDOWN: %s (steps=%llu)] ================\n"
            "  Total Step Time:        %8.4f ms/step (100.0%%)\n"
            "  - Shape Matching (VGS): %8.4f ms/step (%5.1f%%)\n"
            "  - Dynamic Collisions:   %8.4f ms/step (%5.1f%%)\n"
            "  - Spatial Hash Build:   %8.4f ms/step (%5.1f%%)\n"
            "  - Static Collisions:    %8.4f ms/step (%5.1f%%)\n"
            "  - Integration (Euler):  %8.4f ms/step (%5.1f%%)\n"
            "  - Velocity/Pos Commit:  %8.4f ms/step (%5.1f%%)\n"
            "  - Break Masks/Splitting:%8.4f ms/step (%5.1f%%)\n"
            "  - Topology Metadata:    %8.4f ms/step (%5.1f%%)\n"
            "  - Wake Timers:          %8.4f ms/step (%5.1f%%)\n"
            "  * Threadpool Overhead:  %8.4f ms/step (%5.1f%%)\n"
            "===================================================================================\n\n",
            physics_backend_name(physicsBackend.active),
            (unsigned long long)pbdCpuProfile.step_count,
            pbdCpuProfile.t_total_ms / s,
            pbdCpuProfile.t_vgs_shape_ms / s, 100.0 * pbdCpuProfile.t_vgs_shape_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_pair_collisions_ms / s, 100.0 * pbdCpuProfile.t_pair_collisions_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_hash_ms / s, 100.0 * pbdCpuProfile.t_hash_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_static_collisions_ms / s, 100.0 * pbdCpuProfile.t_static_collisions_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_integrate_ms / s, 100.0 * pbdCpuProfile.t_integrate_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_velocities_ms / s, 100.0 * pbdCpuProfile.t_velocities_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_break_masks_ms / s, 100.0 * pbdCpuProfile.t_break_masks_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_metadata_ms / s, 100.0 * pbdCpuProfile.t_metadata_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_wake_timers_ms / s, 100.0 * pbdCpuProfile.t_wake_timers_ms / pbdCpuProfile.t_total_ms,
            pbdCpuProfile.t_parallel_overhead_ms / s, 100.0 * pbdCpuProfile.t_parallel_overhead_ms / pbdCpuProfile.t_total_ms);
    }
    if (pbdProfileEnabled && physics_backend_is_gpu(physicsBackend.active)) {
        double s = (double)steps;
        fprintf(stderr,
            "\n================== [PBD GPU PROFILE BREAKDOWN: %s (steps=%d)] ==================\n"
            "  Total Step Time:        %8.4f ms/step (100.0%%)\n"
            "  - GPU Kernel Execution: %8.4f ms/step (%5.1f%%)\n"
            "  - CPU Blocked Wait:     %8.4f ms/step (%5.1f%%)\n"
            "  - Metal Command Encode: %8.4f ms/step (%5.1f%%)\n"
            "  - World Upload (H->D):  %8.4f ms/step (%5.1f%%)\n"
            "  - State Readback (D->H):%8.4f ms/step (%5.1f%%)\n"
            "  - CPU World Packing:    %8.4f ms/step (%5.1f%%)\n"
            "  - CPU Validate & Commit:%8.4f ms/step (%5.1f%%)\n"
            "===================================================================================\n\n",
            physics_backend_name(physicsBackend.active), steps,
            elapsed_ms / s,
            gpuPhysics.gpu_exec_ms / s, 100.0 * gpuPhysics.gpu_exec_ms / elapsed_ms,
            gpuPhysics.gpu_wait_ms / s, 100.0 * gpuPhysics.gpu_wait_ms / elapsed_ms,
            gpuPhysics.encode_ms / s, 100.0 * gpuPhysics.encode_ms / elapsed_ms,
            gpuPhysics.upload_ms / s, 100.0 * gpuPhysics.upload_ms / elapsed_ms,
            gpuPhysics.readback_ms / s, 100.0 * gpuPhysics.readback_ms / elapsed_ms,
            gpuPhysics.pack_ms / s, 100.0 * gpuPhysics.pack_ms / elapsed_ms,
            gpuPhysics.commit_ms / s, 100.0 * gpuPhysics.commit_ms / elapsed_ms);
    }
    return true;
}

static bool DrawMenuButton(Rectangle rec, const char *text, int fontSize, bool isSelected, Color activeColor, Color idleColor, Color textColor) {
    Vector2 mouse = GetMousePosition();
    bool hovered = CheckCollisionPointRec(mouse, rec);
    Color bg = isSelected ? activeColor : (hovered ? ColorBrightness(idleColor, -0.12f) : idleColor);
    DrawRectangleRec(rec, bg);
    DrawRectangleLines((int)rec.x, (int)rec.y, (int)rec.width, (int)rec.height, isSelected ? RAYWHITE : (hovered ? DARKGRAY : GRAY));
    if (isSelected) {
        DrawRectangleLines((int)rec.x + 1, (int)rec.y + 1, (int)rec.width - 2, (int)rec.height - 2, RAYWHITE);
    }
    int tw = MeasureText(text, fontSize);
    int tx = (int)(rec.x + (rec.width - tw) / 2.0f);
    int ty = (int)(rec.y + (rec.height - fontSize) / 2.0f);
    DrawText(text, tx, ty, fontSize, isSelected ? RAYWHITE : (hovered ? BLACK : textColor));
    return hovered && IsMouseButtonPressed(MOUSE_BUTTON_LEFT);
}

#include "debug_harness.inc"

static bool run_ai_awareness_smoke_test(void) {
    fprintf(stderr, "=== AI Awareness Smoke Test ===\n");
    clear_world_voxels();
    clear_pickups();
    staticHashDirty = false;
    init_static_hash();

    activePlayers = 2;
    gameMode = GAME_MODE_DEATHMATCH;

    // Set up Bot (player 0) at (0, 1.0, 0) facing -Z (yaw=0, pitch=0)
    memset(&players[0], 0, sizeof(Player));
    players[0].pos = (Vector3){ 0.0f, 1.0f, 0.0f };
    players[0].yaw = 0.0f;
    players[0].pitch = 0.0f;
    players[0].respawn_timer = 0.0f;
    players[0].last_damage_time = -1000.0f;
    players[0].enemyType = ENEMY_TYPE_STANDARD;
    playerInput[0] = INPUT_TYPE_BOT_MEDIUM;

    // Set up Target (player 1) at (0, 1.0, -10.0) (10m in front)
    memset(&players[1], 0, sizeof(Player));
    players[1].pos = (Vector3){ 0.0f, 1.0f, -10.0f };
    players[1].yaw = 180.0f;
    players[1].pitch = 0.0f;
    players[1].respawn_timer = 0.0f;
    playerInput[1] = INPUT_TYPE_KEYBOARD;

    // 1. Base awareness test (clear LOS, 10m ahead)
    float dist = 0.0f;
    if (!check_ai_awareness_of_player(0, 1, &dist)) {
        fprintf(stderr, "ai-smoke FAIL: Bot should be aware of target 10m directly ahead in open air!\n");
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: Bot aware of target in front at 10m (dist=%.2f)\n", dist);

    // 2. Test Check 1: Distance check
    // Standard bot maxDist is AI_MAX_AWARENESS_DIST = 32.0f
    players[1].pos = (Vector3){ 0.0f, 1.0f, -40.0f };
    if (check_ai_awareness_of_player(0, 1, &dist)) {
        fprintf(stderr, "ai-smoke FAIL: Bot should NOT be aware of target at 40m (> 32m limit)!\n");
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: Bot ignores target beyond max distance (dist=%.2f > 32m)\n", dist);

    // Difficulty scaling check:
    playerInput[0] = INPUT_TYPE_BOT_EASY; // maxDist = 24.0m
    players[1].pos = (Vector3){ 0.0f, 1.0f, -28.0f };
    if (check_ai_awareness_of_player(0, 1, &dist)) {
        fprintf(stderr, "ai-smoke FAIL: Easy bot should NOT detect target at 28m (> 24m)!\n");
        return false;
    }
    playerInput[0] = INPUT_TYPE_BOT_HARD; // maxDist = 42.0m
    if (!check_ai_awareness_of_player(0, 1, &dist)) {
        fprintf(stderr, "ai-smoke FAIL: Hard bot SHOULD detect target at 28m (< 42m)!\n");
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: Awareness distance scales with difficulty\n");

    // Reset bot difficulty & position
    playerInput[0] = INPUT_TYPE_BOT_MEDIUM;
    players[1].pos = (Vector3){ 0.0f, 1.0f, -10.0f };

    // 3. Test Check 2: Dot product (view direction FOV cone)
    // Lateral 90 degrees (10, 1.0, 0) -> dot = 0.0 < 0.50
    players[1].pos = (Vector3){ 10.0f, 1.0f, 0.0f };
    if (check_ai_awareness_of_player(0, 1, &dist)) {
        fprintf(stderr, "ai-smoke FAIL: Bot should NOT detect target 90 deg outside view cone!\n");
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: Lateral target (90 deg) is outside view cone\n");

    // Directly behind (0, 1.0, 10.0) -> dot = -1.0
    players[1].pos = (Vector3){ 0.0f, 1.0f, 10.0f };
    if (check_ai_awareness_of_player(0, 1, &dist)) {
        fprintf(stderr, "ai-smoke FAIL: Bot should NOT detect target directly behind!\n");
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: Target behind is undetected\n");

    // Specific attacker memory alerts the bot without revealing other actors.
    ai_reset(0);ai_alert(0,1,players[1].pos,AI_ALERT_HIT);
    if (!check_ai_awareness_of_player(0, 1, &dist)) {
        fprintf(stderr, "ai-smoke FAIL: Bot should be alerted to target behind after recent damage!\n");
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: Bot remembers the specific attacker behind\n");
    ai_reset(0);

    // 4. Test Check 3: Ray trace occlusion
    // Target 10m in front
    players[1].pos = (Vector3){ 0.0f, 1.0f, -10.0f };
    int wall_v1 = addVoxel(0.0f, 1.0f, -5.0f, false, true, RED, 0); // Head height
    int wall_v2 = addVoxel(0.0f, 0.5f, -5.0f, false, true, RED, 0); // Chest height
    rebuild_voxel_hash();
    rebuild_static_hash_if_dirty();
    if (wall_v1 >= 0 && wall_v2 >= 0) {
        if (check_ai_awareness_of_player(0, 1, &dist)) {
            fprintf(stderr, "ai-smoke FAIL: Bot should NOT detect player through solid voxel wall!\n");
            return false;
        }
        fprintf(stderr, "ai-smoke PASS: Solid voxel wall occludes bot vision\n");

        // Bullet voxel transparency
        voxels[wall_v1].isBullet = true;
        voxels[wall_v2].isBullet = true;
        if (!check_ai_awareness_of_player(0, 1, &dist)) {
            fprintf(stderr, "ai-smoke FAIL: Bullet voxels should NOT block bot vision!\n");
            return false;
        }
        fprintf(stderr, "ai-smoke PASS: Bullet voxels are transparent to bot vision\n");

        clear_world_voxels();
        init_static_hash();
    }

    // 5. Test find_nearest_aware_enemy
    int awareEnemy = find_nearest_aware_enemy(0, NULL,NULL);
    if (awareEnemy != 1) {
        fprintf(stderr, "ai-smoke FAIL: find_nearest_aware_enemy should return 1, got %d!\n", awareEnemy);
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: find_nearest_aware_enemy correctly finds visible player\n");

    // 6. Test Aim Assist Line-of-Sight Check
    Vector3 aimDir = { 0 };
    float aimAngle = 0.0f;
    players[0].pos = (Vector3){ 0.0f, 1.0f, 0.0f };
    players[0].yaw = 0.0f;
    players[0].pitch = 0.0f;
    players[1].pos = (Vector3){ 0.0f, 1.0f, -10.0f };
    players[1].respawn_timer = 0.0f;

    // Clear LOS in open air -> should find target
    if (!find_aim_assist_target(0, &aimDir, &aimAngle)) {
        fprintf(stderr, "ai-smoke FAIL: Aim assist should find target with clear LOS in open air!\n");
        return false;
    }
    fprintf(stderr, "ai-smoke PASS: Aim assist finds target with clear line of sight\n");

    // Occluded by solid voxel wall -> should NOT find target
    wall_v1 = addVoxel(0.0f, 1.0f, -5.0f, false, true, RED, 0);
    wall_v2 = addVoxel(0.0f, 0.5f, -5.0f, false, true, RED, 0);
    rebuild_voxel_hash();
    rebuild_static_hash_if_dirty();
    if (wall_v1 >= 0 && wall_v2 >= 0) {
        if (find_aim_assist_target(0, &aimDir, &aimAngle)) {
            fprintf(stderr, "ai-smoke FAIL: Aim assist should NOT find target behind solid voxel wall!\n");
            return false;
        }
        fprintf(stderr, "ai-smoke PASS: Aim assist blocked by solid voxel wall\n");

        // Bullet voxels are transparent to line of sight
        voxels[wall_v1].isBullet = true;
        voxels[wall_v2].isBullet = true;
        if (!find_aim_assist_target(0, &aimDir, &aimAngle)) {
            fprintf(stderr, "ai-smoke FAIL: Bullet voxels should NOT block aim assist line of sight!\n");
            return false;
        }
        fprintf(stderr, "ai-smoke PASS: Bullet voxels are transparent to aim assist line of sight\n");

        clear_world_voxels();
        init_static_hash();
    }

    // 7. Test Mining / Deleting Static Voxels Activates Nearby Voxels
    {
        clear_world_voxels();
        init_static_hash();

        // Place two static voxels: one at (0, 1, 0) and one at (1, 1, 0)
        int v0 = add_static_voxel_at_grid(0, 1, 0, BLUE, 0);
        int v1 = add_static_voxel_at_grid(1, 1, 0, BLUE, 0);
        init_static_hash();
        refresh_static_voxel_beliefs();
        if (v0 < 0 || v1 < 0) {
            fprintf(stderr, "ai-smoke FAIL: Failed to spawn static test voxels!\n");
            return false;
        }
        int v1_static_idx = table_get_static_only(1, 1, 0);
        if (v1_static_idx < 0 || voxels[v1_static_idx].simulate) {
            fprintf(stderr, "ai-smoke FAIL: Voxel (1, 1, 0) should initially be static!\n");
            return false;
        }

        // Simulate mining/deleting block (0, 1, 0)
        remove_static_voxels_in_region_recycle(0, 0, 1, 1, 0, 0);
        activate_static_voxels_near_region(0, 0, 1, 1, 0, 0, 0);

        int remaining_idx = table_get(1, 1, 0);
        if (remaining_idx < 0 || !voxels[remaining_idx].simulate) {
            fprintf(stderr, "ai-smoke FAIL: Remaining nearby voxel (1, 1, 0) was NOT activated into dynamic simulation!\n");
            return false;
        }
        fprintf(stderr, "ai-smoke PASS: Mining/deleting static voxel successfully activates remaining nearby voxels\n");

        clear_world_voxels();
        init_static_hash();
    }

    fprintf(stderr, "=== ALL AI AWARENESS SMOKE TESTS PASSED! ===\n");
    return true;
}

#define FPS_EXIT_GPU_CONTEXT_UNAVAILABLE 78
#define FPS_EXIT_GPU_INITIALIZATION_FAILED 79

#include "combat_clarity_menu.inc"
#include "couch_ui.inc"
#include "creative_editor.inc"
#include "victory_town.inc"
#include "victory_town_credits.inc"
#include "firefight_victory.inc"
#include "enemy_lab.inc"
#include "trap_lab.inc"
static void eq_lab(void){
    enemy_lab_start(ENEMY_TYPE_STANDARD);equipmentLab=true;enemy_cleanup(true);clear_world_voxels();clear_pickups();eq_reset_all();
    for(int i=4;i<activePlayers;i++)players[i].respawn_timer=9999;
    const int types[]={PICKUP_DYNAMIC_SHOT,PICKUP_SHOTGUN,PICKUP_CUTTER,PICKUP_RAILGUN,PICKUP_ROCKET,PICKUP_SWORD,PICKUP_ADHESIVE,PICKUP_REINFORCED,PICKUP_AMMO,PICKUP_GRENADE,PICKUP_GLOB,PICKUP_GLOCK,PICKUP_DMR,PICKUP_BLACK_HOLE,PICKUP_IGLOO};
    for(int n=0;n<(int)(sizeof(types)/sizeof(types[0]));n++)pickups[n]=(Pickup){.active=true,.type=types[n],.pos={-4,.7f,2+n*2}};
    enemy_lab_spawn(4,ENEMY_TYPE_STANDARD,(Vector3){0,BASE_EYE_HEIGHT,8});
    enemy_lab_spawn(5,ENEMY_TYPE_GOLIATH,(Vector3){6,BASE_EYE_HEIGHT,12});
    enemy_lab_spawn(6,ENEMY_TYPE_SHIELDBEARER,(Vector3){-6,BASE_EYE_HEIGHT,16});
    enemy_lab_spawn(7,ENEMY_TYPE_FOUNDRY,(Vector3){0,BASE_EYE_HEIGHT,24});
    add_static_box_at_grid(14,20,0,6,12,12,GRAY);
    add_static_box_at_grid(14,20,7,7,12,20,LIGHTGRAY);
    grenadeInventory[0]=2;exGrenades[0][0]=exGrenades[0][1]=2;init_static_hash();rebuild_voxel_hash();rebuild_glue_constraints();rebuild_all_voxel_surfaces();meshDirty=true;
}

#include "mouse_input.inc"
#include "controls_config.inc"
#include "controls_runtime.inc"
#include "controls_menu.inc"

static void update_enemy_contact_damage(float dt) {
    if(netTransport.role==NET_ROLE_CLIENT)return;
        for (int i = 0; i < activePlayers; ++i) {
            if (players[i].contactDamageTimer > 0.0f) {
                players[i].contactDamageTimer -= dt;
            }
        }
        for (int i = 0; i < activePlayers; ++i) {
            Player *bot = &players[i];
            if (bot->respawn_timer > 0.0f) continue;
            if (bot->enemyType != ENEMY_TYPE_SWARMER && bot->enemyType != ENEMY_TYPE_GOLIATH) continue;
            if (bot->contactDamageTimer > 0.0f) continue;

            float contactRadius = (bot->enemyType == ENEMY_TYPE_SWARMER) ? 0.75f : 1.6f;
            float contactDamage = (bot->enemyType == ENEMY_TYPE_SWARMER) ? SWARMER_CONTACT_DAMAGE : 30.0f;
            float knockbackImpulse = (bot->enemyType == ENEMY_TYPE_SWARMER) ? 2.5f : 16.0f;

            for (int j = 0; j < activePlayers; ++j) {
                if (i == j) continue;
                if (gameMode == GAME_MODE_FIREFIGHT && is_player_bot(i) == is_player_bot(j)) continue;
                Player *victim = &players[j];
                if (victim->respawn_timer > 0.0f || victim->invuln_timer > 0.0f) continue;

                Vector3 diff = world_delta(victim->pos, bot->pos);
                float distSq = v_dot(diff, diff);
                if (distSq <= contactRadius * contactRadius) {
                    float dist = sqrtf(distSq);
                    Vector3 knockDir = (dist > 1e-4f) ? v_mul(diff, 1.0f / dist) : (Vector3){ 0.0f, 0.5f, 1.0f };
                    knockDir.y = fmaxf(knockDir.y, 0.35f);
                    knockDir = v_norm(knockDir);

                    victim->vel = v_add(victim->vel, v_mul(knockDir, knockbackImpulse*enemy_knockback_scale(j)));
                    victim->meleeKnockbackActive = true;
                    if(bot->enemyType==ENEMY_TYPE_SWARMER && victim->isExposed)
                        kill_player(j,i,true,false);
                    else apply_matter_damage(j, i, contactDamage);
                    bot->contactDamageTimer = (bot->enemyType == ENEMY_TYPE_SWARMER) ? 0.5f : 0.8f;
                    play_sfx(SFX_IMPACT);
                    if (bot->enemyType == ENEMY_TYPE_SWARMER) {
                        kill_player(i, -1, false, false);
                    }
                    break;
                }
            }
        }

}

int main(int argc, char **argv) {
    if (!parse_physics_arguments(argc, argv)) return 2;
    bool automatedRun = physicsSmokeSteps > 0 || debug_run_requested() || aiSmokeTestRequested || enemySmokeRequested;
    int countFrame = 0;
    SetLoggingEnabled(getenv("FPS_SHADER_LOG") != NULL);
    SetTraceLogLevel(physicsReportRequested ? LOG_ALL : LOG_NONE);
    if ((debug_run_requested() && !debug_show_window_requested()) || aiSmokeTestRequested || physicsSmokeSteps > 0 || enemySmokeRequested) {
        SetConfigFlags(FLAG_WINDOW_HIDDEN);
    }
    // init window and render textures
    InitWindow(SCREEN_WIDTH, SCREEN_HEIGHT, "Split-Screen FPS (raylib)");
    if (!IsWindowReady()) {
        fprintf(stderr, "Unable to create the requested graphics context\n");
        return FPS_EXIT_GPU_CONTEXT_UNAVAILABLE;
    }
#if defined(__APPLE__)
    macos_gamepad_init();
#endif
    SetWindowState(FLAG_WINDOW_RESIZABLE);
    SetExitKey(KEY_NULL);
    if (!automatedRun) init_sfx();
    SetTargetFPS(TARGET_FRAME_RATE);
    // seed RNG
    unsigned int randomSeed = automatedRun ? 1u : (unsigned int)time(NULL);
    srand(randomSeed);
    SetRandomSeed(randomSeed);
    foundry_selection_seed(randomSeed);
    // prepare split-screen render textures
    RenderTexture2D screens[MAX_PLAYERS] = { 0 };
    int renderPlayers = 0;
    int renderW = 0;
    int renderH = 0;

    if (automatedRun) {
        activePlayers = 0;
        clear_world_voxels();
        clear_pickups();
        staticHashDirty = false;
        init_static_hash();
    } else {
        ResetGame();
        ResetGame(); // Init for menu background
    }
    if (!automatedRun && netRequestedRole == NET_ROLE_HOST) {
        if (!net_transport_host(&netTransport, netRequestedPort)) {
            fprintf(stderr, "Unable to host LAN game: %s\n", netTransport.last_error);
            clarity_menu_shutdown();
            CloseWindow();
            return 4;
        }
        net_set_host_local_players(netRequestedLocalPlayers);
        netLobbyStarted = false;
        gameState = GAME_STATE_LOBBY;
        fprintf(stderr, "LAN host listening on port %u\n", (unsigned)netRequestedPort);
    } else if (!automatedRun && netRequestedRole == NET_ROLE_CLIENT) {
        net_prepare_client_local_players(netRequestedLocalPlayers);
        if (!net_transport_connect(&netTransport, netConnectHost, netRequestedPort)) {
            fprintf(stderr, "Unable to connect to LAN host: %s\n", netTransport.last_error);
            clarity_menu_shutdown();
            CloseWindow();
            return 4;
        }
        memset(netPlayerPresent, 0, sizeof(netPlayerPresent));
        memset(netPlayerReady, 0, sizeof(netPlayerReady));
        netLobbyStarted = false;
        gameState = GAME_STATE_MENU;
        fprintf(stderr, "Connecting to %s:%u\n", netConnectHost, (unsigned)netRequestedPort);
    }
    couch_load_settings();
    init_pbd_thread_pool();
    if (!initialize_physics_backend()) {
        fprintf(stderr, "Requested physics backend '%s' is unavailable: %s\n",
                physics_backend_name(physicsBackend.requested), physicsBackend.fallback_reason);
        shutdown_pbd_thread_pool();
        clarity_menu_shutdown();
        CloseWindow();
        return FPS_EXIT_GPU_INITIALIZATION_FAILED;
    }
    if(enemySmokeRequested) {
        character_renderer_init();
        bool ok=enemy_run_smoke(enemySmokeRequested);
        regeneration_shutdown();
        character_renderer_shutdown();
        shutdown_pbd_thread_pool();gpu_physics_shutdown();CloseWindow();return ok?0:5;
    }
    if(enemyLabRequested) {
        bool railRange=!strcmp(enemyLabRequested,"rail-360-noscope");
        int which=railRange?ENEMY_TYPE_STANDARD:enemy_parse_case(enemyLabRequested);
        if(which<0 || netRequestedRole!=NET_ROLE_OFFLINE) {fprintf(stderr,"Invalid/offline-only Enemy Lab case\n");CloseWindow();return 2;}
        enemyLabAll=!strcmp(enemyLabRequested,"all");if(railRange)enemy_lab_fixture(15);else enemy_lab_start(which);
    }
    if (physicsSmokeSteps > 0) {
        bool ok = run_physics_smoke_test(physicsSmokeSteps);
        shutdown_pbd_thread_pool();
        gpu_physics_shutdown();
        shutdown_sfx();
        clarity_menu_shutdown();
        CloseWindow();
        return ok ? 0 : 3;
    }
    if (aiSmokeTestRequested) {
        bool ok = run_ai_awareness_smoke_test();
        shutdown_pbd_thread_pool();
        gpu_physics_shutdown();
        shutdown_sfx();
        clarity_menu_shutdown();
        CloseWindow();
        return ok ? 0 : 4;
    }
    if (debug_run_requested()) {
        int status = run_debug_harness();
        shutdown_pbd_thread_pool();
        gpu_physics_shutdown();
        if (greedyMesh.vertices) {
            UnloadMesh(greedyMesh);
            greedyMesh = (Mesh){ 0 };
        }
        clear_all_chunks();
        if (voxelInstanceVboId != 0) {
            rlUnloadVertexBuffer(voxelInstanceVboId);
            voxelInstanceVboId = 0;
        }
        if (greedyMaterialInit) {
            greedyMaterial.maps[MATERIAL_MAP_DIFFUSE].texture=(Texture2D){0};
            UnloadMaterial(greedyMaterial);
            greedyMaterialInit = false;
        }
        shutdown_shard_rendering();
        shutdown_world_visuals();
        shutdown_sfx();
        clarity_menu_shutdown();
        CloseWindow();
        return status;
    }

    weaponRenderingReady = weapon_renderer_init();
    character_renderer_init();
    voxel_ca_init();
    // main loop
    while (!WindowShouldClose()) {
        if(camp.active && !camp_visible())camp_end();
        aim_focus_tick();
        if(gameState!=GAME_STATE_PLAYING && gameState!=GAME_STATE_CREATIVE)mouse_sync();
#if defined(__APPLE__)
        macos_gamepad_poll();
#endif
        ct_frame(GetFrameTime());
        update_game_music();
        lab_update_audio();
        update_exposed_audio();
        voxel_ca_update(GetTime());
        voxel_render_frame++;
        nightSkyTime=GetTime();
        if (netTransport.role != NET_ROLE_OFFLINE) {
            net_transport_pump(&netTransport, net_on_receive, net_on_connect, NULL);
            if (netTransport.role == NET_ROLE_HOST) {
                netTickAccumulator += GetFrameTime();
                while (netTickAccumulator >= 1.0 / FPS_NET_TICK_RATE) {
                    net_host_tick();
                    netTickAccumulator -= 1.0 / FPS_NET_TICK_RATE;
                }
            }
            if (netStatsEnabled && GetTime() - netLastStatsTime >= 1.0) {
                netLastStatsTime = GetTime();
                fprintf(stderr, "[net] role=%s tick=%u peers=%d local=%d rtt=%ums rx=%llu tx=%llu\n",
                        netTransport.role == NET_ROLE_HOST ? "host" : "client", netServerTick,
                        net_transport_connected_clients(&netTransport), netLocalPlayerCount,
                        net_transport_rtt_ms(&netTransport),
                        (unsigned long long)netTransport.bytes_received,
                        (unsigned long long)netTransport.bytes_sent);
            }
        }
        if (IsKeyPressed(KEY_F2)) {
            //SetLoggingEnabled(!logsEnabled);
        }
        for(int s=0;s<MAX_PLAYERS;s++){
            if(ct_pressed(s,CT_SETTINGS))ct_open();
            if(!ctMenuOpen&&!debugConsoleOpen&&gameState==GAME_STATE_PLAYING&&(ct_pressed(s,CT_PAUSE)||(s==0&&!enemyLab&&IsKeyPressed(KEY_ESCAPE))||(ct_pad(s)&&IsGamepadButtonPressed(seat_device(s),GAMEPAD_BUTTON_MIDDLE_RIGHT)))){ct_cancel_all();if(netTransport.role!=NET_ROLE_OFFLINE)ct_open();else {gameState=GAME_STATE_PAUSED;couchSelection=0;ctPauseOpened=true;}}
        }
        if(ctMenuOpen&&(netTransport.role==NET_ROLE_OFFLINE||gameState!=GAME_STATE_PLAYING)){ct_menu_frame();continue;}
        if(ce_frame())continue;
        if(enemyLab&&!cmTesting) enemy_lab_controls();
        if (ffend_frame(GetFrameTime())){for(int i=0;i<MAX_PLAYERS;i++)equipment[i].buildHeld=false;continue;}
        if (couch_frame()){aim_focus_tick();for(int i=0;i<MAX_PLAYERS;i++)equipment[i].buildHeld=false;continue;}
        if(gameState!=GAME_STATE_PLAYING)for(int i=0;i<MAX_PLAYERS;i++)equipment[i].buildHeld=false;
        switch (gameState) {
            case GAME_STATE_MENU: {
                int boxW = menuSetupSubmenuOpen ? 1040 : 580;
                int boxH = menuSetupSubmenuOpen ? 710 : 440;
                int boxX = (SCREEN_WIDTH - boxW) / 2;
                int boxY = (SCREEN_HEIGHT - boxH) / 2;
                Rectangle sBox = { (float)(boxX + 220), (float)(boxY + 314), 300.0f, 38.0f };

                BeginDrawing();
                    ClearBackground(SKYBLUE);
                    
                    // Drone Background
                    Camera3D menuCam = { 0 };
                    float mTime = (float)GetTime();
                    float mRadius = 35.0f;
                    float mSpeed = 0.15f;
                    menuCam.position = (Vector3){ sinf(mTime * mSpeed) * mRadius, 20.0f, cosf(mTime * mSpeed) * mRadius };
                    menuCam.target = (Vector3){ 0.0f, 0.0f, 0.0f };
                    menuCam.up = (Vector3){ 0.0f, 1.0f, 0.0f };
                    menuCam.fovy = 60.0f;
                    menuCam.projection = CAMERA_PERSPECTIVE;

                    BeginMode3D(menuCam);
                        draw_world_surfaces();
                        DrawVoxels(menuCam);
                        // draw_pickups(menuCam);
                        for (int i = 0; i < activePlayers; i++) {
                             Player *p = &players[i];
                             Color base = player_palette_color(i);
                             Color base_dark = ColorBrightness(base, -0.2f);
                             DrawCube(p->pos, PLAYER_SIZE, PLAYER_SIZE, PLAYER_SIZE, base_dark);
                             DrawCubeWires(p->pos, PLAYER_SIZE, PLAYER_SIZE, PLAYER_SIZE, base_dark);
                        }
                    EndMode3D();

                    if (!menuSetupSubmenuOpen) {
                        // ==========================================
                        // CLASSIC CLEAN MAIN MENU (580 x 440)
                        // ==========================================
                        DrawRectangle(boxX, boxY, boxW, boxH, Fade(RAYWHITE, 0.70f));
                        DrawRectangleLines(boxX, boxY, boxW, boxH, DARKGRAY);

                        DrawText("FPS Game", SCREEN_WIDTH / 2 - MeasureText("FPS Game", 50) / 2, boxY + 25, 50, BLACK);

                        // Option 1: Start Multiplayer (PvP) [ENTER]
                        Rectangle enterRec = { (float)(boxX + 30), (float)(boxY + 95), (float)(boxW - 60), 34.0f };
                        bool enterHover = CheckCollisionPointRec(GetMousePosition(), enterRec);
                        if (enterHover) DrawRectangleRec(enterRec, Fade(GREEN, 0.22f));
                        const char *enterPrompt = "Press ENTER to Start Multiplayer (PvP)";
                        DrawText(enterPrompt, SCREEN_WIDTH / 2 - MeasureText(enterPrompt, 20) / 2, boxY + 102, 20, enterHover ? DARKGREEN : (Color){ 25, 75, 30, 255 });
                        if (enterHover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) {
                                gameMode = GAME_MODE_DEATHMATCH;
                                ResetGame();
                                if (droneIntroEnabled) {
                                    gameState = GAME_STATE_DRONE_INTRO;
                                    droneTimer = 3.0f;
                                } else {
                                    gameState = GAME_STATE_PLAYING;
                                }
                            }
                        }

                        // Option 2: Firefight Mode [F / Shift+ENTER]
                        Rectangle fRec = { (float)(boxX + 30), (float)(boxY + 137), (float)(boxW - 60), 34.0f };
                        bool fHover = CheckCollisionPointRec(GetMousePosition(), fRec);
                        if (fHover) DrawRectangleRec(fRec, Fade(RED, 0.18f));
                        const char *fPrompt = "Press F for Firefight Mode (Waves & Worlds)";
                        DrawText(fPrompt, SCREEN_WIDTH / 2 - MeasureText(fPrompt, 20) / 2, boxY + 144, 20, fHover ? RED : (Color){ 160, 35, 25, 255 });
                        if (fHover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
                            gameMode = GAME_MODE_FIREFIGHT;
                            menuSetupSubmenuOpen = true;
                        }

                        // Option 3: Settings [S]
                        Rectangle sRec = { (float)(boxX + 40), (float)(boxY + 178), (float)(boxW - 80), 26.0f };
                        bool sHover = CheckCollisionPointRec(GetMousePosition(), sRec);
                        if (sHover) DrawRectangleRec(sRec, Fade(SKYBLUE, 0.25f));
                        DrawText("Press S for Settings", SCREEN_WIDTH / 2 - MeasureText("Press S for Settings", 20) / 2, boxY + 181, 20, sHover ? BLACK : DARKGRAY);
                        if (sHover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) gameState = GAME_STATE_SETTINGS;
                        }

                        // Option 4: Creative Mode [C]
                        Rectangle cRec = { (float)(boxX + 40), (float)(boxY + 208), (float)(boxW - 80), 26.0f };
                        bool cHover = CheckCollisionPointRec(GetMousePosition(), cRec);
                        if (cHover) DrawRectangleRec(cRec, Fade(SKYBLUE, 0.25f));
                        DrawText("Press C for Creative Mode", SCREEN_WIDTH / 2 - MeasureText("Press C for Creative Mode", 20) / 2, boxY + 211, 20, cHover ? BLACK : DARKGRAY);
                        if (cHover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) {
                                ResetCreative();
                                gameState = GAME_STATE_CREATIVE;
                            }
                        }

                        // LAN text
                        const char *lan_text = TextFormat("H: Host | J: Join localhost | LAN local screens: %d (-/+)", netRequestedLocalPlayers);
                        DrawText(lan_text, SCREEN_WIDTH / 2 - MeasureText(lan_text, 18) / 2, boxY + 242, 18, DARKGRAY);

                        // Custom map
                        DrawText(TextFormat("Custom Map: %s - U to Toggle, L for Library",useCustomMap ? "ON" : "OFF"),
                                 SCREEN_WIDTH / 2 - MeasureText("Custom Map: ON - U to Toggle, L for Library", 18) / 2,
                                 boxY + 272, 18, DARKGRAY);

                        // World Info
                        const char *stage_labels[] = { "Cella", "Prostyle", "Amphi", "Peripteral", "Sanctuary" };
                        const char *mega_archetypes[] = { "Passage Grave", "Stone Circle" };
                        const char *mega_stages[] = { "Menhir", "Dolmen", "Chamber", "Passage", "Tumulus", "Henge" };
                        const char *hyper_stages[] = { "Avenue", "Outer Henge", "Marble Peristyle", "Great Trilithons", "Full Sanctum" };
                        const char *forerunner_archetypes[] = { "Cartographer", "Crossroads", "Crucible", "Spire" };
                        const char *forerunner_stages[] = { "Chasm", "Gateway", "Skybridge", "Vault", "Cartographer" };
                        const char *world_names[] = { "Greek Temple", "Prehistoric Megalith", "Hyperborean Sun-Henge", "Forerunner Installation", "Precursor Citadel", "Test", "Blood", "Procedural", "Crosscut" };
                        const char *world_info = (currentWorldType == WORLD_TYPE_GREEK_TEMPLE) ?
                            TextFormat("World: Greek Temple [%s, #%u] (W Cycle, T Seed, G Stage)",
                                       stage_labels[templeTargetStage], templeSeed) :
                            (currentWorldType == WORLD_TYPE_MEGALITH) ?
                            TextFormat("World: Megalith [%s: %s, #%u] (W Cycle, M Archetype, G Stage, T Seed)",
                                       mega_archetypes[megalithArchetype], mega_stages[megalithTargetStage], megalithSeed) :
                            (currentWorldType == WORLD_TYPE_HYPERBOREAN) ?
                            TextFormat("World: Hyperborean [%s, #%u] (W Cycle, G Stage, T Seed)",
                                       hyper_stages[hyperTargetStage], hyperSeed) :
                            (currentWorldType == WORLD_TYPE_FORERUNNER) ?
                            TextFormat("World: Forerunner [%s: %s, #%u] (W Cycle, M Archetype, G Stage, T Seed)",
                                       forerunner_archetypes[forerunnerArchetype], forerunner_stages[forerunnerTargetStage], forerunnerSeed) :
                            (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) ?
                            TextFormat("World: Precursor Citadel [Growth: %d steps, #%u] (W Cycle, G Grow, T Seed)",
                                       sanctumGrowthSteps, sanctumSeed) :
                            TextFormat("World: %s (Press W to Cycle)", world_names[currentWorldType]);
                        DrawText(world_info, SCREEN_WIDTH / 2 - MeasureText(world_info, 18) / 2, boxY + 306, 18, DARKBLUE);

                        const char *mode_info = "ENTER = Classic Multiplayer PvP | F = Firefight Waves";
                        DrawText(mode_info, SCREEN_WIDTH / 2 - MeasureText(mode_info, 16) / 2, boxY + 342, 16, (Color){ 60, 60, 80, 255 });

                        if (netTransport.role == NET_ROLE_CLIENT) {
                            DrawText(netWorldReady ? "Connected" : "Connecting...", boxX + 20, boxY + 380, 18, DARKBLUE);
                        }
                    } else {
                        // ==========================================
                        // SUB-MENU: FIREFIGHT & WORLD SETUP (1040 x 710)
                        // ==========================================
                        DrawRectangle(boxX, boxY, boxW, boxH, Fade(RAYWHITE, 0.92f));
                        DrawRectangleLines(boxX, boxY, boxW, boxH, DARKGRAY);
                        DrawRectangleLines(boxX + 1, boxY + 1, boxW - 2, boxH - 2, DARKGRAY);

                        DrawText("FIREFIGHT & WORLD GENERATOR SETUP", boxX + 28, boxY + 18, 26, (Color){ 25, 30, 45, 255 });
                        if(DrawMenuButton((Rectangle){boxX+600,boxY+16,180,32},"Enemy Lab (L)",16,false,DARKBLUE,LIGHTGRAY,BLACK) || IsKeyPressed(KEY_L)) enemy_lab_start(ENEMY_TYPE_SCRAPPER);
                        Rectangle backRec = { (float)(boxX + boxW - 228), (float)(boxY + 16), 200.0f, 34.0f };
                        if (DrawMenuButton(backRec, "< Back to Menu (ESC)", 14, false, (Color){ 80, 90, 110, 255 }, (Color){ 230, 235, 242, 240 }, BLACK)) {
                            menuSetupSubmenuOpen = false;
                            menuEditingSeed = false;
                        }

                        const char *subHeader = "Select any architectural world archetype, customize seeds live, and configure Firefight:";
                        DrawText(subHeader, boxX + 28, boxY + 48, 15, DARKGRAY);

                        // Section 1: World Archetype Selector
                        DrawText("1. SELECT WORLD TYPE (Keys 1-9 or Click):", boxX + 28, boxY + 76, 16, (Color){ 30, 60, 120, 255 });
                        const char *world_btn_names[WORLD_TYPE_COUNT] = {
                            "1. Greek Temple",
                            "2. Megalith",
                            "3. Sun-Henge",
                            "4. Forerunner",
                            "5. Citadel Firefight",
                            "6. Test Arena",
                            "7. Blood Arena",
                            "8. Procedural", "9. Crosscut"
                        };
                        int gridStartX = boxX + 28;
                        int gridStartY = boxY + 98;
                        int btnW = 182;
                        int btnH = 38;
                        int gapX = 18;
                        int gapY = 8;
                        for (int i = 0; i < WORLD_TYPE_COUNT; ++i) {
                            int col = i % 5;
                            int row = i / 5;
                            Rectangle rec = { (float)(gridStartX + col * (btnW + gapX)), (float)(gridStartY + row * (btnH + gapY)), (float)btnW, (float)btnH };
                            bool isSel = (currentWorldType == (WorldType)i);
                            Color actCol = (Color){ 36, 100, 195, 255 };
                            Color idleCol = (Color){ 228, 233, 240, 240 };
                            if (DrawMenuButton(rec, world_btn_names[i], 16, isSel, actCol, idleCol, (Color){ 30, 30, 30, 255 })) {
                                switch_world_type((WorldType)i);
                            }
                        }

                        // Sub-Type / Stage / Archetype / Topology Panel
                        int panelY = boxY + 192;
                        int panelH = 82;
                        DrawRectangle(boxX + 28, panelY, 984, panelH, Fade(LIGHTGRAY, 0.40f));
                        DrawRectangleLines(boxX + 28, panelY, 984, panelH, GRAY);

                        if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
                            DrawText("Firefight Topology (Key M):", boxX + 40, panelY + 14, 15, DARKBLUE);
                            Rectangle topoPrev = { (float)(boxX + 245), (float)(panelY + 10), 32.0f, 26.0f };
                            Rectangle topoBox  = { (float)(boxX + 281), (float)(panelY + 10), 285.0f, 26.0f };
                            Rectangle topoNext = { (float)(boxX + 570), (float)(panelY + 10), 32.0f, 26.0f };
                            const char *topoName = get_sanctum_topology_name(sanctumTopologyMode, sanctumSeed);
                            if (DrawMenuButton(topoPrev, "<", 16, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                sanctumTopologyMode = (sanctumTopologyMode + 4) % 5 - 1;
                                ResetGame();
                            }
                            DrawMenuButton(topoBox, topoName, 14, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);
                            if (DrawMenuButton(topoNext, ">", 16, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                sanctumTopologyMode = (sanctumTopologyMode + 2) % 5 - 1;
                                ResetGame();
                            }
                            if (sanctumTopologyMode != -1) {
                                Rectangle autoRec = { (float)(boxX + 610), (float)(panelY + 10), 65.0f, 26.0f };
                                if (DrawMenuButton(autoRec, "Auto", 13, false, (Color){ 60, 90, 140, 255 }, (Color){ 215, 230, 245, 255 }, DARKBLUE)) {
                                    sanctumTopologyMode = -1;
                                    ResetGame();
                                }
                            }

                            DrawText("Citadel Scale / Growth (Key G):", boxX + 40, panelY + 46, 15, DARKBLUE);
                            Rectangle gPrev = { (float)(boxX + 270), (float)(panelY + 44), 32.0f, 26.0f };
                            Rectangle gBox  = { (float)(boxX + 306), (float)(panelY + 44), 160.0f, 26.0f };
                            Rectangle gNext = { (float)(boxX + 470), (float)(panelY + 44), 32.0f, 26.0f };
                            if (DrawMenuButton(gPrev, "-3", 13, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                sanctumGrowthSteps = (sanctumGrowthSteps <= 5) ? 35 : sanctumGrowthSteps - 3;
                                ResetGame();
                            }
                            DrawMenuButton(gBox, TextFormat("%d Growth Steps", sanctumGrowthSteps), 14, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);
                            if (DrawMenuButton(gNext, "+3", 13, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                sanctumGrowthSteps = (sanctumGrowthSteps >= 35) ? 5 : sanctumGrowthSteps + 3;
                                ResetGame();
                            }
                            DrawText("Precursor layout optimized for firefight: elevated strongholds, choke points & ammo drops.", boxX + 514, panelY + 50, 12, (Color){ 70, 70, 70, 255 });
                        } else if (currentWorldType == WORLD_TYPE_GREEK_TEMPLE) {
                            const char *stage_labels[] = { "Cella", "Prostyle", "Amphiprostyle", "Peripteral", "Sanctuary" };
                            DrawText("Classical Temple Stage (Key G):", boxX + 40, panelY + 16, 16, DARKBLUE);
                            Rectangle tPrev = { (float)(boxX + 295), (float)(panelY + 12), 32.0f, 28.0f };
                            Rectangle tBox  = { (float)(boxX + 331), (float)(panelY + 12), 180.0f, 28.0f };
                            Rectangle tNext = { (float)(boxX + 515), (float)(panelY + 12), 32.0f, 28.0f };
                            if (DrawMenuButton(tPrev, "<", 16, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                templeTargetStage = (TempleStage)((templeTargetStage + 4) % 5);
                                ResetGame();
                            }
                            DrawMenuButton(tBox, stage_labels[templeTargetStage], 15, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);
                            if (DrawMenuButton(tNext, ">", 16, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                templeTargetStage = (TempleStage)((templeTargetStage + 1) % 5);
                                ResetGame();
                            }
                            DrawText("Features stylobate stepped podium, colonnade peristyle, pediment frieze & sacred fluid pool.", boxX + 40, panelY + 52, 14, (Color){ 60, 60, 60, 255 });
                        } else if (currentWorldType == WORLD_TYPE_MEGALITH) {
                            const char *mega_archetypes[] = { "Passage Grave", "Stone Circle" };
                            const char *mega_stages[] = { "Menhir", "Dolmen", "Chamber", "Passage", "Tumulus", "Henge" };
                            DrawText("Archetype (M):", boxX + 40, panelY + 16, 15, DARKBLUE);
                            Rectangle maPrev = { (float)(boxX + 165), (float)(panelY + 12), 30.0f, 26.0f };
                            Rectangle maBox  = { (float)(boxX + 199), (float)(panelY + 12), 160.0f, 26.0f };
                            Rectangle maNext = { (float)(boxX + 363), (float)(panelY + 12), 30.0f, 26.0f };
                            if (DrawMenuButton(maPrev, "<", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK) ||
                                DrawMenuButton(maNext, ">", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                megalithArchetype = (MegalithArchetype)((megalithArchetype + 1) % 2);
                                ResetGame();
                            }
                            DrawMenuButton(maBox, mega_archetypes[megalithArchetype], 14, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);

                            DrawText("Stage (G):", boxX + 415, panelY + 16, 15, DARKBLUE);
                            Rectangle msPrev = { (float)(boxX + 495), (float)(panelY + 12), 30.0f, 26.0f };
                            Rectangle msBox  = { (float)(boxX + 529), (float)(panelY + 12), 140.0f, 26.0f };
                            Rectangle msNext = { (float)(boxX + 673), (float)(panelY + 12), 30.0f, 26.0f };
                            if (DrawMenuButton(msPrev, "<", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                megalithTargetStage = (MegalithStage)((megalithTargetStage + 5) % 6);
                                ResetGame();
                            }
                            DrawMenuButton(msBox, mega_stages[megalithTargetStage], 14, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);
                            if (DrawMenuButton(msNext, ">", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                megalithTargetStage = (MegalithStage)((megalithTargetStage + 1) % 6);
                                ResetGame();
                            }
                            DrawText("Neolithic monumental stone architecture: orthostats, capstones, tumulus mound & ditch henge.", boxX + 40, panelY + 52, 14, (Color){ 60, 60, 60, 255 });
                        } else if (currentWorldType == WORLD_TYPE_HYPERBOREAN) {
                            const char *hyper_stages[] = { "Avenue", "Outer Henge", "Marble Peristyle", "Great Trilithons", "Full Sanctum" };
                            DrawText("Hyperborean Stage (Key G):", boxX + 40, panelY + 16, 16, DARKBLUE);
                            Rectangle hPrev = { (float)(boxX + 265), (float)(panelY + 12), 32.0f, 28.0f };
                            Rectangle hBox  = { (float)(boxX + 301), (float)(panelY + 12), 190.0f, 28.0f };
                            Rectangle hNext = { (float)(boxX + 495), (float)(panelY + 12), 32.0f, 28.0f };
                            if (DrawMenuButton(hPrev, "<", 16, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                hyperTargetStage = (HyperStage)((hyperTargetStage + 4) % 5);
                                ResetGame();
                            }
                            DrawMenuButton(hBox, hyper_stages[hyperTargetStage], 15, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);
                            if (DrawMenuButton(hNext, ">", 16, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                hyperTargetStage = (HyperStage)((hyperTargetStage + 1) % 5);
                                ResetGame();
                            }
                            DrawText("Polar solar alignment: monumental sarsen trilithons, concentric marble ring, and fluid moat.", boxX + 40, panelY + 52, 14, (Color){ 60, 60, 60, 255 });
                        } else if (currentWorldType == WORLD_TYPE_FORERUNNER) {
                            const char *forerunner_archetypes[] = { "Cartographer", "Crossroads", "Crucible", "Spire" };
                            const char *forerunner_stages[] = { "Chasm", "Gateway", "Skybridge", "Vault", "Cartographer" };
                            DrawText("Archetype (M):", boxX + 40, panelY + 16, 15, DARKBLUE);
                            Rectangle faPrev = { (float)(boxX + 165), (float)(panelY + 12), 30.0f, 26.0f };
                            Rectangle faBox  = { (float)(boxX + 199), (float)(panelY + 12), 150.0f, 26.0f };
                            Rectangle faNext = { (float)(boxX + 353), (float)(panelY + 12), 30.0f, 26.0f };
                            if (DrawMenuButton(faPrev, "<", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                forerunnerArchetype = (ForerunnerArchetype)((forerunnerArchetype + FORERUNNER_ARCHETYPE_COUNT - 1) % FORERUNNER_ARCHETYPE_COUNT);
                                ResetGame();
                            }
                            DrawMenuButton(faBox, forerunner_archetypes[forerunnerArchetype], 14, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);
                            if (DrawMenuButton(faNext, ">", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                forerunnerArchetype = (ForerunnerArchetype)((forerunnerArchetype + 1) % FORERUNNER_ARCHETYPE_COUNT);
                                ResetGame();
                            }

                            DrawText("Stage (G):", boxX + 405, panelY + 16, 15, DARKBLUE);
                            Rectangle fsPrev = { (float)(boxX + 485), (float)(panelY + 12), 30.0f, 26.0f };
                            Rectangle fsBox  = { (float)(boxX + 519), (float)(panelY + 12), 150.0f, 26.0f };
                            Rectangle fsNext = { (float)(boxX + 673), (float)(panelY + 12), 30.0f, 26.0f };
                            if (DrawMenuButton(fsPrev, "<", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                forerunnerTargetStage = (ForerunnerStage)((forerunnerTargetStage + 4) % 5);
                                ResetGame();
                            }
                            DrawMenuButton(fsBox, forerunner_stages[forerunnerTargetStage], 14, true, (Color){ 50, 75, 115, 255 }, GRAY, RAYWHITE);
                            if (DrawMenuButton(fsNext, ">", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 220, 225, 235, 255 }, BLACK)) {
                                forerunnerTargetStage = (ForerunnerStage)((forerunnerTargetStage + 1) % 5);
                                ResetGame();
                            }
                            DrawText("Brutalist hardlight megastructure with chasms, skybridges, energy conduits & soaring spires.", boxX + 40, panelY + 52, 14, (Color){ 60, 60, 60, 255 });
                        } else if (currentWorldType == WORLD_TYPE_PROCEDURAL) {
                            DrawText("Procedural Random-Walk Landscape:", boxX + 40, panelY + 16, 16, DARKBLUE);
                            DrawText("Deterministic 3D random-walk terrain. The numeric seed controls monolith coordinates, heights & debris clusters.", boxX + 40, panelY + 48, 14, (Color){ 60, 60, 60, 255 });
                        } else {
                            DrawText("Static Destruction & Combat Arena:", boxX + 40, panelY + 16, 16, DARKBLUE);
                            DrawText("Predefined geometric arena layout optimized for weapon physics benchmarking and fluid particle simulation.", boxX + 40, panelY + 48, 14, (Color){ 60, 60, 60, 255 });
                        }

                        // Section 2: World Seed Controls
                        int seedSecY = boxY + 288;
                        DrawText("2. WORLD SEED CONFIGURATION (Keys Left/Right, 'E' to Type, 'T' to Random):", boxX + 28, seedSecY, 16, (Color){ 30, 60, 120, 255 });
                        int seedRowY = seedSecY + 26;
                        Rectangle sM100 = { (float)(boxX + 28), (float)seedRowY, 66.0f, 38.0f };
                        Rectangle sM10  = { (float)(boxX + 98), (float)seedRowY, 54.0f, 38.0f };
                        Rectangle sM1   = { (float)(boxX + 156), (float)seedRowY, 48.0f, 38.0f };
                        Rectangle sP1   = { (float)(boxX + 534), (float)seedRowY, 48.0f, 38.0f };
                        Rectangle sP10  = { (float)(boxX + 586), (float)seedRowY, 54.0f, 38.0f };
                        Rectangle sP100 = { (float)(boxX + 644), (float)seedRowY, 66.0f, 38.0f };
                        Rectangle sRand = { (float)(boxX + 718), (float)seedRowY, 174.0f, 38.0f };

                        if (DrawMenuButton(sM100, "-100", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 228, 233, 240, 240 }, BLACK)) step_current_world_seed(-100);
                        if (DrawMenuButton(sM10, "-10", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 228, 233, 240, 240 }, BLACK)) step_current_world_seed(-10);
                        if (DrawMenuButton(sM1, "-1", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 228, 233, 240, 240 }, BLACK)) step_current_world_seed(-1);
                        if (DrawMenuButton(sP1, "+1", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 228, 233, 240, 240 }, BLACK)) step_current_world_seed(+1);
                        if (DrawMenuButton(sP10, "+10", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 228, 233, 240, 240 }, BLACK)) step_current_world_seed(+10);
                        if (DrawMenuButton(sP100, "+100", 14, false, (Color){ 60, 90, 140, 255 }, (Color){ 228, 233, 240, 240 }, BLACK)) step_current_world_seed(+100);
                        if (DrawMenuButton(sRand, "Random Seed (T)", 14, false, (Color){ 100, 70, 160, 255 }, (Color){ 235, 230, 245, 240 }, BLACK)) roll_random_world_seed();

                        // Seed text box
                        if (menuEditingSeed) {
                            DrawRectangleRec(sBox, RAYWHITE);
                            DrawRectangleLines((int)sBox.x, (int)sBox.y, (int)sBox.width, (int)sBox.height, BLUE);
                            DrawRectangleLines((int)sBox.x + 1, (int)sBox.y + 1, (int)sBox.width - 2, (int)sBox.height - 2, BLUE);
                            bool blink = ((int)(GetTime() * 3.0f) % 2) == 0;
                            const char *sTxt = TextFormat("Seed: %s%s", menuSeedBuffer, blink ? "_" : " ");
                            int tw = MeasureText(sTxt, 18);
                            DrawText(sTxt, (int)(sBox.x + (sBox.width - tw) / 2.0f), (int)(sBox.y + 10), 18, BLACK);
                            DrawText("Type 0-9 | Press ENTER to confirm | ESC to cancel", boxX + 220, seedRowY + 41, 12, DARKBLUE);
                        } else {
                            bool sHovered = CheckCollisionPointRec(GetMousePosition(), sBox);
                            Color sBg = sHovered ? (Color){ 235, 242, 255, 255 } : (Color){ 245, 248, 252, 255 };
                            DrawRectangleRec(sBox, sBg);
                            DrawRectangleLines((int)sBox.x, (int)sBox.y, (int)sBox.width, (int)sBox.height, sHovered ? DARKBLUE : GRAY);
                            const char *sTxt = TextFormat("Seed: #%u", get_current_world_seed());
                            int tw = MeasureText(sTxt, 18);
                            DrawText(sTxt, (int)(sBox.x + (sBox.width - tw) / 2.0f), (int)(sBox.y + 10), 18, DARKBLUE);
                            DrawText("(Click box or press 'E' to type custom seed directly)", boxX + 220, seedRowY + 41, 12, GRAY);
                            if (sHovered && IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
                                menuEditingSeed = true;
                                snprintf(menuSeedBuffer, sizeof(menuSeedBuffer), "%u", get_current_world_seed());
                            }
                        }

                        // Quick Presets Row
                        int presetRowY = boxY + 394;
                        if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
                            DrawText("Firefight Topologies:", boxX + 28, presetRowY + 6, 14, (Color){ 50, 50, 60, 255 });
                            const char *presetNames[4] = { "#100 Stronghold", "#101 Abyssal Rift", "#102 Crucible", "#103 Outpost" };
                            uint32_t presetSeeds[4] = { 100, 101, 102, 103 };
                            int prW = 202;
                            int prH = 32;
                            int prStartX = boxX + 175;
                            for (int p = 0; p < 4; ++p) {
                                Rectangle prRec = { (float)(prStartX + p * (prW + 10)), (float)presetRowY, (float)prW, (float)prH };
                                bool isP = (sanctumSeed == presetSeeds[p] && sanctumTopologyMode == -1);
                                if (DrawMenuButton(prRec, presetNames[p], 14, isP, (Color){ 42, 130, 95, 255 }, (Color){ 230, 242, 235, 240 }, (Color){ 20, 60, 40, 255 })) {
                                    sanctumTopologyMode = -1;
                                    set_current_world_seed(presetSeeds[p]);
                                    ResetGame();
                                }
                            }
                        } else {
                            DrawText("Seed Presets:", boxX + 28, presetRowY + 6, 14, (Color){ 50, 50, 60, 255 });
                            uint32_t commonSeeds[4] = { 1337, 42069, 77777, 99999 };
                            const char *commonNames[4] = { "#1337 Standard", "#42069 Layout A", "#77777 Layout B", "#99999 Layout C" };
                            int prW = 202;
                            int prH = 32;
                            int prStartX = boxX + 175;
                            for (int p = 0; p < 4; ++p) {
                                Rectangle prRec = { (float)(prStartX + p * (prW + 10)), (float)presetRowY, (float)prW, (float)prH };
                                bool isP = (get_current_world_seed() == commonSeeds[p]);
                                if (DrawMenuButton(prRec, commonNames[p], 14, isP, (Color){ 42, 130, 95, 255 }, (Color){ 230, 242, 235, 240 }, (Color){ 20, 60, 40, 255 })) {
                                    set_current_world_seed(commonSeeds[p]);
                                    ResetGame();
                                }
                            }
                        }

                        // Section 3: Game Mode & Multiplayer Options
                        int mSecY = boxY + 444;
                        DrawText("3. GAME MODE & MULTIPLAYER OPTIONS:", boxX + 28, mSecY, 16, (Color){ 30, 60, 120, 255 });
                        int mRowY = mSecY + 24;

                        Rectangle modeRec = { (float)(boxX + 28), (float)mRowY, 246.0f, 34.0f };
                        const char *modeText = (gameMode == GAME_MODE_FIREFIGHT) ? "Mode: FIREFIGHT [Waves]" : "Mode: DEATHMATCH [PvP]";
                        if (DrawMenuButton(modeRec, modeText, 13, gameMode == GAME_MODE_FIREFIGHT, (Color){ 180, 50, 40, 255 }, (Color){ 235, 235, 240, 240 }, (Color){ 30, 30, 40, 255 })) {
                            gameMode = (gameMode == GAME_MODE_FIREFIGHT) ? GAME_MODE_DEATHMATCH : GAME_MODE_FIREFIGHT;
                            ResetGame();
                        }

                        Rectangle customMapRec = { (float)(boxX + 284), (float)mRowY, 170.0f, 34.0f };
                        if (DrawMenuButton(customMapRec, TextFormat("Custom Map: %s (U)", useCustomMap ? "ON" : "OFF"), 13, useCustomMap, (Color){ 180, 80, 40, 255 }, (Color){ 235, 235, 240, 240 }, BLACK)) {
                            useCustomMap = !useCustomMap;
                        }

                        Rectangle slotRec = { (float)(boxX + 464), (float)mRowY, 114.0f, 34.0f };
                        if (DrawMenuButton(slotRec, "Map library (L)", 13, false, (Color){ 100, 100, 100, 255 }, (Color){ 235, 235, 240, 240 }, BLACK)) {
                            ce_library(true);
                        }

                        Rectangle hostRec = { (float)(boxX + 588), (float)mRowY, 134.0f, 34.0f };
                        if (DrawMenuButton(hostRec, "Host LAN (H)", 13, false, (Color){ 60, 120, 60, 255 }, (Color){ 235, 235, 240, 240 }, BLACK)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) {
                                netRequestedRole = NET_ROLE_HOST;
                                netRequestedCreative = false;
                                if (net_transport_host(&netTransport, netRequestedPort)) {
                                    net_set_host_local_players(netRequestedLocalPlayers);
                                    netLobbyStarted = false;
                                    gameState = GAME_STATE_LOBBY;
                                }
                            }
                        }

                        Rectangle joinRec = { (float)(boxX + 732), (float)mRowY, 134.0f, 34.0f };
                        if (DrawMenuButton(joinRec, "Join LAN (J)", 13, false, (Color){ 60, 120, 60, 255 }, (Color){ 235, 235, 240, 240 }, BLACK)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) {
                                netRequestedRole = NET_ROLE_CLIENT;
                                netRequestedCreative = false;
                                net_prepare_client_local_players(netRequestedLocalPlayers);
                                if (net_transport_connect(&netTransport, "127.0.0.1", netRequestedPort)) {
                                    memset(netPlayerPresent, 0, sizeof(netPlayerPresent)); netWorldReady = false;
                                    memset(netPlayerReady, 0, sizeof(netPlayerReady)); netLobbyStarted = false;
                                }
                            }
                        }

                        Rectangle localPlRec = { (float)(boxX + 876), (float)mRowY, 136.0f, 34.0f };
                        if (DrawMenuButton(localPlRec, TextFormat("LAN Plrs: %d (-/+)", netRequestedLocalPlayers), 13, false, (Color){ 100, 100, 100, 255 }, (Color){ 235, 235, 240, 240 }, BLACK)) {
                            netRequestedLocalPlayers = (netRequestedLocalPlayers % MAX_PLAYERS) + 1;
                        }

                        // Primary Action Buttons
                        int actY = boxY + 520;
                        bool saveActions = gameMode == GAME_MODE_FIREFIGHT && !firefightPractice;
                        bool canContinue = saveActions && fp_save_available();
                        Rectangle startRec = { (float)(boxX + 28), (float)actY, saveActions ? 210.0f : 430.0f, 54.0f };
                        const char *startText = (gameMode == GAME_MODE_FIREFIGHT) ? "New Game (ENTER)" : ">>>  START GAME  (ENTER)  <<<";
                        Color startCol = (gameMode == GAME_MODE_FIREFIGHT) ? (Color){ 195, 45, 40, 255 } : (Color){ 36, 140, 72, 255 };
                        if (DrawMenuButton(startRec, startText, 20, true, startCol, startCol, RAYWHITE)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) {
                                fp_start_new_game();
                                if (droneIntroEnabled) {
                                    gameState = GAME_STATE_DRONE_INTRO;
                                    droneTimer = 3.0f;
                                } else {
                                    gameState = GAME_STATE_PLAYING;
                                }
                            }
                        }

                        if (saveActions) {
                            Rectangle continueRec = { (float)(boxX + 248), (float)actY, 210.0f, 54.0f };
                            if (DrawMenuButton(continueRec, canContinue ? TextFormat("Continue W%d (V)", fpSaveWave) : "No saved game", 18, canContinue,
                                (Color){36,140,72,255}, (Color){190,195,200,255}, BLACK) && canContinue && !menuEditingSeed)
                                fp_save_continue();
                            DrawText(fpSaveError ? fpSaveError : "Autosaves at wave start. New Game replaces the saved run.", boxX + 28, actY + 60, 14, fpSaveError ? RED : DARKBLUE);
                        }

                        Rectangle setRec = { (float)(boxX + 472), (float)actY, 250.0f, 54.0f };
                        if (DrawMenuButton(setRec, "Settings (S)", 18, false, (Color){ 80, 80, 80, 255 }, (Color){ 230, 235, 240, 240 }, BLACK)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) gameState = GAME_STATE_SETTINGS;
                        }

                        Rectangle creatRec = { (float)(boxX + 734), (float)actY, 278.0f, 54.0f };
                        if (DrawMenuButton(creatRec, "Creative Sandbox (C)", 18, false, (Color){ 80, 80, 80, 255 }, (Color){ 230, 235, 240, 240 }, BLACK)) {
                            if (netTransport.role == NET_ROLE_OFFLINE) {
                                ResetCreative();
                                gameState = GAME_STATE_CREATIVE;
                            }
                        }

                        // Navigation & Hotkeys Guide footer
                        DrawRectangle(boxX + 28, boxY + 590, 984, 104, Fade(DARKBLUE, 0.08f));
                        DrawRectangleLines(boxX + 28, boxY + 590, 984, 104, Fade(DARKBLUE, 0.3f));
                        DrawText("CONTROLS & SHORTCUTS GUIDE:", boxX + 42, boxY + 598, 14, DARKBLUE);
                        DrawText("- [ESC / F]: Back to Main Menu            |  [ENTER]: Start Selected Match", boxX + 42, boxY + 620, 13, DARKBLUE);
                        DrawText("- [1 - 8]: Switch World Type instantly     |  [W / Q]: Cycle Next / Previous World", boxX + 42, boxY + 640, 13, (Color){ 40, 40, 55, 255 });
                        DrawText("- [Left / Right]: Seed +/- 1               |  [E]: Type Custom Seed  |  [T / R]: Random Seed", boxX + 42, boxY + 660, 13, (Color){ 40, 40, 55, 255 });
                        DrawText("- Click Mode button to switch between FIREFIGHT (Waves) and DEATHMATCH (PvP)", boxX + 42, boxY + 678, 13, (Color){ 40, 40, 55, 255 });

                        if (netTransport.role == NET_ROLE_CLIENT) {
                            DrawText(netWorldReady ? "Connected to LAN Host" : "Connecting to LAN Host...", boxX + 700, boxY + 600, 13, DARKBLUE);
                        }
                    }
                EndDrawing();

                if (!menuSetupSubmenuOpen) {
                    // Inputs for Classic Main Menu
                    if (IsKeyPressed(KEY_F)) {
                        gameMode = GAME_MODE_FIREFIGHT;
                        menuSetupSubmenuOpen = true;
                    }
                    if (netTransport.role == NET_ROLE_OFFLINE &&
                        (IsKeyDown(KEY_LEFT_SHIFT) || IsKeyDown(KEY_RIGHT_SHIFT)) &&
                        (IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_KP_ENTER))) {
                        gameMode = GAME_MODE_FIREFIGHT;
                        fp_start_new_game();
                        if (droneIntroEnabled) {
                            gameState = GAME_STATE_DRONE_INTRO;
                            droneTimer = 3.0f;
                        } else {
                            gameState = GAME_STATE_PLAYING;
                        }
                    } else if (netTransport.role == NET_ROLE_OFFLINE && (IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_KP_ENTER))) {
                        gameMode = GAME_MODE_DEATHMATCH;
                        ResetGame();
                        if (droneIntroEnabled) {
                            gameState = GAME_STATE_DRONE_INTRO;
                            droneTimer = 3.0f;
                        } else {
                            gameState = GAME_STATE_PLAYING;
                        }
                    }
                    if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_S)) {
                        gameState = GAME_STATE_SETTINGS;
                    }
                    if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_C)) {
                        ResetCreative();
                        gameState = GAME_STATE_CREATIVE;
                    }
                    if (netTransport.role == NET_ROLE_OFFLINE &&
                        (IsKeyPressed(KEY_EQUAL) || IsKeyPressed(KEY_KP_ADD))) {
                        netRequestedLocalPlayers = clampi(netRequestedLocalPlayers + 1, 1, MAX_PLAYERS);
                    }
                    if (netTransport.role == NET_ROLE_OFFLINE &&
                        (IsKeyPressed(KEY_MINUS) || IsKeyPressed(KEY_KP_SUBTRACT))) {
                        netRequestedLocalPlayers = clampi(netRequestedLocalPlayers - 1, 1, MAX_PLAYERS);
                    }
                    if (IsKeyPressed(KEY_U)) {
                        useCustomMap = !useCustomMap;
                    }
                    if (IsKeyPressed(KEY_L)) {
                        ce_library(true);
                    }
                    if (IsKeyPressed(KEY_W)) {
                        currentWorldType = (WorldType)((currentWorldType + 1) % WORLD_TYPE_COUNT);
                        ResetGame();
                    }
                    if (IsKeyPressed(KEY_Q)) {
                        currentWorldType = (WorldType)((currentWorldType + WORLD_TYPE_COUNT - 1) % WORLD_TYPE_COUNT);
                        ResetGame();
                    }
                    if (IsKeyPressed(KEY_M)) {
                        if (currentWorldType == WORLD_TYPE_MEGALITH) {
                            megalithArchetype = (MegalithArchetype)((megalithArchetype + 1) % 2);
                            ResetGame();
                        } else if (currentWorldType == WORLD_TYPE_FORERUNNER) {
                            forerunnerArchetype = (ForerunnerArchetype)((forerunnerArchetype + 1) % FORERUNNER_ARCHETYPE_COUNT);
                            ResetGame();
                        } else if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
                            sanctumTopologyMode = (sanctumTopologyMode + 2) % 5 - 1;
                            ResetGame();
                        }
                    }
                    if (IsKeyPressed(KEY_T)) {
                        roll_random_world_seed();
                    }
                    if (IsKeyPressed(KEY_G)) {
                        if (currentWorldType == WORLD_TYPE_GREEK_TEMPLE) {
                            templeTargetStage = (TempleStage)((templeTargetStage + 1) % 5);
                            ResetGame();
                        } else if (currentWorldType == WORLD_TYPE_MEGALITH) {
                            megalithTargetStage = (MegalithStage)((megalithTargetStage + 1) % 6);
                            ResetGame();
                        } else if (currentWorldType == WORLD_TYPE_HYPERBOREAN) {
                            hyperTargetStage = (HyperStage)((hyperTargetStage + 1) % 5);
                            ResetGame();
                        } else if (currentWorldType == WORLD_TYPE_FORERUNNER) {
                            forerunnerTargetStage = (ForerunnerStage)((forerunnerTargetStage + 1) % 5);
                            ResetGame();
                        } else if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
                            sanctumGrowthSteps = (sanctumGrowthSteps + 3);
                            if (sanctumGrowthSteps > 35) sanctumGrowthSteps = 5;
                            ResetGame();
                        }
                    }
                    if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_H)) {
                        netRequestedRole = NET_ROLE_HOST;
                        netRequestedCreative = false;
                        if (net_transport_host(&netTransport, netRequestedPort)) {
                            net_set_host_local_players(netRequestedLocalPlayers);
                            netLobbyStarted = false;
                            gameState = GAME_STATE_LOBBY;
                        }
                    }
                    if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_J)) {
                        gameMode = GAME_MODE_DEATHMATCH;
                        netRequestedRole = NET_ROLE_CLIENT;
                        netRequestedCreative = false;
                        net_prepare_client_local_players(netRequestedLocalPlayers);
                        if (net_transport_connect(&netTransport, "127.0.0.1", netRequestedPort)) {
                            memset(netPlayerPresent, 0, sizeof(netPlayerPresent)); netWorldReady = false;
                            memset(netPlayerReady, 0, sizeof(netPlayerReady)); netLobbyStarted = false;
                        }
                    }
                } else {
                    // Inputs for Firefight & World Setup Sub-Menu
                    if (menuEditingSeed) {
                        int key = GetCharPressed();
                        while (key > 0) {
                            if (key >= '0' && key <= '9') {
                                size_t len = strlen(menuSeedBuffer);
                                if (len < 9) {
                                    menuSeedBuffer[len] = (char)key;
                                    menuSeedBuffer[len + 1] = '\0';
                                }
                            }
                            key = GetCharPressed();
                        }
                        if (IsKeyPressed(KEY_BACKSPACE)) {
                            size_t len = strlen(menuSeedBuffer);
                            if (len > 0) {
                                menuSeedBuffer[len - 1] = '\0';
                            }
                        }
                        if (IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_KP_ENTER)) {
                            if (strlen(menuSeedBuffer) == 0) {
                                snprintf(menuSeedBuffer, sizeof(menuSeedBuffer), "1");
                            }
                            uint32_t val = (uint32_t)strtoul(menuSeedBuffer, NULL, 10);
                            set_current_world_seed(val);
                            menuEditingSeed = false;
                            ResetGame();
                        }
                        if (IsKeyPressed(KEY_ESCAPE)) {
                            snprintf(menuSeedBuffer, sizeof(menuSeedBuffer), "%u", get_current_world_seed());
                            menuEditingSeed = false;
                        }
                        if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT) && !CheckCollisionPointRec(GetMousePosition(), sBox)) {
                            if (strlen(menuSeedBuffer) == 0) {
                                snprintf(menuSeedBuffer, sizeof(menuSeedBuffer), "1");
                            }
                            uint32_t val = (uint32_t)strtoul(menuSeedBuffer, NULL, 10);
                            set_current_world_seed(val);
                            menuEditingSeed = false;
                            ResetGame();
                        }
                    } else {
                        if (IsKeyPressed(KEY_ESCAPE) || IsKeyPressed(KEY_F)) {
                            menuSetupSubmenuOpen = false;
                        }
                        if (IsKeyPressed(KEY_ONE) || IsKeyPressed(KEY_KP_1)) switch_world_type(WORLD_TYPE_GREEK_TEMPLE);
                        if (IsKeyPressed(KEY_TWO) || IsKeyPressed(KEY_KP_2)) switch_world_type(WORLD_TYPE_MEGALITH);
                        if (IsKeyPressed(KEY_THREE) || IsKeyPressed(KEY_KP_3)) switch_world_type(WORLD_TYPE_HYPERBOREAN);
                        if (IsKeyPressed(KEY_FOUR) || IsKeyPressed(KEY_KP_4)) switch_world_type(WORLD_TYPE_FORERUNNER);
                        if (IsKeyPressed(KEY_FIVE) || IsKeyPressed(KEY_KP_5)) switch_world_type(WORLD_TYPE_UNIFIED_SANCTUM);
                        if (IsKeyPressed(KEY_SIX) || IsKeyPressed(KEY_KP_6)) switch_world_type(WORLD_TYPE_TEST);
                        if (IsKeyPressed(KEY_SEVEN) || IsKeyPressed(KEY_KP_7)) switch_world_type(WORLD_TYPE_BLOOD);
                        if (IsKeyPressed(KEY_EIGHT) || IsKeyPressed(KEY_KP_8)) switch_world_type(WORLD_TYPE_PROCEDURAL);
                        if (IsKeyPressed(KEY_NINE) || IsKeyPressed(KEY_KP_9)) switch_world_type(WORLD_TYPE_CROSSCUT);

                        if (IsKeyPressed(KEY_W)) switch_world_type((WorldType)((currentWorldType + 1) % WORLD_TYPE_COUNT));
                        if (IsKeyPressed(KEY_Q)) switch_world_type((WorldType)((currentWorldType + WORLD_TYPE_COUNT - 1) % WORLD_TYPE_COUNT));

                        if (IsKeyPressed(KEY_LEFT)) step_current_world_seed(-1);
                        if (IsKeyPressed(KEY_RIGHT)) step_current_world_seed(+1);
                        if (IsKeyPressed(KEY_DOWN)) step_current_world_seed(-10);
                        if (IsKeyPressed(KEY_UP)) step_current_world_seed(+10);

                        if (IsKeyPressed(KEY_E)) {
                            menuEditingSeed = true;
                            snprintf(menuSeedBuffer, sizeof(menuSeedBuffer), "%u", get_current_world_seed());
                        }
                        if (IsKeyPressed(KEY_T) || IsKeyPressed(KEY_R)) roll_random_world_seed();

                        if (IsKeyPressed(KEY_M)) {
                            if (currentWorldType == WORLD_TYPE_MEGALITH) {
                                megalithArchetype = (MegalithArchetype)((megalithArchetype + 1) % 2);
                                ResetGame();
                            } else if (currentWorldType == WORLD_TYPE_FORERUNNER) {
                                forerunnerArchetype = (ForerunnerArchetype)((forerunnerArchetype + 1) % FORERUNNER_ARCHETYPE_COUNT);
                                ResetGame();
                            } else if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
                                sanctumTopologyMode = (sanctumTopologyMode + 2) % 5 - 1;
                                ResetGame();
                            }
                        }

                        if (IsKeyPressed(KEY_G)) {
                            if (currentWorldType == WORLD_TYPE_GREEK_TEMPLE) {
                                templeTargetStage = (TempleStage)((templeTargetStage + 1) % 5);
                                ResetGame();
                            } else if (currentWorldType == WORLD_TYPE_MEGALITH) {
                                megalithTargetStage = (MegalithStage)((megalithTargetStage + 1) % 6);
                                ResetGame();
                            } else if (currentWorldType == WORLD_TYPE_HYPERBOREAN) {
                                hyperTargetStage = (HyperStage)((hyperTargetStage + 1) % 5);
                                ResetGame();
                            } else if (currentWorldType == WORLD_TYPE_FORERUNNER) {
                                forerunnerTargetStage = (ForerunnerStage)((forerunnerTargetStage + 1) % 5);
                                ResetGame();
                            } else if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM) {
                                sanctumGrowthSteps = (sanctumGrowthSteps + 3);
                                if (sanctumGrowthSteps > 35) sanctumGrowthSteps = 5;
                                ResetGame();
                            }
                        }

                        if (netTransport.role == NET_ROLE_OFFLINE && (IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_KP_ENTER))) {
                            fp_start_new_game();
                            if (droneIntroEnabled) {
                                gameState = GAME_STATE_DRONE_INTRO;
                                droneTimer = 3.0f;
                            } else {
                                gameState = GAME_STATE_PLAYING;
                            }
                        }
                        if (netTransport.role == NET_ROLE_OFFLINE && gameMode == GAME_MODE_FIREFIGHT && !firefightPractice && IsKeyPressed(KEY_V) && fp_save_available()) fp_save_continue();
                        if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_S)) {
                            gameState = GAME_STATE_SETTINGS;
                        }
                        if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_C)) {
                            ResetCreative();
                            gameState = GAME_STATE_CREATIVE;
                        }
                        if (netTransport.role == NET_ROLE_OFFLINE &&
                            (IsKeyPressed(KEY_EQUAL) || IsKeyPressed(KEY_KP_ADD))) {
                            netRequestedLocalPlayers = clampi(netRequestedLocalPlayers + 1, 1, MAX_PLAYERS);
                        }
                        if (netTransport.role == NET_ROLE_OFFLINE &&
                            (IsKeyPressed(KEY_MINUS) || IsKeyPressed(KEY_KP_SUBTRACT))) {
                            netRequestedLocalPlayers = clampi(netRequestedLocalPlayers - 1, 1, MAX_PLAYERS);
                        }
                        if (IsKeyPressed(KEY_U)) {
                            useCustomMap = !useCustomMap;
                        }
                        if (IsKeyPressed(KEY_L)) {
                            ce_library(true);
                        }
                        if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_H)) {
                            netRequestedRole = NET_ROLE_HOST;
                            netRequestedCreative = false;
                            if (net_transport_host(&netTransport, netRequestedPort)) {
                                net_set_host_local_players(netRequestedLocalPlayers);
                                netLobbyStarted = false;
                                gameState = GAME_STATE_LOBBY;
                            }
                        }
                        if (netTransport.role == NET_ROLE_OFFLINE && IsKeyPressed(KEY_J)) {
                            netRequestedRole = NET_ROLE_CLIENT;
                            netRequestedCreative = false;
                            net_prepare_client_local_players(netRequestedLocalPlayers);
                            if (net_transport_connect(&netTransport, "127.0.0.1", netRequestedPort)) {
                                memset(netPlayerPresent, 0, sizeof(netPlayerPresent)); netWorldReady = false;
                                memset(netPlayerReady, 0, sizeof(netPlayerReady)); netLobbyStarted = false;
                            }
                        }
                    }
                }
                break;
            }
            case GAME_STATE_LOBBY: {
                BeginDrawing();
                    ClearBackground((Color){ 28, 34, 44, 255 });
                    const char *title = netTransport.role == NET_ROLE_HOST ? "LAN LOBBY - HOST" : "LAN LOBBY";
                    DrawText(title, GetScreenWidth()/2 - MeasureText(title, 44)/2, 70, 44, RAYWHITE);
                    DrawText(TextFormat("Mode: %s | Port: %u | Local screens: %d",
                                        netRequestedCreative ? "Creative" : "Gameplay",
                                        (unsigned)netRequestedPort, netLocalPlayerCount),
                             GetScreenWidth()/2 - 150, 135, 22, LIGHTGRAY);
                    if(netTransport.last_error[0])DrawText(netTransport.last_error,30,GetScreenHeight()-35,18,RED);
                    int row_y = 210;
                    for (int i = 0; i < MAX_PLAYERS; ++i) {
                        Color color = netPlayerPresent[i] ? player_palette_color(i) : GRAY;
                        bool local_player = net_local_index_for_slot(i) >= 0;
                        const char *status = !netPlayerPresent[i] ? "OPEN" :
                                             (local_player ? (netTransport.role == NET_ROLE_HOST ? "HOST LOCAL" : "LOCAL") :
                                              (netPlayerReady[i] ? "REMOTE READY" : "REMOTE NOT READY"));
                        DrawRectangle(GetScreenWidth()/2 - 250, row_y - 8, 500, 48, Fade(color, 0.25f));
                        DrawText(TextFormat("Player %d", i + 1), GetScreenWidth()/2 - 225, row_y, 24, color);
                        DrawText(status, GetScreenWidth()/2 + 70, row_y, 24,
                                 netPlayerPresent[i] ? RAYWHITE : LIGHTGRAY);
                        row_y += 62;
                    }
                    if (netTransport.role == NET_ROLE_HOST) {
                        const char *host_help = net_lobby_can_start() ?
                            "Enter / A: start | Esc / B: close lobby" :
                            "Waiting for players to ready | ESC to close lobby";
                        DrawText(host_help,
                                 GetScreenWidth()/2 - MeasureText(host_help, 22)/2,
                                 GetScreenHeight() - 90, 22, RAYWHITE);
                    } else {
                        int slot = netTransport.local_player_slot;
                        const char *ready_text = (slot >= 0 && netPlayerReady[slot]) ?
                            "R / A: unready | Esc / B: leave" : "R / A: ready | Esc / B: leave";
                        DrawText(ready_text, GetScreenWidth()/2 - MeasureText(ready_text, 22)/2,
                                 GetScreenHeight() - 90, 22, RAYWHITE);
                    }
                EndDrawing();
                if (netTransport.role == NET_ROLE_HOST && net_lobby_can_start() && couch_confirm()) {
                    net_host_start_match();
                } else if (netTransport.role == NET_ROLE_CLIENT && (IsKeyPressed(KEY_R)||couch_confirm()) &&
                           netTransport.local_player_slot >= 0) {
                    int slot = netTransport.local_player_slot;
                    bool ready = !netPlayerReady[slot];
                    for (int local_index = 0; local_index < netLocalPlayerCount; ++local_index) {
                        int local_slot = netLocalPlayerSlots[local_index];
                        if (local_slot >= 0 && local_slot < MAX_PLAYERS) netPlayerReady[local_slot] = ready;
                    }
                    net_send_ready(ready);
                }
                if (couch_back()) {
                    net_transport_shutdown(&netTransport);
                    netRequestedRole = NET_ROLE_OFFLINE;
                    netLobbyStarted = false;
                    gameState = GAME_STATE_MENU;
                }
                break;
            }
            case GAME_STATE_DRONE_INTRO:
                droneTimer -= GetFrameTime();
                if (droneTimer <= 0.0f || IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_SPACE)) {
                    gameState = GAME_STATE_PLAYING;
                }
                
                BeginDrawing();
                    ClearBackground(SKYBLUE);
                    Camera3D droneCam = { 0 };
                    float time = (3.0f - droneTimer);
                    float angle = time * 0.8f; // Speed of rotation
                    float radius = 25.0f;
                    droneCam.position = (Vector3){ sinf(angle) * radius, 15.0f, cosf(angle) * radius };
                    droneCam.target = (Vector3){ 0.0f, 2.0f, 0.0f }; // Look at center
                    droneCam.up = (Vector3){ 0.0f, 1.0f, 0.0f };
                    droneCam.fovy = 60.0f;
                    droneCam.projection = CAMERA_PERSPECTIVE;
                    

                    int introW=GetScreenWidth(),introH=GetScreenHeight();
                    if(periodicIntroScene.texture.width!=introW || periodicIntroScene.texture.height!=introH) {
                        if(periodicIntroScene.id)UnloadRenderTexture(periodicIntroScene);
                        periodicIntroScene=world_render_target(introW,introH);
                    }
                    periodicAspect=(float)introW/introH;
                    BeginTextureMode(periodicIntroScene);ClearBackground(worldPeriodic?periodicSky:SKYBLUE);
                    periodic_skyline(droneCam);
                    for(int i=0;i<activePlayers;i++)if(player_uses_rat(i))sample_character(i,(float)GetTime());
                    for(int image=0;image<(worldPeriodic?9:1);image++) {
                    Camera3D imageCam;if(!periodic_camera(droneCam,image,&imageCam))continue;
                    BeginMode3D(imageCam);
                        draw_world_surfaces();
                        DrawVoxels(imageCam);
                        // draw_pickups(droneCam);
                        // Draw players
                        for (int i = 0; i < activePlayers; i++) {
                            Player *p = &players[i];
                            Color base = player_palette_color(i);
                            Color base_dark = ColorBrightness(base, -0.2f);
                            if(player_uses_rat(i)) {
                                draw_rat_world(i,false);continue;
                            }
                            DrawCube(p->pos, PLAYER_SIZE,PLAYER_SIZE, PLAYER_SIZE, base_dark);
                            DrawCubeWires(p->pos, PLAYER_SIZE,PLAYER_SIZE,PLAYER_SIZE, base_dark);
                        }
                        draw_rat_visors(-1,imageCam.position);
                        draw_spawn_glass();
                    EndMode3D();
                    
                    }
                    periodic_fog(periodicIntroScene,droneCam,false,periodicIntroScene.depth);EndTextureMode();
                    periodic_fullscreen(periodicIntroScene.texture,introW,introH);
                    if(gameState!=GAME_STATE_DRONE_INTRO){UnloadRenderTexture(periodicIntroScene);periodicIntroScene=(RenderTexture2D){0};}
                    DrawText("SCANNING MAP...", SCREEN_WIDTH / 2 - MeasureText("SCANNING MAP...", 30) / 2, SCREEN_HEIGHT - 100, 30, WHITE);
                    DrawText("Press SPACE to skip", SCREEN_WIDTH / 2 - MeasureText("Press SPACE to skip", 20) / 2, SCREEN_HEIGHT - 60, 20, LIGHTGRAY);
                EndDrawing();
                break;
            case GAME_STATE_GAMEOVER:
                if (gameMode == GAME_MODE_FIREFIGHT) {
                    BeginDrawing();
                        combat_ui_results();
                        const char *prompt = "Press R to Retry   |   Press M for Main Menu";
                        DrawText(prompt,(GetScreenWidth()-MeasureText(prompt,20))/2,GetScreenHeight()-45,20,GOLD);
                    EndDrawing();

                    if (IsKeyPressed(KEY_R)) {
                        fp_start_new_game();
                        gameState = GAME_STATE_PLAYING;
                    }
                    if (IsKeyPressed(KEY_M)) {
                        gameState = GAME_STATE_MENU;
                    }
                } else {
                    update_draw_confetti(); // Update logic (position)
                    BeginDrawing();
                        ClearBackground(RAYWHITE);
                        
                        const char *winText = TextFormat("PLAYER %d WINS!!!", winnerId);
                        int fontSize = 80;
                        int textW = MeasureText(winText, fontSize);
                        DrawText(winText, SCREEN_WIDTH / 2 - textW / 2, SCREEN_HEIGHT / 2 - 50, fontSize, GOLD);
                        
                        DrawText("Press R to Restart", SCREEN_WIDTH / 2 - MeasureText("Press R to Restart", 20) / 2, SCREEN_HEIGHT / 2 + 50, 20, DARKGRAY);
                        
                        update_draw_confetti(); // Draw AND Update
                        
                    EndDrawing();
                    
                    if (IsKeyPressed(KEY_R)) {
                        ResetGame();
                        gameState = GAME_STATE_PLAYING;
                    }
                }
                break;
            case GAME_STATE_PLAYING: {
        float dt = GetFrameTime();
        if(enemyLab) {
            dt=enemyLabPaused?(enemyLabStep?1.0f/60:0):fminf(dt,.05f);
            enemyLabClock+=dt;enemy_tick(dt);
        }
        clarity_tick(dt);
        eq_tick(dt);
        hologram_tick(dt);
        ducks_tick(dt);
        debug_console_update();
        if(!ctMenuOpen&&netTransport.role==NET_ROLE_OFFLINE&&IsKeyPressed(KEY_PAUSE)){gameState=GAME_STATE_PAUSED;mouse_sync();break;}
        mouse_frame(dt);
        if(gameState==GAME_STATE_PLAYING)eq_local(dt);
        if (netTransport.role == NET_ROLE_CLIENT) {
            net_client_update(dt);
            if(ctMenuOpen)ct_menu_frame();else render_gameplay_view(screens, &renderPlayers, &renderW, &renderH, false);
            break;
        }
        if (gameMode == GAME_MODE_FIREFIGHT) {
            update_firefight_logic(dt);
        } else {
            // Check win condition
            for (int i = 0; i < activePlayers; ++i) {
                if (player_points(&players[i]) >= winningScore) {
                    winnerId = i + 1;
                    gameState = GAME_STATE_GAMEOVER;
                    play_sfx(SFX_WIN);
                    init_confetti();
                }
            }
        }
        for (int i = 0; i < activePlayers; ++i) {
            if (players[i].invuln_timer > 0.0f) {
                players[i].invuln_timer -= dt;
                if (players[i].invuln_timer < 0.0f) {
                    players[i].invuln_timer = 0.0f;
                }
            }
            if (players[i].matter_flash_timer > 0.0f) {
                players[i].matter_flash_timer -= dt;
                if (players[i].matter_flash_timer < 0.0f) {
                    players[i].matter_flash_timer = 0.0f;
                }
            }
            if (players[i].exposed_flash_timer > 0.0f) {
                players[i].exposed_flash_timer -= dt;
                if (players[i].exposed_flash_timer < 0.0f) {
                    players[i].exposed_flash_timer = 0.0f;
                }
            }
        }
        for (int i = 0; i < activePlayers; ++i) {
            if (gameMode == GAME_MODE_FIREFIGHT) {
                continue; // Firefight lifecycle is owned by update_firefight_logic
            }
            if (players[i].respawn_timer > 0.0f) {
                players[i].respawn_timer -= dt;
                if (players[i].respawn_timer <= 0.0f) {
                    ai_reset(i);
                    players[i].respawn_timer = 0.0f;
                    players[i].pos = pick_player_spawn(i);
                    players[i].death_pos = players[i].pos;
                    players[i].vel = (Vector3){ 0, 0, 0 };
                    players[i].onGround = true;
                    players[i].yaw = atan2f(players[i].pos.x, players[i].pos.z) * RAD2DEG;
                    players[i].death_yaw = players[i].yaw;
                    players[i].pitch = 0.0f;
                    UpdateKdRatio(i);
                    players[i].matter = players[i].matterMax;
                    players[i].isExposed = false;
                    players[i].last_damage_time = (float)GetTime();
                    players[i].last_shot_time = -1000.0f;
                    players[i].last_melee_time = -1000.0f;
                    players[i].last_build_time = -1000.0f;
                    players[i].invuln_timer = 0.0f;
                    players[i].matter_flash_timer = 0.0f;
                    players[i].exposed_flash_timer = 0.0f;
                    players[i].tetherHolding = false;
                    players[i].goldTetherCharged = false;
                    players[i].goldTetherHolding = false;
                    players[i].tetherVoxel = -1;
                    players[i].tetherVoxelIdentity = 0;
                    players[i].meleeKnockbackActive = false;
                    players[i].meleeSwingActive = false;
                    players[i].meleeSwingHitApplied = false;
                    players[i].meleeSwingStartTime = -1000.0f;
                    players[i].dynamicShotActive = false;
                    grenadeInventory[i]=1;
                }
            } else {
                if (players[i].tetherHolding) resolve_tether_voxel(&players[i]);
            }
        }
        if (smushBannerTimer > 0.0f) {
            smushBannerTimer -= dt;
            if (smushBannerTimer < 0.0f) {
                smushBannerTimer = 0.0f;
            }
        }
        ct_local_actions(dt);

        if (!ctMenuOpen&&netTransport.role==NET_ROLE_OFFLINE&&IsKeyPressed(KEY_PAUSE)) {
            gameState = GAME_STATE_PAUSED;
        }

        handle_sfx_debug_keys();

        // advance melee swing state and resolve hits during the active window
        update_melee_swings();

        // update players
        for (int i = 0; i < activePlayers; i++) {
            if(go_combat_actor(i))continue;
            if (players[i].respawn_timer > 0.0f) {
                continue;
            }
            if (netTransport.role == NET_ROLE_HOST && i<MAX_PLAYERS && !net_player_is_local(i)) {
                /* Remote movement and integration run at the authoritative 60 Hz tick. */
                continue;
            } else if (ff_input_blocked(i)) {
                players[i].vel.x=players[i].vel.z=0;
            } else if (playerInput[i] == INPUT_TYPE_KEYBOARD) {
                if (!debugConsoleOpen) {
                    HandleKeyboardInput(i, dt);
                }
            } else if (playerInput[i] == INPUT_TYPE_GAMEPAD) {
                HandleGamepadInput(i, dt);
            } else {
                if(i==MAX_PLAYERS)enemy_lab_ai_step(dt);
                if(!(gameMode==GAME_MODE_FIREFIGHT && firefightPractice)) UpdateBot(i, dt);
            }
            Player *p = &players[i];
            if (p->dynamicShotActive && p->matter <= 0.0f && (i>=MAX_PLAYERS || !equipment[i].initialized)) {
                p->dynamicShotActive = false;
            }
            net_integrate_player(p, dt, true);

            // Firefight Gravity Jump Lift pads
            if (currentWorldType == WORLD_TYPE_UNIFIED_SANCTUM && current_sanctum_plan_valid) {
                for (int j = 0; j < current_sanctum_plan.jump_pad_count; ++j) {
                    float jx = (current_sanctum_plan.jump_pads[j].pos.x + 0.5f) * VOXEL_SIZE;
                    float jy = (current_sanctum_offset_y + current_sanctum_plan.jump_pads[j].pos.y + 0.5f) * VOXEL_SIZE;
                    float jz = (current_sanctum_plan.jump_pads[j].pos.z + 0.5f) * VOXEL_SIZE;
                    float dist_sq = (p->pos.x - jx)*(p->pos.x - jx) + (p->pos.z - jz)*(p->pos.z - jz);
                    if (dist_sq < 2.5f * 2.5f && fabsf(p->pos.y - jy) < 2.5f) {
                        p->vel.y = current_sanctum_plan.jump_pads[j].launch_power;
                        p->onGround = false;
                    }
                }
            }
        }

        for (int i = 0; i < activePlayers; ++i) {
            if (players[i].enemyType == ENEMY_TYPE_GOLIATH && players[i].respawn_timer <= 0.0f) {
                update_goliath_armor_positions(i);
            }
            if(enemy_is_special(i) && players[i].respawn_timer<=0) enemy_update_equipment(i);
        }

        update_enemy_contact_damage(dt);

        activate_static_voxels_near_dynamic();
        //batch_glued_dynamic_voxels();
        //update voxel physics
        // int subStep = 1;
        // for( int i = 0; i < subStep; i++){
        //     physics_step(dt/subStep);
        // }
        update_projectiles(dt);
        update_pickups(dt); // Update pickups
        update_tether_drains(dt);
        prepare_tether_forces();
        wake_sleeping_voxels_near_awake();
        rebuild_static_hash_if_dirty();
        pbdTimeAccumulator += dt;
        float pbd_fixed_dt = PBD_MAX_STEP_DT;
        float pbd_max_accum = pbd_fixed_dt * (float)PBD_MAX_ACCUM_STEPS;
        if (pbdTimeAccumulator > pbd_max_accum) {
            pbdTimeAccumulator = pbd_max_accum;
        }
        int pbd_steps_due = (int)(pbdTimeAccumulator / pbd_fixed_dt);
        if (pbd_steps_due > PBD_MAX_ACCUM_STEPS) pbd_steps_due = PBD_MAX_ACCUM_STEPS;
        if (pbd_steps_due > 0) {
            simulate_voxel_pbd_steps(pbd_fixed_dt, pbd_steps_due);
            pbdTimeAccumulator -= pbd_fixed_dt * (float)pbd_steps_due;
        }
        recycle_dead_voxels(dt);
        log_dynamic_glue_cluster_breaks();
        handle_pbd_projectile_hits();
        voxelHashFramesSinceRebuild++;
        if (voxelHashFramesSinceRebuild >= VOXEL_HASH_REBUILD_INTERVAL) {
            rebuild_voxel_hash();
        }
        deactivate_sleeping_voxels();
        rebuild_static_hash_if_dirty();
        update_points_animation(dt);
        if (debugLogFall) {
            int fall_log_budget = DEBUG_FALL_LOG_BUDGET;
            for (int i = 0; i < voxel_count && fall_log_budget > 0; ++i) {
                Voxel *v = &voxels[i];
                if (!v->simulate) {
                    continue;
                }
                if (v->pos.y < DEBUG_FALL_LOG_THRESHOLD) {
                    TraceLog(LOG_WARNING,
                             "[Fall] voxel=%d pos=(%.2f,%.2f,%.2f) vel=(%.2f,%.2f,%.2f)",
                             i,
                             v->pos.x, v->pos.y, v->pos.z,
                             v->vel.x, v->vel.y, v->vel.z);
                    --fall_log_budget;
                }
            }
        }

        // frame by frame debug
        // int frac = 3;
        // if(countFrame==0){
        // integrate_particles(dt);
        // solve_particle_collisions(dt);
        // }

        // if(countFrame==1){
        // for (int i = 0; i < voxel_count; ++i) {
        //     Voxel *voxel = &voxels[i];
        //     if (!voxel->simulate)
        //         continue;
        //     solve_voxel_shape(voxel);
        // }
        // }

        // if(countFrame==2){
        // solve_voxel_glue();
        // }

        // if(countFrame==3){
        // update_particle_velocities(dt);
        // }

        // countFrame += 1;

        // if(countFrame>3){
        // countFrame = 0;
        // }


        if(ctMenuOpen)ct_menu_frame();else render_gameplay_view(screens, &renderPlayers, &renderW, &renderH, false);
        break;
            }
            case GAME_STATE_CREATIVE: {
                float dt=GetFrameTime();
                mouse_frame(dt);
                ce_update(dt);
                rebuild_static_hash_if_dirty();
                render_gameplay_view(screens,&renderPlayers,&renderW,&renderH,true);
                break;
            }
            case GAME_STATE_PAUSED:
                // Draw pause menu
                BeginDrawing();
                    ClearBackground(RAYWHITE);
                    DrawText("Paused", GetScreenWidth() / 2 - MeasureText("Paused", 40) / 2, 100, 40, BLACK);
                    DrawText("Press Pause to Resume", GetScreenWidth() / 2 - MeasureText("Press Pause to Resume", 20) / 2, 200, 20, DARKGRAY);
                    DrawText("Press Q to Quit", GetScreenWidth() / 2 - MeasureText("Press Q to Quit", 20) / 2, 250, 20, DARKGRAY);
                EndDrawing();

                if (IsKeyPressed(KEY_PAUSE)) {
                    gameState = GAME_STATE_PLAYING;
                }
                if (IsKeyPressed(KEY_Q)) {
                    gameState = GAME_STATE_MENU;
                }
                break;
            case GAME_STATE_SETTINGS:
                // Draw settings menu
                BeginDrawing();
                    ClearBackground(RAYWHITE);
                    DrawText("Settings", SCREEN_WIDTH / 2 - MeasureText("Settings", 40) / 2, 50, 40, BLACK);
                    
                    int startY = 120;
                    int spacing = 35;
                    
                    DrawText(TextFormat("Active Players: %d (Press +/-)", activePlayers), 100, startY, 20, DARKGRAY);
                    
                                    const char* inputNames[] = { "Keyboard", "Gamepad", "Bot (Easy)", "Bot (Medium)", "Bot (Hard)" };
                                    DrawText(TextFormat("Player 1 Input: %s (Press 1)", inputNames[playerInput[0]]), 100, startY + spacing*1, 20, DARKGRAY);
                                    DrawText(TextFormat("Player 2 Input: %s (Press 2)", inputNames[playerInput[1]]), 100, startY + spacing*2, 20, DARKGRAY);
                                    DrawText(TextFormat("Player 3 Input: %s (Press 3)", inputNames[playerInput[2]]), 100, startY + spacing*3, 20, DARKGRAY);
                                    DrawText(TextFormat("Player 4 Input: %s (Press 4)", inputNames[playerInput[3]]), 100, startY + spacing*4, 20, DARKGRAY);                    
                    DrawText(TextFormat("Random Spawn: %s (Press R)", randomSpawnEnabled ? "ON" : "OFF"), 100, startY + spacing*5, 20, DARKGRAY);
                    
                    // New Options
                    DrawText(TextFormat("Winning Score: %d (Press [ / ])", winningScore), 100, startY + spacing*6, 20, DARKGRAY);
                    DrawText(TextFormat("Drone Intro: %s (Press D)", droneIntroEnabled ? "ON" : "OFF"), 100, startY + spacing*7, 20, DARKGRAY);

                    int controlsY = startY + spacing * 9;
                    int controlsSize = 18;
                    int controlsSpacing = 24;
                    DrawText("Controls", 100, controlsY, 20, BLACK);
                    for(int seat=0;seat<MAX_PLAYERS;seat++){
                        DrawText(TextFormat("P%d: %s fire | %s jump | %s melee | %s build | %s tether | %s aim",seat+1,ct_hint(seat,CT_FIRE),ct_hint(seat,CT_JUMP),ct_hint(seat,CT_MELEE),ct_hint(seat,CT_BUILD),ct_hint(seat,CT_TETHER),ct_hint(seat,CT_AIM)),100,controlsY+controlsSpacing*(seat+1),controlsSize,DARKGRAY);
                    }
                    DrawText("Change profiles and bindings in Controls & Settings (or console: controls)",100,controlsY+controlsSpacing*5,controlsSize,DARKGRAY);
                    DrawText("Press M to return to Main Menu", 100, SCREEN_HEIGHT - 60, 20, DARKGRAY);
                EndDrawing();

                // Input handling
                if (IsKeyPressed(KEY_M)) {
                    gameState = GAME_STATE_MENU;
                }
                
                // Existing Inputs
                if (IsKeyPressed(KEY_EQUAL) || IsKeyPressed(KEY_KP_ADD)) {
                    activePlayers = clamp_active_players(activePlayers + 1);
                    multiplayerActivePlayers = activePlayers;
                }
                if (IsKeyPressed(KEY_MINUS) || IsKeyPressed(KEY_KP_SUBTRACT)) {
                    activePlayers = clamp_active_players(activePlayers - 1);
                    multiplayerActivePlayers = activePlayers;
                }
                if (IsKeyPressed(KEY_ONE)) {
                    playerInput[0] = (InputType)((playerInput[0] + 1) % 5);
                    multiplayerPlayerInput[0] = playerInput[0];
                }
                if (IsKeyPressed(KEY_TWO)) {
                    playerInput[1] = (InputType)((playerInput[1] + 1) % 5);
                    multiplayerPlayerInput[1] = playerInput[1];
                }
                if (IsKeyPressed(KEY_THREE)) {
                    playerInput[2] = (InputType)((playerInput[2] + 1) % 5);
                    multiplayerPlayerInput[2] = playerInput[2];
                }
                if (IsKeyPressed(KEY_FOUR)) {
                    playerInput[3] = (InputType)((playerInput[3] + 1) % 5);
                    multiplayerPlayerInput[3] = playerInput[3];
                }
                if (IsKeyPressed(KEY_R)) randomSpawnEnabled = !randomSpawnEnabled;
                
                // New Inputs
                if (IsKeyPressed(KEY_LEFT_BRACKET)) {
                    winningScore--;
                    if (winningScore < 1) winningScore = 1;
                }
                if (IsKeyPressed(KEY_RIGHT_BRACKET)) {
                    winningScore++;
                }
                if (IsKeyPressed(KEY_D)) {
                    droneIntroEnabled = !droneIntroEnabled;
                }
                break;

        }
    }
    ffend_reset();
    shutdown_pbd_thread_pool();
    trapLabCase=LAB_NONE;
    golem_physics_reset();
    foundry_traps_reset();
    net_transport_shutdown(&netTransport);
    gpu_physics_shutdown();
    // cleanup
    for (int i = 0; i < renderPlayers; ++i) {
        if (screens[i].id != 0) {
            UnloadRenderTexture(screens[i]);
        }
    }
    if (greedyMesh.vertices) {
        UnloadMesh(greedyMesh);
        greedyMesh = (Mesh){ 0 };
    }
    clear_all_chunks();
    if (voxelInstanceVboId != 0) {
        rlUnloadVertexBuffer(voxelInstanceVboId);
        voxelInstanceVboId = 0;
    }
    if (greedyMaterialInit) {
        greedyMaterial.maps[MATERIAL_MAP_DIFFUSE].texture=(Texture2D){0};
        UnloadMaterial(greedyMaterial);
        greedyMaterialInit = false;
    }
    shutdown_shard_rendering();
    for (int i = 0; i < MAX_PLAYERS; ++i) weapon_bloom_unload(&weaponBlooms[i]);
    regeneration_shutdown();
    character_renderer_shutdown();
    weapon_renderer_shutdown();
    shutdown_world_visuals();
    free(netVoxelProxies);
    free(netVoxelProxyMap);
    netVoxelProxies = NULL;
    netVoxelProxyMap = NULL;
    shutdown_sfx();
    clarity_menu_shutdown();
    ce_shutdown();
    fp_shutdown();
    CloseWindow();
    if (debugLogFile) {
        fclose(debugLogFile);
        debugLogFile = NULL;
    }
    return 0;
}
