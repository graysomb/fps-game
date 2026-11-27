/* Drive the normal couch loop with a fixed clock, scripted combat and a
 * rematch key press. Verify split-screen compositing on the real textures. */
#include "raylib.h"
#if defined(__APPLE__)
#include <OpenGL/gl3.h>
#else
#include <GL/gl.h>
#endif

static void match_init_window(int width, int height, const char *title);
static void match_target_fps(int fps);
static float match_frame_time(void);
static bool match_window_should_close(void);
static bool match_key_pressed(int key);
static bool match_gamepad_available(int device);
static void match_draw_view(Texture2D texture, Rectangle source, Vector2 position, Color tint);

#define InitWindow match_init_window
#define SetTargetFPS match_target_fps
#define GetFrameTime match_frame_time
#define WindowShouldClose match_window_should_close
#define IsKeyPressed match_key_pressed
#define IsGamepadAvailable match_gamepad_available
#define DrawTextureRec match_draw_view
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#undef InitWindow
#undef SetTargetFPS
#undef GetFrameTime
#undef WindowShouldClose
#undef IsKeyPressed
#undef IsGamepadAvailable
#undef DrawTextureRec

#include "match_amr_fixture.h"

enum {
    MATCH_WIDTH = 1280,
    MATCH_HEIGHT = 720,
    COVER_X = -17,
    COVER_Y = 24,
    COVER_Z = -8,
    TIMED_FRAMES = 144,
    MATCH_FRAME_LIMIT = 600
};

typedef struct VersusMatch {
    int frame;
    int timed_frames;
    int first_death_frame;
    int next_shot_frame;
    int rematch_shots;
    bool started;
    bool saw_respawn;
    bool saw_winner;
    bool rematch_pressed;
    bool saw_rematch;
    bool secondary_cover_blocked;
    double frame_start;
    uint64_t syncs_before_frame;
    Texture2D views[2];
} VersusMatch;

static VersusMatch match;

static void match_init_window(int width, int height, const char *title)
{
    (void)width;
    (void)height;
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(MATCH_WIDTH, MATCH_HEIGHT, title);
}

static void match_target_fps(int fps)
{
    (void)fps;
    SetTargetFPS(0);
}

static float match_frame_time(void)
{
    return 1.0f / 60.0f;
}

static bool match_key_pressed(int key)
{
    if (key == KEY_ENTER && match.saw_winner && !match.rematch_pressed) {
        match.rematch_pressed = true;
        return true;
    }
    return false;
}

static bool match_gamepad_available(int device)
{
    (void)device;
    return false;
}

static void match_draw_view(Texture2D texture, Rectangle source, Vector2 position, Color tint)
{
    if (source.width == MATCH_WIDTH / 2 && source.height == -MATCH_HEIGHT &&
        texture.width == MATCH_WIDTH / 2 && texture.height == MATCH_HEIGHT &&
        position.y == 0 && (position.x == 0 || position.x == MATCH_WIDTH / 2)) {
        match.views[position.x > 0] = texture;
    }
    DrawTextureRec(texture, source, position, tint);
}

static uint64_t view_checksum(Texture2D view)
{
    Image image = LoadImageFromTexture(view);
    assert(IsImageValid(image));
    uint64_t digest = UINT64_C(14695981039346656037);
    unsigned differing_pixels = 0;
    const Color first = GetImageColor(image, 0, 0);
    for (int y = 0; y < image.height; y += 11) {
        for (int x = 0; x < image.width; x += 13) {
            const Color pixel = GetImageColor(image, x, y);
            const uint32_t value = ((uint32_t)pixel.r << 24) |
                ((uint32_t)pixel.g << 16) | ((uint32_t)pixel.b << 8) | pixel.a;
            digest = (digest ^ value) * UINT64_C(1099511628211);
            differing_pixels += pixel.r != first.r || pixel.g != first.g || pixel.b != first.b;
        }
    }
    UnloadImage(image);
    assert(differing_pixels > 20);
    return digest;
}

static void verify_views(const char *phase)
{
    assert(match.views[0].id != 0 && match.views[1].id != 0);
    assert(match.views[0].id != match.views[1].id);
    uint64_t left = view_checksum(match.views[0]);
    uint64_t right = view_checksum(match.views[1]);
    assert(left != right);
    fprintf(stderr, "VERSUS_VIEWS phase=%s left=%016llx right=%016llx size=%dx%d\n",
            phase, (unsigned long long)left, (unsigned long long)right,
            match.views[0].width, match.views[0].height);
}

static void place_players(float x, float y)
{
    float near_z = COVER_Z * VOXEL_SIZE - 2.0f;
    float far_z = (COVER_Z + 16) * VOXEL_SIZE + 2.0f;
    players[0].pos = (Vector3){x, y, near_z};
    players[1].pos = (Vector3){x, y, far_z};
    players[0].yaw = 180.0f;
    players[1].yaw = 0.0f;
    for (int i = 0; i < 2; ++i) {
        players[i].pitch = 0.0f;
        players[i].vel = (Vector3){0};
    }
}

static void verify_shot_path(int shooter, int expected_tag)
{
    const int victim = 1 - shooter;
    const Ray ray = {players[shooter].pos, player_forward(&players[shooter])};
    float distance = v_length(world_delta(players[victim].pos, ray.position)) + 1.0f;
    VoxelHit hit;
    const bool blocked = rifle_shield_ray(ray, distance, -1, shooter, &hit);
    if (expected_tag >= 0) {
        assert(blocked && voxels[hit.id].debugClusterTag == expected_tag);
        const float target_distance = v_length(world_delta(players[victim].pos, ray.position));
        assert(hit.t < target_distance);
    } else {
        assert(!blocked && eq_actor_ray(shooter, ray, &distance) == victim);
    }
}

static void shoot_secondary_cover(void)
{
    const float x = (COVER_X + match_offsets[1] + 4.0f) * VOXEL_SIZE;
    const float y = (COVER_Y + 4.0f) * VOXEL_SIZE;
    place_players(x, y);
    const Ray ray = {players[0].pos, player_forward(&players[0])};
    const float target_distance = v_length(world_delta(players[1].pos, ray.position));
    VoxelHit hit;
    const bool terrain_hit = rifle_shield_ray(ray, target_distance, -1, 0, &hit);
    const Voxel *first = terrain_hit && hit.id >= 0 && hit.id < voxel_count
        ? &voxels[hit.id] : NULL;
    bool hit_secondary = first && hit.t < target_distance &&
        first->debugClusterTag == MATCH_SECONDARY_TAG;
    int body_id = -1;
#ifdef AMR_MAX_BODY_LEAVES
    body_id = first ? first->amr_body_id : -1;
    hit_secondary = hit_secondary && body_id >= 0 && body_id < amrBodyCount &&
        amrBodies[body_id].valid && amrBodies[body_id].lifecycle == AMR_BODY_ACTIVE &&
        !first->simulate_dofs;
#endif
    const int first_tag = first ? first->debugClusterTag : -1;
    const float intact_matter = players[1].matter;
    assert(eq_fire(0));
    match.secondary_cover_blocked = hit_secondary && players[1].matter == intact_matter;
    fprintf(stderr,
            "VERSUS_SHOT secondary-cover=%s firstTag=%d body=%d targetMatter=%.1f->%.1f\n",
            match.secondary_cover_blocked ? "blocked" : "FAIL",
            first_tag, body_id, intact_matter, players[1].matter);
}

static void setup_match(void)
{
    SetRandomSeed(193);
    foundry_selection_seed(193);
    gameMode = GAME_MODE_DEATHMATCH;
    currentWorldType = WORLD_TYPE_CROSSCUT;
    useCustomMap = false;
    firefightPractice = false;
    multiplayerActivePlayers = 2;
    multiplayerPlayerInput[0] = INPUT_TYPE_KEYBOARD;
    multiplayerPlayerInput[1] = INPUT_TYPE_KEYBOARD;
    winningScore = 2;
    couchSelection = 0;
    couch_launch();
    assert(activePlayers == 2 && worldPeriodic && weaponRenderingReady);
    assert(gameState == GAME_STATE_PLAYING && netTransport.role == NET_ROLE_OFFLINE);
    equipment[0].gun[0] = EQ_GLOCK;
    equipment[1].gun[0] = EQ_DMR;
    players[0].matter = 51.0f;
    match_cover_create(COVER_X, COVER_Y, COVER_Z);
    match_cover_wake(0);
    const float y = (COVER_Y + 8) * VOXEL_SIZE;
    place_players((COVER_X + 8) * VOXEL_SIZE, y);
    fprintf(stderr,
            "VERSUS_TIMING frames=%d fixedDt=1/60 window=%dx%d phase=active-match "
            "includes=combat,player-update,auto-physics,two-views,GL-completion "
            "excludes=initial-map-fixture-and-pixel-checks\n",
            TIMED_FRAMES, MATCH_WIDTH, MATCH_HEIGHT);
}

static void script_gameplay_frame(void)
{
    float cover_y = (COVER_Y + 8) * VOXEL_SIZE;
    if (match.frame == 1) {
        place_players((COVER_X + 3.5f) * VOXEL_SIZE, cover_y);
        verify_shot_path(0, MATCH_COVER_TAG);
        float intact_matter = players[1].matter;
        assert(eq_fire(0) && players[1].matter == intact_matter);
        fprintf(stderr, "VERSUS_SHOT solid-cover=blocked targetMatter=%.1f\n", intact_matter);
    } else if (match.frame == 2) {
        place_players((COVER_X + 8) * VOXEL_SIZE, cover_y);
        verify_shot_path(1, -1);
        float prior = players[0].matter;
        assert(eq_fire(1));
        assert(players[0].matter == prior - eqGuns[EQ_DMR].damage);
        assert(players[0].respawn_timer == 0 && player_points(&players[1]) == 0);
        fprintf(stderr, "VERSUS_SHOT aperture=damage prior=%.1f current=%.1f\n",
                prior, players[0].matter);
    } else if (match.frame == 18) {
        shoot_secondary_cover();
    } else if (match.frame == 28) {
        place_players((COVER_X - 4) * VOXEL_SIZE, cover_y);
        verify_shot_path(1, -1);
        assert(eq_fire(1));
        assert(players[0].deaths == 1 && players[0].respawn_timer > 0 &&
               players[1].kills == 1 && player_points(&players[1]) == 1);
        match.first_death_frame = match.frame;
    } else if (match.first_death_frame && !match.saw_respawn && players[0].respawn_timer == 0) {
        assert(match.frame > match.first_death_frame + 285);
        assert(players[0].deaths == 1 && players[0].matter == players[0].matterMax);
        assert(player_points(&players[1]) == 1);
        assert(!player_aabb_hits_world(players[0].pos, player_collision_half(&players[0])));
        fprintf(stderr, "VERSUS_RESPAWN frame=%d matter=%.1f score=%d\n",
                match.frame, players[0].matter, player_points(&players[1]));
        match.saw_respawn = true;
        match.next_shot_frame = match.frame + 1;
    } else if (match.saw_respawn && match.frame == match.next_shot_frame) {
        place_players((COVER_X - 4) * VOXEL_SIZE, cover_y);
        verify_shot_path(1, -1);
        assert(eq_fire(1));
        ++match.rematch_shots;
        match.next_shot_frame = match.frame + 26;
    }
}

static bool match_window_should_close(void)
{
    if (!match.started) {
        setup_match();
        match.started = true;
    } else {
        // Include completion of both rendered views before reading wall time.
        glFinish();
        double elapsed_ms = (GetTime() - match.frame_start) * 1000.0;
        if (match.frame > 0 && match.timed_frames < TIMED_FRAMES) {
            if (gpuPhysics.sync_count == match.syncs_before_frame)
                fprintf(stderr, "Versus frame %d missed its Metal step: %s\n",
                        match.frame, physicsBackend.fallback_reason);
            assert(physicsBackend.active == PHYSICS_BACKEND_GPU_METAL &&
                   gpuPhysics.sync_count > match.syncs_before_frame);
            assert(isfinite(elapsed_ms) && elapsed_ms > 0);
            printf("FRAME_MS %.6f\n", elapsed_ms);
            ++match.timed_frames;
        }
        if (match.frame == 0) {
            match_cover_verify();
            verify_views("alive");
        }
        if (match.frame == match.first_death_frame && match.frame > 0)
            verify_views("death");
        if (match.saw_rematch) {
            verify_views("rematch");
            assert(match.timed_frames == TIMED_FRAMES && match.saw_respawn);
            fprintf(stderr, "VERSUS_PASS frames=%d twoHumanViews=1 cover=1 "
                    "aperture=1 secondaryCover=%d respawn=1 winner=2 rematch=1\n",
                    match.frame + 1, match.secondary_cover_blocked);
            return true;
        }
        ++match.frame;
    }

    assert(match.frame < MATCH_FRAME_LIMIT);
    if (gameState == GAME_STATE_GAMEOVER) {
        assert(!match.saw_winner && match.saw_respawn && winnerId == 2);
        assert(players[0].deaths == 2 && player_points(&players[1]) == winningScore);
        assert(match.rematch_shots >= 1);
        match.saw_winner = true;
        fprintf(stderr, "VERSUS_WINNER player=%d kills=%d deaths=%d\n",
                winnerId, players[1].kills, players[0].deaths);
    } else if (match.rematch_pressed) {
        assert(gameState == GAME_STATE_PLAYING && activePlayers == 2);
        assert(currentWorldType == WORLD_TYPE_CROSSCUT && worldPeriodic);
        for (int p = 0; p < 2; ++p)
            assert(player_points(&players[p]) == 0 && players[p].deaths == 0 &&
                   players[p].respawn_timer == 0 && players[p].matter == players[p].matterMax);
        match_cover_verify_reset();
        match.saw_rematch = true;
    } else {
        assert(gameState == GAME_STATE_PLAYING);
    }

    memset(match.views, 0, sizeof(match.views));
    match.syncs_before_frame = gpuPhysics.sync_count;
    match.frame_start = GetTime();
    if (gameState == GAME_STATE_PLAYING && !match.saw_rematch)
        script_gameplay_frame();
    return false;
}

int main(void)
{
    char *argv[] = {"match-versus-amr", "--physics=auto", NULL};
    int status = fps_application_main(2, argv);
    assert(status != 0 || match.saw_rematch);
    if (status != 0) return status;
    return match.secondary_cover_blocked ? match_cover_result() : 1;
}
