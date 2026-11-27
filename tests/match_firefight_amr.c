#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include "match_amr_fixture.h"
#if defined(__APPLE__)
#include <OpenGL/gl3.h>
#else
#include <GL/gl.h>
#endif

bool ffTestReviveHeld[4];

enum { MATCH_WAVE = 12, MATCH_WARMUP_FRAMES = 8, MATCH_TIMED_FRAMES = 180 };

static void match_frame(RenderTexture2D *screens, int *views, int *width, int *height)
{
    const float dt = 1.0f / 60.0f;
    clarity_tick(dt);
    eq_tick(dt);
    update_firefight_logic(dt);
    update_melee_swings();
    for (int i = MAX_PLAYERS; i < activePlayers; ++i) {
        if (go_combat_actor(i) || players[i].respawn_timer > 0.0f) continue;
        UpdateBot(i, dt);
        net_integrate_player(&players[i], dt, true);
        if (players[i].enemyType == ENEMY_TYPE_GOLIATH) update_goliath_armor_positions(i);
        if (enemy_is_special(i)) enemy_update_equipment(i);
    }
    update_enemy_contact_damage(dt);
    activate_static_voxels_near_dynamic();
    update_projectiles(dt);
    update_pickups(dt);
    update_tether_drains(dt);
    prepare_tether_forces();
    wake_sleeping_voxels_near_awake();
    rebuild_static_hash_if_dirty();

    pbdTimeAccumulator = fminf(pbdTimeAccumulator + dt,
                              PBD_MAX_STEP_DT * PBD_MAX_ACCUM_STEPS);
    int steps_due = (int)(pbdTimeAccumulator / PBD_MAX_STEP_DT);
    if (steps_due > 0) {
        simulate_voxel_pbd_steps(PBD_MAX_STEP_DT, steps_due);
        pbdTimeAccumulator -= PBD_MAX_STEP_DT * steps_due;
    }
    recycle_dead_voxels(dt);
    handle_pbd_projectile_hits();
    if (++voxelHashFramesSinceRebuild >= VOXEL_HASH_REBUILD_INTERVAL) rebuild_voxel_hash();
    deactivate_sleeping_voxels();
    rebuild_static_hash_if_dirty();
    render_gameplay_view(screens, views, width, height, false);
    glFinish();
}

static bool match_space_clear(int gx, int gy, int gz)
{
    for (int y = gy - 1; y <= gy + 16; ++y)
        for (int z = gz - 1; z <= gz + 16; ++z)
            for (int x = gx - 1; x <= gx + 34; ++x)
                if (table_get_static_only(x, y, z) >= 0) return false;
    return true;
}

static void match_start_wave(RenderTexture2D *screens, int *views, int *width, int *height)
{
    gameMode = GAME_MODE_FIREFIGHT;
    gameState = GAME_STATE_PLAYING;
    firefightFoundry = true;
    firefightPractice = false;
    firefightEndless = false;
    firefightCheckpoints = true;
    firefightHumans = 1;
    activePlayers = MAX_COMBATANTS;
    multiplayerActivePlayers = 1;
    multiplayerPlayerInput[0] = INPUT_TYPE_KEYBOARD;
    ResetGame();
    start_firefight_wave(MATCH_WAVE);
    assert(fpCheckpoint.valid && fpCheckpoint.wave == MATCH_WAVE);

    // Advance the ordinary spawn timer to start the measured encounter.
    update_firefight_logic(3.0f);
    assert(goActive && goCombatEnabled && !goCombatDead);
    assert(go_combat_actor(MAX_PLAYERS) && goCount > 0);
    assert(firefightEnemiesSpawned == 1 && ffRemaining[ENEMY_TYPE_FOUNDRY] == 0);

    // A stationary, protected player keeps the input and view identical across builds.
    const int gx = goFight.position.x < 0.0f ? -72 : 38;
    const int gz = (int)floorf(goFight.position.z / VOXEL_SIZE) - 7;
    int gy = 6;
    while (gy < 40 && !match_space_clear(gx, gy, gz)) ++gy;
    assert(gy < 40);
    const Vector3 boss_start = goFight.position;
    players[0].pos = v_add(boss_start, (Vector3){boss_start.x > 0 ? -9 : 9, 1, 3});
    const float view_x = (gx + 14) * VOXEL_SIZE - players[0].pos.x;
    const float view_z = (gz + 7) * VOXEL_SIZE - players[0].pos.z;
    goArsenal.rocketTimer = 0.0f;
    players[0].vel = (Vector3){0};
    players[0].yaw = atan2f(-view_x, -view_z) * RAD2DEG;
    players[0].pitch = 15.0f;
    players[0].invuln_timer = 1000.0f;
    for (int frame = 0; frame < MATCH_WARMUP_FRAMES; ++frame)
        match_frame(screens, views, width, height);
    assert(match_space_clear(gx, gy, gz));
    match_solid_cover_create(gx, gy, gz);
    fprintf(stderr, "FIREFIGHT worldVoxels=%d coverOrigin=%d,%d,%d bossCells=%d roster=%d\n",
            voxel_count, gx, gy, gz, goCount, firefightWaveEnemiesTotal);
}

static void match_verify_golem_cells(const char *phase)
{
    int cells = 0;
    for (int i = 0; i < voxel_count; ++i) {
        if (!voxels[i].golemOwned) continue;
        ++cells;
#ifdef AMR_MAX_BODY_LEAVES
        assert(voxels[i].amr_body_id < 0);
#endif
    }
    assert(cells > 0);
    fprintf(stderr, "GOLEM_CELLS phase=%s regular=%d\n", phase, cells);
}

static void match_finish_wave(void)
{
    assert(goActive && !goCombatDead);
    const int kills = players[0].kills;
    const int remaining = firefightWaveEnemiesRemaining;
    eq_damage(0, MAX_PLAYERS, 1000.0f, true, DEATH_RAIL, players[0].pos);
    assert(goCombatDead && players[0].kills == kills + 1);
    assert(firefightWaveEnemiesRemaining == remaining - 1);
    go_combat_damage_from(1000.0f, false, 0);
    assert(players[0].kills == kills + 1);

    for (int tick = 0; tick < 100 && firefightWaveState == FIREFIGHT_STATE_ACTIVE; ++tick) {
        update_firefight_logic(1.0f);
        for (int i = MAX_PLAYERS + 1; i < activePlayers; ++i) {
            if (players[i].respawn_timer > 0.0f) continue;
            players[i].invuln_timer = 0.0f;
            players[i].isExposed = true;
            eq_damage(0, i, 1000.0f, true, DEATH_RAIL, players[0].pos);
        }
    }
    assert(firefightWaveState == FIREFIGHT_STATE_VICTORY);
    assert(firefightWaveEnemiesRemaining == 0);

    assert(fp_retry() && firefightWaveState == FIREFIGHT_STATE_RESTART);
    fp_tick(3.1f);
    assert(firefightWave == MATCH_WAVE && gameState == GAME_STATE_PLAYING);
    assert(firefightWaveState == FIREFIGHT_STATE_ACTIVE && firefightEnemiesSpawned == 0);
    assert(!goActive && !goCombatEnabled && players[0].kills == kills);
    match_cover_verify_reset();
    update_firefight_logic(3.0f);
    assert(goActive && goCombatEnabled && !goCombatDead && firefightEnemiesSpawned == 1);
    fprintf(stderr, "FIREFIGHT wave=%d killCredit=1 victory=1 checkpointRestart=1 respawn=1\n",
            MATCH_WAVE);
}

#ifdef WORLD_METRES_PER_UNIT
static void match_aim_at_slab(Voxel *voxel)
{
    Player *player = &players[0];
    player->pos = v_add(voxel->pos, (Vector3){0, 0.45f, 0});
    player->pitch = -90.0f;
    player->yaw = 0.0f;
    VoxelHit hit;
    Ray ray = {player->pos, player_forward(player)};
    assert(first_voxel_hit_detailed(ray, 1.0f, -1, false, &hit));
    assert(voxels[hit.id].identity == voxel->identity);
}

static void match_refine_foundry_slab(void)
{
    FoundryTrap *slab = &foundryTraps[0];
    assert(slab->kind == FOUNDRY_DROP);
    int center_x = (slab->x0 + slab->x1) / 2;
    int center_z = (slab->z0 + slab->z1) / 2;
    int left = table_get_static_only(center_x, slab->y0, center_z);
    int right = table_get_static_only(center_x + 1, slab->y0, center_z);
    assert(left >= 0 && right >= 0);
    assert(world_metres(voxels[right].pos.x - voxels[left].pos.x) == 2.0);
    assert(world_metres(FLOOR_SIZE * 2) == 320.0);

    int trigger = table_get_static_only(slab->rx, slab->ry, slab->rz);
    assert(foundry_trap_hit(trigger, 0, false));
    foundry_traps_prepare();
    assert(slab->active);
    simulate_voxel_pbd_steps(PBD_MAX_STEP_DT, 1);
    rebuild_voxel_hash();

    uint64_t identity = 0, neighbor_identity = 0;
    for (int id = 0; id < voxel_count; ++id) {
        Voxel *v = &voxels[id];
        if (v->foundryTrapId != 1 || v->orig_min_gz != center_z) continue;
        if (v->orig_min_gx == center_x) identity = v->identity;
        if (v->orig_min_gx == center_x + 2) neighbor_identity = v->identity;
    }
    assert(identity && neighbor_identity);
    Voxel *target = &voxels[enemy_voxel(identity)];
    assert(target->amr_body_id >= 0 && world_metres(target->rest_edge) == 2.0);
    assert(amrBodies[target->amr_body_id].leaf_count == (slab->x1 - slab->x0 + 1) * (slab->z1 - slab->z0 + 1));
    assert(!amr_subcell_patch_for(target));

    match_aim_at_slab(target);
    start_tether(0);
    assert(players[0].tetherHolding && players[0].tetherVoxelIdentity == identity);
    simulate_voxel_pbd_steps(PBD_MAX_STEP_DT, 1);
    const AmrSubcellPatch *coarse = amr_subcell_patch_for(target);
    assert(coarse && coarse->side == 2 && coarse->cell_count == 8 && world_metres(coarse->rest_edge) == 1.0);
    assert(coarse->solved_on_gpu);
    float total_mass = coarse->cell_count * coarse->cell_mass;
    assert(total_mass > 0.0f);
    release_tether(0);

    rebuild_voxel_hash();
    match_aim_at_slab(target);
    eq_reset(0);
    equipment[0].gun[equipment[0].selected] = EQ_SHOTGUN;
    players[0].matter = 100;
    assert(eq_fire(0));
    simulate_voxel_pbd_steps(PBD_MAX_STEP_DT, 1);

    assert(enemy_voxel(identity) >= 0 && enemy_voxel(neighbor_identity) >= 0);
    target = &voxels[enemy_voxel(identity)];
    const AmrSubcellPatch *fine = amr_subcell_patch_for(target);
    assert(fine && fine->side == 4 && fine->cell_count == 64 && world_metres(fine->rest_edge) == 0.5);
    assert(fine->solved_on_gpu);
    assert(fabsf(total_mass - fine->cell_count * fine->cell_mass) < total_mass * 1e-5f);
    assert(!amr_subcell_patch_for(&voxels[enemy_voxel(neighbor_identity)]));
    const AmrFineSolve *solve = amr_subcell_solve_for(target);
    assert(solve && solve->dt > 0.0f);
    float max_offset = 0.0f;
    for (int n = 0; n < 125; ++n) {
        for (int axis = 0; axis < 3; ++axis) {
            float offset = solve->nodes[n].pos[axis];
            assert(isfinite(offset));
            max_offset = fmaxf(max_offset, fabsf(offset));
        }
    }
    assert(max_offset > 1e-7f);
    fprintf(stderr, "FOUNDRY authored=2m tether=8x1m shotgun=64x0.5m maxChildOffset=%.6gm\n",
            world_metres(max_offset));
}
#endif

int main(int argc, char **argv)
{
    assert(parse_physics_arguments(argc, argv));
    assert(physicsBackend.requested == PHYSICS_BACKEND_AUTO);
    SetLoggingEnabled(false);
    SetTraceLogLevel(LOG_WARNING);
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(960, 540, "Wave 12 Firefight AMR match");
    SetTargetFPS(0);
    SetRandomSeed(4242);
    srand(4242);
    init_pbd_thread_pool();
    assert(initialize_physics_backend());
    weaponRenderingReady = weapon_renderer_init();
    assert(weaponRenderingReady);
    character_renderer_init();

    RenderTexture2D screens[MAX_PLAYERS] = {0};
    int views = 0, width = 0, height = 0;
    match_start_wave(screens, &views, &width, &height);
    match_cover_wake(0);
    const uint64_t initial_syncs = gpuPhysics.sync_count;
    double samples[MATCH_TIMED_FRAMES];
    int metal_frames = 0;
    bool was_metal = false;
    printf("TIMING fixed_dt=1/60 resolution=960x540 frames=%d combat+physics+render+glFinish; setup/wake/restart excluded\n",
           MATCH_TIMED_FRAMES);
    for (int frame = 0; frame < MATCH_TIMED_FRAMES; ++frame) {
        const uint64_t syncs_before = gpuPhysics.sync_count;
        const double start = GetTime();
        match_frame(screens, &views, &width, &height);
        samples[frame] = (GetTime() - start) * 1000.0;
        assert(isfinite(samples[frame]) && samples[frame] > 0.0);
        bool stepped_metal = physicsBackend.active == PHYSICS_BACKEND_GPU_METAL &&
                             gpuPhysics.sync_count > syncs_before;
        metal_frames += stepped_metal;
        if (frame == 0 || stepped_metal != was_metal) {
            fprintf(stderr, "BACKEND frame=%d configured=%s metalStep=%d simParticles=%d\n",
                    frame, physics_backend_name(physicsBackend.active), stepped_metal,
                    sim_particle_count);
        }
        was_metal = stepped_metal;
        if (frame == 0) {
            match_cover_verify();
            match_verify_golem_cells("first");
        }
    }
    match_verify_golem_cells("last");
    assert(metal_frames == MATCH_TIMED_FRAMES && gpuPhysics.sync_count > initial_syncs);
    fprintf(stderr, "FIREFIGHT bullets=%d rockets=%d spawned=%d metalFrames=%d metalSyncs=%llu\n",
            goArsenal.bullets, goArsenal.rockets, firefightEnemiesSpawned, metal_frames,
            (unsigned long long)(gpuPhysics.sync_count - initial_syncs));
    assert(goArsenal.bullets + goArsenal.rockets > 0 && firefightEnemiesSpawned > 1);
    for (int frame = 0; frame < MATCH_TIMED_FRAMES; ++frame)
        printf("FRAME_MS %.6f\n", samples[frame]);
    match_finish_wave();
#ifdef WORLD_METRES_PER_UNIT
    match_refine_foundry_slab();
#endif

    for (int view = 0; view < views; ++view) UnloadRenderTexture(screens[view]);
    enemy_cleanup(true);
    clear_world_voxels();
    shutdown_pbd_thread_pool();
    gpu_physics_shutdown();
    shutdown_world_visuals();
    character_renderer_shutdown();
    weapon_renderer_shutdown();
    CloseWindow();
    const int cover_result = match_cover_result();
    puts(cover_result == 0 ? "FIREFIGHT MATCH PASS" : "FIREFIGHT GAMEPLAY PASS; COVER GUARD FAIL");
    return cover_result;
}
