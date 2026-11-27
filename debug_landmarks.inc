static const char *const debugLandmarkNames[] = {
    "castle", "bridge", "skyscraper", "house", "dome",
    "pantheon", "aqueduct", "spire", "colossus", "pyramid"
};
enum { LANDMARK_CELL_TAG = 1000 };
typedef struct {
    Vector3 rest, settling_start;
    int seen;
} DebugLandmarkCell;
static DebugLandmarkCell *debugLandmarkRest;
static bool debug_traverse_landmark(int kind, float *distance)
{
    float extent = landmark_route_extent(kind) * VOXEL_SIZE;
    Player *p = &players[0];
    Player saved = *p;
    p->pos = (Vector3){0.5f * VOXEL_SIZE, BASE_EYE_HEIGHT, 0.5f * VOXEL_SIZE - extent};
    p->vel = (Vector3){0};
    float start = p->pos.z;
    bool clear = !player_aabb_hits_world_ex(p->pos, player_collision_half(p), 0);
    for (int i = 0; clear && i < 4 * landmark_route_extent(kind); ++i)
        clear = !human_body_sweep(p, 0, 2, 0.5f * VOXEL_SIZE);
    *distance = p->pos.z - start;
    *p = saved;
    return clear && fabsf(*distance - 2 * extent) < 0.001f;
}

// Walk and jump the bridge ramps with the game's grounded player integrator.
static bool debug_cross_landmark_deck(float *distance)
{
    Player *p = &players[0];
    Player saved = *p;
    float start = (-46.0f + 0.5f) * VOXEL_SIZE;
    p->pos = (Vector3){start, BASE_EYE_HEIGHT, 0.5f * VOXEL_SIZE};
    p->vel = (Vector3){0};
    p->onGround = true;
    bool touched_deck = false;
    for (int frame = 0; frame < 2400 && p->pos.x - start < 92 * VOXEL_SIZE; ++frame) {
        float last_x = p->pos.x;
        p->vel.x = 2.5f;
        integrate_human_body(0, PBD_MAX_STEP_DT, true);
        if (p->onGround && p->pos.x == last_x) {
            p->vel.y = JUMP_SPEED;
            p->onGround = false;
        }
        if (fabsf(p->pos.x) < 3 && p->onGround &&
            fabsf(p->pos.y - BASE_EYE_HEIGHT - landmark_bridge_floor_cells(0)*VOXEL_SIZE) <= VOXEL_SIZE + 0.001f)
            touched_deck = true;
    }
    *distance = p->pos.x - start;
    *p = saved;
    return touched_deck && *distance >= 92 * VOXEL_SIZE;
}

static bool debug_setup_landmark(DebugRunState *state)
{
    debug_reset_world();
    state->landmark = true;
    debugTrackFractures = true;
    debugLeafBreaks = debugParentBreaks = debugFaceBreaks = 0;
    int kind = 0;
    while (kind < 10 && strcmp(debugRunConfig.scenario + strlen("landmark-"),
                               debugLandmarkNames[kind]) != 0) ++kind;
    if (kind == 10 || PBD_DISABLE_VGS_DEACTIVATION) return false;
    state->landmark_kind = kind;
    CmMap *map = landmark_map(kind);
    if (!map) return false;
    state->expected_voxels = map->count;
    bool loaded = cm_apply(map, false);
    cm_free(map);
    if (!loaded || voxel_count != state->expected_voxels || voxel_count == 0) return false;
    debugLandmarkRest = calloc((size_t)voxel_count, sizeof(*debugLandmarkRest));
    if (!debugLandmarkRest) return false;
    float height = 0;
    for (int i = 0; i < voxel_count; ++i) {
        voxels[i].debugClusterTag = LANDMARK_CELL_TAG + i;
        debugLandmarkRest[i].rest = voxels[i].pos;
        height = fmaxf(height, voxels[i].pos.y);
    }
    state->landmark_original_top = height + VOXEL_SIZE * 0.5f;
    debug_rebuild_world_state();
    if (!debug_traverse_landmark(kind, &state->landmark_route_m)) {
        debug_add_failure(state, "Authored route blocked after %.2f m", state->landmark_route_m);
        return false;
    }
    if (kind == 1 && !debug_cross_landmark_deck(&state->landmark_deck_m)) {
        debug_add_failure(state, "Authored bridge deck crossing failed at %.2f m", state->landmark_deck_m);
        return false;
    }
    state->camera.target = (Vector3){0.25f, 0.5f * height, 0.25f};
    Vector3 direction = v_norm((Vector3){0.55f, 0.48f, -1});
    Vector3 right = v_norm(v_cross((Vector3){0,1,0}, direction));
    Vector3 up = v_cross(direction, right);
    float range = 0;
    for (int i = 0; i < voxel_count; ++i) {
        Vector3 v = v_sub(voxels[i].pos, state->camera.target);
        float fit = fmaxf((fabsf(v_dot(v, right))+.5f)*DEBUG_RENDER_HEIGHT/DEBUG_RENDER_WIDTH,
                          fabsf(v_dot(v, up))+.5f);
        range = fmaxf(range, v_dot(v, direction) + 1.15f * fit/tanf(state->camera.fovy*DEG2RAD*.5f));
    }
    state->camera.position = v_add(state->camera.target, v_mul(direction, range));
    for (int attempts = 0; attempts < state->expected_voxels; ++attempts) {
        int seed = -1;
        for (int i = 0; i < voxel_count; ++i) {
            Voxel *v = &voxels[i];
            if (v->simulate) continue;
            if (seed < 0 || v->gy < voxels[seed].gy ||
                (v->gy == voxels[seed].gy && (v->gz < voxels[seed].gz ||
                 (v->gz == voxels[seed].gz && v->gx < voxels[seed].gx)))) seed = i;
        }
        if (seed < 0) break;
        if (!activate_static_voxel_for_tether(seed, 0, ACTIVATION_TETHER_BELIEF)) {
            debug_add_failure(state, "Gameplay release rejected static cell %d", seed);
            return false;
        }
    }
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (v->simulate && !v->sleeping && v->vgs_active) ++state->landmark_activated;
        for (int c = 0; c < 8; ++c) {
            if (!v->particles[c] || !(v->particles[c]->inv_mass > 0)) {
                debug_add_failure(state, "Cell %d corner %d did not activate", i, c);
                return false;
            }
        }
        for (int f = 0; f < 6; ++f) state->landmark_faces += v->glued_faces[f];
    }
    state->landmark_faces /= 2;
    state->activation_succeeded = state->landmark_activated == state->expected_voxels &&
                                  state->landmark_faces > 0;
    return state->activation_succeeded;
}

static void debug_check_landmark(DebugRunState *state, int step, bool before_sleep)
{
    int bodies = 0;
    for (int i = 0; i < amrBodyCount; ++i)
        bodies += amrBodies[i].valid && amrBodies[i].lifecycle == AMR_BODY_ACTIVE;
    if (bodies > state->landmark_peak_bodies) state->landmark_peak_bodies = bodies;
    int settling_start_step = debugRunConfig.steps - 60;
    int sample = 2 * step + (before_sleep ? 0 : 1);
    int dynamic = 0, sleeping = 0;
    float top = 0;
    bool finite = true;
    if (voxel_count != state->expected_voxels) finite = false;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        int id = v->debugClusterTag - LANDMARK_CELL_TAG;
        if (id < 0 || id >= state->expected_voxels) { finite = false; continue; }
        finite &= debugLandmarkRest[id].seen != sample;
        debugLandmarkRest[id].seen = sample;
        finite &= v_isfinite(v->pos) && v_isfinite(v->vel);
        float drift = v_length(v_sub(v->pos, debugLandmarkRest[id].rest));
        state->landmark_peak_drift = fmaxf(state->landmark_peak_drift, drift);
        top = fmaxf(top, v->pos.y + 0.5f * VOXEL_SIZE);
        if (step == settling_start_step && !before_sleep) debugLandmarkRest[id].settling_start = v->pos;
        if (step > settling_start_step) {
            float motion = v_length(v_sub(v->pos, debugLandmarkRest[id].settling_start));
            state->landmark_settling_motion = fmaxf(state->landmark_settling_motion, motion);
        }
        if (!v->simulate) continue;
        ++dynamic;
        sleeping += v->sleeping;
        for (int c = 0; c < 8; ++c)
            finite &= v->particles[c] && v_isfinite(v->particles[c]->pos);
    }
    state->landmark_final_top = top;
    state->landmark_dynamic = dynamic;
    state->landmark_sleeping = sleeping;
    state->landmark_static = voxel_count - dynamic;
    if (before_sleep && dynamic > sleeping) ++state->landmark_awake_frames;
    if (!finite && state->failure_count == 0)
        debug_add_failure(state, "Frame %d lost cells or finite particle state", step);
    if (!state->failure_count && (debugLeafBreaks || debugParentBreaks || debugFaceBreaks))
        debug_add_failure(state, "Frame %d recorded fracture (leaf %u, parent %u, glue %u)",
                          step, debugLeafBreaks, debugParentBreaks, debugFaceBreaks);

}

static void debug_finish_landmark(DebugRunState *state)
{
    if (state->landmark_settling_motion > VOXEL_SIZE * 0.25f)
        debug_add_failure(state, "Cell still moving in final second (%.3f m)", state->landmark_settling_motion);
    if (state->landmark_final_top < 0.85f * state->landmark_original_top)
        debug_add_failure(state, "Top settled from %.2f m to %.2f m", state->landmark_original_top, state->landmark_final_top);
    if (!state->landmark_awake_frames) debug_add_failure(state, "No awake simulation frame");
    if (!debug_traverse_landmark(state->landmark_kind, &state->landmark_route_m))
        debug_add_failure(state, "Final player route blocked after %.2f m", state->landmark_route_m);
    if (state->landmark_kind == 1 && !debug_cross_landmark_deck(&state->landmark_deck_m))
        debug_add_failure(state, "Final bridge deck crossing failed at %.2f m", state->landmark_deck_m);
    free(debugLandmarkRest);
    debugLandmarkRest = NULL;
    debugTrackFractures = false;
}

static void debug_report_landmark(DebugRunState *s, FILE *file)
{
    fprintf(file, "  \"landmark\": {\"authoredCells\":%d,\"activatedCells\":%d,\"initialGlueFaces\":%d,"
            "\"leafBreaks\":%u,\"parentBreaks\":%u,\"glueBreaks\":%u,\"maxDisplacementM\":%.6g,"
            "\"authoredHeightM\":%.6g,\"finalHeightM\":%.6g,\"lastSecondMotionM\":%.6g,"
            "\"routeM\":%.6g,\"deckCrossingM\":%.6g,\"awakeFrames\":%d,\"peakActiveAmrBodies\":%d,\"finalDynamic\":%d,\"finalSleeping\":%d,\"finalStatic\":%d},\n",
            s->expected_voxels, s->landmark_activated, s->landmark_faces, debugLeafBreaks, debugParentBreaks,
            debugFaceBreaks, s->landmark_peak_drift, s->landmark_original_top, s->landmark_final_top, s->landmark_settling_motion,
            s->landmark_route_m, s->landmark_deck_m, s->landmark_awake_frames, s->landmark_peak_bodies,
            s->landmark_dynamic, s->landmark_sleeping, s->landmark_static);
}
