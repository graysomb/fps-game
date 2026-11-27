// Include after fps_ray.c in a match test. The baseline uses the same geometry and actions.
#include <assert.h>
#ifdef NDEBUG
#error Match verification requires assertions
#endif
enum { MATCH_COVER_TAG = 8310, MATCH_SECONDARY_TAG, MATCH_SMALL_TAG };
static const int match_sides[] = {16, 8, 2};
static const int match_offsets[] = {0, 20, 32};
static int match_counts[] = {3840, 512, 8};
static uint64_t match_initial_syncs;
static bool match_cover_failed;
static int match_cover_result(void) { return match_cover_failed ? 3 : 0; }

static void match_place_cover(int gx, int gy, int gz, bool aperture)
{
    match_counts[0] = aperture ? 3840 : 4096;
    for (int group = 0; group < 3; ++group) {
        int side = match_sides[group];
        for (int y = 0; y < side; ++y)
            for (int z = 0; z < side; ++z)
                for (int x = 0; x < side; ++x) {
                    if (aperture && group == 0 && x >= 6 && x <= 9 && y >= 6 && y <= 9) continue;
                    int world_x = gx + match_offsets[group] + x;
                    assert(table_get_static_only(world_x, gy + y, gz + z) < 0);
                    int id = debug_add_cell(world_x, gy + y, gz + z, true, false,
                                            ORANGE, MATCH_COVER_TAG + group);
                    assert(id >= 0);
                }
    }
    debug_rebuild_world_state();
    match_initial_syncs = gpuPhysics.sync_count;
}

static void match_cover_create(int gx, int gy, int gz)
{
    match_place_cover(gx, gy, gz, true);
}

static void match_solid_cover_create(int gx, int gy, int gz)
{
    match_place_cover(gx, gy, gz, false);
}

static void match_cover_wake(int player)
{
    for (int group = 0; group < 3; ++group) {
        int tag = MATCH_COVER_TAG + group;
        int attempts = 0, seed;
        while ((seed = debug_find_tagged_voxel(tag, true)) >= 0) {
            assert(++attempts <= match_counts[group]);
            bool woke = activate_static_voxel_for_tether(seed, player, ACTIVATION_TETHER_BELIEF);
            assert(woke);
        }
        int actual = debug_count_tagged(tag, 1);
        if (actual != match_counts[group])
            fprintf(stderr, "WAKE count mismatch group=%d dynamic=%d static=%d expected=%d\n",
                    group, actual, debug_count_tagged(tag, 0), match_counts[group]);
        assert(actual == match_counts[group]);
        fprintf(stderr, "WAKE group=%d leaves=%d calls=%d\n", group, match_counts[group], attempts);
    }
}

static void match_cover_verify(void)
{
    assert(physicsBackend.requested == PHYSICS_BACKEND_AUTO);
    assert(physicsBackend.active == PHYSICS_BACKEND_GPU_METAL && gpuPhysics.sync_count > match_initial_syncs);
#ifdef AMR_MAX_BODY_LEAVES
    int owners[2] = {-1, -1};
    int counts[3] = {0}, fine[3] = {0}, terminals[2] = {0}, owned[3] = {0};
    bool ok = true;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        int g = v->debugClusterTag - MATCH_COVER_TAG;
        if (g < 0 || g >= 3) continue;
        ++counts[g];
        fine[g] += v->simulate && v->simulate_dofs;
        if (!v->simulate) ok = false;
        if (v->amr_body_id < 0) continue;
        ++owned[g];
        if (g == 2 || v->amr_body_id >= amrBodyCount) { ok = false; continue; }
        if (owners[g] < 0) owners[g] = v->amr_body_id;
        if (owners[g] != v->amr_body_id) ok = false;
    }
    for (int g = 0; g < 2; ++g) {
        terminals[g] = fine[g];
        if (owners[g] < 0) { ok = false; continue; }
        AmrBody *body = &amrBodies[owners[g]];
        if (!body->valid || body->lifecycle != AMR_BODY_ACTIVE ||
            body->leaf_count != counts[g] || owned[g] != counts[g]) ok = false;
        for (int i = body->node_start; i < body->node_start + body->node_count; ++i) {
            VgsHierarchyNode *n = &vgsHierarchy.nodes[i];
            terminals[g] += vgs_node_constraints_enabled(n) && !vgs_node_has_active_children(n);
        }
        if (terminals[g] <= 0 || terminals[g] >= counts[g]) ok = false;
    }
    if (match_counts[0] == 3840 && owners[0] >= 0) {
        AmrBody *wall = &amrBodies[owners[0]];
        ok &= wall->root_node >= 0 && wall->root_node < vgsHierarchy.node_count &&
              vgsHierarchy.nodes[wall->root_node].occupancy == VGS_OCCUPANCY_PARTIAL;
        if (wall->leaf_capacity == 4096 && wall->leaf_voxel_ids) {
            for (int y = 0; y < 16; ++y)
                for (int z = 0; z < 16; ++z)
                    for (int x = 0; x < 16; ++x) {
                        int id = wall->leaf_voxel_ids[(y * 16 + z) * 16 + x];
                        bool passage = x >= 6 && x <= 9 && y >= 6 && y <= 9;
                        ok &= passage ? id < 0 : id >= 0 && id < voxel_count &&
                                                 voxels[id].debugClusterTag == MATCH_COVER_TAG;
                    }
        } else ok = false;
    }
    ok &= owners[0] != owners[1] && !owned[2] && fine[2] == 8;
    for (int g = 0; g < 3; ++g) ok &= counts[g] == match_counts[g];
    fprintf(stderr, "AMR result=%s owners=%d,%d terminals=%d,%d leaves=%d,%d classic=%d metalSyncs=%llu\n",
            ok ? "PASS" : "FAIL", owners[0], owners[1], terminals[0], terminals[1],
            counts[0], counts[1], fine[2], (unsigned long long)(gpuPhysics.sync_count - match_initial_syncs));
    match_cover_failed |= !ok;
#else
    int regular[3] = {0};
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        int group = v->debugClusterTag - MATCH_COVER_TAG;
        if (group >= 0 && group < 3 && v->simulate && v->simulate_dofs) ++regular[group];
    }
    for (int group = 0; group < 3; ++group) assert(regular[group] == match_counts[group]);
    fprintf(stderr, "REFERENCE classic=%d metalSyncs=%llu\n", regular[0] + regular[1] + regular[2],
            (unsigned long long)(gpuPhysics.sync_count - match_initial_syncs));
#endif
}

static void match_cover_verify_reset(void)
{
    for (int group = 0; group < 3; ++group) assert(debug_count_tagged(MATCH_COVER_TAG + group, -1) == 0);
}
