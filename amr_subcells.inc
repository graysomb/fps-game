// A refined authored hexahedron keeps its welded corners and gameplay identity.
// Only its interior deformation modes are independent. Boundary nodes follow
// the shared face interpolation, including at a coarse/fine interface.
typedef struct {
    int world, side, cell_count;
    bool solved_on_gpu;
    float rest_edge, cell_mass, quiet_seconds;
    int requested_depth, pinned_body, pinned_leaf;
    uint64_t pinned_identity;
    Vector3 hit_point, hit_impulse;
} AmrSubcellPatch;

static AmrSubcellPatch *amrSubcellPatches;
static AmrFineSolve *amrSubcellSolves;
static int amrSubcellCount, amrSubcellCapacity;
static int amrSubcellSlots[MAX_VOXELS]; // Slot plus one. Zero is unrefined.

static const AmrSubcellPatch *amr_subcell_patch_for(const Voxel *voxel)
{
    int slot = amrSubcellSlots[voxel - voxels];
    return slot && amrSubcellPatches[slot - 1].side ? &amrSubcellPatches[slot - 1] : NULL;
}

static const AmrFineSolve *amr_subcell_solve_for(const Voxel *voxel)
{
    int slot = amrSubcellSlots[voxel - voxels];
    return slot && amrSubcellPatches[slot - 1].side ? &amrSubcellSolves[slot - 1] : NULL;
}

static bool amr_subcell_busy(const Voxel *v)
{
    int slot = amrSubcellSlots[v - voxels];
    return slot && amrSubcellPatches[slot - 1].quiet_seconds < 0.05f;
}

static void amr_subcell_reset(void)
{
    for (int i = 0; i < amrSubcellCount; ++i) amrSubcellSlots[amrSubcellPatches[i].world] = 0;
    amrSubcellCount = amrSubcellCapacity = 0;
    free(amrSubcellPatches); amrSubcellPatches = NULL;
    free(amrSubcellSolves); amrSubcellSolves = NULL;
}

// Cover just this leaf's ancestors. Other octants remain free to coarsen.
static bool amr_subcell_pin(const AmrBody *body, int leaf_slot, int delta)
{
    int side = 1 << body->levels;
    int x = leaf_slot % side, z = leaf_slot / side % side, y = leaf_slot / (side * side);
    bool changed = false;
    for (int level = 0; level < body->levels; ++level) {
        int span = side >> level, grid = 1 << level;
        int id = body->level_start[level] + (y / span * grid + z / span) * grid + x / span;
        VgsHierarchyNode *node = &vgsHierarchy.nodes[id];
        node->subcell_users += delta;
        if (delta > 0 && !vgs_node_has_active_children(node)) {
            vgs_hierarchy_transfer_refine(node, true);
            changed = true;
        }
    }
    ++vgsHierarchy.topology_generation; // Metal stores the refinement pins in its hierarchy.
    return changed;
}

static void amr_subcell_unpin(AmrSubcellPatch *patch)
{
    if (patch->pinned_body < 0) return;
    // Registry compaction can move a body before this patch is retired.
    int b = voxels[patch->world].amr_body_id;
    if (b >= 0 && b < amrBodyCount && amrBodies[b].valid &&
        amrBodies[b].identity == patch->pinned_identity)
        amr_subcell_pin(&amrBodies[b], patch->pinned_leaf, -1);
    patch->pinned_body = -1;
}

static void amr_subcell_drop(int i)
{
    AmrSubcellPatch *patch = &amrSubcellPatches[i];
    amr_subcell_unpin(patch);
    amrSubcellSlots[patch->world] = 0;
    --amrSubcellCount;
    if (i != amrSubcellCount) {
        *patch = amrSubcellPatches[amrSubcellCount];
        amrSubcellSolves[i] = amrSubcellSolves[amrSubcellCount];
        amrSubcellSlots[patch->world] = i + 1;
    }
}

static void amr_subcell_remove_world(int removed, int moved_from)
{
    if (amrSubcellSlots[removed]) amr_subcell_drop(amrSubcellSlots[removed] - 1);
    if (moved_from >= 0 && moved_from != removed && amrSubcellSlots[moved_from]) {
        int slot = amrSubcellSlots[moved_from];
        amrSubcellPatches[slot - 1].world = removed;
        amrSubcellSlots[removed] = slot;
        amrSubcellSlots[moved_from] = 0;
    }
}

static bool amr_subcell_request(Voxel *voxel, Vector3 point, int depth, Vector3 impulse)
{
    if (!voxel || !voxel->simulate || voxel->isBullet || voxel->golemOwned ||
        fabsf(voxel->rest_edge - VOXEL_SIZE) > 1e-5f) return false;
    if (depth > AMR_SUBCELL_LEVELS) depth = AMR_SUBCELL_LEVELS;
    while (depth > 0 && voxel->rest_edge / (1 << depth) < amrMinScale) --depth;
    if (!depth) return false;
    int world = (int)(voxel - voxels);
    int slot = amrSubcellSlots[world] - 1;
    if (slot < 0) {
        if (amrSubcellCount == amrSubcellCapacity) {
            int cap = amrSubcellCapacity ? 2 * amrSubcellCapacity : 8;
            AmrSubcellPatch *patches = realloc(amrSubcellPatches, cap * sizeof(*patches));
            if (!patches) return false;
            amrSubcellPatches = patches;
            AmrFineSolve *solves = realloc(amrSubcellSolves, cap * sizeof(*solves));
            if (!solves) return false;
            amrSubcellSolves = solves;
            amrSubcellCapacity = cap;
        }
        slot = amrSubcellCount++;
        amrSubcellSlots[world] = slot + 1;
        amrSubcellPatches[slot] = (AmrSubcellPatch){.world = world, .pinned_body = -1};
        amrSubcellSolves[slot] = (AmrFineSolve){0};
    }
    AmrSubcellPatch *patch = &amrSubcellPatches[slot];
    if (depth > patch->requested_depth) patch->requested_depth = depth;
    patch->quiet_seconds = 0;
    // A pellet group may submit several contacts on one voxel before the tick.
    float incoming = v_length(impulse), previous = v_length(patch->hit_impulse);
    if (incoming > 0 && previous > 0)
        patch->hit_point = v_add(patch->hit_point, v_mul(v_sub(point, patch->hit_point), incoming / (incoming + previous)));
    else if (incoming > 0 || previous == 0) patch->hit_point = point;
    patch->hit_impulse = v_add(patch->hit_impulse, impulse);
    return true;
}

static void amr_subcell_resize(AmrFineSolve *solve, int new_side)
{
    if (solve->side == new_side) return;
    if (solve->side == 2 && new_side == 4) {
        // A 2x2x2 patch has one interior node. Prolong its trilinear shape.
        AmrFineVec offset = solve->nodes[13], speed = solve->velocity[13];
        memset(solve->nodes, 0, sizeof(solve->nodes));
        memset(solve->velocity, 0, sizeof(solve->velocity));
        for (int z = 1; z < 4; ++z) for (int y = 1; y < 4; ++y) for (int x = 1; x < 4; ++x) {
            int index = x + 5 * (y + 5 * z);
            float w = (2 - abs(x - 2)) * (2 - abs(y - 2)) * (2 - abs(z - 2)) / 8.f;
            solve->nodes[index] = amr_fine_add(amr_fine_zero(), offset, w);
            solve->velocity[index] = amr_fine_add(amr_fine_zero(), speed, w);
        }
    }
    solve->side = new_side;
}

static AmrFineVec amr_subcell_vec(Vector3 v)
{
    return (AmrFineVec){{v.x, v.y, v.z}, 0};
}

static void amr_subcell_cage(AmrFineSolve *solve, const Voxel *voxel)
{
    for (int c = 0; c < 8; ++c) solve->cage[c] = amr_subcell_vec(voxel->particles[c]->pos);
}

static void amr_subcell_load(AmrFineSolve *s, const AmrSubcellPatch *patch)
{
    if (!v_length(patch->hit_impulse)) return;
    int side = s->side, pitch = side + 1, nearest = 0;
    float best = FLT_MAX;
    for (int z = 1; z < side; ++z) for (int y = 1; y < side; ++y) for (int x = 1; x < side; ++x) {
        int n = x + pitch * (y + pitch*z);
        AmrFineVec p = amr_fine_add(amr_fine_reference(s, n), s->cage[0], 1);
        Vector3 d = v_sub((Vector3){p.pos[0], p.pos[1], p.pos[2]}, patch->hit_point);
        float dist = v_dot(d, d);
        if (dist < best) { best = dist; nearest = n; }
    }
    // The existing gameplay impulse drives translation. Excite the interior
    // mode with a bounded velocity; reaction scatter below removes translation.
    float speed = v_length(patch->hit_impulse);
    float max_speed = 0.5f * s->edge / s->dt;
    s->velocity[nearest] = amr_fine_add(s->velocity[nearest], amr_subcell_vec(patch->hit_impulse),
                                       fminf(1, max_speed / speed));
}

static void amr_subcell_prepare(float dt)
{
    int forced_depth = 0;
    while (forced_depth < AMR_SUBCELL_LEVELS && VOXEL_SIZE / (1 << forced_depth) > amrMaxScale)
        ++forced_depth;
    if (forced_depth) {
        for (int b = 0; b < amrBodyCount; ++b) {
            const AmrBody *body = &amrBodies[b];
            if (!body->valid || body->lifecycle != AMR_BODY_ACTIVE) continue;
            for (int j = 0; j < body->leaf_capacity; ++j) {
                int w = body->leaf_voxel_ids[j];
                if (w < 0) continue;
                if (!amrSubcellSlots[w]) amr_subcell_request(&voxels[w], (Vector3){0}, forced_depth, (Vector3){0});
            }
        }
    }
    // Continue the coarse hierarchy's measured strain criterion below an exposed
    // authored cell. Reuse the history already produced by either backend.
    if (amrBodyCount && vgsHierarchy.leaf_history && amrMinScale <= VOXEL_SIZE * 0.5f) {
        for (int a = 0; a < active_voxel_count; ++a) {
            int w = active_voxels[a];
            Voxel *v = &voxels[w];
            if (!v->simulate_dofs || !v->vgs_active || v->amr_body_id < 0 ||
                w >= vgsHierarchy.leaf_history_capacity || v->rest_edge != VOXEL_SIZE) continue;
            const float *strain = vgsHierarchy.leaf_history[w].latest;
            float ratio = 0;
            for (int k = 0; k < 6; ++k)
                ratio = fmaxf(ratio, fabsf(strain[k]) / (k < 3 ? STRAIN_BREAK_THRESHOLD : SHEAR_BREAK_THRESHOLD));
            if (ratio > vgsAdaptiveDeformationFineFraction)
                amr_subcell_request(v, v->pos, ratio > 1 ? AMR_SUBCELL_LEVELS : 1, (Vector3){0});
        }
    }
    bool remass = false;
    for (int i = 0; i < amrSubcellCount;) {
        AmrSubcellPatch *patch = &amrSubcellPatches[i];
        Voxel *voxel = &voxels[patch->world];
        int b = voxel->amr_body_id;
        if (!voxel->simulate || voxel->sleeping || !voxel->vgs_active || b < 0 || b >= amrBodyCount ||
            !amrBodies[b].valid || amrBodies[b].lifecycle != AMR_BODY_ACTIVE ||
            (!forced_depth && !tetherTag[patch->world] && patch->quiet_seconds >= 0.5f)) {
            amr_subcell_drop(i);
            continue;
        }
        AmrBody *body = &amrBodies[b];
        if (patch->pinned_identity == body->identity && patch->pinned_body >= 0)
            patch->pinned_body = b; // Registry compaction preserves node pins.
        if (patch->pinned_body != b || patch->pinned_identity != body->identity) {
            amr_subcell_unpin(patch);
            remass |= amr_subcell_pin(body, voxel->amr_leaf_slot, 1);
            patch->pinned_body = b;
            patch->pinned_identity = body->identity;
            patch->pinned_leaf = voxel->amr_leaf_slot;
        }
        int depth = patch->requested_depth > forced_depth ? patch->requested_depth : forced_depth;
        int side = 1 << depth;
        AmrFineSolve *s = &amrSubcellSolves[i];
        amr_subcell_resize(s, side);
        patch->side = side;
        patch->cell_count = side * side * side;
        patch->rest_edge = s->edge = voxel->rest_edge / side;
        patch->cell_mass = body->mass_density * voxel->rest_volume / patch->cell_count;
        s->dt = dt;
        amr_subcell_cage(s, voxel);
        amr_subcell_load(s, patch);
        patch->hit_impulse = (Vector3){0};
        ++i;
    }
    if (remass && !vgs_hierarchy_rebuild_active_masses())
        TraceLog(LOG_WARNING, "Could not update active AMR masses after subcell refinement");
}

static void amr_subcell_finish(bool gpu)
{
    if (!amrSubcellCount) return;
    for (int i = 0; i < amrSubcellCount; ++i)
        amr_subcell_cage(&amrSubcellSolves[i], &voxels[amrSubcellPatches[i].world]);
#if defined(FPS_GPU_METAL)
    bool solved = gpu && fps_metal_solve_fine_cells(amrSubcellSolves, amrSubcellCount);
#else
    (void)gpu;
    bool solved = false;
#endif
    for (int i = 0; i < amrSubcellCount; ++i) {
        AmrSubcellPatch *patch = &amrSubcellPatches[i];
        Voxel *v = &voxels[patch->world];
        AmrFineSolve *s = &amrSubcellSolves[i];
        patch->solved_on_gpu = solved;
        if (!solved) amr_fine_solve(s);
        Vector3 mean = {0};
        for (int c = 0; c < 8; ++c) {
            float *r = s->reaction[c].pos;
            mean = v_add(mean, v_mul((Vector3){r[0],r[1],r[2]}, 0.125f));
        }
        float mass = patch->cell_mass * patch->cell_count;
        float peak = 0;
        int count = (s->side + 1)*(s->side + 1)*(s->side + 1);
        for (int n = 0; n < count; ++n) {
            float *r = s->nodes[n].pos;
            peak = fmaxf(peak, r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
            float *u = s->velocity[n].pos;
            peak = fmaxf(peak, s->dt * s->dt * (u[0]*u[0] + u[1]*u[1] + u[2]*u[2]));
        }
        for (int c = 0; c < 8; ++c) {
            Particle *p = v->particles[c];
            float *r = s->reaction[c].pos;
            Vector3 mode = v_sub((Vector3){r[0],r[1],r[2]}, mean);
            Vector3 before = p->vel;
            p->vel = v_add(before, v_mul(mode, mass * p->inv_mass / s->dt));
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
            // The main Metal solve already committed this tick. Publish just
            // the changed velocity so the next resident step sees the reaction.
            if (gpu && gpuPhysics.resident_valid &&
                (before.x != p->vel.x || before.y != p->vel.y || before.z != p->vel.z)) {
                int id = gpuPhysics.pool_to_compact[p - particles_pool];
                if (id < 0 || id >= gpuPhysics.compact_count || gpuPhysics.compact_to_particle[id] != p) {
                    gpuPhysics.resident_valid = false;
                } else {
                    float velocity[3] = {p->vel.x, p->vel.y, p->vel.z};
                    size_t offset = id * sizeof(GpuParticleState) + offsetof(GpuParticleState, velocity);
                    if (fps_metal_buffer_update((void *)gpuPhysics.particle_buffer.id, velocity,
                                                sizeof(velocity), offset))
                        memcpy(gpuPhysics.particle_stage[id].velocity, velocity, sizeof(velocity));
                    else gpuPhysics.resident_valid = false;
                }
            }
#endif
        }
        float quiet_edge = s->edge * 0.005f;
        patch->quiet_seconds = peak < quiet_edge * quiet_edge ? patch->quiet_seconds + s->dt : 0;
    }
}
