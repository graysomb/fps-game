#define main fps_application_main
#include "../fps_ray.c"
#undef main

#if defined(GRAPHICS_API_OPENGL_43) || (defined(__APPLE__) && defined(FPS_GPU_METAL))
static bool prepare_gpu_query(int probe_id)
{
    if (!gpu_pack_world() || !gpu_upload_world()) return false;
    // Build bounds from all occupied terminals before selecting the single probe.
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    if (!fps_metal_begin_batch(gpuPhysics.hierarchy_node_count != 0)) return false;
#else
    rlEnableShader(gpuPhysics.program);
#endif
    gpu_set_uniforms(PBD_MAX_STEP_DT);
    bool prepared = gpu_dispatch(GPU_MODE_PREPARE_INDIRECT, 1) &&
                    gpu_dispatch_indirect(GPU_MODE_AABB_CLEAR) &&
                    gpu_dispatch_indirect_offset(GPU_MODE_AMR_SPHERE_SETUP,
                                                 gpu_amr_active_indirect_offset());
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    prepared = fps_metal_end_batch() && prepared;
#else
    rlDisableShader();
#endif
    if (!prepared) return false;
    // Dispatch only this external query against the resident edge-frame tree.
    uint32_t active[] = {1, 1, 1, 1, (uint32_t)gpuPhysics.world_to_dynamic[probe_id]};
    gpu_buffer_update(&gpuPhysics.dispatch_buffer, active, sizeof(active),
                      gpu_amr_active_indirect_offset() - sizeof(uint32_t));
    return true;
}

static bool count_gpu_contacts(const CpuSphereShape *probe, uint64_t *count)
{
    for (int corner = 0; corner < 8; ++corner) {
        Particle *particle = probe->particle[corner];
        int id = gpuPhysics.pool_to_compact[particle - particles_pool];
        GpuParticleState staged = gpuPhysics.particle_stage[id];
        memcpy(staged.predicted_base_inv_mass, &particle->predicted_pos, sizeof(Vector3));
        gpu_buffer_update(&gpuPhysics.particle_buffer, &staged, sizeof(staged),
                          (size_t)id * sizeof(staged));
    }
    GpuAabbControl counters = gpuPhysics.aabb_control_stage;
    gpu_buffer_update(&gpuPhysics.aabb_control_buffer, &counters, sizeof(counters), 0);
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    if (!fps_metal_begin_batch(gpuPhysics.hierarchy_node_count != 0)) return false;
#else
    rlEnableShader(gpuPhysics.program);
#endif
    gpu_set_uniforms(PBD_MAX_STEP_DT);
    bool ok = gpu_dispatch(GPU_MODE_AMR_SPHERE_TREE_COLLISIONS, 1);
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    ok = fps_metal_end_batch() && ok;
#else
    rlDisableShader();
#endif
    gpu_buffer_read(&gpuPhysics.aabb_control_buffer, &counters, sizeof(counters), 0);
    *count += counters.contact_count;
    return ok && !counters.overflow;
}
#endif

static bool check_aperture(void)
{
    static DebugRunState state;
    debug_reset_world();
    // Shape 4 is a five-unit cube with thick edges and open faces.
    if (!debug_convert_shape_to_pbd(&state, 5.0f / 16.0f, 4) ||
        !vgs_hierarchy_initialize_adaptive() || !cpu_rebuild_amr_collision_proxies()) return false;
    int id = addVoxel(-5, 12, 0, false, true, WHITE, 0);
    if (id < 0) return false;
    CpuSphereShape probe = {.body = MAX_VOXELS, .edge = 0.1f};
    voxels[id].rest_edge = probe.edge;
    for (int corner = 0; corner < 8; ++corner) {
        Particle *p = voxels[id].particles[corner];
        p->radius = 0.02f;
        p->collision_group = probe.body;
        probe.particle[corner] = p;
    }
#if defined(GRAPHICS_API_OPENGL_43) || (defined(__APPLE__) && defined(FPS_GPU_METAL))
    bool gpu = physics_backend_is_gpu(physicsBackend.active);
    if (gpu && !prepare_gpu_query(id)) return false;
#endif
    const Vector3 paths[] = {{-3.0f, 11.5f, 0.0f}, {-3.0f, 9.625f, -1.875f}};
    uint64_t contacts[2] = {0};
    for (int path = 0; path < 2; ++path) {
        for (int sample = 0; sample <= 240; ++sample) {
            Vector3 center = paths[path];
            center.x += sample * 0.025f;
            for (int c = 0; c < 8; ++c) {
                Vector3 offset = {corner_signs[c][0], corner_signs[c][1], corner_signs[c][2]};
                probe.particle[c]->predicted_pos = v_add(center, v_mul(offset, 0.5f * probe.edge));
            }
#if defined(GRAPHICS_API_OPENGL_43) || (defined(__APPLE__) && defined(FPS_GPU_METAL))
            if (gpu) {
                if (!count_gpu_contacts(&probe, &contacts[path])) return false;
                continue;
            }
#endif
            uint64_t before = cpuAabbContacts;
            cpu_solve_sphere_tree_query(&probe);
            contacts[path] += cpuAabbContacts - before;
        }
    }
    printf("AMR aperture contacts in opening %llu, in beam %llu\n",
           (unsigned long long)contacts[0], (unsigned long long)contacts[1]);
    return contacts[0] == 0 && contacts[1] > 0;
}

#if defined(__APPLE__) && defined(FPS_GPU_METAL)
typedef struct {
    uint32_t contacts;
    GpuCorrectionState corrections[8];
} StaticContactResult;

static bool run_static_contact_pass(Vector3 center, bool use_rows, StaticContactResult *result)
{
    const VgsHierarchyNode *root = &vgsHierarchy.nodes[0];
    const GpuCorrectionState zero = {0};
    int compact_ids[8];
    for (int c = 0; c < 8; ++c) {
        int id = gpuPhysics.pool_to_compact[root->particles[c] - particles_pool];
        if (id < 0 || id >= gpuPhysics.compact_count) return false;
        compact_ids[c] = id;
        Vector3 corner = {
            center.x + 0.5f * corner_signs[c][0],
            center.y + 0.5f * corner_signs[c][1],
            center.z + 0.5f * corner_signs[c][2]
        };
        GpuParticleState staged = gpuPhysics.particle_stage[id];
        memcpy(staged.predicted_base_inv_mass, &corner, sizeof(corner));
        gpu_buffer_update(&gpuPhysics.particle_buffer, &staged, sizeof(staged),
                          (size_t)id * sizeof(staged));
        gpu_buffer_update(&gpuPhysics.correction_buffer, &zero, sizeof(zero),
                          (size_t)id * sizeof(zero));
    }

    GpuAabbControl control = gpuPhysics.aabb_control_stage;
    if (control.mode != GPU_AABB_MODE_SPHERE_TREE || !control.static_row_words ||
        !gpuStaticIncremental || gpuPhysics.static_row_generation != staticHashGeneration)
        return false;
    if (!use_rows) control.static_row_words = 0;
    gpu_buffer_update(&gpuPhysics.aabb_control_buffer, &control, sizeof(control), 0);
    uint32_t active[] = {1, 1, 1, 1, (uint32_t)gpuPhysics.dynamic_voxel_count};
    gpu_buffer_update(&gpuPhysics.dispatch_buffer, active, sizeof(active),
                      gpu_amr_active_indirect_offset() - sizeof(uint32_t));

    if (!fps_metal_begin_batch(true)) return false;
    gpu_set_uniforms(PBD_MAX_STEP_DT);
    bool ok = gpu_dispatch(GPU_MODE_AMR_SPHERE_STATIC_COLLISIONS, 1);
    ok = fps_metal_end_batch() && ok;
    gpu_buffer_read(&gpuPhysics.aabb_control_buffer, &control, sizeof(control), 0);
    result->contacts = control.contact_count;
    for (int c = 0; c < 8; ++c)
        gpu_buffer_read(&gpuPhysics.correction_buffer, &result->corrections[c], sizeof(zero),
                        (size_t)compact_ids[c] * sizeof(zero));
    return ok && !control.overflow;
}

static bool verify_static_contact_pair(const char *label, Vector3 center, bool solid)
{
    StaticContactResult rows = {0}, exhaustive = {0};
    if (!run_static_contact_pass(center, true, &rows) ||
        !run_static_contact_pass(center, false, &exhaustive)) return false;
    printf("AMR static %s: rows=%u exhaustive=%u\n",
           label, rows.contacts, exhaustive.contacts);
    return rows.contacts == exhaustive.contacts && (rows.contacts > 0) == solid &&
           memcmp(rows.corrections, exhaustive.corrections, sizeof(rows.corrections)) == 0;
}

static bool upload_static_contact_fixture(void)
{
    rebuild_static_hash_if_dirty();
    return gpu_pack_world() && gpu_upload_world();
}

static bool check_metal_static_rows(void)
{
    debug_reset_world();
    worldPeriodic = true;
    int lattice[8];
    for (int y = 0; y < 2; ++y) for (int z = 0; z < 2; ++z) for (int x = 0; x < 2; ++x) {
        int index = debug_add_cell(x, 24 + y, z, false, true, WHITE, 0);
        if (index < 0) return false;
        int slot = (y * 2 + z) * 2 + x;
        lattice[slot] = index;
        if (x > 0) debug_glue_pbd_faces(index, lattice[slot - 1], 1);
        if (y > 0) debug_glue_pbd_faces(index, lattice[slot - 4], 3);
        if (z > 0) debug_glue_pbd_faces(index, lattice[slot - 2], 5);
    }
    debug_rebuild_world_state();
    if (!vgs_build_hierarchy_from_occupancy(lattice, 2, VOXEL_SIZE) ||
        !vgs_hierarchy_initialize_adaptive()) return false;

    // Keep the surface cache populated even while the two query regions are empty.
    if (add_static_voxel_at_grid(12, 24, 12, GRAY, 0) < 0) return false;
    const Vector3 word_edge = {-16.0f, 12.25f, 0.25f};
    const Vector3 seam = {19.5f, 12.25f, 0.25f};
    if (!upload_static_contact_fixture() ||
        !verify_static_contact_pair("empty", word_edge, false)) return false;
    uint64_t initial_generation = gpuPhysics.static_row_generation;

    if (add_static_voxel_at_grid(-33, 24, 0, GRAY, 0) < 0 ||
        add_static_voxel_at_grid(-32, 24, 0, GRAY, 0) < 0 ||
        add_static_voxel_at_grid(-40, 24, 0, GRAY, 0) < 0 ||
        !upload_static_contact_fixture() ||
        gpuPhysics.static_row_generation == initial_generation ||
        !verify_static_contact_pair("negative word edge", word_edge, true) ||
        !verify_static_contact_pair("periodic seam", seam, true)) return false;

    uint64_t inserted_generation = gpuPhysics.static_row_generation;
    int seam_voxel = table_get_static_only(-40, 24, 0);
    if (seam_voxel < 0) return false;
    remove_voxel_index(seam_voxel);
    return upload_static_contact_fixture() &&
           gpuPhysics.static_row_generation != inserted_generation &&
           verify_static_contact_pair("removed across seam", seam, false) &&
           verify_static_contact_pair("retained word edge", word_edge, true);
}
#endif

int main(int argc, char **argv)
{
    if (!parse_physics_arguments(argc, argv)) return 1;
    SetTraceLogLevel(LOG_ERROR);
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(120, 80, "AMR aperture regression");
    init_pbd_thread_pool();
    bool ok = initialize_physics_backend() &&
              (!physics_backend_is_gpu(physicsBackend.requested) ||
               physics_backend_is_gpu(physicsBackend.active)) && check_aperture();
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    if (ok && physicsBackend.active == PHYSICS_BACKEND_GPU_METAL)
        ok = check_metal_static_rows();
#endif
    gpu_physics_shutdown();
    shutdown_pbd_thread_pool();
    CloseWindow();
    return ok ? 0 : 1;
}
