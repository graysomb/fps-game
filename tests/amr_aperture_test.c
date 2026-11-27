#define main fps_application_main
#include "../fps_ray.c"
#undef main

#if defined(GRAPHICS_API_OPENGL_43) || (defined(__APPLE__) && defined(FPS_GPU_METAL))
static bool prepare_gpu_query(int probe_id)
{
    if (!gpu_pack_world() || !gpu_upload_world()) return false;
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
    gpu_physics_shutdown();
    shutdown_pbd_thread_pool();
    CloseWindow();
    return ok ? 0 : 1;
}
