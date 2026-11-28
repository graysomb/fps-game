/* Included by fps_ray.c after the voxel/PBD helpers are defined. */
#include "physics_gpu_metal.h"

typedef struct { float pos_radius[4], prev_inv_mass[4], predicted_base_inv_mass[4], velocity[4]; } GpuParticleState;
typedef struct { uint32_t bits[4]; } GpuCorrectionState;
typedef struct { int32_t value[4]; } GpuCellState;
typedef struct { int32_t value[4]; } GpuCollisionMeta;
typedef int32_t GpuTetherState;
static SkeletonGpuConstraint *gpuSkeletonStage;
static int gpuSkeletonCapacity;
typedef struct { int32_t value[4]; } GpuStaticCell;
typedef struct {
    float center[4];
    float bounds_min[4];
    float bounds_max[4];
} GpuStaticCollider;
typedef struct { int32_t particle_count, sim_count, particle_capacity, overflow; } GpuControlState;
typedef struct { int32_t value[4]; } GpuTopologyState;
typedef struct {
    uint32_t particle[8];
    float pos_rest_edge[4];
    float velocity_rest_volume[4];
    int32_t flags[4];
    float bounds_min[4];
    float bounds_max[4];
    uint32_t lifecycle[4];
    float rest_shape[4];
} GpuVoxelState;

typedef struct {
    uint32_t kind;       // 0 VGS, 1 parent-to-terminal weld, 2 legacy two-way weld.
    uint32_t voxel_id;   // Packed voxel/node stage index.
    uint32_t child_mask; // Terminal children of this parent.
    uint32_t reserved;
} GpuConstraintState;

typedef struct {
    float latest[8];
    float previous[8];
} GpuAmrState;

typedef struct {
    uint32_t position_sum[4];
    uint32_t velocity_sum_mass[4];
} GpuAmrScratch;

typedef struct {
    float previous_min[4];
    float previous_max[4];
    float predicted_min[4];
    float predicted_max[4];
    int32_t cell_level[4];
    uint32_t meta[4];
} GpuAabbState;

typedef struct {
    uint32_t proxy_count;
    uint32_t candidate_count;
    uint32_t contact_count;
    uint32_t overflow;
    uint32_t total_stage_count;
    uint32_t enabled;
    uint32_t mode;
    uint32_t node_visit_count;
    uint32_t bounds_reject_count;
    uint32_t empty_reject_count;
    uint32_t max_stack_depth;
    uint32_t static_row_words;
} GpuAabbControl;

typedef struct {
    uint32_t constraint_count, frame_refine_count, frame_coarsen_count, topology_generation;
    uint32_t overflow, hierarchy_count, total_stage_count, levels;
    uint32_t sample_count, use_deformation, particle_capacity, constraint_capacity;
    float curvature_threshold, threshold_factor, deformation_coarse_fraction, deformation_fine_fraction;
    float mass_density;
    uint32_t total_refine_count, total_coarsen_count, changed;
    uint32_t padding[4];
} GpuAmrControl;

_Static_assert(sizeof(GpuParticleState) == 64, "GpuParticleState/std430 mismatch");
_Static_assert(sizeof(GpuCorrectionState) == 16, "GpuCorrectionState/std430 mismatch");
_Static_assert(sizeof(GpuCellState) == 16, "GpuCellState/std430 mismatch");
_Static_assert(sizeof(GpuCollisionMeta) == 16, "GpuCollisionMeta/std430 mismatch");
_Static_assert(sizeof(GpuVoxelState) == 144, "GpuVoxelState/std430 mismatch");
_Static_assert(sizeof(GpuConstraintState) == 16, "GpuConstraintState/std430 mismatch");
_Static_assert(sizeof(GpuStaticCell) == 16, "GpuStaticCell/std430 mismatch");
_Static_assert(sizeof(GpuStaticCollider) == 48, "GpuStaticCollider/std430 mismatch");
_Static_assert(sizeof(GpuControlState) == 16, "GpuControlState/std430 mismatch");
_Static_assert(sizeof(GpuAmrState) == 64, "GpuAmrState/Metal mismatch");
_Static_assert(sizeof(GpuAmrScratch) == 32, "GpuAmrScratch/Metal mismatch");
_Static_assert(sizeof(GpuAmrControl) == 96, "GpuAmrControl/Metal mismatch");
_Static_assert(sizeof(GpuAabbState) == 96, "GpuAabbState/Metal mismatch");
_Static_assert(sizeof(GpuAabbControl) == 48, "GpuAabbControl/Metal mismatch");

enum {
    GPU_AMR_META_OCCUPANCY_SHIFT = 8,
    GPU_AMR_META_FORCE_REFINED = 1u << 10,
    GPU_AMR_META_PARTIAL_EMBEDDED = 1u << 11,
    GPU_AMR_META_REFINEMENT_FLOOR = 1u << 12,
    GPU_AMR_META_BODY_MEMBER = 1u << 13,
    GPU_AMR_META_STRUCTURAL = 1u << 14,
    GPU_AMR_META_MIXED = 1u << 15,
    GPU_AMR_META_REAL_MASK_SHIFT = 16,
    GPU_AMR_DECISION_REFINE = 1u,
    GPU_AMR_DECISION_COARSEN = 2u
};

enum { GPU_PARTIAL_NODE_WORDS = 144, GPU_PARTIAL_REL_WORDS = 20,
       GPU_PARTIAL_WELD_CHUNK = 32 };

static uint32_t gpu_float_word(float value) {
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
}

typedef struct {
    uintptr_t id;
    size_t capacity;
} GpuBuffer;

enum {
    GPU_LOC_MODE = 0,
    GPU_LOC_PARTICLE_COUNT,
    GPU_LOC_SIM_COUNT,
    GPU_LOC_VOXEL_COUNT,
    GPU_LOC_VGS_BEGIN,
    GPU_LOC_VGS_COUNT,
    GPU_LOC_STATIC_COLLIDER_COUNT,
    GPU_LOC_HASH_SIZE,
    GPU_LOC_STATIC_HASH_SIZE,
    GPU_LOC_ACTIVE_PLAYERS,
    GPU_LOC_DT,
    GPU_LOC_VOXEL_SIZE,
    GPU_LOC_PARTICLE_HASH_STEP,
    GPU_LOC_FLOOR_SIZE,
    GPU_LOC_GRAVITY,
    GPU_LOC_VELOCITY_DAMPING,
    GPU_LOC_SOR,
    GPU_LOC_COLLISION_RELAXATION,
    GPU_LOC_VGS_ALPHA,
    GPU_LOC_VGS_BETA,
    GPU_LOC_VGS_VOLUME,
    GPU_LOC_VGS_EPSILON,
    GPU_LOC_STRAIN_THRESHOLD,
    GPU_LOC_SHEAR_THRESHOLD,
    GPU_LOC_FRACTURE_PROBABILITY,
    GPU_LOC_FRACTURE_EVALUATION_SERIAL,
    GPU_LOC_TETHER_SPRING,
    GPU_LOC_TETHER_DAMPING,
    GPU_LOC_BREAK_DAMP_FRAMES,
    GPU_LOC_REST_GRID_STEP,
    GPU_LOC_PLAYERS,
    GPU_LOC_PLAYER_EXTENTS,
    GPU_LOC_TETHER_TARGETS,
    GPU_LOC_COUNT
};

typedef struct {
    bool ready;
    bool resident_valid;
    unsigned int program;
    int loc[GPU_LOC_COUNT];
    long long max_ssbo_size;
    GpuBuffer particle_buffer;
    GpuBuffer correction_buffer;
    GpuBuffer cell_buffer;
    GpuBuffer sim_id_buffer;
    GpuBuffer voxel_buffer;
    GpuBuffer hash_head_buffer;
    GpuBuffer hash_next_buffer;
    GpuBuffer static_cell_buffer;
    GpuBuffer static_collider_buffer;
    GpuBuffer refcount_buffer;
    GpuBuffer control_buffer;
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    GpuBuffer skeleton_input[PBD_SUBSTEPS];
#endif
    GpuBuffer clone_parent_buffer;
    GpuBuffer dispatch_buffer;
    GpuBuffer topology_buffer;
    GpuBuffer amr_state_buffer;
    GpuBuffer amr_scratch_buffer;
    GpuBuffer amr_control_buffer;
    GpuBuffer aabb_state_buffer;
    GpuBuffer aabb_owner_buffer;
    GpuBuffer aabb_control_buffer;
    GpuBuffer partial_buffer;
    GpuBuffer tether_buffer;
    GpuBuffer collision_meta_buffer;
    GpuBuffer hull_occupancy_buffer;
    GpuBuffer hull_net_vertex_buffer;
    GpuBuffer hull_net_active_buffer;
    GpuBuffer hull_position_buffer;
    GpuBuffer hull_normal_buffer;
    GpuBuffer hull_counter_buffer;
    Mesh hull_mesh;
    unsigned int hull_program;
    int hull_loc[9];
    uintptr_t hull_position_id;
    uintptr_t hull_normal_id;
    unsigned int step_time_query;
    unsigned int hull_time_query;
    uint32_t last_neighbor_overflow;
    double last_gpu_compute_ms;
    double last_hull_gpu_ms;
    bool last_hull_used_gpu;
    int hash_capacity;
    int last_dispatches;
    size_t last_upload_bytes;
    size_t last_readback_bytes;
    double last_pack_ms;
    double last_upload_ms;
    double last_readback_ms;
    GpuParticleState *particle_stage;
    GpuCellState *cell_stage;
    GpuTetherState *tether_stage;
    GpuTetherState *tether_compare_stage;
    GpuCollisionMeta *collision_meta_stage;
    Particle **compact_to_particle;
    uint32_t *sim_ids;
    uint32_t *collision_ids;
    GpuVoxelState *voxel_stage;
    GpuConstraintState *constraint_stage;
    GpuStaticCell *static_stage;
    GpuStaticCollider *static_collider_stage;
    int *compact_to_voxel;
    int32_t *refcount_stage;
    int32_t *clone_parent_stage;
    GpuControlState control_stage;
    GpuTopologyState *topology_stage;
    GpuAmrState *amr_state_stage;
    uint32_t *active_readback_ids;
    uint8_t *active_readback_mask;
    size_t active_readback_capacity;
    GpuAmrControl amr_control_stage;
    uint32_t *partial_stage;
    size_t partial_words;
    size_t partial_mask_base;
    uint32_t partial_relation_count;
    uint32_t partial_constraint_capacity;
    uint32_t partial_global_job_count;
    uint32_t partial_global_job_start;
    uint32_t partial_level_job_count[MAX_AMR_BODIES][8];
    GpuAabbControl aabb_control_stage;
    int *world_to_dynamic;
    int *pool_to_compact;
    size_t particle_capacity;
    size_t sim_capacity;
    size_t voxel_capacity;
    size_t constraint_stage_capacity;
    size_t amr_stage_capacity;
    bool has_external_voxels;
    size_t static_collider_capacity;
    uint64_t static_uploaded_generation;
    uint64_t static_row_generation;
    uint64_t collision_uploaded_generation;
    int compact_count;
    int uploaded_particle_count;
    int particle_slot_capacity;
    int sim_slot_capacity;
    int dynamic_voxel_count;
    int hierarchy_node_count;
    int constraint_count;
    uint64_t hierarchy_generation;
    int collision_count;
    int static_collider_count;
    uint64_t upload_bytes;
    uint64_t readback_bytes;
    uint64_t sync_count;
    uint64_t full_uploads;
    uint64_t resident_reuses;
    uint64_t static_uploads;
    uint64_t clones_created;
    double pack_ms;
    double upload_ms;
    double dispatch_ms;
    double encode_ms;
    double gpu_exec_ms;
    double gpu_wait_ms;
    double readback_ms;
    double commit_ms;
    PhysicsGpuFailureKind step_failure_kind;
    char step_failure_reason[160];
} GpuPhysicsState;

static GpuPhysicsState gpuPhysics = { 0 };

static void gpu_set_step_failure(PhysicsGpuFailureKind kind, const char *reason) {
    gpuPhysics.step_failure_kind = kind;
    snprintf(gpuPhysics.step_failure_reason, sizeof(gpuPhysics.step_failure_reason), "%s",
             reason ? reason : "GPU step failed");
}

static void gpu_clear_step_failure(void) {
    gpuPhysics.step_failure_kind = PHYSICS_GPU_FAILURE_NONE;
    gpuPhysics.step_failure_reason[0] = '\0';
}

static bool gpu_aabb_collisions_enabled(void) {
    return vgsHierarchy.adaptive && vgsHierarchy.node_count > 0 &&
           getenv("FPS_AMR_COLLISION_PARTICLES") == NULL;
}

enum {
    GPU_AABB_MODE_DISABLED = 0,
    GPU_AABB_MODE_HASH = 1,
    GPU_AABB_MODE_TREE = 2,
    GPU_AABB_MODE_SPHERE_TREE = 3
};

static uint32_t gpu_aabb_collision_mode(void) {
    if (!gpu_aabb_collisions_enabled()) return GPU_AABB_MODE_DISABLED;
#if defined(GRAPHICS_API_OPENGL_43) && !defined(FPS_GPU_METAL)
    // The resident GLSL backend uses the conservative nine-sphere hierarchy
    // for every AMR collision dispatch. The legacy AABB experiments remain
    // available on CPU and Metal without changing the production GL path.
    return GPU_AABB_MODE_SPHERE_TREE;
#else
    if (getenv("FPS_AMR_COLLISION_HASH")) return GPU_AABB_MODE_HASH;
    if (getenv("FPS_AMR_COLLISION_AABB")) return GPU_AABB_MODE_TREE;
    return GPU_AABB_MODE_SPHERE_TREE;
#endif
}

static bool gpu_resize_array(void **ptr, size_t count, size_t item_size) {
    if (count == 0) count = 1;
    if (item_size != 0 && count > SIZE_MAX / item_size) return false;
    void *next = realloc(*ptr, count * item_size);
    if (!next) return false;
    *ptr = next;
    return true;
}

static void gpu_buffer_destroy(GpuBuffer *buffer) {
    if (buffer->id != 0) {
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
        fps_metal_buffer_destroy((void *)buffer->id);
#else
        rlUnloadShaderBuffer((unsigned int)buffer->id);
#endif
    }
    buffer->id = 0;
    buffer->capacity = 0;
}

static bool gpu_buffer_ensure(GpuBuffer *buffer, size_t size) {
    if (size == 0) size = 16;
    if (size > UINT_MAX || (gpuPhysics.max_ssbo_size > 0 && (long long)size > gpuPhysics.max_ssbo_size)) {
        return false;
    }
    if (buffer->id != 0 && buffer->capacity >= size) return true;
    size_t capacity = 256;
    while (capacity < size) {
        if (capacity > SIZE_MAX / 2) return false;
        capacity *= 2;
    }
    if (gpuPhysics.max_ssbo_size > 0 && (long long)capacity > gpuPhysics.max_ssbo_size) return false;
    gpu_buffer_destroy(buffer);
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    buffer->id = (uintptr_t)fps_metal_buffer_create(capacity);
#else
    buffer->id = (uintptr_t)rlLoadShaderBuffer((unsigned int)capacity, NULL, RL_DYNAMIC_COPY);
#endif
    if (buffer->id == 0) return false;
    buffer->capacity = capacity;
    return true;
}

static void gpu_buffer_update(GpuBuffer *buffer, const void *data, size_t size, size_t offset) {
    if (!buffer || !buffer->id || !data || size == 0) return;
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    (void)fps_metal_buffer_update((void *)buffer->id, data, size, offset);
#else
    rlUpdateShaderBuffer((unsigned int)buffer->id, data, (unsigned int)size, (unsigned int)offset);
#endif
}

static void gpu_buffer_read(GpuBuffer *buffer, void *data, size_t size, size_t offset) {
    if (!buffer || !buffer->id || !data || size == 0) return;
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    (void)fps_metal_buffer_read((void *)buffer->id, data, size, offset);
#else
    rlReadShaderBuffer((unsigned int)buffer->id, data, (unsigned int)size, (unsigned int)offset);
#endif
}

static void gpu_physics_release_resources(void) {
    gpu_buffer_destroy(&gpuPhysics.particle_buffer);
    gpu_buffer_destroy(&gpuPhysics.correction_buffer);
    gpu_buffer_destroy(&gpuPhysics.cell_buffer);
    gpu_buffer_destroy(&gpuPhysics.sim_id_buffer);
    gpu_buffer_destroy(&gpuPhysics.voxel_buffer);
    gpu_buffer_destroy(&gpuPhysics.hash_head_buffer);
    gpu_buffer_destroy(&gpuPhysics.hash_next_buffer);
    gpu_buffer_destroy(&gpuPhysics.static_cell_buffer);
    gpu_buffer_destroy(&gpuPhysics.static_collider_buffer);
    gpu_buffer_destroy(&gpuPhysics.refcount_buffer);
    gpu_buffer_destroy(&gpuPhysics.control_buffer);
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    for(int step=0;step<PBD_SUBSTEPS;step++)gpu_buffer_destroy(&gpuPhysics.skeleton_input[step]);
#endif
    gpu_buffer_destroy(&gpuPhysics.clone_parent_buffer);
    gpu_buffer_destroy(&gpuPhysics.dispatch_buffer);
    gpu_buffer_destroy(&gpuPhysics.topology_buffer);
    gpu_buffer_destroy(&gpuPhysics.amr_state_buffer);
    gpu_buffer_destroy(&gpuPhysics.amr_scratch_buffer);
    gpu_buffer_destroy(&gpuPhysics.amr_control_buffer);
    gpu_buffer_destroy(&gpuPhysics.aabb_state_buffer);
    gpu_buffer_destroy(&gpuPhysics.aabb_owner_buffer);
    gpu_buffer_destroy(&gpuPhysics.aabb_control_buffer);
    gpu_buffer_destroy(&gpuPhysics.partial_buffer);
    gpu_buffer_destroy(&gpuPhysics.tether_buffer);
    gpu_buffer_destroy(&gpuPhysics.collision_meta_buffer);
#if defined(GRAPHICS_API_OPENGL_43)
    if (gpuPhysics.step_time_query != 0) glDeleteQueries(1, &gpuPhysics.step_time_query);
    if (gpuPhysics.hull_time_query != 0) glDeleteQueries(1, &gpuPhysics.hull_time_query);
    if (gpuPhysics.hull_program != 0) rlUnloadShaderProgram(gpuPhysics.hull_program);
#endif
    gpuPhysics.step_time_query = 0;
    gpuPhysics.hull_time_query = 0;
    gpuPhysics.hull_program = 0;
    if (gpuPhysics.hull_mesh.vaoId != 0) rlUnloadVertexArray(gpuPhysics.hull_mesh.vaoId);
    if (gpuPhysics.hull_mesh.vboId) RL_FREE(gpuPhysics.hull_mesh.vboId);
    gpuPhysics.hull_mesh.vaoId = 0;
    gpuPhysics.hull_mesh.vboId = NULL;
    gpu_buffer_destroy(&gpuPhysics.hull_occupancy_buffer);
    gpu_buffer_destroy(&gpuPhysics.hull_net_vertex_buffer);
    gpu_buffer_destroy(&gpuPhysics.hull_net_active_buffer);
    gpu_buffer_destroy(&gpuPhysics.hull_position_buffer);
    gpu_buffer_destroy(&gpuPhysics.hull_normal_buffer);
    gpu_buffer_destroy(&gpuPhysics.hull_counter_buffer);
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    fps_metal_shutdown();
#else
    if (gpuPhysics.program != 0) rlUnloadShaderProgram(gpuPhysics.program);
#endif
    gpuPhysics.program = 0;
    gpuPhysics.ready = false;
    gpuPhysics.resident_valid = false;
}

static void gpu_static_cache_reset(void);

static void gpu_physics_shutdown(void) {
    gpu_static_cache_reset();
    if (gpuTransferStatsEnabled && (gpuPhysics.full_uploads || gpuPhysics.sync_count)) {
        fprintf(stderr,
                "gpu-transfer mode=%s uploads=%llu reuses=%llu staticUploads=%llu syncs=%llu clones=%llu uploadBytes=%llu readbackBytes=%llu packMs=%.3f uploadMs=%.3f dispatchMs=%.3f encodeMs=%.3f gpuExecMs=%.3f waitMs=%.3f readbackMs=%.3f commitMs=%.3f\n",
                gpuTransferMode == GPU_TRANSFER_RESIDENT ? "resident" : "legacy",
                (unsigned long long)gpuPhysics.full_uploads,
                (unsigned long long)gpuPhysics.resident_reuses,
                (unsigned long long)gpuPhysics.static_uploads,
                (unsigned long long)gpuPhysics.sync_count,
                (unsigned long long)gpuPhysics.clones_created,
                (unsigned long long)gpuPhysics.upload_bytes,
                (unsigned long long)gpuPhysics.readback_bytes,
                gpuPhysics.pack_ms, gpuPhysics.upload_ms, gpuPhysics.dispatch_ms,
                gpuPhysics.encode_ms, gpuPhysics.gpu_exec_ms, gpuPhysics.gpu_wait_ms,
                gpuPhysics.readback_ms, gpuPhysics.commit_ms);
    }
    gpu_physics_release_resources();
    free(gpuPhysics.particle_stage);
    free(gpuPhysics.cell_stage);
    free(gpuSkeletonStage);gpuSkeletonStage=NULL;gpuSkeletonCapacity=0;
    free(gpuPhysics.tether_stage);
    free(gpuPhysics.tether_compare_stage);
    free(gpuPhysics.collision_meta_stage);
    free(gpuPhysics.compact_to_particle);
    free(gpuPhysics.sim_ids);
    free(gpuPhysics.collision_ids);
    free(gpuPhysics.voxel_stage);
    free(gpuPhysics.constraint_stage);
    free(gpuPhysics.static_stage);
    free(gpuPhysics.static_collider_stage);
    free(gpuPhysics.compact_to_voxel);
    free(gpuPhysics.refcount_stage);
    free(gpuPhysics.clone_parent_stage);
    free(gpuPhysics.topology_stage);
    free(gpuPhysics.amr_state_stage);
    free(gpuPhysics.active_readback_ids);
    free(gpuPhysics.active_readback_mask);
    free(gpuPhysics.partial_stage);
    free(gpuPhysics.world_to_dynamic);
    free(gpuPhysics.pool_to_compact);
    memset(&gpuPhysics, 0, sizeof(gpuPhysics));
    support_cache_reset();static_cache_reset();
}

static void gpu_fail(const char *reason) {
    snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "%s", reason ? reason : "GPU failure");
    physicsBackend.sticky_fallback = true;
    physicsBackend.gpu_available = false;
    gpu_physics_release_resources();
}

static bool gpu_stage_reserve(size_t particles, size_t sims, size_t voxels_count) {
    if (particles > gpuPhysics.particle_capacity) {
        size_t cap = gpuPhysics.particle_capacity ? gpuPhysics.particle_capacity : 256;
        while (cap < particles) cap *= 2;
        if (!gpu_resize_array((void **)&gpuPhysics.particle_stage, cap, sizeof(*gpuPhysics.particle_stage)) ||
            !gpu_resize_array((void **)&gpuPhysics.cell_stage, cap, sizeof(*gpuPhysics.cell_stage)) ||
            !gpu_resize_array((void **)&gpuPhysics.tether_stage, cap, sizeof(*gpuPhysics.tether_stage)) ||
            !gpu_resize_array((void **)&gpuPhysics.tether_compare_stage, cap, sizeof(*gpuPhysics.tether_compare_stage)) ||
            !gpu_resize_array((void **)&gpuPhysics.collision_meta_stage, cap, sizeof(*gpuPhysics.collision_meta_stage)) ||
            !gpu_resize_array((void **)&gpuPhysics.compact_to_particle, cap, sizeof(*gpuPhysics.compact_to_particle)) ||
            !gpu_resize_array((void **)&gpuPhysics.refcount_stage, cap, sizeof(*gpuPhysics.refcount_stage)) ||
            !gpu_resize_array((void **)&gpuPhysics.clone_parent_stage, cap, sizeof(*gpuPhysics.clone_parent_stage))) return false;
        gpuPhysics.particle_capacity = cap;
    }
    if (sims > gpuPhysics.sim_capacity) {
        size_t cap = gpuPhysics.sim_capacity ? gpuPhysics.sim_capacity : 256;
        while (cap < sims) cap *= 2;
        if (!gpu_resize_array((void **)&gpuPhysics.sim_ids, cap, sizeof(*gpuPhysics.sim_ids)) ||
            !gpu_resize_array((void **)&gpuPhysics.collision_ids, cap, sizeof(*gpuPhysics.collision_ids))) return false;
        gpuPhysics.sim_capacity = cap;
    }
    if (voxels_count > gpuPhysics.voxel_capacity) {
        size_t cap = gpuPhysics.voxel_capacity ? gpuPhysics.voxel_capacity : 256;
        while (cap < voxels_count) cap *= 2;
        if (!gpu_resize_array((void **)&gpuPhysics.voxel_stage, cap, sizeof(*gpuPhysics.voxel_stage)) ||
            !gpu_resize_array((void **)&gpuPhysics.compact_to_voxel, cap, sizeof(*gpuPhysics.compact_to_voxel)) ||
            !gpu_resize_array((void **)&gpuPhysics.topology_stage, cap * 2u, sizeof(*gpuPhysics.topology_stage))) return false;
        gpuPhysics.voxel_capacity = cap;
    }
    if (!vgsHierarchy.node_count) return true;
    if (voxels_count > gpuPhysics.amr_stage_capacity) {
        if (!gpu_resize_array((void **)&gpuPhysics.amr_state_stage, gpuPhysics.voxel_capacity,
                              sizeof(*gpuPhysics.amr_state_stage))) return false;
        gpuPhysics.amr_stage_capacity = gpuPhysics.voxel_capacity;
    }
    size_t partial_chunks = 0;
    for (int i = 0; i < vgsHierarchy.node_count; ++i)
        if (vgsHierarchy.nodes[i].partial_coarsenable)
            partial_chunks += ((size_t)vgsHierarchy.nodes[i].embedding_count +
                               GPU_PARTIAL_WELD_CHUNK - 1u) / GPU_PARTIAL_WELD_CHUNK;
    size_t constraints = voxels_count * 2u + partial_chunks +
        (size_t)vgsHierarchy.node_count;
    if (constraints > gpuPhysics.constraint_stage_capacity) {
        if (!gpu_resize_array((void **)&gpuPhysics.constraint_stage, constraints,
                              sizeof(*gpuPhysics.constraint_stage))) return false;
        gpuPhysics.constraint_stage_capacity = constraints;
    }
    return true;
}

static int gpu_add_particle(Particle *p) {
    if (!p) return -1;
    ptrdiff_t pool_id = p - particles_pool;
    if (pool_id < 0 || pool_id >= particle_pool_count) return -1;
    int mapped = gpuPhysics.pool_to_compact[pool_id];
    if (mapped >= 0) return mapped;
    int id = gpuPhysics.compact_count++;
    gpuPhysics.pool_to_compact[pool_id] = id;
    gpuPhysics.compact_to_particle[id] = p;
    GpuParticleState *g = &gpuPhysics.particle_stage[id];
    g->pos_radius[0] = p->pos.x; g->pos_radius[1] = p->pos.y; g->pos_radius[2] = p->pos.z; g->pos_radius[3] = p->radius;
    g->prev_inv_mass[0] = p->prev_pos.x; g->prev_inv_mass[1] = p->prev_pos.y; g->prev_inv_mass[2] = p->prev_pos.z; g->prev_inv_mass[3] = p->inv_mass;
    g->predicted_base_inv_mass[0] = p->predicted_pos.x; g->predicted_base_inv_mass[1] = p->predicted_pos.y;
    g->predicted_base_inv_mass[2] = p->predicted_pos.z; g->predicted_base_inv_mass[3] = p->base_inv_mass;
    g->velocity[0] = p->vel.x; g->velocity[1] = p->vel.y; g->velocity[2] = p->vel.z; g->velocity[3] = 0.0f;
    gpuPhysics.cell_stage[id].value[0] = p->cell_x;
    gpuPhysics.cell_stage[id].value[1] = p->cell_y;
    gpuPhysics.cell_stage[id].value[2] = p->cell_z;
    gpuPhysics.cell_stage[id].value[3] = p->break_timer;
    gpuPhysics.collision_meta_stage[id].value[0] = p->rest_cell_x + (p->authored_shape?0x40000000:0);
    gpuPhysics.collision_meta_stage[id].value[1] = p->rest_cell_y;
    gpuPhysics.collision_meta_stage[id].value[2] = p->rest_cell_z;
    gpuPhysics.collision_meta_stage[id].value[3] = p->collision_group;
    gpuPhysics.tether_stage[id] = -1;
    return id;
}

static uint32_t gpu_glued_face_mask(const Voxel *v) {
    uint32_t mask = 0;
    for (int face = 0; face < 6; ++face) if (v->glued_faces[face]) mask |= 1u << face;
    return mask;
}

/* Preserve the legacy owner in the low six bits; high bits hold a weak-player
 * mask so two people can pull the same particle without losing either impulse. */
static void gpu_map_weak_tethers(void){
    for(int i=0;i<MAX_PLAYERS;i++){
        WeakTetherCoupling *c=&weakTethers[i];if(!c->active||!weak_tether_enabled(i))continue;
        for(int k=0;k<c->count;k++){
            ptrdiff_t pool=c->corner[k]-particles_pool;if(pool<0||pool>=particle_pool_count)continue;
            int id=gpuPhysics.pool_to_compact[pool];if(id<0||id>=gpuPhysics.compact_count)continue;
            int owner=gpuPhysics.tether_stage[id];
            gpuPhysics.tether_stage[id]=(owner>=64?owner:owner+1)|((1<<i)<<6);
        }
    }
}

static bool gpu_pack_partial_embeddings(void) {
    size_t nodes = (size_t)vgsHierarchy.node_count;
    if (!nodes) {
        gpuPhysics.partial_words = 0;
        gpuPhysics.partial_relation_count = 0;
        gpuPhysics.partial_constraint_capacity = 0;
        gpuPhysics.partial_global_job_count = 0;
        gpuPhysics.partial_global_job_start = 0;
        return true;
    }
    size_t relations = 0, chunks = 0;
    for (size_t i = 0; i < nodes; ++i) {
        const VgsHierarchyNode *node = &vgsHierarchy.nodes[i];
        if (!node->partial_coarsenable) continue;
        relations += (size_t)node->embedding_count;
        chunks += ((size_t)node->embedding_count + GPU_PARTIAL_WELD_CHUNK - 1u) /
                  GPU_PARTIAL_WELD_CHUNK;
    }
    size_t particles = (size_t)gpuPhysics.compact_count;
    size_t words = nodes * GPU_PARTIAL_NODE_WORDS + relations * GPU_PARTIAL_REL_WORDS +
                   particles + 1u + relations * 3u + 1u + chunks + particles * 2u;
    if (words > UINT32_MAX || relations > UINT32_MAX || chunks > UINT32_MAX ||
        !gpu_resize_array((void **)&gpuPhysics.partial_stage, words ? words : 1u,
                          sizeof(uint32_t))) return false;
    gpuPhysics.partial_words = words;
    gpuPhysics.partial_relation_count = (uint32_t)relations;
    gpuPhysics.partial_constraint_capacity = (uint32_t)chunks;
    gpuPhysics.partial_global_job_count = 0;
    memset(gpuPhysics.partial_level_job_count, 0,
           sizeof(gpuPhysics.partial_level_job_count));
    memset(gpuPhysics.partial_stage, 0, (words ? words : 1u) * sizeof(uint32_t));
    size_t relation_base = nodes * GPU_PARTIAL_NODE_WORDS;
    size_t offset_base = relation_base + relations * GPU_PARTIAL_REL_WORDS;
    size_t incidence_base = offset_base + particles + 1u;
    uint32_t *offset = gpuPhysics.partial_stage + offset_base;
    uint32_t relation_id = 0;
    for (size_t i = 0; i < nodes; ++i) {
        const VgsHierarchyNode *node = &vgsHierarchy.nodes[i];
        uint32_t *dst = gpuPhysics.partial_stage + i * GPU_PARTIAL_NODE_WORDS;
        dst[0] = relation_id;
        if (!node->partial_coarsenable) continue;
        dst[1] = (uint32_t)node->embedding_count;
        dst[2] = node->embedding_rank;
        dst[3] = gpu_float_word(node->occupied_fraction);
        float diagonal[8] = {0}, sum = 0.0f;
        for (int n = 0; n < node->embedding_count; ++n) {
            const VgsEmbeddingRelation *rel =
                &vgsHierarchy.embedding_relations[node->embedding_begin + n];
            for (int a = 0; a < node->embedding_rank; ++a)
                diagonal[a] += rel->mass * rel->refine[a] * rel->refine[a];
        }
        for (int a = 0; a < node->embedding_rank; ++a) sum += diagonal[a];
        for (int a = 0; a < node->embedding_rank; ++a)
            dst[4 + a] = gpu_float_word(sum > VGS_EPS ? diagonal[a] / sum : 0.0f);
        for (int c = 0; c < 8; ++c) for (int a = 0; a < 8; ++a) {
            dst[12 + c * 8 + a] = gpu_float_word(node->cage_from_anchor[c][a]);
            dst[76 + a * 8 + c] = gpu_float_word(node->anchor_from_cage[a][c]);
        }
        // Counting sort keeps each region's rows together without duplicating
        // particles that lie on an immediate-child boundary.
        uint32_t region_count[256] = {0}, region_next[256];
        for (int n = 0; n < node->embedding_count; ++n) {
            uint8_t mask = vgsHierarchy.embedding_relations[
                node->embedding_begin + n].immediate_child_mask;
            if (!mask) return false;
            ++region_count[mask];
        }
        uint32_t region_offset = 0;
        for (int mask = 0; mask < 256; ++mask) {
            region_next[mask] = region_offset;
            region_offset += region_count[mask];
        }
        for (int n = 0; n < node->embedding_count; ++n) {
            const VgsEmbeddingRelation *rel =
                &vgsHierarchy.embedding_relations[node->embedding_begin + n];
            ptrdiff_t pool = rel->particle - particles_pool;
            if (pool < 0 || pool >= particle_pool_count) return false;
            int compact = gpuPhysics.pool_to_compact[pool];
            if (compact < 0 || (size_t)compact >= particles) return false;
            uint32_t *record = gpuPhysics.partial_stage + relation_base +
                (size_t)(relation_id + region_next[rel->immediate_child_mask]++) *
                GPU_PARTIAL_REL_WORDS;
            record[0] = (uint32_t)compact;
            record[1] = (uint32_t)i;
            record[2] = gpu_float_word(rel->mass);
            record[3] = rel->immediate_child_mask;
            for (int a = 0; a < 8; ++a) {
                record[4 + a] = gpu_float_word(rel->refine[a]);
                record[12 + a] = gpu_float_word(rel->coarsen[a]);
            }
            offset[compact + 1]++;
        }
        relation_id += (uint32_t)node->embedding_count;
    }
    for (size_t p = 1; p <= particles; ++p) offset[p] += offset[p - 1];
    uint32_t *cursor = calloc(particles ? particles : 1u, sizeof(uint32_t));
    if (!cursor) return false;
    for (uint32_t r = 0; r < relation_id; ++r) {
        uint32_t compact = gpuPhysics.partial_stage[relation_base +
                            (size_t)r * GPU_PARTIAL_REL_WORDS];
        gpuPhysics.partial_stage[incidence_base + offset[compact] + cursor[compact]++] = r;
    }
    free(cursor);
    size_t jobs_base = incidence_base + relations;
    uint32_t job_count = 0;
    uint8_t *seen = calloc(particles ? particles : 1u, 1);
    if (!seen) return false;
    for (int body_id = 0; body_id < amrBodyCount; ++body_id) {
        const AmrBody *body = &amrBodies[body_id];
        if (!body->valid) continue;
        for (int level = 0; level < body->levels && level < 8; ++level) {
            uint32_t first = job_count;
            memset(seen, 0, particles);
            for (int node_id = body->level_start[level];
                 node_id < body->level_start[level] + body->level_count[level];
                 ++node_id) {
                if (node_id < 0 || (size_t)node_id >= nodes) continue;
                uint32_t *meta = gpuPhysics.partial_stage +
                                 (size_t)node_id * GPU_PARTIAL_NODE_WORDS;
                for (uint32_t n = 0; n < meta[1]; ++n) {
                    uint32_t id = gpuPhysics.partial_stage[relation_base +
                                  (size_t)(meta[0] + n) * GPU_PARTIAL_REL_WORDS];
                    if (!seen[id]) {
                        seen[id] = 1;
                        gpuPhysics.partial_stage[jobs_base + job_count++] = id;
                    }
                }
            }
            uint32_t count = job_count - first;
            gpuPhysics.partial_level_job_count[body_id][level] = count;
            for (int node_id = body->level_start[level];
                 node_id < body->level_start[level] + body->level_count[level];
                 ++node_id) {
                if (node_id < 0 || (size_t)node_id >= nodes) continue;
                uint32_t *meta = gpuPhysics.partial_stage +
                                 (size_t)node_id * GPU_PARTIAL_NODE_WORDS;
                meta[140] = first;
                meta[141] = count;
            }
        }
    }
    uint32_t global_start = job_count;
    memset(seen, 0, particles);
    for (uint32_t r = 0; r < relation_id; ++r) {
        uint32_t id = gpuPhysics.partial_stage[relation_base +
                      (size_t)r * GPU_PARTIAL_REL_WORDS];
        if (!seen[id]) {
            seen[id] = 1;
            gpuPhysics.partial_stage[jobs_base + job_count++] = id;
        }
    }
    free(seen);
    gpuPhysics.partial_global_job_count = job_count - global_start;
    gpuPhysics.partial_global_job_start = global_start;
    size_t mask_base = jobs_base + job_count + 1u;
    gpuPhysics.partial_mask_base = mask_base;
    uint32_t chunk_id = 0;
    for (size_t i = 0; i < nodes; ++i) {
        uint32_t *meta = gpuPhysics.partial_stage + i * GPU_PARTIAL_NODE_WORDS;
        meta[142] = chunk_id;
        meta[143] = (meta[1] + GPU_PARTIAL_WELD_CHUNK - 1u) /
                    GPU_PARTIAL_WELD_CHUNK;
        for (uint32_t c = 0; c < meta[143]; ++c) {
            uint32_t mask = 0;
            for (uint32_t n = c * GPU_PARTIAL_WELD_CHUNK;
                 n < meta[1] && n < (c + 1u) * GPU_PARTIAL_WELD_CHUNK; ++n)
                mask |= gpuPhysics.partial_stage[relation_base +
                    (size_t)(meta[0] + n) * GPU_PARTIAL_REL_WORDS + 3u];
            gpuPhysics.partial_stage[mask_base + chunk_id++] = mask;
        }
    }
    // One deterministic owner per unique fine particle.  The full-node 27-point
    // grid has only one canonical particle per point and cannot cover duplicate
    // corners from distinct fine voxels.
    size_t owner_base = mask_base + chunk_id;
    gpuPhysics.partial_stage[mask_base - 1u] = (uint32_t)owner_base;
    uint32_t *owner = gpuPhysics.partial_stage + owner_base;
    for (size_t p = 0; p < particles; ++p) owner[p * 2u] = UINT32_MAX;
    // Ownerless particles keep their classic solver membership during compaction.
    // Owned particles use this word for their leaf corner instead.
    for (int i = 0; i < sim_particle_count; ++i)
        owner[(size_t)gpuPhysics.sim_ids[i] * 2u + 1u] |= 1u;
    for (int i = 0; i < gpuPhysics.collision_count; ++i)
        owner[(size_t)gpuPhysics.collision_ids[i] * 2u + 1u] |= 2u;
    for (int body_id = 0; body_id < amrBodyCount; ++body_id) {
        const AmrBody *body = &amrBodies[body_id];
        if (!body->valid || body->lifecycle != AMR_BODY_ACTIVE) continue;
        for (int slot = 0; slot < body->leaf_capacity; ++slot) {
            int world = body->leaf_voxel_ids[slot];
            if (world < 0 || world >= voxel_count) continue;
            int leaf_stage = gpuPhysics.world_to_dynamic[world];
            if (leaf_stage < 0) return false;
            for (int corner = 0; corner < 8; ++corner) {
                ptrdiff_t pool = voxels[world].particles[corner] - particles_pool;
                if (pool < 0 || pool >= particle_pool_count) return false;
                int id = gpuPhysics.pool_to_compact[pool];
                if (id < 0 || (size_t)id >= particles) return false;
                if (owner[(size_t)id * 2u] == UINT32_MAX) {
                    owner[(size_t)id * 2u] = (uint32_t)leaf_stage;
                    owner[(size_t)id * 2u + 1u] = (uint32_t)corner;
                }
            }
        }
    }
    gpuPhysics.partial_words = owner_base + particles * 2u;
    return relation_id == gpuPhysics.partial_relation_count && chunk_id == chunks &&
           gpuPhysics.partial_words <= words;
}

static bool gpu_pack_world(void) {
    int dynamic_count = 0;
    for (int i = 0; i < voxel_count; ++i) if (voxels[i].simulate) dynamic_count++;
    size_t maximum_references = (size_t)sim_particle_count + (size_t)dynamic_count * 8u;
    if (maximum_references > (size_t)particle_pool_count) maximum_references = (size_t)particle_pool_count;
    size_t cpu_free_slots = (size_t)free_particle_count + (size_t)(MAX_PARTICLES - particle_pool_count);
    size_t possible_clones = (size_t)dynamic_count * 8u;
    if (possible_clones > cpu_free_slots) possible_clones = cpu_free_slots;
    size_t slot_capacity = maximum_references + possible_clones;
    if (slot_capacity > (size_t)MAX_PARTICLES) slot_capacity = MAX_PARTICLES;
    if (!gpu_stage_reserve(slot_capacity, slot_capacity,
                           (size_t)dynamic_count + (size_t)vgsHierarchy.node_count)) return false;
    if (!gpuPhysics.world_to_dynamic) {
        gpuPhysics.world_to_dynamic = malloc((size_t)MAX_VOXELS * sizeof(*gpuPhysics.world_to_dynamic));
        if (!gpuPhysics.world_to_dynamic) return false;
    }
    if (voxel_count > 0) memset(gpuPhysics.world_to_dynamic, 0xff,
                                (size_t)voxel_count * sizeof(*gpuPhysics.world_to_dynamic));
    if (!gpuPhysics.pool_to_compact) {
        gpuPhysics.pool_to_compact = malloc((size_t)MAX_PARTICLES * sizeof(*gpuPhysics.pool_to_compact));
        if (!gpuPhysics.pool_to_compact) return false;
    }
    if (particle_pool_count > 0) memset(gpuPhysics.pool_to_compact, 0xff, (size_t)particle_pool_count * sizeof(*gpuPhysics.pool_to_compact));
    gpuPhysics.compact_count = 0;

    for (int i = 0; i < sim_particle_count; ++i) {
        int id = gpu_add_particle(sim_particles[i]);
        if (id < 0) return false;
        gpuPhysics.sim_ids[i] = (uint32_t)id;
    }
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (!v->simulate) continue;
        for (int c = 0; c < 8; ++c) if (gpu_add_particle(v->particles[c]) < 0) return false;
    }

    gpuPhysics.uploaded_particle_count = gpuPhysics.compact_count;
    gpuPhysics.particle_slot_capacity = (int)slot_capacity;
    gpuPhysics.sim_slot_capacity = (int)slot_capacity;
    gpuPhysics.collision_count = 0;
    for (int i = 0; i < collision_particle_count; ++i) {
        Particle *particle = collision_particles[i];
        if (!particle) continue;
        ptrdiff_t pool_id = particle - particles_pool;
        if (pool_id < 0 || pool_id >= particle_pool_count) continue;
        int compact_id = gpuPhysics.pool_to_compact[pool_id];
        if (compact_id < 0 || compact_id >= gpuPhysics.compact_count) continue;
        gpuPhysics.collision_ids[gpuPhysics.collision_count++] = (uint32_t)compact_id;
    }
    for (int i = 0; i < gpuPhysics.compact_count; ++i) {
        Particle *p = gpuPhysics.compact_to_particle[i];
        gpuPhysics.refcount_stage[i] = p ? p->refcount : 0;
        ptrdiff_t pool_id = p ? p - particles_pool : -1;
        bool potential_shell = pool_id >= 0 && pool_id < particle_pool_count &&
                               collision_particle_shell_refs[pool_id] > 0;
        gpuPhysics.clone_parent_stage[i] = potential_shell ? -1 : INT_MAX;
    }
    for (int i = gpuPhysics.compact_count; i < gpuPhysics.particle_slot_capacity; ++i) {
        gpuPhysics.compact_to_particle[i] = NULL;
        gpuPhysics.refcount_stage[i] = 0;
        gpuPhysics.clone_parent_stage[i] = INT_MAX;
    }
    for (int i = 0; i < gpuPhysics.collision_count; ++i) {
        uint32_t id = gpuPhysics.collision_ids[i];
        if (id < (uint32_t)gpuPhysics.particle_slot_capacity)
            gpuPhysics.clone_parent_stage[id] |= INT_MIN;
    }
    gpuPhysics.control_stage = (GpuControlState){
        gpuPhysics.compact_count, sim_particle_count, gpuPhysics.particle_slot_capacity, 0
    };
    if (getenv("FPS_COLLISION_DIAGNOSTICS")) {
        fprintf(stderr, "collision-pack sim=%d collision=%d particles=%d capacity=%d\n",
                sim_particle_count, gpuPhysics.collision_count,
                gpuPhysics.compact_count, gpuPhysics.sim_slot_capacity);
    }

    gpuPhysics.dynamic_voxel_count = 0;
    gpuPhysics.has_external_voxels = false;
    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (!v->simulate) continue;
        int dynamic_id = gpuPhysics.dynamic_voxel_count++;
        gpuPhysics.compact_to_voxel[dynamic_id] = i;
        gpuPhysics.world_to_dynamic[i] = dynamic_id;
        GpuVoxelState *g = &gpuPhysics.voxel_stage[dynamic_id];
        memset(g, 0, sizeof(*g));
        Vector3 shape=v->rest_dimensions;
        if(shape.x<=0||shape.y<=0||shape.z<=0)shape=(Vector3){v->rest_edge,v->rest_edge,v->rest_edge};
        g->rest_shape[0]=shape.x;g->rest_shape[1]=shape.y;g->rest_shape[2]=shape.z;g->rest_shape[3]=v->golemOwned?.05f:VGS_BETA;
        for (int c = 0; c < 8; ++c) {
            g->particle[c] = UINT32_MAX;
            if (v->particles[c]) {
                ptrdiff_t pool_id = v->particles[c] - particles_pool;
                if (pool_id >= 0 && pool_id < particle_pool_count) {
                    int mapped = gpuPhysics.pool_to_compact[pool_id];
                    if (mapped >= 0) g->particle[c] = (uint32_t)mapped;
                }
            }
        }
        g->pos_rest_edge[0] = v->pos.x; g->pos_rest_edge[1] = v->pos.y; g->pos_rest_edge[2] = v->pos.z; g->pos_rest_edge[3] = v->rest_edge;
        g->velocity_rest_volume[0] = v->vel.x; g->velocity_rest_volume[1] = v->vel.y;
        g->velocity_rest_volume[2] = v->vel.z; g->velocity_rest_volume[3] = v->rest_volume;
        // Adaptive Metal keeps fracture state and tree activity independent:
        // flags.x is intact VGS state and flags.w is active DOF state.
        g->flags[0] = (v->sleeping || !v->vgs_active) ? 0 : 1;
        g->flags[1] = v->isBullet ? 1 : 0;
        // Both solid materials use the same collision, fracture and tether kernels.
        g->flags[2] = voxel_type_is_solid(v->type) ? 0 : v->type;
        g->flags[3] = v->simulate_dofs ? 1 : 0;
        VoxelWorldBounds bounds;
        voxel_world_bounds(v, &bounds);
        g->bounds_min[0] = bounds.minx; g->bounds_min[1] = bounds.miny; g->bounds_min[2] = bounds.minz;
        g->bounds_max[0] = bounds.maxx; g->bounds_max[1] = bounds.maxy; g->bounds_max[2] = bounds.maxz;
        g->bounds_min[3] = (float)v->wake_timer;
        g->bounds_max[3] = (float)v->wake_timer;
        g->lifecycle[0] = (uint32_t)((v->skipCollisionVelocityFrames > 0) ? v->skipCollisionVelocityFrames : 0);
        g->lifecycle[1] = v->wake_source ? 1u : 0u;
        g->lifecycle[2] = gpu_glued_face_mask(v) | (v->glueEligible ? 0x80000000u : 0u);
        g->lifecycle[3] = ((uint32_t)v->orig_min_gx & 1u) |
                         (((uint32_t)v->orig_min_gy & 1u) << 1) |
                         (((uint32_t)v->orig_min_gz & 1u) << 2) |
                         ((uint32_t)VGS_OCCUPANCY_FULL << GPU_AMR_META_OCCUPANCY_SHIFT) |
                         (0xffu << GPU_AMR_META_REAL_MASK_SHIFT);
        if (v->type == VOXEL_TYPE_STRUCTURAL) g->lifecycle[3] |= GPU_AMR_META_STRUCTURAL;
        if(v->reinforced)g->lifecycle[3]|=0x40000000u;
        if (v->goliathProjectile || clarity_is_remains(v->identity)) g->lifecycle[3] |= 0x80000000u;
        if (!vgsHierarchy.node_count) continue;
        if (v->amr_body_id >= 0) g->lifecycle[3] |= GPU_AMR_META_BODY_MEMBER;
        else gpuPhysics.has_external_voxels = true;
        GpuAmrState *history = &gpuPhysics.amr_state_stage[dynamic_id];
        memset(history, 0, sizeof(*history));
        uint32_t no_parent = UINT32_MAX;
        memcpy(&history->latest[7], &no_parent, sizeof(no_parent));
        if (v->amr_body_id >= 0 && i < vgsHierarchy.leaf_history_capacity) {
            memcpy(history->latest, vgsHierarchy.leaf_history[i].latest,
                   sizeof(vgsHierarchy.leaf_history[i].latest));
            memcpy(history->previous, vgsHierarchy.leaf_history[i].previous,
                   sizeof(vgsHierarchy.leaf_history[i].previous));
            history->latest[6] = vgsHierarchy.leaf_history[i].curvature;
        }
    }

    gpuPhysics.hierarchy_node_count = vgsHierarchy.node_count;
    for (int i = 0; i < vgsHierarchy.node_count; ++i) {
        VgsHierarchyNode *node = &vgsHierarchy.nodes[i];
        GpuVoxelState *g = &gpuPhysics.voxel_stage[gpuPhysics.dynamic_voxel_count + i];
        memset(g, 0, sizeof(*g));
        bool body_active = node->body_id < 0 ||
            (node->body_id < amrBodyCount && amrBodies[node->body_id].valid &&
             amrBodies[node->body_id].lifecycle == AMR_BODY_ACTIVE);
        g->flags[0] = node->vgs_enabled && body_active ? 1 : 0;
        g->flags[2] = body_active ? 0 : 1;
        g->flags[3] = node->active && body_active ? 1 : 0;
        uint32_t parent_stage = node->parent >= 0
            ? (uint32_t)(gpuPhysics.dynamic_voxel_count + node->parent) : UINT32_MAX;
        memcpy(&g->pos_rest_edge[0], &parent_stage, sizeof(parent_stage));
        // Hierarchy stages store the parent in x and their body's density in y.
        g->pos_rest_edge[1] = node->body_id >= 0 && node->body_id < amrBodyCount &&
                              amrBodies[node->body_id].mass_density > 0.0f
            ? amrBodies[node->body_id].mass_density : vgsHierarchy.mass_density;
        g->pos_rest_edge[3] = node->rest_edge;
        for (int axis = 0; axis < 3; ++axis) g->rest_shape[axis] = node->rest_edge;
        g->rest_shape[3] = VGS_BETA;
        g->velocity_rest_volume[3] = node->rest_volume;
        for (int c = 0; c < 8; ++c) {
            Particle *p = node->particles[c];
            int mapped = p ? gpuPhysics.pool_to_compact[p - particles_pool] : -1;
            g->particle[c] = mapped >= 0 ? (uint32_t)mapped : UINT32_MAX;
            int child = node->children[c];
            uint32_t child_stage = child == VGS_CHILD_EMPTY ? UINT32_MAX : child >= 0
                ? (uint32_t)(gpuPhysics.dynamic_voxel_count + child)
                : (uint32_t)gpuPhysics.world_to_dynamic[-child - 1];
            memcpy(c < 4 ? &g->bounds_min[c] : &g->bounds_max[c - 4],
                   &child_stage, sizeof(child_stage));
        }
        g->lifecycle[3] = GPU_AMR_META_BODY_MEMBER |
                          (node->material_mask == VGS_MATERIAL_STRUCTURAL ? GPU_AMR_META_STRUCTURAL : 0u) |
                          (node->material_mask == VGS_MATERIAL_MIXED ? GPU_AMR_META_MIXED : 0u) |
                          (node->refinement_floor ? GPU_AMR_META_REFINEMENT_FLOOR : 0u) |
                          ((uint32_t)node->occupancy << GPU_AMR_META_OCCUPANCY_SHIFT) |
                          (node->force_refined ? GPU_AMR_META_FORCE_REFINED : 0u) |
                          (node->partial_coarsenable ? GPU_AMR_META_PARTIAL_EMBEDDED : 0u) |
                          ((uint32_t)node->real_corner_mask << GPU_AMR_META_REAL_MASK_SHIFT);
        GpuAmrState *history =
            &gpuPhysics.amr_state_stage[gpuPhysics.dynamic_voxel_count + i];
        memset(history, 0, sizeof(*history));
        if (vgsHierarchy.node_history) {
            memcpy(history->latest, vgsHierarchy.node_history[i].latest,
                   sizeof(vgsHierarchy.node_history[i].latest));
            memcpy(history->previous, vgsHierarchy.node_history[i].previous,
                   sizeof(vgsHierarchy.node_history[i].previous));
            history->latest[6] = vgsHierarchy.node_history[i].curvature;
        }
        memcpy(&history->latest[7], &parent_stage, sizeof(parent_stage));
        int root_node = amr_root_node_for_body(node->body_id);
        uint32_t root_stage = root_node >= 0
            ? (uint32_t)(gpuPhysics.dynamic_voxel_count + root_node) : UINT32_MAX;
        memcpy(&history->previous[6], &root_stage, sizeof(root_stage));
    }
    // Root nodes form a compact linked list for GPU forest traversal.  This
    // avoids a new buffer and lets every external or terminal shape cull once
    // against each AMR body rather than assuming node zero is the only root.
    for (int body_id = 0; body_id < amrBodyCount; ++body_id) {
        AmrBody *body = &amrBodies[body_id];
        if (!body->valid || body->root_node < 0) continue;
        uint32_t next_root = UINT32_MAX;
        for (int next = body_id + 1; next < amrBodyCount; ++next) {
            if (amrBodies[next].valid && amrBodies[next].root_node >= 0) {
                next_root = (uint32_t)(gpuPhysics.dynamic_voxel_count +
                                       amrBodies[next].root_node);
                break;
            }
        }
        gpuPhysics.voxel_stage[gpuPhysics.dynamic_voxel_count + body->root_node]
            .lifecycle[0] = next_root;
    }
    for (int i = 0; i < vgsHierarchy.node_count; ++i) {
        uint32_t parent_stage = (uint32_t)(gpuPhysics.dynamic_voxel_count + i);
        for (int c = 0; c < 8; ++c) {
            int child = vgsHierarchy.nodes[i].children[c];
            if (child >= 0 || child == VGS_CHILD_EMPTY) continue;
            int dynamic_id = gpuPhysics.world_to_dynamic[-child - 1];
            if (dynamic_id >= 0)
                memcpy(&gpuPhysics.amr_state_stage[dynamic_id].latest[7],
                       &parent_stage, sizeof(parent_stage));
        }
    }
    for (int dynamic_id = 0; vgsHierarchy.node_count && dynamic_id < gpuPhysics.dynamic_voxel_count; ++dynamic_id) {
        int world = gpuPhysics.compact_to_voxel[dynamic_id];
        int root_node = amr_root_node_for_body(voxels[world].amr_body_id);
        uint32_t root_stage = root_node >= 0
            ? (uint32_t)(gpuPhysics.dynamic_voxel_count + root_node) : UINT32_MAX;
        memcpy(&gpuPhysics.amr_state_stage[dynamic_id].previous[6],
               &root_stage, sizeof(root_stage));
    }

    if (!gpu_pack_partial_embeddings()) return false;

    // The dispatch list is compact even though the voxel array remains stable
    // for collision, rendering, and parent/child index references.
    gpuPhysics.constraint_count = 0;
    for (int i = 0; vgsHierarchy.node_count && i < gpuPhysics.dynamic_voxel_count; ++i) {
        Voxel *v = &voxels[gpuPhysics.compact_to_voxel[i]];
        if (v->sleeping || !v->vgs_active || !v->simulate_dofs || v->isBullet || !voxel_type_is_solid(v->type)) continue;
        gpuPhysics.constraint_stage[gpuPhysics.constraint_count++] =
            (GpuConstraintState){0u, (uint32_t)i, 0u, 0u};
    }
    for (int i = 0; i < vgsHierarchy.node_count; ++i) {
        if (!vgs_node_constraints_enabled(&vgsHierarchy.nodes[i])) continue;
        gpuPhysics.constraint_stage[gpuPhysics.constraint_count++] =
            (GpuConstraintState){0u, (uint32_t)(gpuPhysics.dynamic_voxel_count + i), 0u, 0u};
        uint32_t mask = vgsHierarchy.adaptive ? vgs_terminal_child_mask(&vgsHierarchy.nodes[i]) :
            vgs_enabled_child_mask(&vgsHierarchy.nodes[i]);
        if (vgsHierarchy.nodes[i].partial_coarsenable) {
            const VgsHierarchyNode *node = &vgsHierarchy.nodes[i];
            if (mask) {
                const uint32_t *meta = gpuPhysics.partial_stage +
                                       (size_t)i * GPU_PARTIAL_NODE_WORDS;
                const uint32_t *chunk_masks = gpuPhysics.partial_stage +
                    gpuPhysics.partial_mask_base;
                for (int begin = 0; begin < node->embedding_count;
                     begin += GPU_PARTIAL_WELD_CHUNK) {
                    if (!(chunk_masks[meta[142] + begin / GPU_PARTIAL_WELD_CHUNK] & mask))
                        continue;
                    gpuPhysics.constraint_stage[gpuPhysics.constraint_count++] =
                        (GpuConstraintState){3u,
                            (uint32_t)(gpuPhysics.dynamic_voxel_count + i),
                            (uint32_t)begin, 0u};
                }
            }
            continue;
        }
        if (!mask) continue;
        gpuPhysics.constraint_stage[gpuPhysics.constraint_count++] =
            (GpuConstraintState){!vgsHierarchy.adaptive && mask == 0xffu ? 2u : 1u,
                                 (uint32_t)(gpuPhysics.dynamic_voxel_count + i), mask, 0u};
    }

    for (int dynamic_id = 0; dynamic_id < gpuPhysics.dynamic_voxel_count; ++dynamic_id) {
        int world_id = gpuPhysics.compact_to_voxel[dynamic_id];
        Voxel *v = &voxels[world_id];
        GpuTopologyState *a = &gpuPhysics.topology_stage[dynamic_id * 2];
        GpuTopologyState *b = &gpuPhysics.topology_stage[dynamic_id * 2 + 1];
        for (int face = 0; face < 6; ++face) {
            int neighbor_world = collisionVoxelGlueNeighbors[world_id][face];
            if (neighbor_world < 0) {
                neighbor_world = table_get(v->gx + face_offsets[face][0],
                                           v->gy + face_offsets[face][1],
                                           v->gz + face_offsets[face][2]);
            }
            int neighbor_dynamic = (neighbor_world >= 0 && neighbor_world < voxel_count)
                ? gpuPhysics.world_to_dynamic[neighbor_world] : -1;
            if (face < 4) a->value[face] = neighbor_dynamic;
            else b->value[face - 4] = neighbor_dynamic;
        }
        b->value[2] = dynamic_id;
        b->value[3] = world_id;
    }

    for (int i = 0; i < voxel_count; ++i) {
        Voxel *v = &voxels[i];
        if (!v->simulate || !voxel_type_is_solid(v->type) || v->isBullet || !v->vgs_active || tetherTag[i] <= 0) continue;
        int player = tetherTag[i] - 1;
        if(weak_tether_enabled(player))continue;
        if (player < 0 || player >= MAX_COMBATANTS) continue;
        bool gold = players[player].goldTetherHolding;
        int tether_face = players[player].tetherFace;
        if (tether_face < 0 || tether_face >= 6) {
            Vector3 delta = v_sub(tetherTargetByPlayer[player], v->pos);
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
        for (int c = 0; c < (gold ? VOXEL_CORNER_COUNT : 4); ++c) {
            int corner = gold ? c : face_corner_indices[tether_face][c];
            ptrdiff_t pool_id = v->particles[corner] - particles_pool;
            if (pool_id < 0 || pool_id >= particle_pool_count) continue;
            int id = gpuPhysics.pool_to_compact[pool_id];
            if (id < 0 || gpuPhysics.tether_stage[id] >= 0) continue;
            gpuPhysics.tether_stage[id] = gold ? player + MAX_COMBATANTS : player;
        }
    }
    // Tether owner 8 protects a released voxel group without applying tether force.
    if (goldReleaseGraceActiveCount > 0) {
        for (int i = 0; i < voxel_count; ++i) {
            Voxel *v = &voxels[i];
            if (goldReleaseGraceFrames[i] == 0 || !v->simulate || !v->vgs_active) continue;
            for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                if (!v->particles[c]) continue;
                ptrdiff_t pool_id = v->particles[c] - particles_pool;
                if (pool_id < 0 || pool_id >= particle_pool_count) continue;
                int id = gpuPhysics.pool_to_compact[pool_id];
                if (id >= 0 && gpuPhysics.tether_stage[id] < 0) gpuPhysics.tether_stage[id] = 2 * MAX_COMBATANTS;
            }
        }
    }
    gpu_map_weak_tethers();
    // velocity.w carries a stable compact particle anchor for each connected island.
    static int periodicAnchor[MAX_VOXELS];
    for(int i=0;i<voxel_count;i++)periodicAnchor[i]=-1;
    for(int id=0;id<gpuPhysics.compact_count;id++) {
        int g=gpuPhysics.compact_to_particle[id]->collision_group;
        if(g>=0 && g<voxel_count && (periodicAnchor[g]<0 || gpuPhysics.compact_to_particle[id]->inv_mass==0))periodicAnchor[g]=id;
    }
    for(int id=0;id<gpuPhysics.compact_count;id++) {
        int g=gpuPhysics.compact_to_particle[id]->collision_group;
        gpuPhysics.particle_stage[id].velocity[3]=(float)(g>=0 && g<voxel_count?periodicAnchor[g]:id);
    }

    gpuPhysics.amr_control_stage = (GpuAmrControl){
        .constraint_count = (uint32_t)gpuPhysics.constraint_count,
        .topology_generation = (uint32_t)vgsHierarchy.topology_generation,
        .hierarchy_count = (uint32_t)gpuPhysics.hierarchy_node_count,
        .total_stage_count = (uint32_t)(gpuPhysics.dynamic_voxel_count +
                                        gpuPhysics.hierarchy_node_count),
        .levels = (uint32_t)vgsHierarchy.levels,
        .sample_count = (uint32_t)vgsHierarchy.sample_count,
        .particle_capacity = (uint32_t)gpuPhysics.particle_slot_capacity,
        .constraint_capacity = gpuPhysics.hierarchy_node_count ? (uint32_t)((gpuPhysics.dynamic_voxel_count +
                                           gpuPhysics.hierarchy_node_count) * 2u +
                                          gpuPhysics.partial_constraint_capacity) : 0u,
        .curvature_threshold = VGS_ADAPTIVE_CURVATURE_THRESHOLD,
        .threshold_factor = (float)VGS_ADAPTIVE_THRESHOLD_LEVEL_FACTOR,
        .deformation_coarse_fraction = vgsAdaptiveDeformationCoarseFraction,
        .deformation_fine_fraction = vgsAdaptiveDeformationFineFraction,
        .mass_density = vgsHierarchy.mass_density,
        .total_refine_count = vgsHierarchy.refine_count,
        .total_coarsen_count = vgsHierarchy.coarsen_count
    };
    gpuPhysics.amr_control_stage.padding[0] = gpuPhysics.partial_relation_count;
    gpuPhysics.amr_control_stage.padding[1] = (uint32_t)gpuPhysics.compact_count;
    gpuPhysics.amr_control_stage.padding[2] = gpuPhysics.partial_global_job_start;
    gpuPhysics.amr_control_stage.padding[3] = gpuPhysics.partial_global_job_count;
    gpuPhysics.aabb_control_stage = (GpuAabbControl){
        .total_stage_count = (uint32_t)(gpuPhysics.dynamic_voxel_count +
                                        gpuPhysics.hierarchy_node_count),
        .enabled = gpu_aabb_collisions_enabled() ? 1u : 0u,
        .mode = gpu_aabb_collision_mode()
    };
    gpuPhysics.hierarchy_generation = vgsHierarchy.topology_generation;
    return true;
}

static uint32_t gpu_static_hash_coord(int x, int y, int z) {
    uint32_t h = (uint32_t)x * 73856093u;
    h ^= (uint32_t)y * 19349663u;
    h ^= (uint32_t)z * 83492791u;
    return h & (HASH_SIZE - 1u);
}

static float gpu_int_bits_as_float(int value) {
    uint32_t bits = (uint32_t)value;
    float result;
    memcpy(&result, &bits, sizeof(result));
    return result;
}

static void gpu_fill_static_patch(GpuStaticCollider *collider, const Patch *patch,
                                  int patch_index, int next) {
    memset(collider, 0, sizeof(*collider));
    float plane = (float)(patch->layer + (patch->positive ? 1 : 0)) * VOXEL_SIZE;
    float min_i = (float)patch->i0 * VOXEL_SIZE;
    float max_i = (float)(patch->i0 + patch->di) * VOXEL_SIZE;
    float min_j = (float)patch->j0 * VOXEL_SIZE;
    float max_j = (float)(patch->j0 + patch->dj) * VOXEL_SIZE;
    if (patch->plane == 0) {
        collider->center[2] = patch->positive ? 1.0f : -1.0f;
        collider->bounds_min[0] = min_i; collider->bounds_max[0] = max_i;
        collider->bounds_min[1] = min_j; collider->bounds_max[1] = max_j;
        collider->bounds_min[2] = collider->bounds_max[2] = plane;
    } else if (patch->plane == 1) {
        collider->center[1] = patch->positive ? 1.0f : -1.0f;
        collider->bounds_min[0] = min_i; collider->bounds_max[0] = max_i;
        collider->bounds_min[2] = min_j; collider->bounds_max[2] = max_j;
        collider->bounds_min[1] = collider->bounds_max[1] = plane;
    } else {
        collider->center[0] = patch->positive ? 1.0f : -1.0f;
        collider->bounds_min[1] = min_i; collider->bounds_max[1] = max_i;
        collider->bounds_min[2] = min_j; collider->bounds_max[2] = max_j;
        collider->bounds_min[0] = collider->bounds_max[0] = plane;
    }
    collider->center[3] = gpu_int_bits_as_float(next);
    collider->bounds_min[3] = gpu_int_bits_as_float(patch_index);
}

#include "gpu_static_cache.inc"

static bool gpu_rebuild_static_cells_legacy(void) {
    bool use_surface_cache = getenv("FPS_COLLISION_STATIC_LEGACY") == NULL;
    if (use_surface_cache && !ensure_static_surface_cache()) return false;
    if (!gpuPhysics.static_stage) {
        gpuPhysics.static_stage = malloc((size_t)HASH_SIZE * sizeof(*gpuPhysics.static_stage));
        if (!gpuPhysics.static_stage) return false;
    }
    for (int i = 0; i < HASH_SIZE; ++i) {
        gpuPhysics.static_stage[i].value[0] = 0;
        gpuPhysics.static_stage[i].value[1] = 0;
        gpuPhysics.static_stage[i].value[2] = 0;
        gpuPhysics.static_stage[i].value[3] = -1;
    }
    int static_voxel_count = 0;
    for (int i = 0; i < voxel_count; ++i) if (!voxels[i].simulate) static_voxel_count++;
    size_t required = (use_surface_cache ? (size_t)staticSurfacePatchRefCount : 0u) +
                      (size_t)static_voxel_count;
    if (required > gpuPhysics.static_collider_capacity) {
        size_t cap = gpuPhysics.static_collider_capacity ? gpuPhysics.static_collider_capacity : 256;
        while (cap < required) cap *= 2;
        if (!gpu_resize_array((void **)&gpuPhysics.static_collider_stage, cap,
                              sizeof(*gpuPhysics.static_collider_stage))) return false;
        gpuPhysics.static_collider_capacity = cap;
    }
    gpuPhysics.static_collider_count = 0;

    for (int cell_index = 0; use_surface_cache && cell_index < staticSurfaceCellCount; ++cell_index) {
        const StaticSurfaceCell *surface_cell = &staticSurfaceCells[cell_index];
        int head = -1;
        for (int item = 0; item < surface_cell->count; ++item) {
            int patch_index = staticSurfacePatchRefs[surface_cell->start + item];
            if (patch_index < 0 || patch_index >= patchCount) continue;
            int collider_id = gpuPhysics.static_collider_count++;
            gpu_fill_static_patch(&gpuPhysics.static_collider_stage[collider_id],
                                  &patches[patch_index], patch_index, head);
            head = collider_id;
        }
        uint32_t h = gpu_static_hash_coord(surface_cell->x, surface_cell->y, surface_cell->z);
        while (gpuPhysics.static_stage[h].value[3] != -1) h = (h + 1u) & (HASH_SIZE - 1u);
        gpuPhysics.static_stage[h].value[0] = surface_cell->x;
        gpuPhysics.static_stage[h].value[1] = surface_cell->y;
        gpuPhysics.static_stage[h].value[2] = surface_cell->z;
        gpuPhysics.static_stage[h].value[3] = head;
    }

    for (int i = 0; i < voxel_count; ++i) {
        const Voxel *v = &voxels[i];
        if (v->simulate) continue;
        int collider_id = gpuPhysics.static_collider_count++;
        GpuStaticCollider *collider = &gpuPhysics.static_collider_stage[collider_id];
        VoxelWorldBounds bounds;
        voxel_world_bounds(v, &bounds);
        collider->center[0] = v->pos.x; collider->center[1] = v->pos.y;
        collider->center[2] = v->pos.z; collider->center[3] = 0.0f;
        collider->bounds_min[0] = bounds.minx; collider->bounds_min[1] = bounds.miny;
        collider->bounds_min[2] = bounds.minz; collider->bounds_min[3] = 0.0f;
        collider->bounds_max[0] = bounds.maxx; collider->bounds_max[1] = bounds.maxy;
        collider->bounds_max[2] = bounds.maxz; collider->bounds_max[3] = 0.0f;
        for (int z = v->min_gz; z <= v->max_gz; ++z) {
            for (int y = v->min_gy; y <= v->max_gy; ++y) {
                for (int x = v->min_gx; x <= v->max_gx; ++x) {
                    uint32_t h = gpu_static_hash_coord(x, y, z);
                    for (int probe = 0; probe < HASH_SIZE; ++probe) {
                        GpuStaticCell *entry = &gpuPhysics.static_stage[h];
                        if (entry->value[3] == -1 ||
                            (entry->value[0] == x && entry->value[1] == y && entry->value[2] == z)) {
                            entry->value[0] = x; entry->value[1] = y; entry->value[2] = z;
                            entry->value[3] = -(collider_id + 2);
                            break;
                        }
                        h = (h + 1u) & (HASH_SIZE - 1u);
                    }
                }
            }
        }
    }
    return true;
}

static bool gpu_rebuild_static_cells(void) {
    double begin=GetTime();
    if(!getenv("FPS_COLLISION_STATIC_LEGACY") && !ensure_static_surface_cache())return false;
    bool result=false;
    if(staticCacheReady && !getenv("FPS_COLLISION_STATIC_LEGACY"))result=gpu_build_static_chunks();
    if(!result){gpu_static_cache_reset();result=gpu_rebuild_static_cells_legacy();}
    gpuStaticRebuildMs+=(GetTime()-begin)*1000;return result;
}

static void gpu_bind_world_buffers(void) {
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    GpuBuffer *buffers[FPS_GPU_BUFFER_COUNT] = {
        &gpuPhysics.particle_buffer, &gpuPhysics.correction_buffer, &gpuPhysics.cell_buffer,
        &gpuPhysics.sim_id_buffer, &gpuPhysics.voxel_buffer, &gpuPhysics.hash_head_buffer,
        &gpuPhysics.hash_next_buffer, &gpuPhysics.static_cell_buffer, &gpuPhysics.tether_buffer,
        &gpuPhysics.collision_meta_buffer, &gpuPhysics.static_collider_buffer,
        &gpuPhysics.refcount_buffer, &gpuPhysics.control_buffer, &gpuPhysics.clone_parent_buffer,
        &gpuPhysics.dispatch_buffer, &gpuPhysics.topology_buffer,
        &gpuPhysics.amr_state_buffer, &gpuPhysics.amr_scratch_buffer,
        &gpuPhysics.amr_control_buffer, &gpuPhysics.aabb_state_buffer,
        &gpuPhysics.aabb_owner_buffer, &gpuPhysics.aabb_control_buffer,
        &gpuPhysics.partial_buffer
    };
    for (int i = 0; i < FPS_GPU_BUFFER_COUNT; ++i)
        fps_metal_bind_buffer(i, (void *)buffers[i]->id);
#else
    rlBindShaderBuffer((unsigned int)gpuPhysics.particle_buffer.id, 0);
    rlBindShaderBuffer((unsigned int)gpuPhysics.correction_buffer.id, 1);
    rlBindShaderBuffer((unsigned int)gpuPhysics.cell_buffer.id, 2);
    rlBindShaderBuffer((unsigned int)gpuPhysics.sim_id_buffer.id, 3);
    rlBindShaderBuffer((unsigned int)gpuPhysics.voxel_buffer.id, 4);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hash_head_buffer.id, 5);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hash_next_buffer.id, 6);
    rlBindShaderBuffer((unsigned int)gpuPhysics.static_cell_buffer.id, 7);
    rlBindShaderBuffer((unsigned int)gpuPhysics.tether_buffer.id, 8);
    rlBindShaderBuffer((unsigned int)gpuPhysics.collision_meta_buffer.id, 9);
    rlBindShaderBuffer((unsigned int)gpuPhysics.static_collider_buffer.id, 10);
    rlBindShaderBuffer((unsigned int)gpuPhysics.refcount_buffer.id, 11);
    rlBindShaderBuffer((unsigned int)gpuPhysics.control_buffer.id, 12);
    rlBindShaderBuffer((unsigned int)gpuPhysics.clone_parent_buffer.id, 13);
    rlBindShaderBuffer((unsigned int)gpuPhysics.dispatch_buffer.id, 14);
    rlBindShaderBuffer((unsigned int)gpuPhysics.topology_buffer.id, 15);
    rlBindShaderBuffer((unsigned int)gpuPhysics.amr_state_buffer.id, 16);
    rlBindShaderBuffer((unsigned int)gpuPhysics.amr_scratch_buffer.id, 17);
    rlBindShaderBuffer((unsigned int)gpuPhysics.amr_control_buffer.id, 18);
    rlBindShaderBuffer((unsigned int)gpuPhysics.aabb_state_buffer.id, 19);
    rlBindShaderBuffer((unsigned int)gpuPhysics.aabb_owner_buffer.id, 20);
    rlBindShaderBuffer((unsigned int)gpuPhysics.aabb_control_buffer.id, 21);
    rlBindShaderBuffer((unsigned int)gpuPhysics.partial_buffer.id, 22);
#endif
}

static bool gpu_upload_world(void) {
    double upload_started = GetTime();
    bool static_changed = gpuPhysics.static_uploaded_generation != staticHashGeneration;
    if (static_changed && !gpu_rebuild_static_cells()) return false;
    size_t particle_bytes = (size_t)gpuPhysics.compact_count * sizeof(GpuParticleState);
    size_t cell_bytes = (size_t)gpuPhysics.compact_count * sizeof(GpuCellState);
    size_t sim_bytes = (size_t)sim_particle_count * sizeof(uint32_t);
    size_t voxel_bytes = (size_t)(gpuPhysics.dynamic_voxel_count + gpuPhysics.hierarchy_node_count) * sizeof(GpuVoxelState);
    size_t static_bytes = (size_t)HASH_SIZE * sizeof(GpuStaticCell);
    size_t static_collider_bytes = (size_t)gpuPhysics.static_collider_count * sizeof(GpuStaticCollider);
    size_t collision_meta_bytes = (size_t)gpuPhysics.compact_count * sizeof(GpuCollisionMeta);
    size_t particle_capacity_bytes = (size_t)gpuPhysics.particle_slot_capacity * sizeof(GpuParticleState);
    size_t correction_capacity_bytes = (size_t)gpuPhysics.particle_slot_capacity * sizeof(GpuCorrectionState);
    size_t cell_capacity_bytes = (size_t)gpuPhysics.particle_slot_capacity * sizeof(GpuCellState);
    size_t sim_capacity_bytes = (size_t)gpuPhysics.sim_slot_capacity * sizeof(uint32_t);
    size_t collision_id_bytes = (size_t)gpuPhysics.collision_count * sizeof(uint32_t);
    size_t collision_meta_capacity_bytes = (size_t)gpuPhysics.particle_slot_capacity * sizeof(GpuCollisionMeta);
    bool fullStaticCells=!gpuPhysics.static_cell_buffer.id || gpuPhysics.static_cell_buffer.capacity<static_bytes;
    bool fullStaticColliders=!gpuPhysics.static_collider_buffer.id || gpuPhysics.static_collider_buffer.capacity<static_collider_bytes;

    size_t total_stage_count = (size_t)gpuPhysics.dynamic_voxel_count +
                               (size_t)gpuPhysics.hierarchy_node_count;
    size_t hash_next_bytes = sim_capacity_bytes;
    if (hash_next_bytes < total_stage_count * sizeof(int32_t))
        hash_next_bytes = total_stage_count * sizeof(int32_t);
    size_t amr_stages = gpuPhysics.hierarchy_node_count ? total_stage_count : 0;
    size_t amr_particles = gpuPhysics.hierarchy_node_count ? (size_t)gpuPhysics.particle_slot_capacity : 0;
    size_t constraint_capacity = amr_stages * 2u + gpuPhysics.partial_constraint_capacity;
    size_t active_list_bytes = vgsHierarchy.adaptive && amr_stages
        ? (total_stage_count + 7u) * sizeof(uint32_t) : 0u;
    if (!gpu_buffer_ensure(&gpuPhysics.particle_buffer, particle_capacity_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.correction_buffer, correction_capacity_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.cell_buffer, cell_capacity_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.sim_id_buffer, sim_capacity_bytes * 2u) ||
        !gpu_buffer_ensure(&gpuPhysics.voxel_buffer, voxel_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.hash_head_buffer, (size_t)PARTICLE_HASH_SIZE * sizeof(int32_t)) ||
        !gpu_buffer_ensure(&gpuPhysics.hash_next_buffer, hash_next_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.static_cell_buffer, static_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.static_collider_buffer, static_collider_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.tether_buffer, (size_t)gpuPhysics.particle_slot_capacity * sizeof(GpuTetherState)) ||
        !gpu_buffer_ensure(&gpuPhysics.collision_meta_buffer, collision_meta_capacity_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.refcount_buffer, (size_t)gpuPhysics.particle_slot_capacity * sizeof(int32_t)) ||
        !gpu_buffer_ensure(&gpuPhysics.control_buffer, sizeof(GpuControlState)+16) ||
        !gpu_buffer_ensure(&gpuPhysics.clone_parent_buffer, (size_t)gpuPhysics.particle_slot_capacity * sizeof(int32_t)) ||
        !gpu_buffer_ensure(&gpuPhysics.dispatch_buffer,
                           64u + constraint_capacity * sizeof(GpuConstraintState) +
                           active_list_bytes) ||
        !gpu_buffer_ensure(&gpuPhysics.topology_buffer,
                           (size_t)gpuPhysics.dynamic_voxel_count * 2u * sizeof(GpuTopologyState))
        || !gpu_buffer_ensure(&gpuPhysics.amr_state_buffer,
                              amr_stages * sizeof(GpuAmrState))
        || !gpu_buffer_ensure(&gpuPhysics.amr_scratch_buffer,
                              amr_particles * sizeof(GpuAmrScratch))
        || !gpu_buffer_ensure(&gpuPhysics.amr_control_buffer, sizeof(GpuAmrControl))
        || !gpu_buffer_ensure(&gpuPhysics.aabb_state_buffer,
                              amr_stages * sizeof(GpuAabbState))
        || !gpu_buffer_ensure(&gpuPhysics.aabb_owner_buffer,
                              amr_particles * sizeof(uint32_t))
        || !gpu_buffer_ensure(&gpuPhysics.aabb_control_buffer, sizeof(GpuAabbControl) +
                              (amr_stages ? sizeof(gpuStaticRows) : 0))
        || !gpu_buffer_ensure(&gpuPhysics.partial_buffer,
                              (gpuPhysics.partial_words ? gpuPhysics.partial_words : 1u) *
                              sizeof(uint32_t))
        ) return false;
    if (particle_bytes) gpu_buffer_update(&gpuPhysics.particle_buffer, gpuPhysics.particle_stage, particle_bytes, 0);
    if (cell_bytes) gpu_buffer_update(&gpuPhysics.cell_buffer, gpuPhysics.cell_stage, cell_bytes, 0);
    if (sim_bytes) gpu_buffer_update(&gpuPhysics.sim_id_buffer, gpuPhysics.sim_ids, sim_bytes, 0);
    if (collision_id_bytes) gpu_buffer_update(&gpuPhysics.sim_id_buffer,
                                              gpuPhysics.collision_ids, collision_id_bytes,
                                              sim_capacity_bytes);
    uint32_t dispatch_stage[16] = { 0 };
    dispatch_stage[8] = (uint32_t)gpuPhysics.collision_count;
    dispatch_stage[9] = (uint32_t)gpuPhysics.sim_slot_capacity;
    dispatch_stage[12] = getenv("FPS_COLLISION_STATIC_LEGACY") ? 0u : 1u;
    dispatch_stage[13] = ((uint32_t)gpuPhysics.constraint_count + 127u) / 128u;
    dispatch_stage[14] = 1u;
    dispatch_stage[15] = 1u;
    gpu_buffer_update(&gpuPhysics.dispatch_buffer, dispatch_stage, sizeof(dispatch_stage), 0);
    if (gpuPhysics.constraint_count)
        gpu_buffer_update(&gpuPhysics.dispatch_buffer, gpuPhysics.constraint_stage,
                          (size_t)gpuPhysics.constraint_count * sizeof(GpuConstraintState), 64);
    if (vgsHierarchy.adaptive && amr_stages) {
        uint32_t *active = calloc(total_stage_count + 4u, sizeof(*active));
        if (!active) return false;
        for (size_t stage = 0; stage < total_stage_count; ++stage) {
            const GpuVoxelState *v = &gpuPhysics.voxel_stage[stage];
            bool embedded_terminal = false;
            if (v->flags[3] == 0 && stage < (size_t)gpuPhysics.dynamic_voxel_count &&
                gpuPhysics.partial_relation_count > 0) {
                int world = gpuPhysics.compact_to_voxel[stage];
                embedded_terminal = world >= 0 && world < voxel_count &&
                    cpu_partial_relation_for_particle(voxels[world].particles[0], NULL) != NULL;
            }
            if ((v->flags[3] == 0 && !embedded_terminal) ||
                v->flags[1] != 0 || v->flags[2] != 0) continue;
            if (((v->lifecycle[3] >> GPU_AMR_META_OCCUPANCY_SHIFT) & 3u) ==
                VGS_OCCUPANCY_EMPTY) continue;
            active[4u + active[0]++] = (uint32_t)stage;
        }
        active[1] = (active[0] + 127u) / 128u;
        active[2] = active[3] = 1u;
        size_t bytes = (size_t)(active[0] + 4u) * sizeof(*active);
        gpu_buffer_update(&gpuPhysics.dispatch_buffer, active, bytes,
                          64u + constraint_capacity * sizeof(GpuConstraintState));
        gpuPhysics.upload_bytes += bytes;
        free(active);
    }
    if (voxel_bytes) gpu_buffer_update(&gpuPhysics.voxel_buffer, gpuPhysics.voxel_stage, voxel_bytes, 0);
    if (gpuPhysics.compact_count) gpu_buffer_update(&gpuPhysics.tether_buffer, gpuPhysics.tether_stage,
                                                    (size_t)gpuPhysics.compact_count * sizeof(GpuTetherState), 0);
    if (collision_meta_bytes) gpu_buffer_update(&gpuPhysics.collision_meta_buffer,
                                                gpuPhysics.collision_meta_stage, collision_meta_bytes, 0);
    if (gpuPhysics.compact_count) {
        gpu_buffer_update(&gpuPhysics.refcount_buffer, gpuPhysics.refcount_stage,
                          (size_t)gpuPhysics.compact_count * sizeof(int32_t), 0);
        gpu_buffer_update(&gpuPhysics.clone_parent_buffer, gpuPhysics.clone_parent_stage,
                          (size_t)gpuPhysics.compact_count * sizeof(int32_t), 0);
    }
    gpu_buffer_update(&gpuPhysics.control_buffer, &gpuPhysics.control_stage,
                      sizeof(gpuPhysics.control_stage), 0);
    if (gpuPhysics.dynamic_voxel_count) {
        gpu_buffer_update(&gpuPhysics.topology_buffer, gpuPhysics.topology_stage,
                          (size_t)gpuPhysics.dynamic_voxel_count * 2u * sizeof(GpuTopologyState), 0);
    }
    if (amr_stages) {
        gpu_buffer_update(&gpuPhysics.amr_state_buffer, gpuPhysics.amr_state_stage,
                          total_stage_count * sizeof(GpuAmrState), 0);
    }
    gpu_buffer_update(&gpuPhysics.amr_control_buffer, &gpuPhysics.amr_control_stage,
                      sizeof(gpuPhysics.amr_control_stage), 0);
    if (gpuPhysics.partial_words)
        gpu_buffer_update(&gpuPhysics.partial_buffer, gpuPhysics.partial_stage,
                          gpuPhysics.partial_words * sizeof(uint32_t), 0);
    gpuPhysics.aabb_control_stage.static_row_words = amr_stages ? GPU_STATIC_ROW_WORDS : 0;
    gpu_buffer_update(&gpuPhysics.aabb_control_buffer, &gpuPhysics.aabb_control_stage,
                      sizeof(gpuPhysics.aabb_control_stage), 0);
    if (static_changed) {
        if(gpuStaticIncremental){static_bytes=gpu_upload_static_pages(fullStaticCells,fullStaticColliders);static_collider_bytes=0;}
        else {
        gpu_buffer_update(&gpuPhysics.static_cell_buffer, gpuPhysics.static_stage, static_bytes, 0);
        if (static_collider_bytes) gpu_buffer_update(&gpuPhysics.static_collider_buffer,
                                                     gpuPhysics.static_collider_stage,
                                                     static_collider_bytes, 0);
        gpuStaticBytesUploaded+=static_bytes+static_collider_bytes;
        }
        gpuPhysics.static_uploaded_generation = staticHashGeneration;
        gpuPhysics.static_uploads++;
    }
    if (amr_stages && (static_changed || gpuPhysics.static_row_generation != staticHashGeneration)) {
        if (!gpuStaticIncremental) {
            // The legacy collider builder has no chunk insert notifications.
            memset(gpuStaticRows,0,sizeof(gpuStaticRows));
            for (int i=0;i<HASH_SIZE;++i) {
                if (gpuPhysics.static_stage[i].value[3] != -1)
                    gpu_mark_static_row(&gpuPhysics.static_stage[i]);
            }
        }
        gpu_buffer_update(&gpuPhysics.aabb_control_buffer, gpuStaticRows, sizeof(gpuStaticRows),
                          sizeof(GpuAabbControl));
        gpuPhysics.static_row_generation = staticHashGeneration;
        gpuPhysics.upload_bytes += sizeof(gpuStaticRows);
    }
    gpu_bind_world_buffers();
    gpuPhysics.collision_uploaded_generation = collisionMetadataGeneration;
    gpuPhysics.upload_bytes += (uint64_t)(particle_bytes + cell_bytes + sim_bytes + voxel_bytes +
        (size_t)gpuPhysics.compact_count * sizeof(GpuTetherState) + collision_meta_bytes +
        (size_t)gpuPhysics.compact_count * sizeof(int32_t) * 2u + sizeof(GpuControlState) +
        (size_t)gpuPhysics.dynamic_voxel_count * 2u * sizeof(GpuTopologyState) +
        collision_id_bytes + sizeof(dispatch_stage) +
        amr_stages * sizeof(GpuAmrState) + sizeof(GpuAmrControl) +
          sizeof(GpuAabbControl) + gpuPhysics.partial_words * sizeof(uint32_t)
        );
    if (static_changed) gpuPhysics.upload_bytes += (uint64_t)(static_bytes + static_collider_bytes);
    gpuPhysics.full_uploads++;
    gpuPhysics.upload_ms += (GetTime() - upload_started) * 1000.0;
    return true;
}

#if defined(__APPLE__) && defined(FPS_GPU_METAL)
static bool gpu_dispatch(int mode, int count) { return fps_metal_dispatch(mode, count); }
static void gpu_set_vgs_color(int color) { fps_metal_set_vgs_color(color); }
static void gpu_set_vgs_layer(int begin, int count) { fps_metal_set_vgs_layer(begin, count); }
static bool gpu_dispatch_indirect_offset(int mode, size_t offset) {
    return fps_metal_dispatch_indirect(mode, (void *)gpuPhysics.dispatch_buffer.id, offset);
}
static bool gpu_dispatch_indirect(int mode) { return gpu_dispatch_indirect_offset(mode, 0); }
#elif defined(GRAPHICS_API_OPENGL_43)
static void gpu_set_vgs_color(int color) { (void)color; }
static void gpu_set_vgs_layer(int begin, int count) {
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VGS_BEGIN], &begin, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VGS_COUNT], &count, SHADER_UNIFORM_INT, 1);
}
static bool gpu_dispatch(int mode, int count) {
    if (count <= 0) return true;
    while (glGetError() != GL_NO_ERROR) { }
    rlSetUniform(gpuPhysics.loc[GPU_LOC_MODE], &mode, SHADER_UNIFORM_INT, 1);
    unsigned int groups = ((unsigned int)count + 127u) / 128u;
    rlComputeShaderDispatch(groups, 1, 1);
    glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | GL_BUFFER_UPDATE_BARRIER_BIT | GL_COMMAND_BARRIER_BIT);
    return glGetError() == GL_NO_ERROR;
}

static bool gpu_dispatch_indirect_offset(int mode, size_t offset) {
    while (glGetError() != GL_NO_ERROR) { }
    rlSetUniform(gpuPhysics.loc[GPU_LOC_MODE], &mode, SHADER_UNIFORM_INT, 1);
    glBindBuffer(GL_DISPATCH_INDIRECT_BUFFER, (unsigned int)gpuPhysics.dispatch_buffer.id);
    glDispatchComputeIndirect((GLintptr)offset);
    glBindBuffer(GL_DISPATCH_INDIRECT_BUFFER, 0);
    glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | GL_COMMAND_BARRIER_BIT);
    return glGetError() == GL_NO_ERROR;
}
static bool gpu_dispatch_indirect(int mode) { return gpu_dispatch_indirect_offset(mode, 0); }
#else
static bool gpu_dispatch(int mode, int count) { (void)mode; (void)count; return false; }
static void gpu_set_vgs_color(int color) { (void)color; }
static void gpu_set_vgs_layer(int begin, int count) { (void)begin; (void)count; }
static bool gpu_dispatch_indirect(int mode) { (void)mode; return false; }
static bool gpu_dispatch_indirect_offset(int mode, size_t offset) { (void)mode; (void)offset; return false; }
#endif

static bool gpu_resident_amr_enabled(void) {
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    return vgsHierarchy.adaptive && vgsHierarchy.node_count > 0 &&
           fps_metal_supports_resident_amr();
#elif defined(GRAPHICS_API_OPENGL_43)
    return vgsHierarchy.adaptive && vgsHierarchy.node_count > 0 && gpuPhysics.ready;
#else
    return false;
#endif
}

static size_t gpu_amr_active_indirect_offset(void) {
    return 64u + (size_t)gpuPhysics.amr_control_stage.constraint_capacity *
                   sizeof(GpuConstraintState) + sizeof(uint32_t);
}

static size_t gpu_amr_transition_indirect_offset(void) {
    return 64u + (size_t)gpuPhysics.amr_control_stage.constraint_capacity *
                   sizeof(GpuConstraintState) +
           ((size_t)gpuPhysics.dynamic_voxel_count +
            (size_t)gpuPhysics.hierarchy_node_count + 4u) * sizeof(uint32_t);
}

static void gpu_set_uniforms(float dt) {
    int particle_count = gpuPhysics.compact_count;
    int dynamic_voxel_count = gpuPhysics.dynamic_voxel_count;
    int static_collider_count = gpuPhysics.static_collider_count;
    // This must exactly match the number of hash heads cleared below.  Using
    // slot capacity here while clearing by collision count leaves stale heads
    // in the upper buckets and can create self-referential chains.
    // Resident AMR collision IDs contain only particles with mass.  A dormant
    // tree does not need one hash bucket range per allocated leaf.  The CPU
    // count is from the preceding frame; a refinement can increase chain
    // lengths within this frame, but exact cell checks preserve correctness.
    int hash_items = gpu_resident_amr_enabled()
        ? sim_particle_count : gpuPhysics.collision_count;
    int hash_size = particle_hash_size_for_count(hash_items);
    int static_hash_size = HASH_SIZE;
    float voxel_size = VOXEL_SIZE, floor_size = worldPeriodic?-FLOOR_SIZE:FLOOR_SIZE, gravity = debugRipTest ? 0.0f : GRAVITY;
    float damping = powf(VELOCITY_DAMPING,dt/(PBD_MAX_STEP_DT/PBD_SUBSTEPS)), sor = PBD_SOR_FACTOR, collision = COLLISION_RELAXATION;
    float alpha = VGS_ALPHA, beta = VGS_BETA, volume = VGS_VOLUME, eps = VGS_EPS;
    float strain = STRAIN_BREAK_THRESHOLD, shear = SHEAR_BREAK_THRESHOLD;
    float tether_spring = TETHER_SPRING, tether_damping = TETHER_DAMPING;
    int break_damp_frames = BREAK_DAMP_FRAMES;
    float particle_hash_step = pbdSolidVoxelSize;
    float rest_grid_step = particle_hash_step * 0.5f;
    float player_data[MAX_COMBATANTS][4];
    float player_extents[MAX_COMBATANTS][4];
    float tether_data[MAX_COMBATANTS][4];
    for (int i = 0; i < MAX_COMBATANTS; ++i) {
        BoundingBox body=combatant_bounds(i,PLAYER_SIZE*.5f);
        for(int a=0;a<3;a++) {
            player_data[i][a]=((&body.min.x)[a]+(&body.max.x)[a])*.5f;
            player_extents[i][a]=((&body.max.x)[a]-(&body.min.x)[a])*.5f;
        }
        player_extents[i][3]=0;
        player_data[i][3] = (i < activePlayers && players[i].respawn_timer <= 0.0f && !go_combat_actor(i)) ? PLAYER_SIZE * 0.5f : -1.0f;
        Vector3 pull = world_delta(tetherTargetByPlayer[i], tetherComByPlayer[i]);
        tether_data[i][0] = pull.x;
        tether_data[i][1] = pull.y;
        tether_data[i][2] = pull.z;
        tether_data[i][3] = tetherScaleByPlayer[i];
        if(i<MAX_PLAYERS&&weakTethers[i].active&&weak_tether_enabled(i)){
            Vector3 force=weakTethers[i].count?v_mul(weakTethers[i].force,1.f/weakTethers[i].count):(Vector3){0};
            tether_data[i][0]=force.x;tether_data[i][1]=force.y;tether_data[i][2]=force.z;tether_data[i][3]=-1;
        }
    }
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    FpsGpuUniforms uniforms = { 0 };
    uniforms.particle_count = particle_count; uniforms.sim_count = sim_particle_count;
    uniforms.voxel_count = dynamic_voxel_count; uniforms.static_collider_count = static_collider_count;
    uniforms.hash_size = hash_size; uniforms.static_hash_size = static_hash_size;
    uniforms.active_players = activePlayers; uniforms.break_damp_frames = break_damp_frames;
    uniforms.dt = dt; uniforms.voxel_size = voxel_size; uniforms.floor_size = floor_size;
    uniforms.gravity = gravity; uniforms.velocity_damping = damping; uniforms.sor = sor;
    uniforms.collision_relaxation = collision; uniforms.vgs_alpha = alpha; uniforms.vgs_beta = beta;
    uniforms.vgs_epsilon = eps; uniforms.strain_threshold = strain; uniforms.shear_threshold = shear;
    uniforms.tether_spring = tether_spring; uniforms.tether_damping = tether_damping;
    uniforms.rest_grid_step = rest_grid_step;
    uniforms.particle_hash_step = particle_hash_step;
    uniforms.vgs_volume = volume;
    uniforms.fracture_probability = VGS_FRACTURE_PROBABILITY;
    uniforms.fracture_evaluation_serial = vgsFractureEvaluationSerial;
    memcpy(uniforms.players, player_data, sizeof(player_data));
    memcpy(uniforms.player_extents, player_extents, sizeof(player_extents));
    memcpy(uniforms.tether_targets, tether_data, sizeof(tether_data));
    fps_metal_set_uniforms(&uniforms);
#else
    rlSetUniform(gpuPhysics.loc[GPU_LOC_PARTICLE_COUNT], &particle_count, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_SIM_COUNT], &sim_particle_count, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VOXEL_COUNT], &dynamic_voxel_count, SHADER_UNIFORM_INT, 1);
    gpu_set_vgs_layer(0, dynamic_voxel_count);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_STATIC_COLLIDER_COUNT], &static_collider_count, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_HASH_SIZE], &hash_size, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_STATIC_HASH_SIZE], &static_hash_size, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_ACTIVE_PLAYERS], &activePlayers, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_DT], &dt, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VOXEL_SIZE], &voxel_size, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_PARTICLE_HASH_STEP], &particle_hash_step, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_FLOOR_SIZE], &floor_size, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_GRAVITY], &gravity, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VELOCITY_DAMPING], &damping, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_SOR], &sor, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_COLLISION_RELAXATION], &collision, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VGS_ALPHA], &alpha, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VGS_BETA], &beta, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VGS_VOLUME], &volume, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_VGS_EPSILON], &eps, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_STRAIN_THRESHOLD], &strain, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_SHEAR_THRESHOLD], &shear, SHADER_UNIFORM_FLOAT, 1);
    float fracture_probability = VGS_FRACTURE_PROBABILITY;
    int fracture_evaluation_serial = (int)vgsFractureEvaluationSerial;
    rlSetUniform(gpuPhysics.loc[GPU_LOC_FRACTURE_PROBABILITY], &fracture_probability,
                 SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_FRACTURE_EVALUATION_SERIAL],
                 &fracture_evaluation_serial, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_TETHER_SPRING], &tether_spring, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_TETHER_DAMPING], &tether_damping, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_BREAK_DAMP_FRAMES], &break_damp_frames, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_REST_GRID_STEP], &rest_grid_step, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_PLAYER_EXTENTS], player_extents, SHADER_UNIFORM_VEC4, MAX_COMBATANTS);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_PLAYERS], player_data, SHADER_UNIFORM_VEC4, MAX_COMBATANTS);
    rlSetUniform(gpuPhysics.loc[GPU_LOC_TETHER_TARGETS], tether_data, SHADER_UNIFORM_VEC4, MAX_COMBATANTS);
#endif
}

static bool gpu_validate_and_commit(void) {
    double read_started = GetTime();
    bool collision_diagnostics = getenv("FPS_COLLISION_DIAGNOSTICS") != NULL;
    bool resident_amr = gpu_resident_amr_enabled();
    gpu_buffer_read(&gpuPhysics.control_buffer, &gpuPhysics.control_stage,
                    sizeof(gpuPhysics.control_stage), 0);
    if (resident_amr) {
        gpu_buffer_read(&gpuPhysics.amr_control_buffer, &gpuPhysics.amr_control_stage,
                        sizeof(gpuPhysics.amr_control_stage), 0);
        gpu_buffer_read(&gpuPhysics.aabb_control_buffer, &gpuPhysics.aabb_control_stage,
                        sizeof(gpuPhysics.aabb_control_stage), 0);
        if (getenv("FPS_AMR_ACTIVE_LIST_DIAGNOSTICS")) {
            uint32_t count = 0;
            gpu_buffer_read(&gpuPhysics.dispatch_buffer, &count, sizeof(count),
                            gpu_amr_active_indirect_offset() - sizeof(uint32_t));
            fprintf(stderr, "amr-active-list cells=%u constraints=%u\n",
                    count, gpuPhysics.amr_control_stage.constraint_count);
        }
    }
    int used_particles = gpuPhysics.control_stage.particle_count;
    if (collision_diagnostics) {
        uint32_t dispatch_stage[12] = { 0 };
        gpu_buffer_read(&gpuPhysics.dispatch_buffer, dispatch_stage, sizeof(dispatch_stage), 0);
        fprintf(stderr,
                "collision-readback particles=%d/%d uploaded=%d sim=%d/%d flags=0x%x "
                "dispatch-full=%u collision=%u/%u overflow=%u chainGuards=%u\n",
                used_particles, gpuPhysics.particle_slot_capacity, gpuPhysics.uploaded_particle_count,
                gpuPhysics.control_stage.sim_count, gpuPhysics.sim_slot_capacity,
                gpuPhysics.control_stage.overflow, dispatch_stage[0], dispatch_stage[8],
                dispatch_stage[9], dispatch_stage[10], dispatch_stage[11]);
        if (resident_amr)
            fprintf(stderr, "aabb-readback enabled=%u mode=%u queries=%u candidates=%u contacts=%u nodes=%u boundsReject=%u emptyReject=%u maxStack=%u overflow=%u\n",
                    gpuPhysics.aabb_control_stage.enabled,
                    gpuPhysics.aabb_control_stage.mode,
                    gpuPhysics.aabb_control_stage.proxy_count,
                    gpuPhysics.aabb_control_stage.candidate_count,
                    gpuPhysics.aabb_control_stage.contact_count,
                    gpuPhysics.aabb_control_stage.node_visit_count,
                    gpuPhysics.aabb_control_stage.bounds_reject_count,
                    gpuPhysics.aabb_control_stage.empty_reject_count,
                    gpuPhysics.aabb_control_stage.max_stack_depth,
                    gpuPhysics.aabb_control_stage.overflow);
    }
    if (used_particles < gpuPhysics.uploaded_particle_count ||
        used_particles > gpuPhysics.particle_slot_capacity ||
        gpuPhysics.control_stage.sim_count < 0 ||
        gpuPhysics.control_stage.sim_count > gpuPhysics.sim_slot_capacity ||
        (gpuPhysics.control_stage.overflow & FPS_GPU_CONTROL_OVERFLOW) != 0 ||
        (resident_amr && (gpuPhysics.amr_control_stage.overflow != 0 ||
                          gpuPhysics.aabb_control_stage.overflow != 0))) {
        if (collision_diagnostics) fprintf(stderr, "collision-validation: invalid GPU control state\n");
        return false;
    }
    size_t particle_bytes = (size_t)used_particles * sizeof(GpuParticleState);
    size_t cell_bytes = (size_t)used_particles * sizeof(GpuCellState);
    size_t stage_count = (size_t)gpuPhysics.dynamic_voxel_count +
                         (size_t)gpuPhysics.hierarchy_node_count;
    size_t voxel_bytes = stage_count * sizeof(GpuVoxelState);
    bool sparse_state = false;
    bool sparse_candidate = false;
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    sparse_candidate = resident_amr && !gpuPhysics.has_external_voxels && getenv("FPS_AMR_FULL_STATE_READBACK") == NULL;
#endif
    // A node can fracture and then leave the active list during a topology
    // transition in this frame. Read the full state on such frames so the CPU
    // mirror cannot lose that persistent fracture before a later rebuild.
    if (sparse_candidate &&
        gpuPhysics.amr_control_stage.topology_generation !=
            vgsHierarchy.topology_generation)
        sparse_candidate = false;
    uint32_t active_stage_count = 0;
    if (particle_bytes) gpu_buffer_read(&gpuPhysics.particle_buffer, gpuPhysics.particle_stage, particle_bytes, 0);
    if (cell_bytes && BREAK_DAMP_FRAMES > 0) gpu_buffer_read(&gpuPhysics.cell_buffer, gpuPhysics.cell_stage, cell_bytes, 0);
    if (sparse_candidate) {
        size_t active_base = gpu_amr_active_indirect_offset() - sizeof(uint32_t);
        gpu_buffer_read(&gpuPhysics.dispatch_buffer, &active_stage_count,
                        sizeof(active_stage_count), active_base);
        if (active_stage_count > stage_count) return false;
        sparse_state = (size_t)active_stage_count * 4u < stage_count;
    }
    if (sparse_state) {
        size_t active_base = gpu_amr_active_indirect_offset() - sizeof(uint32_t);
        if (gpuPhysics.active_readback_capacity < stage_count) {
            uint32_t *ids = realloc(gpuPhysics.active_readback_ids,
                                    stage_count * sizeof(*ids));
            if (!ids) return false;
            gpuPhysics.active_readback_ids = ids;
            uint8_t *mask = realloc(gpuPhysics.active_readback_mask,
                                    stage_count * sizeof(*mask));
            if (!mask) return false;
            gpuPhysics.active_readback_mask = mask;
            gpuPhysics.active_readback_capacity = stage_count;
        }
        memset(gpuPhysics.active_readback_mask, 0, stage_count);
        if (active_stage_count)
            gpu_buffer_read(&gpuPhysics.dispatch_buffer, gpuPhysics.active_readback_ids,
                            (size_t)active_stage_count * sizeof(uint32_t),
                            active_base + 4u * sizeof(uint32_t));
        for (size_t stage = 0; stage < stage_count; ++stage)
            gpuPhysics.voxel_stage[stage].flags[3] = 0;
        for (uint32_t i = 0; i < active_stage_count; ++i) {
            uint32_t stage = gpuPhysics.active_readback_ids[i];
            if (stage >= stage_count || gpuPhysics.active_readback_mask[stage]) return false;
            gpuPhysics.active_readback_mask[stage] = 1;
            gpu_buffer_read(&gpuPhysics.voxel_buffer, &gpuPhysics.voxel_stage[stage],
                            sizeof(GpuVoxelState), (size_t)stage * sizeof(GpuVoxelState));
            gpu_buffer_read(&gpuPhysics.amr_state_buffer, &gpuPhysics.amr_state_stage[stage],
                            sizeof(GpuAmrState), (size_t)stage * sizeof(GpuAmrState));
        }
    } else if (voxel_bytes) {
        gpu_buffer_read(&gpuPhysics.voxel_buffer, gpuPhysics.voxel_stage, voxel_bytes, 0);
    }
    int gpu_sim_count = gpuPhysics.control_stage.sim_count;
    int gpu_collision_count = gpuPhysics.collision_count;
    if (resident_amr) {
        uint32_t dispatch_stage[12] = {0};
        gpu_buffer_read(&gpuPhysics.dispatch_buffer, dispatch_stage, sizeof(dispatch_stage), 0);
        gpu_collision_count = (int)dispatch_stage[8];
        if (gpu_collision_count < 0 || gpu_collision_count > gpuPhysics.sim_slot_capacity)
            return false;
        if (gpu_sim_count > 0)
            gpu_buffer_read(&gpuPhysics.sim_id_buffer, gpuPhysics.sim_ids,
                            (size_t)gpu_sim_count * sizeof(uint32_t), 0);
        if (gpu_collision_count > 0)
            gpu_buffer_read(&gpuPhysics.sim_id_buffer, gpuPhysics.collision_ids,
                            (size_t)gpu_collision_count * sizeof(uint32_t),
                            (size_t)gpuPhysics.sim_slot_capacity * sizeof(uint32_t));
        if (voxel_bytes && !sparse_state)
            gpu_buffer_read(&gpuPhysics.amr_state_buffer, gpuPhysics.amr_state_stage,
                            stage_count * sizeof(GpuAmrState), 0);
    }
    if (used_particles > gpuPhysics.uploaded_particle_count) {
        size_t offset = (size_t)gpuPhysics.uploaded_particle_count * sizeof(int32_t);
        size_t bytes = (size_t)(used_particles - gpuPhysics.uploaded_particle_count) * sizeof(int32_t);
        gpu_buffer_read(&gpuPhysics.clone_parent_buffer,
                        gpuPhysics.clone_parent_stage + gpuPhysics.uploaded_particle_count,
                        bytes, offset);
    }
    gpuPhysics.sync_count++;
    gpuPhysics.readback_bytes += (uint64_t)(sizeof(GpuControlState) + particle_bytes +
        (BREAK_DAMP_FRAMES > 0 ? cell_bytes : 0) +
        (sparse_state ? (size_t)active_stage_count *
             (sizeof(GpuVoxelState) + sizeof(GpuAmrState) + sizeof(uint32_t)) +
             sizeof(uint32_t) : voxel_bytes +
             (sparse_candidate ? sizeof(uint32_t) : 0u)) +
        (size_t)(used_particles - gpuPhysics.uploaded_particle_count) * sizeof(int32_t) +
        (resident_amr ? (uint64_t)((size_t)(gpu_sim_count + gpu_collision_count) * sizeof(uint32_t) +
         (sparse_state ? 0u : stage_count * sizeof(GpuAmrState)) +
         sizeof(GpuAmrControl) + sizeof(GpuAabbControl)) : 0u));
    gpuPhysics.readback_ms += (GetTime() - read_started) * 1000.0;
    double commit_started = GetTime();
    if (collision_diagnostics) {
        for (int i = 0; i < used_particles; ++i) {
            GpuParticleState *g = &gpuPhysics.particle_stage[i];
            for (int c = 0; c < 3; ++c) {
                if (!isfinite(g->pos_radius[c]) || !isfinite(g->predicted_base_inv_mass[c]) ||
                    !isfinite(g->velocity[c]) || fabsf(g->pos_radius[c]) > 100000.0f) {
                    fprintf(stderr, "collision-validation: invalid particle %d component %d\n", i, c);
                    return false;
                }
            }
        }
        for (int i = 0; i < gpuPhysics.dynamic_voxel_count; ++i) {
            GpuVoxelState *g = &gpuPhysics.voxel_stage[i];
            if (!isfinite(g->pos_rest_edge[0]) || !isfinite(g->pos_rest_edge[1]) || !isfinite(g->pos_rest_edge[2])) {
                fprintf(stderr, "collision-validation: invalid voxel %d\n", i);
                return false;
            }
        }
    }
    int safe_particles = (used_particles > gpuPhysics.uploaded_particle_count) ?
                         gpuPhysics.uploaded_particle_count : used_particles;
    for (int i = 0; i < safe_particles; ++i) {
        if (i + 8 < safe_particles) {
            __builtin_prefetch(gpuPhysics.compact_to_particle[i + 8], 1, 1);
            __builtin_prefetch(&gpuPhysics.particle_stage[i + 8], 0, 1);
        }
        Particle *p = gpuPhysics.compact_to_particle[i];
        if (!p) return false;
        GpuParticleState *g = &gpuPhysics.particle_stage[i];
        p->pos = (Vector3){g->pos_radius[0], g->pos_radius[1], g->pos_radius[2]};
        p->radius = g->pos_radius[3];
        p->prev_pos = (Vector3){g->prev_inv_mass[0], g->prev_inv_mass[1], g->prev_inv_mass[2]};
        p->inv_mass = g->prev_inv_mass[3];
        p->predicted_pos = (Vector3){g->predicted_base_inv_mass[0], g->predicted_base_inv_mass[1], g->predicted_base_inv_mass[2]};
        p->base_inv_mass = g->predicted_base_inv_mass[3];
        p->vel = (Vector3){g->velocity[0], g->velocity[1], g->velocity[2]};
        if (BREAK_DAMP_FRAMES > 0) {
            p->break_timer = gpuPhysics.cell_stage[i].value[3];
        }
    }
    bool topology_changed = false;
    bool authored_binding_changed = false;
    for (int i = 0; i < gpuPhysics.dynamic_voxel_count; ++i) {
        int voxel_id = gpuPhysics.compact_to_voxel[i];
        if (voxel_id < 0 || voxel_id >= voxel_count) return false;
        Voxel *v = &voxels[voxel_id]; GpuVoxelState *g = &gpuPhysics.voxel_stage[i];
        if (sparse_state && !gpuPhysics.active_readback_mask[i]) {
            v->simulate_dofs = false;
            continue;
        }
        // flags.x is also zero for sleeping groups; only an awake constraint
        // can have been broken by this dispatch. Preserve sleeping glue/mass.
        if (!v->sleeping && v->vgs_active && g->flags[0] == 0 &&
            (!vgsHierarchy.adaptive || v->simulate_dofs)) {
            bool is_tethered = (voxel_id >= 0 && voxel_id < voxel_count && tetherTag[voxel_id] > 0);
            int holder = is_tethered ? tetherTag[voxel_id] - 1 : -1;
            if ((holder >= 0 && holder < MAX_COMBATANTS && players[holder].goldTetherHolding) ||
                goldReleaseGraceFrames[voxel_id] > 0) {
                g->flags[0] = 1;
                continue;
            }
            if (debugTrackFractures) ++debugLeafBreaks;
            if (is_tethered) {
                v->vgs_active = true;
                v->glueEligible = false;
            } else {
                v->vgs_active = false;
                net_queue_dynamic_delete(v->identity);
                voxel_table_unregister(v);
                table_cache_invalidate();
            }
            v->wake_source = true;
            for (int corner = 0; corner < 8; ++corner) {
                Particle *part = v->particles[corner];
                if (part && part->glue_count > 0) {
                    part->glue_count--;
                }
            }
            for (int f = 0; f < 6; ++f) {
                if (!v->glued_faces[f]) continue;
                if (debugTrackFractures) ++debugFaceBreaks;
                int nidx = v->glued_neighbors[f];
                if (nidx >= 0 && nidx < voxel_count) {
                    voxels[nidx].glued_faces[opposite_face[f]] = false;
                    voxels[nidx].glued_neighbors[opposite_face[f]] = -1;
                    int n_dyn = gpuPhysics.world_to_dynamic[nidx];
                    if (n_dyn >= 0 && n_dyn < gpuPhysics.dynamic_voxel_count) {
                        gpuPhysics.voxel_stage[n_dyn].lifecycle[2] &= ~(1u << opposite_face[f]);
                    }
                }
                v->glued_faces[f] = false;
                v->glued_neighbors[f] = -1;
            }
            // For an authored resident tree the GPU owns corner IDs. Do not
            // create a transient host clone before mirroring those same IDs.
            bool clone_pinned_corners = !resident_amr || !debugAdaptiveOctree;
            for (int corner = 0; clone_pinned_corners && corner < 8; ++corner) {
                Particle *part = v->particles[corner];
                if (!part) continue;
                if (part->inv_mass <= 0.0f || (is_tethered && part->refcount > 1)) {
                    Particle *clone = particle_clone(part);
                    if (clone) {
                        clone->inv_mass = 1.0f;
                        clone->base_inv_mass = 1.0f;
                        clone->vel = v->vel;
                        clone->break_timer = BREAK_DAMP_FRAMES;
                        part->break_timer = BREAK_DAMP_FRAMES;
                        if (clone->sim_index < 0) {
                            sim_particles_add(clone);
                        }
                        authored_binding_changed |= amr_replace_fractured_corner(v, part, clone);
                        v->particles[corner] = clone;
                        particle_release(part);
                    }
                }
            }
            g->lifecycle[2] = 0;
            topology_changed = true;
        }
        for (int corner = 0; corner < 8; ++corner) {
            uint32_t particle_id = g->particle[corner];
            if (particle_id >= (uint32_t)safe_particles || !gpuPhysics.compact_to_particle[particle_id]) return false;
            Particle *desired = gpuPhysics.compact_to_particle[particle_id];
            Particle *old = v->particles[corner];
            if (old != desired) {
                authored_binding_changed |= amr_replace_fractured_corner(v, old, desired);
                particle_retain(desired);
                if (old) particle_release(old);
                v->particles[corner] = desired;
                topology_changed = true;
            }
        }
        if (voxel_type_is_solid(v->type) && !v->isBullet) {
            Vector3 centroid = { 0.0f, 0.0f, 0.0f };
            for (int c = 0; c < 8; ++c) {
                if (v->particles[c]) centroid = v_add(centroid, v->particles[c]->pos);
            }
            v->pos = v_mul(centroid, 0.125f);
            v->vel = (Vector3){g->velocity_rest_volume[0], g->velocity_rest_volume[1], g->velocity_rest_volume[2]};
            v->skipCollisionVelocityFrames = (int)g->lifecycle[0];
        }
        v->wake_source = g->lifecycle[1] != 0;
        if (resident_amr) v->simulate_dofs = g->flags[3] != 0;
        v->wake_timer = (int)g->bounds_min[3];
        v->break_mask = 0;
        for (int face = 0; face < 6; ++face) {
            bool glued = (g->lifecycle[2] & (1u << face)) != 0;
            if (debugTrackFractures && v->glued_faces[face] && !glued) ++debugFaceBreaks;
            if (v->glued_faces[face] != glued) topology_changed = true;
            v->glued_faces[face] = glued;
        }
    }
    bool hierarchy_broken = false;
    for (int i = 0; i < vgsHierarchy.node_count; ++i) {
        VgsHierarchyNode *node = &vgsHierarchy.nodes[i];
        GpuVoxelState *g = &gpuPhysics.voxel_stage[gpuPhysics.dynamic_voxel_count + i];
        if (node->vgs_enabled && g->flags[0] == 0) {
            if (debugTrackFractures && !g->flags[2]) ++debugParentBreaks;
            node->vgs_enabled = false;
            hierarchy_broken = true;
        }
        if (resident_amr) {
            node->active = g->flags[3] != 0;
            if (sparse_state &&
                !gpuPhysics.active_readback_mask[gpuPhysics.dynamic_voxel_count + i])
                continue;
            GpuAmrState *history =
                &gpuPhysics.amr_state_stage[gpuPhysics.dynamic_voxel_count + i];
            memcpy(vgsHierarchy.node_history[i].latest, history->latest,
                   sizeof(vgsHierarchy.node_history[i].latest));
            memcpy(vgsHierarchy.node_history[i].previous, history->previous,
                   sizeof(vgsHierarchy.node_history[i].previous));
            vgsHierarchy.node_history[i].curvature = history->latest[6];
        }
    }
    if (resident_amr) {
        for (int i = 0; i < gpuPhysics.dynamic_voxel_count; ++i) {
            if (sparse_state && !gpuPhysics.active_readback_mask[i]) continue;
            int world_id = gpuPhysics.compact_to_voxel[i];
            if (voxels[world_id].amr_body_id < 0) continue;
            GpuAmrState *history = &gpuPhysics.amr_state_stage[i];
            memcpy(vgsHierarchy.leaf_history[world_id].latest, history->latest,
                   sizeof(vgsHierarchy.leaf_history[world_id].latest));
            memcpy(vgsHierarchy.leaf_history[world_id].previous, history->previous,
                   sizeof(vgsHierarchy.leaf_history[world_id].previous));
            vgsHierarchy.leaf_history[world_id].curvature = history->latest[6];
        }
        for (int i = 0; i < sim_particle_count; ++i)
            if (sim_particles[i]) sim_particles[i]->sim_index = -1;
        sim_particle_count = 0;
        for (int i = 0; i < gpu_sim_count; ++i) {
            uint32_t id = gpuPhysics.sim_ids[i];
            if (id >= (uint32_t)used_particles || !gpuPhysics.compact_to_particle[id]) return false;
            Particle *p = gpuPhysics.compact_to_particle[id];
            p->sim_index = sim_particle_count;
            sim_particles[sim_particle_count++] = p;
        }
        collision_particle_count = 0;
        for (int i = 0; i < gpu_collision_count; ++i) {
            uint32_t id = gpuPhysics.collision_ids[i];
            if (id >= (uint32_t)used_particles || !gpuPhysics.compact_to_particle[id]) return false;
            collision_particles[collision_particle_count++] = gpuPhysics.compact_to_particle[id];
        }
        gpuPhysics.collision_count = gpu_collision_count;
        gpuPhysics.constraint_count = (int)gpuPhysics.amr_control_stage.constraint_count;
        vgsHierarchy.sample_count = (int)gpuPhysics.amr_control_stage.sample_count;
        vgsHierarchy.refine_count = gpuPhysics.amr_control_stage.total_refine_count;
        vgsHierarchy.coarsen_count = gpuPhysics.amr_control_stage.total_coarsen_count;
        vgsHierarchy.topology_generation = gpuPhysics.amr_control_stage.topology_generation;
        gpuPhysics.hierarchy_generation = vgsHierarchy.topology_generation;
    }
    if (authored_binding_changed) ++vgsHierarchy.topology_generation;
    // Resident AMR already rebuilt the active simulation and collision lists
    // on the GPU. Its CPU changes are a mirror of that authoritative state,
    // so they must not trigger a redundant full repack on the next frame.
    if (topology_changed) {
        amrRegistryDirty = true;
        if (!resident_amr) collisionTopologyDirty = true;
    }
    gpuPhysics.compact_count = used_particles;
    gpuPhysics.uploaded_particle_count = used_particles;
    gpuPhysics.resident_valid = resident_amr || (!topology_changed && !hierarchy_broken);
    gpuPhysics.commit_ms += (GetTime() - commit_started) * 1000.0;
    return true;
}

static bool gpu_resident_matches_cpu(void) {
    if (!gpuPhysics.resident_valid || gpuPhysics.hierarchy_generation != vgsHierarchy.topology_generation ||
        gpuPhysics.static_uploaded_generation != staticHashGeneration ||
        gpuPhysics.collision_uploaded_generation != collisionMetadataGeneration) return false;
    int dynamic_count = 0;
    for (int i = 0; i < voxel_count; ++i) if (voxels[i].simulate) dynamic_count++;
    if (dynamic_count != gpuPhysics.dynamic_voxel_count ||
        vgsHierarchy.node_count != gpuPhysics.hierarchy_node_count) return false;
    for (int i = 0; i < gpuPhysics.compact_count; ++i) {
        Particle *p = gpuPhysics.compact_to_particle[i];
        if (!p || !p->active) continue;
        GpuParticleState *g = &gpuPhysics.particle_stage[i];
        if (p->pos.x != g->pos_radius[0] || p->pos.y != g->pos_radius[1] || p->pos.z != g->pos_radius[2] ||
            p->vel.x != g->velocity[0] || p->vel.y != g->velocity[1] || p->vel.z != g->velocity[2] ||
            p->inv_mass != g->prev_inv_mass[3] || p->base_inv_mass != g->predicted_base_inv_mass[3] ||
            p->break_timer != gpuPhysics.cell_stage[i].value[3]) return false;
    }
    for (int i = 0; i < gpuPhysics.dynamic_voxel_count; ++i) {
        int world_id = gpuPhysics.compact_to_voxel[i];
        if (world_id < 0 || world_id >= voxel_count || !voxels[world_id].simulate) return false;
        Voxel *v = &voxels[world_id];
        GpuVoxelState *g = &gpuPhysics.voxel_stage[i];
        int expected_vgs = !v->sleeping && v->vgs_active;
        if (expected_vgs != g->flags[0] ||
            (voxel_type_is_solid(v->type) ? 0 : v->type) != g->flags[2] ||
            (v->type == VOXEL_TYPE_STRUCTURAL) != ((g->lifecycle[3] & GPU_AMR_META_STRUCTURAL) != 0) ||
            (v->isBullet ? 1 : 0) != g->flags[1] ||
            (v->simulate_dofs ? 1 : 0) != g->flags[3]) return false;
        uint32_t glue_mask = gpu_glued_face_mask(v);
        if ((g->lifecycle[2] & 0x3fu) != glue_mask) return false;
        for (int corner = 0; corner < 8; ++corner) {
            Particle *p = v->particles[corner];
            if (!p) return false;
            ptrdiff_t pool_id = p - particles_pool;
            if (pool_id < 0 || pool_id >= particle_pool_count) return false;
            int compact_id = gpuPhysics.pool_to_compact[pool_id];
            if (compact_id < 0 || g->particle[corner] != (uint32_t)compact_id) return false;
        }
    }
    for (int i = 0; i < vgsHierarchy.node_count; ++i) {
        VgsHierarchyNode *node = &vgsHierarchy.nodes[i];
        GpuVoxelState *g = &gpuPhysics.voxel_stage[gpuPhysics.dynamic_voxel_count + i];
        if ((node->vgs_enabled ? 1 : 0) != g->flags[0] ||
            (node->active ? 1 : 0) != g->flags[3]) return false;
    }
    return true;
}

static bool gpu_refresh_tethers(void) {
    if (gpuPhysics.compact_count <= 0) return true;
    memcpy(gpuPhysics.tether_compare_stage, gpuPhysics.tether_stage,
           (size_t)gpuPhysics.compact_count * sizeof(*gpuPhysics.tether_compare_stage));
    for (int i = 0; i < gpuPhysics.compact_count; ++i) gpuPhysics.tether_stage[i] = -1;
    for (int i = 0; i < gpuPhysics.dynamic_voxel_count; ++i) {
        int world_id = gpuPhysics.compact_to_voxel[i];
        if (world_id < 0 || world_id >= voxel_count) return false;
        Voxel *v = &voxels[world_id];
        if (!voxel_type_is_solid(v->type) || v->isBullet || !v->vgs_active || tetherTag[world_id] <= 0) continue;
        int player = tetherTag[world_id] - 1;
        if(weak_tether_enabled(player))continue;
        if (player < 0 || player >= MAX_COMBATANTS) continue;
        bool gold = players[player].goldTetherHolding;
        int tether_face = players[player].tetherFace;
        if (tether_face < 0 || tether_face >= 6) {
            Vector3 delta = v_sub(tetherTargetByPlayer[player], v->pos);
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
        for (int c = 0; c < (gold ? VOXEL_CORNER_COUNT : 4); ++c) {
            int corner = gold ? c : face_corner_indices[tether_face][c];
            ptrdiff_t pool_id = v->particles[corner] - particles_pool;
            if (pool_id < 0 || pool_id >= particle_pool_count) continue;
            int id = gpuPhysics.pool_to_compact[pool_id];
            if (id < 0 || id >= gpuPhysics.compact_count || gpuPhysics.tether_stage[id] >= 0) continue;
            gpuPhysics.tether_stage[id] = gold ? player + MAX_COMBATANTS : player;
        }
    }
    if (goldReleaseGraceActiveCount > 0) {
        for (int i = 0; i < gpuPhysics.dynamic_voxel_count; ++i) {
            int world_id = gpuPhysics.compact_to_voxel[i];
            if (world_id < 0 || world_id >= voxel_count || goldReleaseGraceFrames[world_id] == 0) continue;
            Voxel *v = &voxels[world_id];
            if (!v->vgs_active) continue;
            for (int c = 0; c < VOXEL_CORNER_COUNT; ++c) {
                if (!v->particles[c]) continue;
                ptrdiff_t pool_id = v->particles[c] - particles_pool;
                if (pool_id < 0 || pool_id >= particle_pool_count) continue;
                int id = gpuPhysics.pool_to_compact[pool_id];
                if (id >= 0 && id < gpuPhysics.compact_count && gpuPhysics.tether_stage[id] < 0)
                    gpuPhysics.tether_stage[id] = 2 * MAX_COMBATANTS;
            }
        }
    }
    gpu_map_weak_tethers();
    bool changed = memcmp(gpuPhysics.tether_compare_stage, gpuPhysics.tether_stage,
                          (size_t)gpuPhysics.compact_count * sizeof(*gpuPhysics.tether_compare_stage)) != 0;
    if (changed) {
        gpu_buffer_update(&gpuPhysics.tether_buffer, gpuPhysics.tether_stage,
                          (size_t)gpuPhysics.compact_count * sizeof(GpuTetherState), 0);
        gpuPhysics.upload_bytes += (uint64_t)((size_t)gpuPhysics.compact_count * sizeof(GpuTetherState));
    }
    gpu_bind_world_buffers();
    gpuPhysics.resident_reuses++;
    return true;
}

static bool gpu_upload_skeleton(int step){
    int count=skeletonConstraintCount;
    if(!count)return true;
    if(count>gpuSkeletonCapacity){
        SkeletonGpuConstraint *next=realloc(gpuSkeletonStage,(size_t)count*sizeof(*next));
        if(!next)return false;gpuSkeletonStage=next;gpuSkeletonCapacity=count;
    }
    for(int i=0;i<count;i++){
        SkeletonConstraint *c=&skeletonConstraints[i];SkeletonGpuConstraint *g=&gpuSkeletonStage[i];memset(g,0,sizeof(*g));
        for(int k=0;k<9;k++){
            Particle *p=k?c->support[k-1]:c->corner;g->corner[k]=UINT32_MAX;
            if(p){ptrdiff_t index=p-particles_pool;if(index>=0&&index<particle_pool_count){int id=gpuPhysics.pool_to_compact[index];if(id>=0)g->corner[k]=(uint32_t)id;}}
        }
        memcpy(g->weight,c->weight,sizeof(g->weight));g->target[0]=c->target.x;g->target[1]=c->target.y;g->target[2]=c->target.z;
        g->previous_target[0]=c->previous_target.x;g->previous_target[1]=c->previous_target.y;g->previous_target[2]=c->previous_target.z;
        g->parameters[0]=c->compliance;g->parameters[1]=c->limit;
    }
    size_t required=32+(size_t)count*sizeof(*gpuSkeletonStage);
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    GpuBuffer *input=&gpuPhysics.skeleton_input[step];
    if(required>input->capacity)return false;
    /* The skeleton kernel reads the same particle-count prefix as the other
     * kernels. Snapshot that prefix alongside this substep's immutable pose. */
    gpu_buffer_update(input,&gpuPhysics.control_stage,sizeof(GpuControlState),0);
#else
    (void)step;
    GpuBuffer *input=&gpuPhysics.control_buffer;
    bool grew=input->capacity<required;
    if(!gpu_buffer_ensure(input,required))return false;
    if(grew)gpu_buffer_update(input,&gpuPhysics.control_stage,sizeof(GpuControlState),0);
    gpu_bind_world_buffers();
#endif
    int header[4]={count,0,0,0};
    gpu_buffer_update(input,header,sizeof header,16);
    gpu_buffer_update(input,gpuSkeletonStage,(size_t)count*sizeof(*gpuSkeletonStage),32);
    return true;
}
static bool gpu_dispatch_substep(float sub_dt,int step) {
    golem_physics_tick(sub_dt);
    if(!gpu_upload_skeleton(step))return false;
    ++vgsFractureEvaluationSerial;
    gpu_set_uniforms(sub_dt);
    bool resident_amr = gpu_resident_amr_enabled();
    bool aabb_collisions = resident_amr && gpu_aabb_collisions_enabled();
    uint32_t aabb_mode = gpu_aabb_collision_mode();
    int total_stage = gpuPhysics.dynamic_voxel_count + gpuPhysics.hierarchy_node_count;
    int hash_items = resident_amr ? sim_particle_count : gpuPhysics.collision_count;
    int hash_size = particle_hash_size_for_count(hash_items);
    int aabb_clear_count = gpuPhysics.particle_slot_capacity;
    if (aabb_clear_count < total_stage) aabb_clear_count = total_stage;
    bool ok = true;
    // Test the positions committed by the preceding substep. Adaptive runs
    // rebuild the tree between calls, so newly refined children reach this
    // check before integration or any constraint projection can move them.
    if (vgsHierarchy.node_count && !PBD_DISABLE_VGS_DEACTIVATION) {
        if (resident_amr) {
            ok = gpu_dispatch_indirect_offset(GPU_MODE_AMR_BREAK_MASK,
                                              gpu_amr_active_indirect_offset());
        } else {
            gpu_set_vgs_layer(0, gpuPhysics.dynamic_voxel_count);
            ok = gpu_dispatch(GPU_MODE_BREAK_MASK, gpuPhysics.dynamic_voxel_count);
            if (ok && vgsHierarchy.node_count) {
                gpu_set_vgs_layer(gpuPhysics.dynamic_voxel_count, vgsHierarchy.node_count);
                ok = gpu_dispatch(GPU_MODE_BREAK_MASK, vgsHierarchy.node_count);
            }
        }
    }
    ok = ok && gpu_dispatch(GPU_MODE_PREPARE_INDIRECT, 1) &&
              (!worldPeriodic || (gpu_dispatch_indirect(GPU_MODE_WRAP_GATHER) &&
                                  gpu_dispatch_indirect(GPU_MODE_WRAP_APPLY))) &&
              gpu_dispatch_indirect(GPU_MODE_INTEGRATE) &&
              gpu_dispatch_indirect(GPU_MODE_RESET);
    if (ok && aabb_collisions) {
        ok = aabb_mode == GPU_AABB_MODE_SPHERE_TREE
            ? gpu_dispatch_indirect(GPU_MODE_AABB_CLEAR)
            : gpu_dispatch(GPU_MODE_AABB_CLEAR, aabb_clear_count);
        if (ok && aabb_mode == GPU_AABB_MODE_SPHERE_TREE) {
            ok = gpu_dispatch_indirect_offset(GPU_MODE_AMR_SPHERE_SETUP,
                                              gpu_amr_active_indirect_offset());
        } else {
            ok = gpu_dispatch(GPU_MODE_AABB_BOUNDS, total_stage);
        }
        if (ok && aabb_mode == GPU_AABB_MODE_TREE) {
            for (int body_id = 0; ok && body_id < amrBodyCount; ++body_id) {
              AmrBody *body = &amrBodies[body_id];
              if (!body->valid || body->lifecycle != AMR_BODY_ACTIVE) continue;
              for (int level = body->levels - 1; ok && level >= 0; --level) {
                gpu_set_vgs_layer(gpuPhysics.dynamic_voxel_count + body->level_start[level],
                                  body->level_count[level]);
                ok = gpu_dispatch(GPU_MODE_AABB_REDUCE, body->level_count[level]);
              }
            }
            gpu_set_vgs_layer(0, total_stage);
        }
    }
    ok = ok && gpu_dispatch(GPU_MODE_HASH_CLEAR, hash_size) &&
         gpu_dispatch_indirect_offset(GPU_MODE_HASH_BUILD, 16) &&
         gpu_dispatch_indirect_offset(GPU_MODE_PAIR_COLLISIONS, 16);
    if (ok && aabb_collisions) {
        if (aabb_mode == GPU_AABB_MODE_HASH)
            ok = gpu_dispatch(GPU_MODE_HASH_CLEAR, hash_size) &&
                 gpu_dispatch(GPU_MODE_AABB_HASH_BUILD, total_stage) &&
                 gpu_dispatch(GPU_MODE_AABB_COLLISIONS, total_stage);
        else if (aabb_mode == GPU_AABB_MODE_TREE)
            ok = gpu_dispatch(GPU_MODE_AABB_TREE_COLLISIONS,
                              gpuPhysics.dynamic_voxel_count);
        else
            ok = gpu_dispatch_indirect_offset(GPU_MODE_AMR_SPHERE_TREE_COLLISIONS,
                                              gpu_amr_active_indirect_offset());
    }
    ok = ok && gpu_dispatch_indirect(GPU_MODE_APPLY);
    // Leaves and hierarchy nodes share the same particle correction buffer.
    // Internal nodes scatter VGS plus trilinear/pseudoinverse weld corrections
    // from one position snapshot; apply all scales together once per iteration.
    if (ok && !vgsHierarchy.node_count && !PBD_DISABLE_VGS_DEACTIVATION) {
        gpu_set_vgs_layer(0, gpuPhysics.dynamic_voxel_count);
        ok = gpu_dispatch(GPU_MODE_BREAK_MASK, gpuPhysics.dynamic_voxel_count);
    }
    int vgs_count = !vgsHierarchy.node_count ? gpuPhysics.dynamic_voxel_count : resident_amr
        ? (gpuPhysics.dynamic_voxel_count + gpuPhysics.hierarchy_node_count) * 2
        : gpuPhysics.constraint_count;
    for (int it = 0; ok && it < (skeletonConstraintCount ? 12 : PBD_CONSTRAINT_ITERS); ++it) {
        gpu_set_vgs_layer(0, vgs_count);
        ok = (it >= PBD_CONSTRAINT_ITERS
              ? gpu_dispatch(GPU_MODE_SKELETON_SHAPE, gpuPhysics.dynamic_voxel_count)
              : resident_amr
              ? gpu_dispatch_indirect_offset(GPU_MODE_VGS, 52)
              : gpu_dispatch(GPU_MODE_VGS, vgs_count)) &&
             gpu_dispatch_indirect(GPU_MODE_APPLY);
        if(ok && skeletonConstraintCount){
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
            fps_metal_bind_buffer(FPS_GPU_BUFFER_CONTROL,(void *)gpuPhysics.skeleton_input[step].id);
#endif
            ok=gpu_dispatch(GPU_MODE_SKELETON,skeletonConstraintCount);
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
            fps_metal_bind_buffer(FPS_GPU_BUFFER_CONTROL,(void *)gpuPhysics.control_buffer.id);
#endif
            ok=ok && gpu_dispatch_indirect(GPU_MODE_APPLY);
        }
    }
    ok = ok && gpu_dispatch_indirect_offset(GPU_MODE_STATIC_COLLISIONS, 16);
    if (ok && aabb_collisions) {
        if (aabb_mode == GPU_AABB_MODE_SPHERE_TREE)
            ok = gpu_dispatch_indirect_offset(GPU_MODE_AMR_SPHERE_STATIC_COLLISIONS,
                                              gpu_amr_active_indirect_offset());
        else
            ok = gpu_dispatch(GPU_MODE_AABB_BOUNDS, total_stage) &&
                 gpu_dispatch(GPU_MODE_AABB_STATIC_COLLISIONS, total_stage);
        ok = ok && gpu_dispatch_indirect(GPU_MODE_APPLY);
    }
    ok = ok && gpu_dispatch(GPU_MODE_WAKE_GATHER, gpuPhysics.dynamic_voxel_count) &&
         gpu_dispatch_indirect(GPU_MODE_FINALIZE_PARTICLES) &&
         gpu_dispatch(GPU_MODE_FINALIZE_VOXELS, gpuPhysics.dynamic_voxel_count);
    return ok;
}

static bool gpu_dispatch_amr(float sub_dt, bool use_deformation) {
    if (!gpu_resident_amr_enabled()) return true;
    int total_stage = gpuPhysics.dynamic_voxel_count + gpuPhysics.hierarchy_node_count;
    int particles = gpuPhysics.particle_slot_capacity;
    gpu_set_uniforms(sub_dt);
    gpu_set_vgs_layer(use_deformation ? 1 : 0, total_stage);
    bool ok = gpu_dispatch_indirect_offset(GPU_MODE_AMR_SAMPLE, 52) &&
           gpu_dispatch(GPU_MODE_AMR_SAMPLE_COMPLETE, 1) &&
           gpu_dispatch_indirect_offset(GPU_MODE_AMR_SELECT,
                                        gpu_amr_active_indirect_offset()) &&
           gpu_dispatch_indirect_offset(GPU_MODE_AMR_RESOLVE,
                                        gpu_amr_active_indirect_offset()) &&
           gpu_dispatch(GPU_MODE_AMR_PREPARE_TRANSITION, 1) &&
           // Mass scatter reuses this scratch even without a topology change.
           gpu_dispatch(GPU_MODE_AMR_TRANSITION_CLEAR, particles) &&
           (gpuPhysics.partial_relation_count
             ? gpu_dispatch(GPU_MODE_AMR_TRANSITION_SCATTER,
                            (int)gpuPhysics.partial_global_job_count >
                                gpuPhysics.hierarchy_node_count * 8
                              ? (int)gpuPhysics.partial_global_job_count
                              : gpuPhysics.hierarchy_node_count * 8)
             : gpu_dispatch_indirect_offset(GPU_MODE_AMR_TRANSITION_SCATTER,
                                            gpu_amr_active_indirect_offset())) &&
           gpu_dispatch_indirect_offset(GPU_MODE_AMR_TRANSITION_APPLY,
                                        gpu_amr_transition_indirect_offset()) &&
           gpu_dispatch(GPU_MODE_AMR_CLEAR, 1) &&
           gpu_dispatch_indirect_offset(GPU_MODE_AMR_TOPOLOGY_APPLY,
                                        gpu_amr_active_indirect_offset()) &&
           gpu_dispatch(GPU_MODE_AMR_ACTIVE_CLEAR, 1);
    gpu_set_vgs_layer(0, total_stage);
    ok = ok && gpu_dispatch(GPU_MODE_FINALIZE_VOXELS, gpuPhysics.dynamic_voxel_count) &&
           gpu_dispatch(GPU_MODE_AMR_COMPILE, total_stage) &&
           gpu_dispatch(GPU_MODE_AMR_PREPARE_INDIRECT, 1) &&
           gpu_dispatch_indirect_offset(GPU_MODE_AMR_MASS_SCATTER,
                                        gpu_amr_active_indirect_offset()) &&
           gpu_dispatch(GPU_MODE_AMR_COMPACT, particles) &&
           gpu_dispatch(GPU_MODE_AMR_PREPARE_INDIRECT, 1);
    // Remassing must finish before selecting dormant targets.  A single gather
    // covers both full and partial ancestors and every unique fine corner.
    return ok && gpu_dispatch(GPU_MODE_AMR_TRANSITION_CLEAR, particles) &&
           gpu_dispatch(GPU_MODE_AMR_DORMANT_SCATTER, gpuPhysics.compact_count) &&
           gpu_dispatch(GPU_MODE_AMR_TRANSITION_APPLY, particles);
}

static bool gpu_rebuild_topology_if_needed(void) {
    return true;
}

static bool gpu_forced_step_failure_consumed = false;
static bool gpu_forced_validation_failure_consumed = false;

static int gpu_physics_steps(float dt, int fixed_steps, int substeps) {
    gpu_clear_step_failure();
    if (fixed_steps <= 0 || substeps <= 0) return 0;
    if (vgsHierarchy.adaptive && vgsHierarchy.node_count > 0 &&
        !gpu_resident_amr_enabled()) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT,
                             "GPU backend lacks resident AMR support; using CPU AMR");
        return 0;
    }
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    if (vgsHierarchy.node_count && !fps_metal_supports_vgs_hierarchy()) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT,
                             "Metal library lacks hierarchical VGS support");
        return 0;
    }
#endif
    if (getenv("FPS_FORCE_GPU_STEP_FAILURE") != NULL) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, "forced GPU step failure");
        return 0;
    }
    if (getenv("FPS_FORCE_GPU_STEP_FAILURE_ONCE") != NULL && !gpu_forced_step_failure_consumed) {
        gpu_forced_step_failure_consumed = true;
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, "forced one-time GPU step failure");
        return 0;
    }
    if (gpuTransferMode == GPU_TRANSFER_RESIDENT && gpu_resident_matches_cpu()) {
        if (!gpu_refresh_tethers()) {
            gpu_set_step_failure(PHYSICS_GPU_FAILURE_VALIDATION, "GPU resident tether mapping validation failed");
            return 0;
        }
    } else {
        gpuPhysics.resident_valid = false;
        double pack_started = GetTime();
        if (!gpu_pack_world()) {
            gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, "GPU world packing or staging allocation failed");
            return 0;
        }
        gpuPhysics.pack_ms += (GetTime() - pack_started) * 1000.0;
        if (!gpu_upload_world()) {
            gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, "GPU buffer allocation or world upload failed");
            return 0;
        }
    }
    float sub_dt = dt / (float)substeps;
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    if(goActive && !goCombatDead){
        /* Animated fixed ticks are submitted individually. golem_physics_tick
         * can discard welds within a tick but cannot add any after prepare. */
        size_t max_constraints=(size_t)goWeldCount*4+GM_COUNT*4+(size_t)goCount*8;
        for(int step=0;step<PBD_SUBSTEPS;step++){
            if(!gpu_buffer_ensure(&gpuPhysics.skeleton_input[step],32+max_constraints*sizeof(*gpuSkeletonStage))){
                gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT,"Metal skeleton input allocation failed");
                return 0;
            }
        }
    }
    if (!fps_metal_begin_batch(gpuPhysics.hierarchy_node_count != 0)) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, "Metal failed to begin a compute batch");
        return 0;
    }
#else
    rlEnableShader(gpuPhysics.program);
#endif
    double dispatch_started = GetTime();
    bool ok = true;
    for (int fixed = 0; ok && fixed < fixed_steps; ++fixed) {
        for (int step = 0; step < substeps; ++step) {
            if (!gpu_dispatch_substep(sub_dt,step)) { ok = false; break; }
            if (!gpu_dispatch_amr(sub_dt, step == substeps - 1)) { ok = false; break; }
        }
        if (ok) ok = gpu_rebuild_topology_if_needed();
    }
    gpuPhysics.dispatch_ms += (GetTime() - dispatch_started) * 1000.0;
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    bool batch_finished = fps_metal_end_batch();
    FpsMetalProfileInfo minfo;
    fps_metal_get_profile_info(&minfo);
    gpuPhysics.encode_ms += minfo.last_encode_ms;
    gpuPhysics.gpu_exec_ms += minfo.last_gpu_exec_ms;
    gpuPhysics.gpu_wait_ms += minfo.last_wait_ms;
#else
    rlDisableShader();
    bool batch_finished = true;
#endif
    if (!ok) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, "GPU compute dispatch failed");
        return 0;
    }
    if (!batch_finished) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, "Metal compute batch completion failed");
        return 0;
    }
    if (getenv("FPS_FORCE_GPU_VALIDATION_FAILURE_ONCE") != NULL &&
        !gpu_forced_validation_failure_consumed) {
        gpu_forced_validation_failure_consumed = true;
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_VALIDATION, "forced one-time GPU validation failure");
        return 0;
    }
    if (!gpu_validate_and_commit()) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_VALIDATION, "GPU readback or state validation failed");
        return 0;
    }
    return fixed_steps;
}

static bool gpu_physics_init(void) {
    gpu_clear_step_failure();
#if defined(__APPLE__) && defined(FPS_GPU_METAL)
    physicsBackend.gpu_compiled = true;
    if (getenv("FPS_FORCE_GPU_INIT_FAILURE") != NULL) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "forced GPU initialization failure");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, physicsBackend.fallback_reason);
        return false;
    }
    if (!fps_metal_initialize("shaders/pbd/pbd_pipeline.metallib", &gpuPhysics.max_ssbo_size,
                              physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason))) {
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, physicsBackend.fallback_reason);
        return false;
    }
    if (!gpuPhysics.pool_to_compact)
        gpuPhysics.pool_to_compact = malloc((size_t)MAX_PARTICLES * sizeof(*gpuPhysics.pool_to_compact));
    if (!gpuPhysics.pool_to_compact) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "GPU particle map allocation failed");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, physicsBackend.fallback_reason);
        gpu_physics_release_resources();
        return false;
    }
    gpuPhysics.ready = true;
    gpuPhysics.static_uploaded_generation = 0;
    physicsBackend.gpu_available = true;
    return true;
#elif !defined(GRAPHICS_API_OPENGL_43)
    physicsBackend.gpu_compiled = false;
#if defined(__APPLE__)
    snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "binary was built without Metal compute support");
#else
    snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "binary was built without OpenGL 4.3 compute support");
#endif
    gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT, physicsBackend.fallback_reason);
    return false;
#else
    physicsBackend.gpu_compiled = true;
    if (getenv("FPS_FORCE_GPU_INIT_FAILURE") != NULL) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "forced GPU initialization failure");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, physicsBackend.fallback_reason);
        return false;
    }
    if (rlGetVersion() != RL_OPENGL_43) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "raylib did not create an OpenGL 4.3 context");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT, physicsBackend.fallback_reason);
        return false;
    }
    GLint max_bindings = 0, max_invocations = 0;
    GLint64 max_block = 0;
    glGetIntegerv(GL_MAX_SHADER_STORAGE_BUFFER_BINDINGS, &max_bindings);
    glGetIntegerv(GL_MAX_COMPUTE_WORK_GROUP_INVOCATIONS, &max_invocations);
    glGetInteger64v(GL_MAX_SHADER_STORAGE_BLOCK_SIZE, &max_block);
    if (max_bindings < FPS_GPU_BUFFER_COUNT || max_invocations < 128 || max_block < 1024 * 1024) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason),
                 "insufficient compute limits (bindings=%d invocations=%d block=%lld)",
                 max_bindings, max_invocations, (long long)max_block);
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT, physicsBackend.fallback_reason);
        return false;
    }
    gpuPhysics.max_ssbo_size = (long long)max_block;
    char *source = LoadFileText("shaders/pbd/pbd_pipeline.comp");
    if (!source) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "missing shaders/pbd/pbd_pipeline.comp");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT, physicsBackend.fallback_reason);
        return false;
    }
    unsigned int shader = glCreateShader(GL_COMPUTE_SHADER);
    const char *shader_source = source;
    glShaderSource(shader, 1, &shader_source, NULL);
    glCompileShader(shader);
    GLint shader_compiled = GL_FALSE;
    glGetShaderiv(shader, GL_COMPILE_STATUS, &shader_compiled);
    if (shader_compiled == GL_FALSE) {
        char compile_log[2048] = { 0 };
        glGetShaderInfoLog(shader, (GLsizei)sizeof(compile_log) - 1, NULL, compile_log);
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason),
                 "PBD compute shader compilation failed: %.1800s", compile_log);
        glDeleteShader(shader);
        shader = 0;
    }
    UnloadFileText(source);
    if (shader == 0) {
        if (!physicsBackend.fallback_reason[0])
            snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "PBD compute shader compilation failed");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT, physicsBackend.fallback_reason);
        return false;
    }
    gpuPhysics.program = glCreateProgram();
    glAttachShader(gpuPhysics.program, shader);
    glLinkProgram(gpuPhysics.program);
    GLint program_linked = GL_FALSE;
    glGetProgramiv(gpuPhysics.program, GL_LINK_STATUS, &program_linked);
    if (program_linked == GL_FALSE) {
        char link_log[2048] = { 0 };
        glGetProgramInfoLog(gpuPhysics.program, (GLsizei)sizeof(link_log) - 1, NULL, link_log);
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason),
                 "PBD compute shader link failed: %.1800s", link_log);
        glDeleteProgram(gpuPhysics.program);
        gpuPhysics.program = 0;
    }
    glDeleteShader(shader);
    if (gpuPhysics.program == 0) {
        if (!physicsBackend.fallback_reason[0])
            snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "PBD compute shader link failed");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT, physicsBackend.fallback_reason);
        return false;
    }
    static const char *names[GPU_LOC_COUNT] = {
        "uMode", "uParticleCount", "uSimCount", "uVoxelCount", "uVgsBegin", "uVgsCount",
        "uStaticColliderCount", "uHashSize", "uStaticHashSize",
        "uActivePlayers", "uDt", "uVoxelSize", "uParticleHashStep", "uFloorSize", "uGravity", "uVelocityDamping",
        "uSor", "uCollisionRelaxation", "uVgsAlpha", "uVgsBeta", "uVgsVolume", "uVgsEpsilon",
        "uStrainBreakThreshold", "uShearBreakThreshold", "uFractureProbability",
        "uFractureEvaluationSerial", "uTetherSpring", "uTetherDamping",
        "uBreakDampFrames", "uRestGridStep", "uPlayerPosHalf", "uPlayerExtents", "uTetherTarget"
    };
    for (int i = 0; i < GPU_LOC_COUNT; ++i) {
        gpuPhysics.loc[i] = rlGetLocationUniform(gpuPhysics.program, names[i]);
        if (gpuPhysics.loc[i] < 0) {
            snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "compute shader uniform missing: %s", names[i]);
            gpu_set_step_failure(PHYSICS_GPU_FAILURE_PERMANENT, physicsBackend.fallback_reason);
            gpu_physics_release_resources();
            return false;
        }
    }
    if (!gpuPhysics.pool_to_compact)
        gpuPhysics.pool_to_compact = malloc((size_t)MAX_PARTICLES * sizeof(*gpuPhysics.pool_to_compact));
    if (!gpuPhysics.pool_to_compact) {
        snprintf(physicsBackend.fallback_reason, sizeof(physicsBackend.fallback_reason), "GPU particle map allocation failed");
        gpu_set_step_failure(PHYSICS_GPU_FAILURE_TRANSIENT, physicsBackend.fallback_reason);
        gpu_physics_release_resources();
        return false;
    }
    gpuPhysics.ready = true;
    gpuPhysics.static_uploaded_generation = 0;
    physicsBackend.gpu_available = true;
    return true;
#endif
}

#if defined(GRAPHICS_API_OPENGL_43)
static bool gpu_fluid_hull_init(void) {
    if (gpuPhysics.hull_program != 0) return true;
    char *source = LoadFileText("shaders/pbd/fluid_hull.comp");
    if (!source) return false;
    unsigned int shader = glCreateShader(GL_COMPUTE_SHADER);
    const char *shader_source = source;
    glShaderSource(shader, 1, &shader_source, NULL);
    glCompileShader(shader);
    GLint shader_compiled = GL_FALSE;
    glGetShaderiv(shader, GL_COMPILE_STATUS, &shader_compiled);
    UnloadFileText(source);
    if (shader == 0) return false;
    gpuPhysics.hull_program = rlLoadComputeShaderProgram(shader);
    glDeleteShader(shader);
    if (gpuPhysics.hull_program == 0) return false;
    static const char *names[9] = {
        "uMode", "uSimCount", "uFluidCount", "uOccupancyOrigin", "uOccupancyDims",
        "uCubeOrigin", "uCubeDims", "uCellSize", "uMaxVertices"
    };
    for (int i = 0; i < 9; ++i) {
        gpuPhysics.hull_loc[i] = rlGetLocationUniform(gpuPhysics.hull_program, names[i]);
        if (gpuPhysics.hull_loc[i] < 0) {
            rlUnloadShaderProgram(gpuPhysics.hull_program);
            gpuPhysics.hull_program = 0;
            return false;
        }
    }
    return true;
}

static bool gpu_fluid_hull_configure_mesh(void) {
    if (gpuPhysics.hull_mesh.vaoId != 0 &&
        gpuPhysics.hull_position_id == gpuPhysics.hull_position_buffer.id &&
        gpuPhysics.hull_normal_id == gpuPhysics.hull_normal_buffer.id) return true;
    if (gpuPhysics.hull_mesh.vaoId != 0) rlUnloadVertexArray(gpuPhysics.hull_mesh.vaoId);
    if (!gpuPhysics.hull_mesh.vboId) {
        gpuPhysics.hull_mesh.vboId = RL_CALLOC(9, sizeof(unsigned int));
        if (!gpuPhysics.hull_mesh.vboId) return false;
    }
    gpuPhysics.hull_mesh.vaoId = rlLoadVertexArray();
    if (gpuPhysics.hull_mesh.vaoId == 0) return false;
    rlEnableVertexArray(gpuPhysics.hull_mesh.vaoId);
    rlEnableVertexBuffer((unsigned int)gpuPhysics.hull_position_buffer.id);
    rlSetVertexAttribute(RL_DEFAULT_SHADER_ATTRIB_LOCATION_POSITION, 3, RL_FLOAT, 0, 0, 0);
    rlEnableVertexAttribute(RL_DEFAULT_SHADER_ATTRIB_LOCATION_POSITION);
    rlEnableVertexBuffer((unsigned int)gpuPhysics.hull_normal_buffer.id);
    rlSetVertexAttribute(RL_DEFAULT_SHADER_ATTRIB_LOCATION_NORMAL, 3, RL_FLOAT, 0, 0, 0);
    rlEnableVertexAttribute(RL_DEFAULT_SHADER_ATTRIB_LOCATION_NORMAL);
    rlDisableVertexBuffer();
    rlDisableVertexArray();
    gpuPhysics.hull_mesh.vboId[RL_DEFAULT_SHADER_ATTRIB_LOCATION_POSITION] = (unsigned int)gpuPhysics.hull_position_buffer.id;
    gpuPhysics.hull_mesh.vboId[RL_DEFAULT_SHADER_ATTRIB_LOCATION_NORMAL] = (unsigned int)gpuPhysics.hull_normal_buffer.id;
    gpuPhysics.hull_position_id = gpuPhysics.hull_position_buffer.id;
    gpuPhysics.hull_normal_id = gpuPhysics.hull_normal_buffer.id;
    return true;
}

static bool gpu_fluid_hull_draw(Material material) {
    gpuPhysics.last_hull_used_gpu = false;
    if (!gpuPhysics.ready || active_fluid_particle_count <= 0 || !gpu_fluid_hull_init()) return false;
    int min_cell[3] = { INT_MAX, INT_MAX, INT_MAX };
    int max_cell[3] = { INT_MIN, INT_MIN, INT_MIN };
    int renderable = 0;
    for (int i = 0; i < active_fluid_particle_count; ++i) {
        Particle *p = fluid_particles[i];
        if (!p || !p->active || !v_isfinite(p->pos)) continue;
        int c[3] = { (int)floorf(p->pos.x / PBF_HULL_CELL_SIZE),
                     (int)floorf(p->pos.y / PBF_HULL_CELL_SIZE),
                     (int)floorf(p->pos.z / PBF_HULL_CELL_SIZE) };
        for (int axis = 0; axis < 3; ++axis) {
            if (c[axis] < min_cell[axis]) min_cell[axis] = c[axis];
            if (c[axis] > max_cell[axis]) max_cell[axis] = c[axis];
        }
        renderable++;
    }
    if (renderable == 0) return false;
    int occupancy_origin[3], occupancy_dims[3], cube_origin[3], cube_dims[3];
    size_t occupancy_count = 1, cube_count = 1;
    for (int axis = 0; axis < 3; ++axis) {
        occupancy_origin[axis] = min_cell[axis] - 2;
        occupancy_dims[axis] = max_cell[axis] - min_cell[axis] + 5;
        cube_origin[axis] = min_cell[axis] - 1;
        cube_dims[axis] = max_cell[axis] - min_cell[axis] + 3;
        if (occupancy_dims[axis] <= 0 || cube_dims[axis] <= 0 ||
            occupancy_count > SIZE_MAX / (size_t)occupancy_dims[axis] ||
            cube_count > SIZE_MAX / (size_t)cube_dims[axis]) return false;
        occupancy_count *= (size_t)occupancy_dims[axis];
        cube_count *= (size_t)cube_dims[axis];
    }
    if (cube_count > SIZE_MAX / 18u) return false;
    size_t max_vertices = cube_count * 18u;
    if (max_vertices > UINT_MAX || max_vertices > SIZE_MAX / (3u * sizeof(float))) return false;
    if (!gpu_buffer_ensure(&gpuPhysics.hull_occupancy_buffer, occupancy_count * sizeof(uint32_t)) ||
        !gpu_buffer_ensure(&gpuPhysics.hull_net_vertex_buffer, cube_count * 4u * sizeof(float)) ||
        !gpu_buffer_ensure(&gpuPhysics.hull_net_active_buffer, cube_count * sizeof(uint32_t)) ||
        !gpu_buffer_ensure(&gpuPhysics.hull_position_buffer, max_vertices * 3u * sizeof(float)) ||
        !gpu_buffer_ensure(&gpuPhysics.hull_normal_buffer, max_vertices * 3u * sizeof(float)) ||
        !gpu_buffer_ensure(&gpuPhysics.hull_counter_buffer, 4u * sizeof(uint32_t)) ||
        !gpu_fluid_hull_configure_mesh()) return false;
    rlBindShaderBuffer((unsigned int)gpuPhysics.particle_buffer.id, 0);
    rlBindShaderBuffer((unsigned int)gpuPhysics.sim_id_buffer.id, 1);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hull_occupancy_buffer.id, 2);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hull_net_vertex_buffer.id, 3);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hull_net_active_buffer.id, 4);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hull_position_buffer.id, 5);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hull_normal_buffer.id, 6);
    rlBindShaderBuffer((unsigned int)gpuPhysics.hull_counter_buffer.id, 7);
    rlEnableShader(gpuPhysics.hull_program);
    if (gpuPhysics.hull_time_query != 0) glBeginQuery(GL_TIME_ELAPSED, gpuPhysics.hull_time_query);
    rlSetUniform(gpuPhysics.hull_loc[1], &sim_particle_count, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.hull_loc[2], &active_fluid_particle_count, SHADER_UNIFORM_INT, 1);
    rlSetUniform(gpuPhysics.hull_loc[3], occupancy_origin, SHADER_UNIFORM_IVEC3, 1);
    rlSetUniform(gpuPhysics.hull_loc[4], occupancy_dims, SHADER_UNIFORM_IVEC3, 1);
    rlSetUniform(gpuPhysics.hull_loc[5], cube_origin, SHADER_UNIFORM_IVEC3, 1);
    rlSetUniform(gpuPhysics.hull_loc[6], cube_dims, SHADER_UNIFORM_IVEC3, 1);
    float cell_size = PBF_HULL_CELL_SIZE;
    unsigned int max_vertices_uniform = (unsigned int)max_vertices;
    rlSetUniform(gpuPhysics.hull_loc[7], &cell_size, SHADER_UNIFORM_FLOAT, 1);
    rlSetUniform(gpuPhysics.hull_loc[8], &max_vertices_uniform, SHADER_UNIFORM_UINT, 1);
    int modes[4] = { 0, 1, 2, 3 };
    size_t clear_count = occupancy_count > cube_count ? occupancy_count : cube_count;
    const size_t counts[4] = { clear_count, (size_t)active_fluid_particle_count, cube_count, occupancy_count };
    for (int pass = 0; pass < 4; ++pass) {
        rlSetUniform(gpuPhysics.hull_loc[0], &modes[pass], SHADER_UNIFORM_INT, 1);
        rlComputeShaderDispatch((unsigned int)((counts[pass] + 127u) / 128u), 1, 1);
        glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | GL_VERTEX_ATTRIB_ARRAY_BARRIER_BIT |
                        GL_BUFFER_UPDATE_BARRIER_BIT);
    }
    rlDisableShader();
    if (gpuPhysics.hull_time_query != 0) glEndQuery(GL_TIME_ELAPSED);
    uint32_t counters[4] = { 0, 0, 0, 0 };
    rlReadShaderBuffer((unsigned int)gpuPhysics.hull_counter_buffer.id, counters, sizeof(counters), 0);
    if (gpuPhysics.hull_time_query != 0) {
        GLuint64 nanoseconds = 0;
        glGetQueryObjectui64v(gpuPhysics.hull_time_query, GL_QUERY_RESULT, &nanoseconds);
        gpuPhysics.last_hull_gpu_ms = (double)nanoseconds / 1000000.0;
    }
    if (counters[1] != 0 || counters[0] == 0) return false;
    gpuPhysics.hull_mesh.vertexCount = (int)counters[0];
    gpuPhysics.hull_mesh.triangleCount = (int)counters[0] / 3;
    rlDisableBackfaceCulling();
    DrawMesh(gpuPhysics.hull_mesh, material, MatrixIdentity());
    rlEnableBackfaceCulling();
    gpuPhysics.last_hull_used_gpu = true;
    return true;
}
#else
static bool gpu_fluid_hull_draw(Material material) { (void)material; return false; }
#endif
