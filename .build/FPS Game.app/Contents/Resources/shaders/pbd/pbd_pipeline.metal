#include <metal_stdlib>
using namespace metal;

constant bool hasHierarchy [[function_constant(0)]];
constant int sphereMode [[function_constant(1)]];

struct ParticleState {
    float4 pos_radius;
    float4 prev_inv_mass;
    float4 predicted_base_inv_mass;
    float4 velocity;
};

struct VoxelState {
    uint4 particle_0_3;
    uint4 particle_4_7;
    float4 pos_rest_edge;
    float4 velocity_rest_volume;
    int4 flags;
    float4 bounds_min;
    float4 bounds_max;
    uint4 lifecycle;
    float4 rest_shape;
};

struct StaticCollider { float4 center, bounds_min, bounds_max; };

struct AmrState {
    float latest[8];
    float previous[8];
};

struct AmrScratch {
    atomic_uint position_sum[4];
    atomic_uint velocity_sum_mass[4];
};

struct AabbState {
    float4 previous_min;
    float4 previous_max;
    float4 predicted_min;
    float4 predicted_max;
    int4 cell_level;
    uint4 meta;
};

struct AabbControl {
    atomic_uint proxy_count;
    atomic_uint candidate_count;
    atomic_uint contact_count;
    atomic_uint overflow;
    uint total_stage_count;
    uint enabled;
    uint mode;
    atomic_uint node_visit_count;
    atomic_uint bounds_reject_count;
    atomic_uint empty_reject_count;
    atomic_uint max_stack_depth;
    uint static_row_words;
};

struct AmrControl {
    uint constraint_count, frame_refine_count, frame_coarsen_count, topology_generation;
    uint overflow, hierarchy_count, total_stage_count, levels;
    uint sample_count, use_deformation, particle_capacity, constraint_capacity;
    float curvature_threshold, threshold_factor, deformation_coarse_fraction, deformation_fine_fraction;
    float mass_density;
    uint total_refine_count, total_coarsen_count, changed;
    uint padding[4];
};

struct GpuUniforms {
    int particle_count, sim_count, voxel_count, static_collider_count;
    int hash_size, static_hash_size, active_players, break_damp_frames;
    int mode;
    int vgs_color, integer_padding_1, integer_padding_2;
    float dt, voxel_size, floor_size, gravity;
    float velocity_damping, sor, collision_relaxation, vgs_alpha;
    float vgs_beta, vgs_epsilon, strain_threshold, shear_threshold;
    float tether_spring, tether_damping, rest_grid_step, particle_hash_step;
    float vgs_volume, fracture_probability;
    uint fracture_evaluation_serial;
    float float_padding;
    float4 players[28];
    float4 player_extents[28];
    float4 tether_targets[28];
};

inline float3 periodicDelta(float3 d,constant GpuUniforms &u) {
    if(u.floor_size<0)d.xz-=floor((d.xz-u.floor_size)/(-2*u.floor_size))*(-2*u.floor_size);
    return d;
}
inline int3 periodicCell(int3 c,float cellSize,constant GpuUniforms &u) {
    if(u.floor_size<0){int h=int(round(-u.floor_size/cellSize)),n=2*h;c.x=((c.x+h)%n+n)%n-h;c.z=((c.z+h)%n+n)%n-h;}return c;
}
inline StaticCollider periodicCollider(StaticCollider b,float3 pos,constant GpuUniforms &u) {
    float3 center=(b.bounds_min.xyz+b.bounds_max.xyz)*.5f;
    float3 shift=pos+periodicDelta(center-pos,u)-center;
    b.bounds_min.xyz+=shift;b.bounds_max.xyz+=shift;return b;
}
static_assert(sizeof(ParticleState) == 64, "ParticleState layout mismatch");
static_assert(sizeof(VoxelState) == 144, "VoxelState layout mismatch");
static_assert(sizeof(StaticCollider) == 48, "StaticCollider layout mismatch");
static_assert(sizeof(GpuUniforms) == 1472, "GpuUniforms layout mismatch");
static_assert(sizeof(AmrState) == 64, "AmrState layout mismatch");
static_assert(sizeof(AmrScratch) == 32, "AmrScratch layout mismatch");
static_assert(sizeof(AmrControl) == 96, "AmrControl layout mismatch");
static_assert(sizeof(AabbState) == 96, "AabbState layout mismatch");
static_assert(sizeof(AabbControl) == 48, "AabbControl layout mismatch");

constant int MODE_RESET = 0;
constant int MODE_INTEGRATE = 1;
constant int MODE_HASH_CLEAR = 2;
constant int MODE_HASH_BUILD = 3;
constant int MODE_SCENE_COLLISIONS = 4;
constant int MODE_PAIR_COLLISIONS = 5;
constant int MODE_APPLY = 6;
constant int MODE_VGS = 7;
constant int MODE_STATIC_COLLISIONS = 8;
constant int MODE_BREAK_MASK = 9;
constant int MODE_FINALIZE_PARTICLES = 10;
constant int MODE_FINALIZE_VOXELS = 11;
constant int MODE_SPLIT_BREAKS = 12;
constant int MODE_PREPARE_INDIRECT = 13;
constant int MODE_WAKE_GATHER = 14;
constant int MODE_WAKE_APPLY = 15;
constant int MODE_TOPOLOGY_REBUILD_SERIAL = 16;
constant int MODE_HIERARCHY_MASK = 17;
constant int MODE_AMR_CLEAR = 18;
constant int MODE_AMR_SAMPLE = 19;
constant int MODE_AMR_SAMPLE_COMPLETE = 20;
constant int MODE_AMR_SELECT = 21;
constant int MODE_AMR_RESOLVE = 22;
constant int MODE_AMR_TRANSITION_CLEAR = 23;
constant int MODE_AMR_TRANSITION_SCATTER = 24;
constant int MODE_AMR_TRANSITION_APPLY = 25;
constant int MODE_AMR_TOPOLOGY_APPLY = 26;
constant int MODE_AMR_MASS_SCATTER = 27;
constant int MODE_AMR_COMPACT = 28;
constant int MODE_AMR_COMPILE = 29;
constant int MODE_AMR_PREPARE_INDIRECT = 30;
constant int MODE_AMR_DORMANT_SCATTER = 31;
constant int MODE_AABB_CLEAR = 32;
constant int MODE_AABB_BOUNDS = 33;
constant int MODE_AABB_HASH_BUILD = 34;
constant int MODE_AABB_COLLISIONS = 35;
constant int MODE_AABB_STATIC_COLLISIONS = 36;
constant int MODE_AABB_REDUCE = 37;
constant int MODE_AABB_TREE_COLLISIONS = 38;
constant int MODE_AMR_SPHERE_SETUP = 39;
constant int MODE_AMR_SPHERE_TREE_COLLISIONS = 40;
constant int MODE_AMR_SPHERE_STATIC_COLLISIONS = 41;
constant int MODE_AMR_DORMANT_FULL_SNAPSHOT = 42;
constant int MODE_AMR_BREAK_MASK = 43;
constant int MODE_AMR_ACTIVE_CLEAR = 44;
constant int MODE_AMR_PREPARE_TRANSITION = 45;
constant int MODE_WRAP_GATHER = 46;
constant int MODE_WRAP_APPLY = 47;
constant int MODE_SKELETON = 48;
constant int MODE_SKELETON_SHAPE = 49;
constant int CONTROL_FLAG_OVERFLOW = 1;
constant int CONTROL_FLAG_TOPOLOGY_DIRTY = 2;
constant int CONTROL_FLAG_BREAK_OCCURRED = 4;
constant uint AMR_OCCUPANCY_SHIFT = 8u;
constant uint AMR_FORCE_REFINED = 1u << 10u;
constant uint AMR_PARTIAL_EMBEDDED = 1u << 11u;
constant uint AMR_REFINEMENT_FLOOR = 1u << 12u;
constant uint AMR_BODY_MEMBER = 1u << 13u;
constant uint AMR_STRUCTURAL = 1u << 14u;
constant uint AMR_MIXED = 1u << 15u;
constant uint AMR_REAL_MASK_SHIFT = 16u;
constant uint AMR_DECISION_REFINE = 1u;
constant uint AMR_DECISION_COARSEN = 2u;
constant uint AMR_OVERFLOW_CONSTRAINT = 1u;
constant uint AMR_OVERFLOW_PARTICLE = 2u;

// Presence of this entry point identifies libraries with hierarchical VGS support.
kernel void pbd_hierarchy_marker() {}
kernel void pbd_resident_amr_marker() {}
kernel void pbd_sphere_pipelines_marker() {}

constant int FACE_CORNERS[24] = {
    1,3,5,7, 0,2,4,6, 2,3,6,7,
    0,1,4,5, 4,5,6,7, 0,1,2,3
};

inline int controlLoad(device const int *control, int component) {
    return control[component];
}

inline uint voxelParticle(VoxelState v, int corner) {
    return corner < 4 ? v.particle_0_3[corner] : v.particle_4_7[corner - 4];
}

inline uint hashCoord(int3 c, int size) {
    uint h = uint(c.x) * 73856093u;
    h ^= uint(c.y) * 19349663u;
    h ^= uint(c.z) * 83492791u;
    return h & uint(size - 1);
}

inline uint aabbHashCoord(int3 c, int level, int size) {
    uint h = hashCoord(c, size);
    h ^= uint(level + 1) * 2654435761u;
    h ^= h >> 16u;
    return h & uint(size - 1);
}

inline void atomicAddFloat(device atomic_uint *value, float addend) {
    if (addend == 0.0f) return;
    uint expected = atomic_load_explicit(value, memory_order_relaxed);
    uint desired;
    do {
        desired = as_type<uint>(as_type<float>(expected) + addend);
    } while (!atomic_compare_exchange_weak_explicit(value, &expected, desired,
                                                    memory_order_relaxed,
                                                    memory_order_relaxed));
}

inline void accumulate(device atomic_uint *correction, device const int *control,
                       uint id, float3 delta, float weight) {
    if (weight <= 0.0f || id >= uint(controlLoad(control, 0))) return;
    device atomic_uint *base = correction + id * 4u;
    atomicAddFloat(base + 0, delta.x * weight);
    atomicAddFloat(base + 1, delta.y * weight);
    atomicAddFloat(base + 2, delta.z * weight);
    atomicAddFloat(base + 3, weight);
}

inline float3 projectOnto(float3 onto, float3 value, constant GpuUniforms &u) {
    float denom = dot(onto, onto);
    return denom < u.vgs_epsilon ? float3(0.0f) : onto * (dot(onto, value) / denom);
}

inline void resetCorrections(uint gid, device atomic_uint *correction,
                             device uint *simId, device const int *refcount,
                             device const int *control) {
    if (gid >= uint(controlLoad(control, 1))) return;
    uint id = simId[gid];
    if (refcount[id] <= 0) return;
    device float *base = reinterpret_cast<device float *>(correction) + id * 4u;
    base[0] = 0.0f;
    base[1] = 0.0f;
    base[2] = 0.0f;
    base[3] = 0.0f;
}

inline void integrateParticle(uint gid, device ParticleState *particle,
                              device int *tetherOwner, device uint *simId,
                              device const int *refcount, device const int *control,
                              constant GpuUniforms &u) {
    if (gid >= uint(controlLoad(control, 1))) return;
    uint id = simId[gid];
    if (refcount[id] <= 0) return;
    ParticleState p = particle[id];
    p.prev_inv_mass.xyz = p.pos_radius.xyz;
    p.predicted_base_inv_mass.xyz = p.pos_radius.xyz;
    if (p.prev_inv_mass.w > 0.0f) {
        p.velocity.xyz *= u.velocity_damping;
        p.predicted_base_inv_mass.xyz += p.velocity.xyz * u.dt;
        p.predicted_base_inv_mass.y -= u.gravity * u.dt * u.dt;
        int owner = tetherOwner[id];
        int weakMask=owner>=64?owner>>6:0;
        if(owner>=64)owner=(owner&63)-1;
        int player = owner >= 28 ? owner - 28 : owner;
        if (player >= 0 && player < 28) {
            float scale = u.tether_targets[player].w;
            float3 accel = u.tether_targets[player].xyz * u.tether_spring * scale;
            p.predicted_base_inv_mass.xyz += accel * u.dt * u.dt;
            p.velocity.xyz += accel * u.dt;
            float damp = clamp(u.tether_damping * scale * u.dt, 0.0f, 0.9f);
            float3 disp = p.predicted_base_inv_mass.xyz - p.prev_inv_mass.xyz;
            p.predicted_base_inv_mass.xyz = p.prev_inv_mass.xyz + disp * (1.0f - damp);
            p.velocity.xyz *= 1.0f - damp;
        }
        for(int i=0;i<4;i++)if((weakMask&(1<<i))!=0){
            float3 dv=u.tether_targets[i].xyz*p.prev_inv_mass.w*u.dt/float(max(1,refcount[id]));
            p.velocity.xyz+=dv;p.predicted_base_inv_mass.xyz+=dv*u.dt;
        }
    }
    particle[id] = p;
}

inline void clearHash(uint gid, device atomic_int *hashHead, constant GpuUniforms &u) {
    if (gid < uint(u.hash_size)) atomic_store_explicit(&hashHead[gid], -1, memory_order_relaxed);
}

inline void buildHash(uint gid, device ParticleState *particle, device int4 *cell,
                      device uint *collisionId, device atomic_uint *collisionControl,
                      device atomic_int *hashHead,
                      device int *hashNext, device const int *refcount,
                      device const atomic_uint *aabbOwner,
                      device const AabbControl *aabb,
                      device const int *control, constant GpuUniforms &u) {
    if (gid >= atomic_load_explicit(&collisionControl[0], memory_order_relaxed)) return;
    uint id = collisionId[gid];
    if (refcount[id] <= 0) return;
    if (hasHierarchy && aabb->enabled != 0u &&
        atomic_load_explicit(aabbOwner + id, memory_order_relaxed) != 0u) return;
    int3 c = int3(floor(particle[id].predicted_base_inv_mass.xyz / u.particle_hash_step));
    c=periodicCell(c,u.particle_hash_step,u);cell[id].xyz = c;
    uint h = hashCoord(c, u.hash_size);
    hashNext[gid] = atomic_exchange_explicit(&hashHead[h], int(gid), memory_order_relaxed);
}

inline bool skeletonNeighbors(int a,int b){
 if(a<131072||b<131072)return false;a-=131072;b-=131072;
 if(a>=19||b>=19)return false;
 const int parent[19]={-1,0,1,2,2,4,5,2,7,8,1,10,11,1,13,14,2,2,3};
 return a==b||parent[a]==b||parent[b]==a||parent[a]==parent[b];
}
inline void pairCollisions(uint gid, device ParticleState *particle,
                           device atomic_uint *correction, device int4 *cell,
                           device uint *collisionId, device atomic_uint *collisionControl,
                           device atomic_int *hashHead,
                           device int *hashNext, device int *collisionMeta,
                           device const atomic_uint *aabbOwner,
                           device const AabbControl *aabb,
                           device const int *refcount, device const int *control,
                           constant GpuUniforms &u) {
    int collisionCount = int(atomic_load_explicit(&collisionControl[0], memory_order_relaxed));
    if (gid >= uint(collisionCount)) return;
    uint aid = collisionId[gid];
    if (refcount[aid] <= 0) return;
    ParticleState a = particle[aid];
    float wa = a.prev_inv_mass.w;
    if (wa <= 0.0f) return;
    constexpr float eps = 1e-6f;

    float3 scenePos = a.predicted_base_inv_mass.xyz;
    float sceneRadius = a.pos_radius.w;
    for (int playerIndex = 0; playerIndex < u.active_players && playerIndex < 28; ++playerIndex) {
        if (u.players[playerIndex].w < 0.0f) continue;
        float3 halfSize = u.player_extents[playerIndex].xyz;
        float3 playerImage=scenePos+periodicDelta(u.players[playerIndex].xyz-scenePos,u);
        float3 nearest=clamp(scenePos,playerImage-halfSize,playerImage+halfSize);
        float3 sceneDelta = scenePos - nearest;
        float sceneDistSq = dot(sceneDelta, sceneDelta);
        if (sceneDistSq < sceneRadius * sceneRadius) {
            float sceneDist = sqrt(max(sceneDistSq, eps));
            float3 normal = sceneDist > eps ? sceneDelta / sceneDist : float3(0.0f, 1.0f, 0.0f);
            scenePos += normal * (sceneRadius - sceneDist);
        }
    }
    accumulate(correction, control, aid, scenePos - a.predicted_base_inv_mass.xyz, 1.0f);
    if (hasHierarchy && aabb->enabled != 0u &&
        atomic_load_explicit(aabbOwner + aid, memory_order_relaxed) != 0u) return;

    int3 ac = cell[aid].xyz;
    for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
        if (dz < 0 || (dz == 0 && dy < 0) || (dz == 0 && dy == 0 && dx < 0)) continue;
        int3 nc = periodicCell(ac + int3(dx, dy, dz),u.particle_hash_step,u);
        int item = atomic_load_explicit(&hashHead[hashCoord(nc, u.hash_size)], memory_order_relaxed);
        int traversed = 0;
        while (item >= 0 && item < collisionCount && traversed < collisionCount) {
            ++traversed;
            bool sameCell = dx == 0 && dy == 0 && dz == 0;
            if (!sameCell || uint(item) > gid) {
                uint bid = collisionId[item];
                if (refcount[bid] <= 0) {
                    item = hashNext[item]; continue;
                }
                if (all(cell[bid].xyz == nc)) {
                    ParticleState b = particle[bid];
                    device int *metaA = collisionMeta + aid * 4u;
                    device int *metaB = collisionMeta + bid * 4u;
                    if(skeletonNeighbors(metaA[3],metaB[3])){item=hashNext[item];continue;}
                    if (metaA[3] >= 0 && metaA[3] == metaB[3]) {
                        float3 restDelta = float3(metaA[0]-metaB[0], metaA[1]-metaB[1], metaA[2]-metaB[2]) * u.rest_grid_step;
                        float restTarget = a.pos_radius.w + b.pos_radius.w + 1e-5f;
                        if (dot(restDelta, restDelta) <= restTarget * restTarget) {
                            item = hashNext[item]; continue;
                        }
                    }
                    float wb = b.prev_inv_mass.w;
                    float wsum = wa + wb;
                    float3 delta = periodicDelta(a.predicted_base_inv_mass.xyz - b.predicted_base_inv_mass.xyz,u);
                    float distSq = dot(delta, delta);
                    float target = a.pos_radius.w + b.pos_radius.w;
                    if (wsum > 0.0f && distSq < target * target) {
                        float dist = sqrt(max(distSq, eps));
                        float penetration = target - dist;
                        if (penetration > 0.0f) {
                            float3 normal = dist > eps ? delta / dist : float3(1.0f, 0.0f, 0.0f);
                            float scale = u.collision_relaxation * (0.5f * penetration) / wsum;
                            int maxTimer = max(cell[aid].w, cell[bid].w);
                            float damp = u.break_damp_frames > 0
                                ? clamp(1.0f - float(maxTimer) / float(u.break_damp_frames), 0.0f, 1.0f) : 1.0f;
                            if (wa > 0.0f) accumulate(correction, control, aid, normal * (scale * wa * damp), 1.0f);
                            if (wb > 0.0f) accumulate(correction, control, bid, normal * (-scale * wb * damp), 1.0f);
                        }
                    }
                }
            }
            item = hashNext[item];
        }
        if (item >= 0 && item < collisionCount)
            atomic_fetch_add_explicit(collisionControl + 3, 1u, memory_order_relaxed);
    }
}

inline void applyCorrections(uint gid, device ParticleState *particle,
                             device atomic_uint *correction, device uint *simId,
                             device const int *refcount, device const int *control,
                             constant GpuUniforms &u) {
    if (gid >= uint(controlLoad(control, 1))) return;
    uint id = simId[gid];
    if (refcount[id] <= 0) return;
    device float *base = reinterpret_cast<device float *>(correction) + id * 4u;
    float weight = base[3];
    if (weight > 0.0f) {
        float3 sum(base[0], base[1], base[2]);
        particle[id].predicted_base_inv_mass.xyz += sum * (u.sor / weight);
    }
    base[0] = 0.0f;
    base[1] = 0.0f;
    base[2] = 0.0f;
    base[3] = 0.0f;
}

// Separable, precomputed factors of A and R=(A^T A)^-1 A^T.
inline bool amrPartial(VoxelState v);
inline uint partialNodeBase(uint stage, constant GpuUniforms &u);
inline float partialFloat(device const uint *partial, uint index);
inline void amrLoadCorners(uint stage, device const ParticleState *particle,
                           VoxelState v, device const uint *partial,
                           device const int *control, constant GpuUniforms &u,
                           bool predicted, thread float3 corners[8]);
constant float WELD_A[6] = {1.0f, 0.0f, 0.5f, 0.5f, 0.0f, 1.0f};
constant float WELD_R[6] = {5.0f/6.0f, 1.0f/3.0f, -1.0f/6.0f,
                            -1.0f/6.0f, 1.0f/3.0f, 5.0f/6.0f};

inline void scatterHierarchyWeld(uint voxelId, device ParticleState *particle,
                                 device atomic_uint *correction, device VoxelState *voxel,
                                 device const int *control, uint terminalMask,
                                 bool includeCoarsening) {
    VoxelState parent = voxel[voxelId];
    // The break pass runs before projection and may disable this parent after
    // the flat constraint list was built. Suppress its stale weld immediately.
    if (parent.flags.x == 0) return;
    for (int c = 0; c < 8; ++c) {
        uint child = as_type<uint>(c < 4 ? parent.bounds_min[c] : parent.bounds_max[c - 4]);
        if (voxel[child].flags.x == 0) terminalMask &= ~(1u << c);
    }
    if (terminalMask == 0u) return;
    includeCoarsening = includeCoarsening && terminalMask == 0xffu;
    uint fineId[27];
    float3 finePos[27], coarsePos[8];
    for (int c = 0; c < 8; ++c) {
        uint id = voxelParticle(parent, c);
        if (id >= uint(controlLoad(control, 0))) return;
        uint child = as_type<uint>(c < 4 ? parent.bounds_min[c] : parent.bounds_max[c - 4]);
        if ((terminalMask & (1u << c)) != 0u && voxel[child].flags.w == 0) return;
        coarsePos[c] = particle[id].predicted_base_inv_mass.xyz;
    }
    for (int r = 0; r < 27; ++r) {
        int gx = r % 3, gy = (r / 3) % 3, gz = r / 9;
        int childCorner = (gx == 2) | ((gy == 2) << 1) | ((gz == 2) << 2);
        int localCorner = (gx != 0) | ((gy != 0) << 1) | ((gz != 0) << 2);
        uint child = as_type<uint>(childCorner < 4 ? parent.bounds_min[childCorner]
                                                 : parent.bounds_max[childCorner - 4]);
        uint id = voxelParticle(voxel[child], localCorner);
        if (id >= uint(controlLoad(control, 0))) return;
        fineId[r] = id;
        finePos[r] = particle[id].predicted_base_inv_mass.xyz;
    }
    for (int r = 0; r < 27; ++r) {
        int gx = r % 3, gy = (r / 3) % 3, gz = r / 9;
        if (gx != 1 && gy != 1 && gz != 1) continue;
        bool covered = false;
        for (int c = 0; c < 8; ++c) {
            if ((terminalMask & (1u << c)) == 0u) continue;
            int cx = c & 1, cy = (c >> 1) & 1, cz = (c >> 2) & 1;
            covered = covered || (gx >= cx && gx <= cx + 1 &&
                                  gy >= cy && gy <= cy + 1 && gz >= cz && gz <= cz + 1);
        }
        if (!covered) continue;
        float weight = particle[fineId[r]].prev_inv_mass.w;
        if (weight <= 0.0f) continue;
        float3 target(0.0f);
        for (int c = 0; c < 8; ++c) {
            float w = WELD_A[2*gx+(c&1)] * WELD_A[2*gy+((c>>1)&1)] *
                      WELD_A[2*gz+((c>>2)&1)];
            target += coarsePos[c] * w;
        }
        accumulate(correction, control, fineId[r], target - finePos[r], weight);
    }
    if (!includeCoarsening) return;
    for (int c = 0; c < 8; ++c) {
        uint id = voxelParticle(parent, c);
        float weight = particle[id].prev_inv_mass.w;
        if (weight <= 0.0f) continue;
        float3 target(0.0f);
        for (int r = 0; r < 27; ++r) {
            int gx = r % 3, gy = (r / 3) % 3, gz = r / 9;
            float w = WELD_R[3*(c&1)+gx] * WELD_R[3*((c>>1)&1)+gy] *
                      WELD_R[3*((c>>2)&1)+gz];
            target += finePos[r] * w;
        }
        accumulate(correction, control, id, target - coarsePos[c], weight);
    }
}

inline void solveVgs(uint stage, bool hierarchyNode, device ParticleState *particle,
                     device atomic_uint *correction, device VoxelState *voxel,
                     device const uint *partial, device const int *control,
                     constant GpuUniforms &u) {
    VoxelState v = voxel[stage];
    if (v.flags.x == 0 || v.flags.y != 0 || v.flags.z != 0 || v.flags.w == 0) return;
    float3 p[8], original[8];
    float applyWeight[8];
    bool dynamicParticle = false;
    for (int i = 0; i < 8; ++i) {
        uint id = voxelParticle(v, i);
        if (id >= uint(controlLoad(control, 0))) return;
        p[i] = particle[id].predicted_base_inv_mass.xyz;
        original[i] = p[i];
        float w = particle[id].prev_inv_mass.w;
        applyWeight[i] = w > 0.0f ? w : 0.0f;
        dynamicParticle = dynamicParticle || w > 0.0f;
    }
    if (!dynamicParticle) return;
    bool embedded = hierarchyNode && amrPartial(v);
    uint nodeBase = embedded ? partialNodeBase(stage,u) : 0u;
    if (embedded) {
        amrLoadCorners(stage,particle,v,partial,control,u,true,p);
        for (int c=0;c<8;++c) original[c]=p[c];
    }
    float restVolume = v.velocity_rest_volume.w;
    float vgsAlpha = u.vgs_alpha;
    float vgsBeta = v.rest_shape.w > 0.0 ? v.rest_shape.w : u.vgs_beta;
    float vgsVolume = u.vgs_volume;
    if (hierarchyNode && (v.lifecycle.w & AMR_STRUCTURAL) == 0u) {
        float restEdge = v.pos_rest_edge.w;
        float sizeRatio = clamp(u.particle_hash_step / restEdge, 0.0f, 1.0f);
        float strengthScale = sizeRatio * sizeRatio;
        int level = clamp(int(round(log2(max(restEdge / max(u.particle_hash_step, u.vgs_epsilon), 1.0f)))), 0, 5);
        constexpr float shearFit[6] = {1.0f, 0.167465888f, 0.147586011f, 0.143609412f, 0.142652311f, 0.142450549f};
        constexpr float compressionFit[6] = {1.0f, 0.332471773f, 0.285779610f, 0.276316121f, 0.274034485f, 0.274624392f};
        vgsAlpha *= strengthScale * shearFit[level];
        vgsBeta = 1.0f - (1.0f - vgsBeta) * strengthScale * compressionFit[level];
        vgsVolume *= strengthScale * compressionFit[level];
    }
    for (int iteration = 0; iteration < 3; ++iteration) {
        float3 centerPos(0.0f);
        for (int i = 0; i < 8; ++i) centerPos += p[i];
        centerPos *= 0.125f;
        float3 v0=((p[1]-p[0])+(p[3]-p[2])+(p[5]-p[4])+(p[7]-p[6]))*0.25f;
        float3 v1=((p[2]-p[0])+(p[3]-p[1])+(p[6]-p[4])+(p[7]-p[5]))*0.25f;
        float3 v2=((p[4]-p[0])+(p[5]-p[1])+(p[6]-p[2])+(p[7]-p[3]))*0.25f;
        float3 u0=v0-vgsAlpha*(projectOnto(v1,v0,u)+projectOnto(v2,v0,u));
        float3 u1=v1-vgsAlpha*(projectOnto(v2,v1,u)+projectOnto(v0,v1,u));
        float3 u2=v2-vgsAlpha*(projectOnto(v0,v2,u)+projectOnto(v1,v2,u));
        float target0=mix(v.rest_shape.x,length(v0),vgsBeta);
        float target1=mix(v.rest_shape.y,length(v1),vgsBeta);
        float target2=mix(v.rest_shape.z,length(v2),vgsBeta);
        if(length(u0)>u.vgs_epsilon)u0*=target0/length(u0);
        if(length(u1)>u.vgs_epsilon)u1*=target1/length(u1);
        if(length(u2)>u.vgs_epsilon)u2*=target2/length(u2);
        float volume=dot(cross(u0,u1),u2);
        float root=1.0f;
        if(vgsVolume>0.0f && fabs(volume)>u.vgs_epsilon){float targetVolume=mix(volume,restVolume,vgsVolume);float scale=targetVolume/volume;root=pow(fabs(scale),1.0f/3.0f)*(scale<0.0f?-1.0f:1.0f);}
        u0*=0.5f*root;u1*=0.5f*root;u2*=0.5f*root;
        p[0]=centerPos-u0-u1-u2;p[1]=centerPos+u0-u1-u2;p[2]=centerPos-u0+u1-u2;p[3]=centerPos+u0+u1-u2;
        p[4]=centerPos-u0-u1+u2;p[5]=centerPos+u0-u1+u2;p[6]=centerPos-u0+u1+u2;p[7]=centerPos+u0+u1+u2;
    }
    if (embedded) {
        uint rank=partial[nodeBase+2u];
        float fraction=partialFloat(partial,nodeBase+3u);
        for(uint a=0u;a<rank;++a) {
            if(applyWeight[a]<=0.0f)continue;
            float3 delta(0.0f);
            for(uint c=0u;c<8u;++c)
                delta+=(p[c]-original[c])*partialFloat(partial,nodeBase+76u+a*8u+c);
            accumulate(correction,control,voxelParticle(v,int(a)),delta*fraction,applyWeight[a]);
        }
    } else for (int i = 0; i < 8; ++i) {
        if (applyWeight[i] > 0.0f)
            accumulate(correction, control, voxelParticle(v, i), p[i] - original[i], applyWeight[i]);
    }
}

inline void propagateHierarchyMask(uint gid, device VoxelState *voxel,
                                   constant GpuUniforms &u) {
    if (gid >= uint(u.integer_padding_2)) return;
    uint id = uint(u.integer_padding_1) + gid;
    if (voxel[id].flags.x == 0) return;
    VoxelState parent = voxel[id];
    for (int c = 0; c < 8; ++c) {
        uint child = as_type<uint>(c < 4 ? parent.bounds_min[c] : parent.bounds_max[c - 4]);
        if (voxel[child].flags.x == 0) {
            voxel[id].flags.x = 0;
            return;
        }
    }
}

inline uint amrOccupancy(VoxelState v) {
    return (v.lifecycle.w >> AMR_OCCUPANCY_SHIFT) & 3u;
}
inline uint amrRealMask(VoxelState v) {
    return (v.lifecycle.w >> AMR_REAL_MASK_SHIFT) & 0xffu;
}

constant uint PARTIAL_NODE_WORDS = 144u;
constant uint PARTIAL_REL_WORDS = 20u;
constant uint PARTIAL_WELD_CHUNK = 32u;

inline bool amrPartial(VoxelState v) {
    return (v.lifecycle.w & AMR_PARTIAL_EMBEDDED) != 0u;
}
inline bool amrRepresented(VoxelState v) {
    return (v.lifecycle.w & AMR_MIXED) == 0u &&
           (amrOccupancy(v) == 2u || amrPartial(v)) && amrRealMask(v) == 0xffu;
}
inline uint partialNodeBase(uint stage, constant GpuUniforms &u) {
    return (stage - uint(u.voxel_count)) * PARTIAL_NODE_WORDS;
}
inline uint partialRelationBase(uint relation, device const uint *partial,
                                device const AmrControl *amr) {
    return amr->hierarchy_count * PARTIAL_NODE_WORDS + relation * PARTIAL_REL_WORDS;
}
inline uint partialChunkMaskBase(device const AmrControl *amr) {
    return amr->hierarchy_count * PARTIAL_NODE_WORDS +
           amr->padding[0] * PARTIAL_REL_WORDS + amr->padding[1] + 1u +
           amr->padding[0] + amr->padding[2] + amr->padding[3] + 1u;
}
inline float partialFloat(device const uint *partial, uint index) {
    return as_type<float>(partial[index]);
}
inline void amrLoadCorners(uint stage, device const ParticleState *particle,
                           VoxelState v, device const uint *partial,
                           device const int *control, constant GpuUniforms &u,
                           bool predicted, thread float3 corners[8]) {
    float3 anchor[8];
    for (int a = 0; a < 8; ++a) {
        uint id = voxelParticle(v, a);
        anchor[a] = id < uint(controlLoad(control,0)) ?
            (predicted ? particle[id].predicted_base_inv_mass.xyz : particle[id].pos_radius.xyz)
            : float3(0.0f);
    }
    if (!amrPartial(v)) {
        for (int c = 0; c < 8; ++c) corners[c] = anchor[c];
        return;
    }
    uint base = partialNodeBase(stage,u);
    uint rank = partial[base+2u];
    for (int c = 0; c < 8; ++c) {
        float3 p(0.0f);
        for (uint a = 0u; a < rank; ++a)
            p += anchor[a] * partialFloat(partial,base+12u+uint(c)*8u+a);
        corners[c] = p;
    }
}

inline uint amrChild(VoxelState parent, int corner) {
    return as_type<uint>(corner < 4 ? parent.bounds_min[corner]
                                    : parent.bounds_max[corner - 4]);
}

inline bool amrHasActiveChildren(VoxelState parent, device const VoxelState *voxel,
                                 device const AmrControl *amr) {
    for (int c = 0; c < 8; ++c) {
        uint child = amrChild(parent, c);
        if (child < amr->total_stage_count && voxel[child].flags.w != 0) return true;
    }
    return false;
}

inline uint amrTerminalMask(VoxelState parent, device const VoxelState *voxel,
                            device const AmrControl *amr);

inline void scatterPartialWeld(uint stage, uint chunk,
                               device const ParticleState *particle,
                               device atomic_uint *correction,
                               device const VoxelState *voxel,
                               device const uint *partial,
                               device const AmrControl *amr,
                               device const int *control, constant GpuUniforms &u) {
    VoxelState parent=voxel[stage];
    uint terminalMask=amrTerminalMask(parent,voxel,amr);
    if(terminalMask==0u)return;
    uint base=partialNodeBase(stage,u), begin=partial[base], count=partial[base+1u];
    if(chunk>=count ||
       (partial[partialChunkMaskBase(amr)+partial[base+142u]+chunk/PARTIAL_WELD_CHUNK]
        & terminalMask)==0u)return;
    uint rank=partial[base+2u];
    float fraction=partialFloat(partial,base+3u);
    float3 anchor[8];
    for(uint a=0u;a<rank;++a) {
        uint id=voxelParticle(parent,int(a));
        if(id>=uint(controlLoad(control,0)))return;
        anchor[a]=particle[id].predicted_base_inv_mass.xyz;
    }
    for(uint n=chunk;n<min(chunk+PARTIAL_WELD_CHUNK,count);++n) {
        uint rel=partialRelationBase(begin+n,partial,amr);
        if((partial[rel+3u]&terminalMask)==0u)continue;
        uint id=partial[rel];
        if(id>=uint(controlLoad(control,0)))continue;
        float weight=particle[id].prev_inv_mass.w;
        if(weight<=0.0f)continue;
        float3 target(0.0f);
        for(uint a=0u;a<rank;++a)
            target+=anchor[a]*partialFloat(partial,rel+4u+a);
        accumulate(correction,control,id,
                   (target-particle[id].predicted_base_inv_mass.xyz)*fraction,weight);
    }
}

inline bool aabbEligible(uint gid, VoxelState v, device const VoxelState *voxel,
                         device const AmrControl *amr, constant GpuUniforms &u) {
    if (v.flags.x == 0 || v.flags.w == 0 || v.flags.y != 0 || v.flags.z != 0 ||
        amrOccupancy(v) != 2u || amrRealMask(v) != 0xffu) return false;
    return gid < uint(u.voxel_count) || !amrHasActiveChildren(v, voxel, amr);
}

// Ordered IEEE bits let min/max atomics include negative world coordinates.
inline uint orderedCoordinate(float value) {
    uint bits = as_type<uint>(value);
    return (bits & 0x80000000u) ? ~bits : (bits ^ 0x80000000u);
}
inline float coordinateFromOrder(uint bits) {
    return as_type<float>((bits & 0x80000000u) ? (bits ^ 0x80000000u) : ~bits);
}

inline void aabbClear(uint gid, device atomic_uint *owner, device AabbState *state,
                      device AabbControl *aabb, device const AmrControl *amr,
                      device const uint *simId, device const int *control) {
    if(aabb->mode==3u){
        uint simCount=uint(max(controlLoad(control,1),0));
        uint threads=max(128u,((simCount+127u)/128u)*128u);
        for(uint n=gid; n<amr->hierarchy_count; n+=threads) {
            device atomic_uint *bounds=reinterpret_cast<device atomic_uint *>(
                state+amr->total_stage_count-amr->hierarchy_count+n);
            for(int k=0;k<3;++k) {
                atomic_store_explicit(bounds+k,0xffffffffu,memory_order_relaxed);
                atomic_store_explicit(bounds+4+k,0u,memory_order_relaxed);
            }
        }
        if(gid<simCount){
            uint id=simId[gid];
            if(id<amr->particle_capacity)
                atomic_store_explicit(owner+id,0u,memory_order_relaxed);
        }
    }else{
        if(gid<amr->particle_capacity)
            atomic_store_explicit(owner+gid,0u,memory_order_relaxed);
        if(gid<aabb->total_stage_count)state[gid].meta.x=0u;
    }
    if (gid == 0u) {
        atomic_store_explicit(&aabb->proxy_count, 0u, memory_order_relaxed);
        atomic_store_explicit(&aabb->candidate_count, 0u, memory_order_relaxed);
        atomic_store_explicit(&aabb->contact_count, 0u, memory_order_relaxed);
        atomic_store_explicit(&aabb->overflow, 0u, memory_order_relaxed);
        atomic_store_explicit(&aabb->node_visit_count, 0u, memory_order_relaxed);
        atomic_store_explicit(&aabb->bounds_reject_count, 0u, memory_order_relaxed);
        atomic_store_explicit(&aabb->empty_reject_count, 0u, memory_order_relaxed);
        atomic_store_explicit(&aabb->max_stack_depth, 0u, memory_order_relaxed);
    }
}

inline void aabbBounds(uint gid, device const ParticleState *particle,
                       device const VoxelState *voxel, device const int *collisionMeta,
                       device const AmrState *amrState,
                       device atomic_uint *owner, device AabbState *state,
                       device AabbControl *aabb, device const AmrControl *amr,
                       device const int *control, constant GpuUniforms &u) {
    if (gid >= aabb->total_stage_count || aabb->enabled == 0u) return;
    VoxelState v = voxel[gid];
    uint occupancy = amrOccupancy(v);
    uint realMask = amrRealMask(v);
    bool hashMode = aabb->mode == 1u;
    if (hashMode) {
        if (!aabbEligible(gid, v, voxel, amr, u)) return;
    } else if (occupancy != 2u || realMask != 0xffu) {
        return;
    }
    bool firstBuildThisSubstep = state[gid].meta.x == 0u;
    float3 previousMin(INFINITY), previousMax(-INFINITY);
    float3 predictedMin(INFINITY), predictedMax(-INFINITY);
    uint first = uint(controlLoad(control, 0));
    for (int c = 0; c < 8; ++c) {
        uint id = voxelParticle(v, c);
        if (id >= uint(controlLoad(control, 0))) return;
        first = min(first, id);
        float3 previous = particle[id].prev_inv_mass.xyz;
        float3 predicted = particle[id].predicted_base_inv_mass.xyz;
        previousMin = min(previousMin, previous); previousMax = max(previousMax, previous);
        predictedMin = min(predictedMin, predicted); predictedMax = max(predictedMax, predicted);
    }
    float rootEdge = voxel[uint(u.voxel_count)].pos_rest_edge.w;
    int level = int(round(log2(max(rootEdge / max(v.pos_rest_edge.w, u.vgs_epsilon), 1.0f))));
    level = clamp(level, 0, int(amr->levels));
    float cellSize = rootEdge / float(1 << level);
    float3 center = 0.25f * (previousMin + previousMax + predictedMin + predictedMax);
    int body = first < uint(controlLoad(control, 0)) ? collisionMeta[first * 4u + 3u] : -1;
    if (body < 0) body = gid >= uint(u.voxel_count) ? 0 : int(gid) + 1;
    uint parent = gid < uint(u.voxel_count) ? as_type<uint>(amrState[gid].latest[7])
                                             : as_type<uint>(v.pos_rest_edge.x);
    bool hasParent = parent < aabb->total_stage_count;
    bool hierarchyNode = gid >= uint(u.voxel_count);
    bool amrOwned = hierarchyNode || hasParent;
    bool terminalAmr = amrOwned && v.flags.w != 0 &&
        (!hierarchyNode || !amrHasActiveChildren(v, voxel, amr));
    bool externalQuery = !hierarchyNode && !hasParent && v.flags.x != 0 &&
                         v.flags.w != 0 && v.flags.y == 0 && v.flags.z == 0;
    AabbState out;
    out.previous_min = float4(previousMin, 0.0f);
    out.previous_max = float4(previousMax, 0.0f);
    out.predicted_min = float4(predictedMin, 0.0f);
    out.predicted_max = float4(predictedMax, v.pos_rest_edge.w);
    out.cell_level = int4(int3(floor(center / cellSize)), level);
    out.meta = uint4(1u, uint(body + 1), gid,
                     externalQuery ? 2u : (amrOwned ? 1u : 0u));
    state[gid] = out;
    bool cover = hashMode ? true : (terminalAmr && v.flags.x != 0);
    if (cover) for (int c = 0; c < 8; ++c) {
        uint id = voxelParticle(v, c);
        atomic_store_explicit(owner + id, 1u, memory_order_relaxed);
    }
    if (firstBuildThisSubstep && (hashMode || externalQuery))
        atomic_fetch_add_explicit(&aabb->proxy_count, 1u, memory_order_relaxed);
}

inline void aabbHashBuild(uint gid, device const AabbState *state,
                          device atomic_int *hashHead, device int *hashNext,
                          device const AabbControl *aabb, constant GpuUniforms &u) {
    if (gid >= aabb->total_stage_count || state[gid].meta.x == 0u) return;
    int4 key = state[gid].cell_level;
    uint hash = aabbHashCoord(key.xyz, key.w, u.hash_size);
    hashNext[gid] = atomic_exchange_explicit(hashHead + hash, int(gid), memory_order_relaxed);
}

inline void atomicMaxUint(device atomic_uint *value, uint candidate) {
    uint expected = atomic_load_explicit(value, memory_order_relaxed);
    while (expected < candidate &&
           !atomic_compare_exchange_weak_explicit(value, &expected, candidate,
                                                   memory_order_relaxed,
                                                   memory_order_relaxed)) {}
}

inline void aabbReduce(uint gid, device const VoxelState *voxel,
                       device AabbState *state, device const AabbControl *aabb,
                       constant GpuUniforms &u) {
    if (aabb->mode != 2u || gid >= uint(u.integer_padding_2)) return;
    uint stage = uint(u.integer_padding_1) + gid;
    if (stage >= aabb->total_stage_count) return;
    VoxelState node = voxel[stage];
    if (amrOccupancy(node) == 0u) { state[stage].meta.x = 0u; return; }
    bool valid = state[stage].meta.x != 0u;
    float3 previousMin = valid ? state[stage].previous_min.xyz : float3(INFINITY);
    float3 previousMax = valid ? state[stage].previous_max.xyz : float3(-INFINITY);
    float3 predictedMin = valid ? state[stage].predicted_min.xyz : float3(INFINITY);
    float3 predictedMax = valid ? state[stage].predicted_max.xyz : float3(-INFINITY);
    for (int c = 0; c < 8; ++c) {
        uint child = amrChild(node, c);
        if (child >= aabb->total_stage_count || state[child].meta.x == 0u) continue;
        valid = true;
        previousMin = min(previousMin, state[child].previous_min.xyz);
        previousMax = max(previousMax, state[child].previous_max.xyz);
        predictedMin = min(predictedMin, state[child].predicted_min.xyz);
        predictedMax = max(predictedMax, state[child].predicted_max.xyz);
    }
    if (!valid) { state[stage].meta.x = 0u; return; }
    AabbState out = state[stage];
    out.previous_min = float4(previousMin, 0.0f);
    out.previous_max = float4(previousMax, 0.0f);
    out.predicted_min = float4(predictedMin, 0.0f);
    out.predicted_max = float4(predictedMax, node.pos_rest_edge.w);
    out.meta.x = 1u; out.meta.z = stage; out.meta.w = 1u;
    if (out.meta.y == 0u) out.meta.y = 1u;
    state[stage] = out;
}

inline bool aabbSweptOverlap(AabbState a, AabbState b, float skin) {
    float3 amin = min(a.previous_min.xyz, a.predicted_min.xyz) - float3(skin);
    float3 amax = max(a.previous_max.xyz, a.predicted_max.xyz) + float3(skin);
    float3 bmin = min(b.previous_min.xyz, b.predicted_min.xyz);
    float3 bmax = max(b.previous_max.xyz, b.predicted_max.xyz);
    return all(amax >= bmin) && all(bmax >= amin);
}

inline float aabbWeight(int corner, float3 uvw) {
    return ((corner & 1) ? uvw.x : 1.0f - uvw.x) *
           ((corner & 2) ? uvw.y : 1.0f - uvw.y) *
           ((corner & 4) ? uvw.z : 1.0f - uvw.z);
}

inline bool aabbContact(AabbState a, AabbState b, float skin,
                        thread float3 &normal, thread float &depth, thread float &toi,
                        thread float3 &amin, thread float3 &amax,
                        thread float3 &bmin, thread float3 &bmax) {
    float3 overlap = min(a.predicted_max.xyz, b.predicted_max.xyz) -
                     max(a.predicted_min.xyz, b.predicted_min.xyz);
    float3 ac = 0.5f * (a.predicted_min.xyz + a.predicted_max.xyz);
    float3 bc = 0.5f * (b.predicted_min.xyz + b.predicted_max.xyz);
    if (all(overlap >= float3(-skin))) {
        int axis = overlap.y < overlap.x ? 1 : 0;
        if (overlap.z < overlap[axis]) axis = 2;
        normal = float3(0.0f); normal[axis] = ac[axis] < bc[axis] ? -1.0f : 1.0f;
        depth = max(overlap[axis] + skin, skin);
        toi = 1.0f;
        amin = a.predicted_min.xyz; amax = a.predicted_max.xyz;
        bmin = b.predicted_min.xyz; bmax = b.predicted_max.xyz;
        return true;
    }
    float3 a0 = 0.5f * (a.previous_min.xyz + a.previous_max.xyz);
    float3 a1 = ac;
    float3 b0 = 0.5f * (b.previous_min.xyz + b.previous_max.xyz);
    float3 b1 = bc;
    float3 ea = max(0.5f * (a.previous_max.xyz - a.previous_min.xyz),
                    0.5f * (a.predicted_max.xyz - a.predicted_min.xyz));
    float3 eb = max(0.5f * (b.previous_max.xyz - b.previous_min.xyz),
                    0.5f * (b.predicted_max.xyz - b.predicted_min.xyz));
    float3 start = a0 - b0;
    float3 travel = (a1 - a0) - (b1 - b0);
    float entry = 0.0f, exit = 1.0f;
    int hitAxis = -1;
    for (int axis = 0; axis < 3; ++axis) {
        float extent = ea[axis] + eb[axis] + skin;
        if (fabs(travel[axis]) < 1e-8f) {
            if (fabs(start[axis]) > extent) return false;
            continue;
        }
        float t0 = (-extent - start[axis]) / travel[axis];
        float t1 = ( extent - start[axis]) / travel[axis];
        if (t0 > t1) { float swap = t0; t0 = t1; t1 = swap; }
        if (t0 > entry) { entry = t0; hitAxis = axis; }
        exit = min(exit, t1);
        if (entry > exit) return false;
    }
    if (hitAxis < 0 || entry < 0.0f || entry > 1.0f) return false;
    toi = entry;
    normal = float3(0.0f);
    normal[hitAxis] = travel[hitAxis] > 0.0f ? -1.0f : 1.0f;
    depth = max(skin, fabs(travel[hitAxis]) * (1.0f - entry) + skin);
    amin = mix(a.previous_min.xyz, a.predicted_min.xyz, entry);
    amax = mix(a.previous_max.xyz, a.predicted_max.xyz, entry);
    bmin = mix(b.previous_min.xyz, b.predicted_min.xyz, entry);
    bmax = mix(b.previous_max.xyz, b.predicted_max.xyz, entry);
    return true;
}

inline void scatterAabbPoint(float3 point, float3 normal, float depth,
                             uint aId, uint bId, bool dynamicB,
                             device const AabbState *state, device const VoxelState *voxel,
                             device const ParticleState *particle, device atomic_uint *correction,
                             device const int *control, constant GpuUniforms &u) {
    AabbState a = state[aId]; VoxelState av = voxel[aId];
    float3 aspan = max(a.predicted_max.xyz - a.predicted_min.xyz, float3(u.vgs_epsilon));
    float3 auvw = clamp((point - a.predicted_min.xyz) / aspan, 0.0f, 1.0f);
    float aw[8], bw[8];
    float denominator = 0.0f;
    for (int c = 0; c < 8; ++c) {
        aw[c] = aabbWeight(c, auvw);
        uint id = voxelParticle(av, c);
        if (id < uint(controlLoad(control, 0)))
            denominator += particle[id].prev_inv_mass.w * aw[c] * aw[c];
    }
    VoxelState bv;
    if (dynamicB) {
        AabbState b = state[bId]; bv = voxel[bId];
        float3 bspan = max(b.predicted_max.xyz - b.predicted_min.xyz, float3(u.vgs_epsilon));
        float3 buvw = clamp((point - b.predicted_min.xyz) / bspan, 0.0f, 1.0f);
        for (int c = 0; c < 8; ++c) {
            bw[c] = aabbWeight(c, buvw);
            uint id = voxelParticle(bv, c);
            if (id < uint(controlLoad(control, 0)))
                denominator += particle[id].prev_inv_mass.w * bw[c] * bw[c];
        }
    }
    if (denominator <= u.vgs_epsilon) return;
    float lambda = u.collision_relaxation * depth / denominator;
    for (int c = 0; c < 8; ++c) {
        uint id = voxelParticle(av, c); if (id >= uint(controlLoad(control, 0))) continue;
        float invMass = particle[id].prev_inv_mass.w;
        if (invMass > 0.0f && aw[c] > 0.0f)
            accumulate(correction, control, id, normal * (lambda * invMass * aw[c]), 1.0f);
    }
    if (dynamicB) for (int c = 0; c < 8; ++c) {
        uint id = voxelParticle(bv, c); if (id >= uint(controlLoad(control, 0))) continue;
        float invMass = particle[id].prev_inv_mass.w;
        if (invMass > 0.0f && bw[c] > 0.0f)
            accumulate(correction, control, id, -normal * (lambda * invMass * bw[c]), 1.0f);
    }
}

inline void scatterAabbManifold(uint aId, uint bId, bool dynamicB,
                                float3 normal, float depth,
                                float3 amin, float3 amax, float3 bmin, float3 bmax,
                                device const AabbState *state, device const VoxelState *voxel,
                                device const ParticleState *particle, device atomic_uint *correction,
                                device const int *control, constant GpuUniforms &u) {
    int axis = fabs(normal.x) > 0.5f ? 0 : (fabs(normal.y) > 0.5f ? 1 : 2);
    int t0 = axis == 0 ? 1 : 0;
    int t1 = axis == 2 ? 1 : 2;
    float3 low = max(amin, bmin), high = min(amax, bmax);
    float3 point = 0.5f * (max(amin, bmin) + min(amax, bmax));
    point[axis] = normal[axis] < 0.0f ? 0.5f * (amax[axis] + bmin[axis])
                                            : 0.5f * (amin[axis] + bmax[axis]);
    low[t0] = min(low[t0], high[t0]); low[t1] = min(low[t1], high[t1]);
    for (int corner = 0; corner < 4; ++corner) {
        float3 q = point;
        q[t0] = (corner & 1) ? high[t0] : low[t0];
        q[t1] = (corner & 2) ? high[t1] : low[t1];
        scatterAabbPoint(q, normal, depth, aId, bId, dynamicB,
                         state, voxel, particle, correction, control, u);
    }
}

inline void aabbCollisions(uint gid, device const ParticleState *particle,
                           device atomic_uint *correction, device const VoxelState *voxel,
                           device atomic_int *hashHead, device const int *hashNext,
                           device const AabbState *state, device AabbControl *aabb,
                           device const AmrControl *amr, device const int *control,
                           constant GpuUniforms &u) {
    if (gid >= aabb->total_stage_count || state[gid].meta.x == 0u) return;
    AabbState a = state[gid];
    float rootEdge = voxel[uint(u.voxel_count)].pos_rest_edge.w;
    float3 sweptMin = min(a.previous_min.xyz, a.predicted_min.xyz);
    float3 sweptMax = max(a.previous_max.xyz, a.predicted_max.xyz);
    float skin = max(1e-4f, 0.002f * u.voxel_size);
    for (int level = a.cell_level.w; level >= 0; --level) {
        float cellSize = rootEdge / float(1 << level);
        int3 lo = int3(floor((sweptMin - float3(cellSize)) / cellSize));
        int3 hi = int3(floor((sweptMax + float3(cellSize)) / cellSize));
        int3 span = hi - lo + 1;
        if (any(span <= int3(0)) || any(span > int3(64))) {
            atomic_store_explicit(&aabb->overflow, 1u, memory_order_relaxed);
            return;
        }
        for (int z = lo.z; z <= hi.z; ++z) for (int y = lo.y; y <= hi.y; ++y)
        for (int x = lo.x; x <= hi.x; ++x) {
            int3 key(x,y,z);
            int item = atomic_load_explicit(hashHead + aabbHashCoord(key, level, u.hash_size),
                                            memory_order_relaxed);
            int traversed = 0;
            while (item >= 0 && uint(item) < aabb->total_stage_count &&
                   traversed++ < int(aabb->total_stage_count)) {
                uint bid = uint(item); AabbState b = state[bid];
                if (b.meta.x != 0u && b.cell_level.w == level && all(b.cell_level.xyz == key) &&
                    b.meta.y != a.meta.y && (level < a.cell_level.w || bid > gid)) {
                    atomic_fetch_add_explicit(&aabb->candidate_count, 1u, memory_order_relaxed);
                    float3 normal, amin, amax, bmin, bmax; float depth, toi;
                    if (aabbContact(a, b, skin, normal, depth, toi, amin, amax, bmin, bmax)) {
                        scatterAabbManifold(gid, bid, true, normal, depth,
                                            amin, amax, bmin, bmax,
                                            state, voxel, particle, correction, control, u);
                        atomic_fetch_add_explicit(&aabb->contact_count, 1u, memory_order_relaxed);
                    }
                }
                item = hashNext[item];
            }
            if (item >= 0 && uint(item) < aabb->total_stage_count)
                atomic_store_explicit(&aabb->overflow, 1u, memory_order_relaxed);
        }
    }
}

inline void aabbTreeCollisions(uint gid, device const ParticleState *particle,
                               device atomic_uint *correction,
                               device const VoxelState *voxel,
                               device const AabbState *state, device AabbControl *aabb,
                               device const AmrControl *amr, device const int *control,
                               constant GpuUniforms &u) {
    if (aabb->mode != 2u || gid >= uint(u.voxel_count) ||
        state[gid].meta.x == 0u || state[gid].meta.w != 2u) return;
    uint root = uint(u.voxel_count);
    if (root >= aabb->total_stage_count) return;
    uint stack[64]; uint stackSize = 1u; stack[0] = root;
    atomicMaxUint(&aabb->max_stack_depth, stackSize);
    AabbState query = state[gid];
    float skin = max(1e-4f, 0.002f * u.voxel_size);
    while (stackSize > 0u) {
        uint nodeId = stack[--stackSize];
        if (nodeId >= aabb->total_stage_count) {
            atomic_fetch_add_explicit(&aabb->empty_reject_count, 1u,
                                      memory_order_relaxed);
            continue;
        }
        atomic_fetch_add_explicit(&aabb->node_visit_count, 1u, memory_order_relaxed);
        VoxelState node = voxel[nodeId];
        uint occupancy = amrOccupancy(node);
        if (occupancy == 0u) {
            atomic_fetch_add_explicit(&aabb->empty_reject_count, 1u,
                                      memory_order_relaxed);
            continue;
        }
        if (state[nodeId].meta.x == 0u ||
            !aabbSweptOverlap(query, state[nodeId], skin)) {
            atomic_fetch_add_explicit(&aabb->bounds_reject_count, 1u,
                                      memory_order_relaxed);
            continue;
        }
        bool hierarchyNode = nodeId >= uint(u.voxel_count);
        bool descend = occupancy == 1u ||
            (hierarchyNode && (node.flags.w == 0 || amrHasActiveChildren(node, voxel, amr)));
        if (descend && hierarchyNode) {
            for (int c = 7; c >= 0; --c) {
                uint child = amrChild(node, c);
                if (child >= aabb->total_stage_count) {
                    atomic_fetch_add_explicit(&aabb->empty_reject_count, 1u,
                                              memory_order_relaxed);
                    continue;
                }
                if (occupancy != 1u && node.flags.w != 0 && voxel[child].flags.w == 0) continue;
                if (stackSize >= 64u) {
                    atomic_store_explicit(&aabb->overflow, 1u, memory_order_relaxed);
                    return;
                }
                stack[stackSize++] = child;
            }
            atomicMaxUint(&aabb->max_stack_depth, stackSize);
            continue;
        }
        if (occupancy != 2u || amrRealMask(node) != 0xffu ||
            node.flags.x == 0 || node.flags.w == 0 ||
            state[nodeId].meta.y == query.meta.y) continue;
        atomic_fetch_add_explicit(&aabb->candidate_count, 1u, memory_order_relaxed);
        float3 normal, amin, amax, bmin, bmax; float depth, toi;
        if (!aabbContact(query, state[nodeId], skin, normal, depth, toi,
                         amin, amax, bmin, bmax)) continue;
        scatterAabbManifold(gid, nodeId, true, normal, depth,
                            amin, amax, bmin, bmax,
                            state, voxel, particle, correction, control, u);
        atomic_fetch_add_explicit(&aabb->contact_count, 1u, memory_order_relaxed);
    }
}

inline int findStaticCell(int3 coord, device int4 *staticCell,
                          constant GpuUniforms &u);

inline void aabbStaticCollisions(uint gid, device const ParticleState *particle,
                                 device atomic_uint *correction, device const VoxelState *voxel,
                                 device int4 *staticCell,
                                 device const StaticCollider *staticCollider,
                                 device const AabbState *state, device AabbControl *aabb,
                                 device const AmrState *amrState,
                                 device const AmrControl *amr,
                                 device const atomic_uint *collisionControl,
                                 device const int *control, constant GpuUniforms &u) {
    if (gid >= aabb->total_stage_count || state[gid].meta.x == 0u) return;
    if (aabb->mode == 2u) {
        VoxelState v = voxel[gid];
        bool hierarchyNode = gid >= uint(u.voxel_count);
        uint parent = hierarchyNode ? as_type<uint>(v.pos_rest_edge.x)
                                    : as_type<uint>(amrState[gid].latest[7]);
        bool amrOwned = hierarchyNode || parent < aabb->total_stage_count;
        if (!amrOwned || v.flags.x == 0 || v.flags.w == 0 ||
            v.flags.y != 0 || v.flags.z != 0 || amrOccupancy(v) != 2u ||
            amrRealMask(v) != 0xffu ||
            (hierarchyNode && amrHasActiveChildren(v, voxel, amr))) return;
    }
    AabbState a = state[gid];
    float skin = max(1e-4f, 0.002f * u.voxel_size);
    // Analytic floor and terrain side walls use the same trilinear scatter.
    float3 normal, amin, amax, bmin, bmax; float depth, toi;
    if (a.predicted_min.y < skin) {
        normal=float3(0,1,0);depth=skin-a.predicted_min.y;
        amin=a.predicted_min.xyz;amax=a.predicted_max.xyz;
        bmin=float3(amin.x,-abs(u.floor_size),amin.z);bmax=float3(amax.x,0.0f,amax.z);
        scatterAabbManifold(gid,0u,false,normal,depth,amin,amax,bmin,bmax,
                            state,voxel,particle,correction,control,u);
        atomic_fetch_add_explicit(&aabb->contact_count,1u,memory_order_relaxed);
    }
    for (int side=0;u.floor_size>=0.0f && side<2;++side) for (int axis=0;axis<2;++axis) {
        int d=axis==0?0:2;float limit=side==0?-u.floor_size:u.floor_size;
        float face=side==0?a.predicted_min[d]:a.predicted_max[d];
        float penetration=side==0?(limit+skin-face):(face-(limit-skin));
        if(penetration<=0.0f)continue;normal=float3(0);normal[d]=side==0?1.0f:-1.0f;
        amin=a.predicted_min.xyz;amax=a.predicted_max.xyz;bmin=amin;bmax=amax;
        bmin[d]=bmax[d]=limit;
        scatterAabbManifold(gid,0u,false,normal,penetration,amin,amax,bmin,bmax,
                            state,voxel,particle,correction,control,u);
        atomic_fetch_add_explicit(&aabb->contact_count,1u,memory_order_relaxed);
    }
    // Query only static cells touched by the swept proxy. Surface patches can
    // span several cells, so keep the same compact per-thread de-duplication
    // used by the particle collision path.
    float3 sweptMin=min(a.previous_min.xyz,a.predicted_min.xyz)-float3(skin);
    float3 sweptMax=max(a.previous_max.xyz,a.predicted_max.xyz)+float3(skin);
    int3 cellMin=int3(floor(sweptMin/u.voxel_size));
    int3 cellMax=int3(floor(sweptMax/u.voxel_size));
    int3 cellSpan=cellMax-cellMin+1;
    if(any(cellSpan<=int3(0))||any(cellSpan>int3(64))){
        atomic_store_explicit(&aabb->overflow,1u,memory_order_relaxed);return;
    }
    bool surfaceMode=atomic_load_explicit(&collisionControl[4],memory_order_relaxed)!=0u;
    int seen[128];int seenCount=0;
    for(int z=cellMin.z;z<=cellMax.z;++z)for(int y=cellMin.y;y<=cellMax.y;++y)
    for(int x=cellMin.x;x<=cellMax.x;++x){
        int item=findStaticCell(int3(x,y,z),staticCell,u);
        int guard=0;
        while(item!=-1&&guard++<u.static_collider_count+1){
            int sid=item;
            if(!surfaceMode&&item<=-2)sid=-item-2;
            if(sid<0||sid>=u.static_collider_count)break;
            StaticCollider box=periodicCollider(staticCollider[sid],0.5f*(sweptMin+sweptMax),u);
            int patchId=surfaceMode?as_type<int>(box.bounds_min.w):sid;
            bool duplicate=false;for(int s=0;s<seenCount;++s)duplicate=duplicate||seen[s]==patchId;
            if(!duplicate){
                if(seenCount<128)seen[seenCount++]=patchId;
                AabbState b;float3 smin=box.bounds_min.xyz,smax=box.bounds_max.xyz;
                for(int d=0;d<3;++d)if(smax[d]-smin[d]<2.0f*skin){float mid=0.5f*(smin[d]+smax[d]);smin[d]=mid-skin;smax[d]=mid+skin;}
                b.previous_min=b.predicted_min=float4(smin,0);b.previous_max=b.predicted_max=float4(smax,0);
                atomic_fetch_add_explicit(&aabb->candidate_count,1u,memory_order_relaxed);
                if(aabbContact(a,b,skin,normal,depth,toi,amin,amax,bmin,bmax)){
                    scatterAabbManifold(gid,0u,false,normal,depth,amin,amax,bmin,bmax,
                                        state,voxel,particle,correction,control,u);
                    atomic_fetch_add_explicit(&aabb->contact_count,1u,memory_order_relaxed);
                }
            }
            if(!surfaceMode||item<=-2)break;
            item=as_type<int>(box.center.w);
        }
        if(guard>=u.static_collider_count+1&&item!=-1)
            atomic_store_explicit(&aabb->overflow,1u,memory_order_relaxed);
    }
}

constant ushort AMR_HEX_FACE_CORNERS[24] = {
    0,4,6,2, 1,3,7,5, 0,1,5,4,
    2,6,7,3, 0,2,3,1, 4,5,7,6
};

struct SphereContact {
    ushort aProxy;
    ushort bProxy;
    float depth;
    float3 normal;
};

inline bool loadSphereShape(uint voxelId, device const ParticleState *particle,
                            device const VoxelState *voxel, device const int *control,
                            thread float3 *position, thread uint *particleId) {
    VoxelState v = voxel[voxelId];
    float3 center(0.0f);
    for (int c = 0; c < 8; ++c) {
        uint id = voxelParticle(v, c);
        if (id >= uint(controlLoad(control, 0))) return false;
        particleId[c] = id;
        position[c] = particle[id].predicted_base_inv_mass.xyz;
        center += position[c] * 0.125f;
    }
    position[8] = center;
    return true;
}

inline void loadSphereRadii(float edge, thread const uint *particleId,
                            device const ParticleState *particle,
                            thread float *radius) {
    for (int c = 0; c < 8; ++c) radius[c] = particle[particleId[c]].pos_radius.w;
    radius[8] = 0.5f * edge;
}

inline float3 hexaFaceNormal(thread const float3 *position, int face) {
    int base = face * 4;
    float3 p0 = position[AMR_HEX_FACE_CORNERS[base]];
    float3 p1 = position[AMR_HEX_FACE_CORNERS[base + 1]];
    float3 p2 = position[AMR_HEX_FACE_CORNERS[base + 2]];
    float3 p3 = position[AMR_HEX_FACE_CORNERS[base + 3]];
    float3 normal = cross(p1 - p0, p2 - p0) + cross(p2 - p0, p3 - p0);
    float lengthSquared = dot(normal, normal);
    return lengthSquared > 1e-12f ? normal * rsqrt(lengthSquared) : float3(0.0f);
}

inline bool sphereHexOverlap(thread const float3 *queryPosition, float queryRadius,
                             thread const float3 *nodePosition, float nodeMargin) {
    uint candidates = 0x1ffu;
    for (int face = 0; face < 6 && candidates != 0u; ++face) {
        float3 axis = hexaFaceNormal(nodePosition, face);
        if (dot(axis, axis) <= 1e-12) continue;
        float lo = INFINITY, hi = -INFINITY;
        for (int c = 0; c < 8; ++c) {
            float projection = dot(nodePosition[c], axis);
            lo = min(lo, projection);
            hi = max(hi, projection);
        }
        for (int query = 0; query < 9; ++query) {
            float projection = dot(queryPosition[query], axis);
            if (projection + queryRadius < lo - nodeMargin ||
                projection - queryRadius > hi + nodeMargin)
                candidates &= ~(1u << query);
        }
    }
    return candidates != 0u;
}

inline void insertSphereContact(thread SphereContact *contacts, thread int &count,
                                SphereContact candidate) {
    int slot;
    if (count < 4) slot = count++;
    else {
        slot = 3;
        if (candidate.depth <= contacts[slot].depth) return;
    }
    contacts[slot] = candidate;
    while (slot > 0 && contacts[slot].depth > contacts[slot - 1].depth) {
        SphereContact swap = contacts[slot - 1];
        contacts[slot - 1] = contacts[slot];
        contacts[slot] = swap;
        --slot;
    }
}

inline int gatherSphereContacts(thread const float3 *aPosition,
                                thread const float *aRadius,
                                thread const float3 *bPosition,
                                thread const float *bRadius,
                                thread SphereContact *contacts) {
    int count = 0;
    float3 fallback = aPosition[8] - bPosition[8];
    float fallbackSquared = dot(fallback, fallback);
    fallback = fallbackSquared > 1e-12f ? fallback * rsqrt(fallbackSquared)
                                        : float3(1.0f, 0.0f, 0.0f);
    for (int a = 0; a < 9; ++a) for (int b = 0; b < 9; ++b) {
        float target = aRadius[a] + bRadius[b];
        float targetSquared = target * target;
        float3 delta = aPosition[a] - bPosition[b];
        float distanceSquared = dot(delta, delta);
        if (distanceSquared >= targetSquared) continue;
        float distance = sqrt(max(distanceSquared, 0.0f));
        SphereContact contact;
        contact.aProxy = ushort(a);
        contact.bProxy = ushort(b);
        contact.depth = target - distance;
        contact.normal = distance > 1e-6f ? delta / distance : fallback;
        insertSphereContact(contacts, count, contact);
    }
    return count;
}

inline float sphereProxyWeight(int proxy, int corner) {
    return proxy == 8 ? 0.125f : (proxy == corner ? 1.0f : 0.0f);
}

inline uint amrEmbeddedRelation(uint id, device const VoxelState *voxel,
                                device const uint *partial,
                                device const AmrControl *amr,
                                constant GpuUniforms &u) {
    if(id>=amr->padding[1])return 0xffffffffu;
    uint offsets=amr->hierarchy_count*PARTIAL_NODE_WORDS+
                 amr->padding[0]*PARTIAL_REL_WORDS;
    uint incidences=offsets+amr->padding[1]+1u;
    for(uint i=partial[offsets+id];i<partial[offsets+id+1u];++i) {
        uint rel=partial[incidences+i];
        uint record=partialRelationBase(rel,partial,amr);
        uint stage=uint(u.voxel_count)+partial[record+1u];
        if(stage>=amr->total_stage_count)continue;
        VoxelState owner=voxel[stage];
        if(owner.flags.w!=0&&owner.flags.x!=0&&amrPartial(owner)&&
           !amrHasActiveChildren(owner,voxel,amr))return rel;
    }
    return 0xffffffffu;
}

inline void sphereContactDof(uint id,float proxyWeight,float sign,float3 normal,
                             float lambda,bool scatter,thread float &denominator,
                             device const ParticleState *particle,
                             device atomic_uint *correction,
                             device const VoxelState *voxel,
                             device const uint *partial,
                             device const AmrControl *amr,
                             device const int *control,constant GpuUniforms &u) {
    if(id>=uint(controlLoad(control,0))||proxyWeight<=0.0f)return;
    float inv=particle[id].prev_inv_mass.w;
    if(inv>0.0f) {
        if(scatter)accumulate(correction,control,id,
                              normal*(sign*lambda*inv*proxyWeight),1.0f);
        else denominator+=inv*proxyWeight*proxyWeight;
        return;
    }
    uint rel=amrEmbeddedRelation(id,voxel,partial,amr,u);
    if(rel==0xffffffffu)return;
    uint record=partialRelationBase(rel,partial,amr);
    uint stage=uint(u.voxel_count)+partial[record+1u];
    uint base=partialNodeBase(stage,u),rank=partial[base+2u];
    for(uint a=0u;a<rank;++a) {
        uint anchor=voxelParticle(voxel[stage],int(a));
        if(anchor>=uint(controlLoad(control,0)))continue;
        float w=proxyWeight*partialFloat(partial,record+4u+a);
        float mass=particle[anchor].prev_inv_mass.w;
        if(mass<=0.0f)continue;
        if(scatter)accumulate(correction,control,anchor,
                              normal*(sign*lambda*mass*w),1.0f);
        else denominator+=mass*w*w;
    }
}

inline void scatterSphereContact(uint aId, uint bId, bool dynamicB,
                                 SphereContact contact,
                                 device const ParticleState *particle,
                                 device atomic_uint *correction,
                                 device const VoxelState *voxel,
                                 device const uint *partial,
                                 device const AmrControl *amr,
                                 device const int *control,
                                 constant GpuUniforms &u) {
    VoxelState a = voxel[aId];
    VoxelState b;
    if (dynamicB) b = voxel[bId];
    float denominator = 0.0f;
    for (int c = 0; c < 8; ++c) {
        float weight = sphereProxyWeight(contact.aProxy, c);
        uint id = voxelParticle(a, c);
        sphereContactDof(id,weight,1.0f,contact.normal,0.0f,false,denominator,
                         particle,correction,voxel,partial,amr,control,u);
        if (dynamicB) {
            weight = sphereProxyWeight(contact.bProxy, c);
            id = voxelParticle(b, c);
            sphereContactDof(id,weight,-1.0f,contact.normal,0.0f,false,denominator,
                             particle,correction,voxel,partial,amr,control,u);
        }
    }
    if (denominator <= u.vgs_epsilon) return;
    float lambda = u.collision_relaxation * contact.depth / denominator;
    for (int c = 0; c < 8; ++c) {
        float weight = sphereProxyWeight(contact.aProxy, c);
        uint id = voxelParticle(a, c);
        sphereContactDof(id,weight,1.0f,contact.normal,lambda,true,denominator,
                         particle,correction,voxel,partial,amr,control,u);
        if (dynamicB) {
            weight = sphereProxyWeight(contact.bProxy, c);
            id = voxelParticle(b, c);
            sphereContactDof(id,weight,-1.0f,contact.normal,lambda,true,denominator,
                             particle,correction,voxel,partial,amr,control,u);
        }
    }
}

inline bool amrSphereTerminal(uint gid, VoxelState v, device const VoxelState *voxel,
                             device const AmrState *amrState,
                             device const uint *partial,
                             device const AmrControl *amr,
                             constant GpuUniforms &u) {
    bool hierarchyNode = gid >= uint(u.voxel_count);
    uint parent = hierarchyNode ? as_type<uint>(v.pos_rest_edge.x)
                                : as_type<uint>(amrState[gid].latest[7]);
    bool owned = hierarchyNode || parent < amr->total_stage_count;
    if(!owned||v.flags.x==0||v.flags.y!=0||v.flags.z!=0||
       amrOccupancy(v)!=2u||amrRealMask(v)!=0xffu)return false;
    if(hierarchyNode)return v.flags.w!=0&&!amrHasActiveChildren(v,voxel,amr);
    return v.flags.w!=0 ||
           amrEmbeddedRelation(voxelParticle(v,0),voxel,partial,amr,u)!=0xffffffffu;
}

inline int sphereShapeBody(VoxelState v, device const int *collisionMeta,
                           device const int *control) {
    uint id = voxelParticle(v, 0);
    return id < uint(controlLoad(control, 0)) ? collisionMeta[id * 4u + 3u] : -1;
}

inline void contactSphereBounds(thread const float3 *p,thread const float *r,
                                thread float3 &lo,thread float3 &hi) {
    lo=p[8]-r[8];hi=p[8]+r[8];
    for(int k=0;k<8;++k) {
        lo=min(lo,p[k]-r[k]);hi=max(hi,p[k]+r[k]);
    }
}

inline bool outsideContactBounds(uint stage,float3 queryMid,float3 queryHalf,
                                 device const AabbState *state,constant GpuUniforms &u) {
    device const atomic_uint *bounds=reinterpret_cast<device const atomic_uint *>(state+stage);
    float3 lo,hi;
    for (int axis=0;axis<3;++axis) {
        uint lower=atomic_load_explicit(bounds+axis,memory_order_relaxed);
        uint upper=atomic_load_explicit(bounds+4+axis,memory_order_relaxed);
        if(lower>upper)return false;
        lo[axis]=coordinateFromOrder(lower);hi[axis]=coordinateFromOrder(upper);
    }
    float3 halfSize=(hi-lo)*0.5f;
    float3 between=periodicDelta((lo+halfSize)-queryMid,u);
    return any(abs(between)>halfSize+queryHalf+1e-4f);
}

inline void amrSphereSetup(uint gid, device const VoxelState *voxel,
                           device const AmrState *amrState,
                           device const ParticleState *particle, device AabbState *boundsState,
                           device const uint *partial, device const int *control, device atomic_uint *owner, device AabbControl *aabb,
                           device const AmrControl *amr, device const uint *dispatchArgs,
                           constant GpuUniforms &u) {
    uint activeBase = 16u + 4u * amr->constraint_capacity;
    if (aabb->mode != 3u || gid >= dispatchArgs[activeBase]) return;
    gid = dispatchArgs[activeBase + 4u + gid];
    VoxelState v = voxel[gid];
    bool hierarchyNode = gid >= uint(u.voxel_count);
    uint parent = hierarchyNode ? as_type<uint>(v.pos_rest_edge.x)
                                : as_type<uint>(amrState[gid].latest[7]);
    bool amrOwned = hierarchyNode || parent < amr->total_stage_count;
    // The hierarchy is one collision body. Active cell anchors are masked
    // from the ordinary hash; dormant particles have zero mass and never enter
    // that hash. Terminal cells alone provide the collision surface.
    if (amrOwned) {
        for (int c = 0; c < 8; ++c) {
            uint id = voxelParticle(v, c);
            if (id < amr->particle_capacity)
                atomic_store_explicit(owner + id, 1u, memory_order_relaxed);
        }
    }
    if (amrOwned && amrSphereTerminal(gid,v,voxel,amrState,partial,amr,u)) {
        float3 p[9],lo,hi;uint ids[8];float r[9];
        if (loadSphereShape(gid,particle,voxel,control,p,ids)) {
            loadSphereRadii(v.pos_rest_edge.w,ids,particle,r);
            contactSphereBounds(p,r,lo,hi);
            uint node=hierarchyNode?gid:parent;
            while(node>=uint(u.voxel_count) && node<amr->total_stage_count) {
                device atomic_uint *bounds=reinterpret_cast<device atomic_uint *>(boundsState+node);
                for(int axis=0;axis<3;++axis) {
                    atomic_fetch_min_explicit(bounds+axis,orderedCoordinate(lo[axis]),memory_order_relaxed);
                    atomic_fetch_max_explicit(bounds+4+axis,orderedCoordinate(hi[axis]),memory_order_relaxed);
                }
                node=as_type<uint>(voxel[node].pos_rest_edge.x);
            }
        }
    }
    if (gid < uint(u.voxel_count)) {
        bool external = parent >= amr->total_stage_count && v.flags.x != 0 && v.flags.w != 0 &&
                        v.flags.y == 0 && v.flags.z == 0;
        if (external)
            atomic_fetch_add_explicit(&aabb->proxy_count, 1u, memory_order_relaxed);
    }
}

inline void amrSphereTreeCollisions(uint gid, device const ParticleState *particle,
                                    device atomic_uint *correction,
                                    device const VoxelState *voxel,
                                    device const int *collisionMeta,
                                    device const AmrState *amrState, device const AabbState *boundsState,
                                    device const uint *partial,
                                    device AabbControl *aabb,
                                    device const AmrControl *amr,
                                    device const int *control, device const uint *dispatchArgs,
                                    constant GpuUniforms &u) {
    uint activeBase = 16u + 4u * amr->constraint_capacity;
    if (aabb->mode != 3u || gid >= dispatchArgs[activeBase]) return;
    gid = dispatchArgs[activeBase + 4u + gid];
    VoxelState queryVoxel = voxel[gid];
    bool hierarchyQuery = gid >= uint(u.voxel_count);
    uint parent = hierarchyQuery ? as_type<uint>(queryVoxel.pos_rest_edge.x)
                                 : as_type<uint>(amrState[gid].latest[7]);
    bool externalQuery = !hierarchyQuery && parent >= amr->total_stage_count &&
        queryVoxel.flags.x != 0 && queryVoxel.flags.w != 0 &&
        queryVoxel.flags.y == 0 && queryVoxel.flags.z == 0;
    if (!externalQuery && !amrSphereTerminal(gid, queryVoxel, voxel, amrState, partial, amr, u)) return;
    float3 queryPosition[9]; uint queryParticle[8];
    if (!loadSphereShape(gid, particle, voxel, control, queryPosition, queryParticle)) return;
    float queryProxyRadius[9];
    loadSphereRadii(queryVoxel.pos_rest_edge.w, queryParticle, particle, queryProxyRadius);
    float3 queryLo,queryHi;
    contactSphereBounds(queryPosition,queryProxyRadius,queryLo,queryHi);
    float3 queryHalf=(queryHi-queryLo)*0.5f,queryMid=queryLo+queryHalf;
    int queryBody = sphereShapeBody(queryVoxel, collisionMeta, control);
    float queryRadius = 0.5f * queryVoxel.pos_rest_edge.w;
    uint queryRoot = as_type<uint>(amrState[gid].previous[6]);
    uint root = uint(u.voxel_count);
    while (root < amr->total_stage_count) {
      uint nextRoot = voxel[root].lifecycle.x;
      // AMR pairs are evaluated once: the lower root owns the query side.
      // External fixed-scale voxels have no root and visit every active body.
      if (root != queryRoot && (queryRoot >= amr->total_stage_count || queryRoot < root) &&
          voxel[root].flags.w != 0) {
       uint stack[64]; uint stackSize = 1u; stack[0] = root;
       atomicMaxUint(&aabb->max_stack_depth, stackSize);
       while (stackSize > 0u) {
        uint nodeId = stack[--stackSize];
        if (nodeId >= amr->total_stage_count) {
            atomic_fetch_add_explicit(&aabb->empty_reject_count, 1u, memory_order_relaxed);
            continue;
        }
        atomic_fetch_add_explicit(&aabb->node_visit_count, 1u, memory_order_relaxed);
        if(nodeId>=uint(u.voxel_count) && outsideContactBounds(nodeId,queryMid,queryHalf,boundsState,u)) {
            atomic_fetch_add_explicit(&aabb->bounds_reject_count,1u,memory_order_relaxed);
            continue;
        }
        VoxelState node = voxel[nodeId];
        uint occupancy = amrOccupancy(node);
        if (occupancy == 0u) {
            atomic_fetch_add_explicit(&aabb->empty_reject_count, 1u, memory_order_relaxed);
            continue;
        }
        float3 nodePosition[9]; uint nodeParticle[8];
        if (occupancy == 2u) {
            if (amrRealMask(node) != 0xffu ||
                !loadSphereShape(nodeId, particle, voxel, control, nodePosition, nodeParticle)) {
                atomic_fetch_add_explicit(&aabb->bounds_reject_count, 1u, memory_order_relaxed);
                continue;
            }
            if (u.floor_size < 0.0f) {
                float3 d = nodePosition[8] - queryPosition[8];
                float3 shift = periodicDelta(d,u) - d;
                for (int p = 0; p < 9; ++p) nodePosition[p] += shift;
            }
            if (!sphereHexOverlap(queryPosition, queryRadius, nodePosition,
                                  0.5f * node.pos_rest_edge.w)) {
                atomic_fetch_add_explicit(&aabb->bounds_reject_count, 1u,
                                          memory_order_relaxed);
                continue;
            }
        }
        bool hierarchyNode = nodeId >= uint(u.voxel_count);
        bool descend = occupancy == 1u ||
            (hierarchyNode && (node.flags.w == 0 || amrHasActiveChildren(node, voxel, amr)));
        if (descend && hierarchyNode) {
            for (int c = 7; c >= 0; --c) {
                uint child = amrChild(node, c);
                if (child >= amr->total_stage_count) {
                    atomic_fetch_add_explicit(&aabb->empty_reject_count, 1u,
                                              memory_order_relaxed);
                    continue;
                }
                if (occupancy != 1u && node.flags.w != 0 && voxel[child].flags.w == 0) continue;
                if (stackSize >= 64u) {
                    atomic_store_explicit(&aabb->overflow, 1u, memory_order_relaxed);
                    return;
                }
                stack[stackSize++] = child;
            }
            atomicMaxUint(&aabb->max_stack_depth, stackSize);
            continue;
        }
        if (occupancy != 2u ||
            !amrSphereTerminal(nodeId,node,voxel,amrState,partial,amr,u) ||
            sphereShapeBody(node, collisionMeta, control) == queryBody) continue;
        atomic_fetch_add_explicit(&aabb->candidate_count, 1u, memory_order_relaxed);
        float nodeProxyRadius[9];
        loadSphereRadii(node.pos_rest_edge.w, nodeParticle, particle, nodeProxyRadius);
        SphereContact contacts[4];
        int contactCount = gatherSphereContacts(queryPosition, queryProxyRadius, nodePosition,
                                                 nodeProxyRadius, contacts);
        for (int c = 0; c < contactCount; ++c)
            scatterSphereContact(gid, nodeId, true, contacts[c], particle, correction,
                                 voxel,partial,amr,control, u);
        if (contactCount > 0)
            atomic_fetch_add_explicit(&aabb->contact_count, uint(contactCount),
                                      memory_order_relaxed);
       }
      }
      root = nextRoot;
    }
}

inline void gatherSpherePlaneContact(int proxy, float depth, float3 normal,
                                     thread SphereContact *contacts, thread int &count) {
    if (depth <= 0.0f) return;
    SphereContact contact;
    contact.aProxy = ushort(proxy); contact.bProxy = 0;
    contact.depth = depth; contact.normal = normal;
    insertSphereContact(contacts, count, contact);
}

inline void amrSphereStaticCollisions(uint gid, device const ParticleState *particle,
                                      device atomic_uint *correction,
                                      device const VoxelState *voxel,
                                      device int4 *staticCell,
                                      device const StaticCollider *staticCollider,
                                      device const AmrState *amrState,
                                      device const uint *partial,
                                      device AabbControl *aabb,
                                      device const AmrControl *amr,
                                      device const atomic_uint *collisionControl,
                                      device const int *control, device const uint *dispatchArgs,
                                      constant GpuUniforms &u) {
    uint activeBase = 16u + 4u * amr->constraint_capacity;
    if (aabb->mode != 3u || gid >= dispatchArgs[activeBase]) return;
    gid = dispatchArgs[activeBase + 4u + gid];
    VoxelState v = voxel[gid];
    bool brokenLeaf = gid < uint(u.voxel_count) && v.flags.x == 0 && v.flags.w != 0 &&
        v.flags.y == 0 && v.flags.z == 0 && (v.lifecycle.w & AMR_BODY_MEMBER) != 0u &&
        amrOccupancy(v) == 2u && amrRealMask(v) == 0xffu;
    if (!brokenLeaf && !amrSphereTerminal(gid, v, voxel, amrState, partial, amr, u)) return;
    // Fracture releases the corners. The center sphere assumes intact material.
    int proxyCount = brokenLeaf ? 8 : 9;
    float3 position[9]; uint particleId[8];
    if (!loadSphereShape(gid, particle, voxel, control, position, particleId)) return;
    float proxyRadius[9];
    loadSphereRadii(v.pos_rest_edge.w, particleId, particle, proxyRadius);
    SphereContact contacts[4]; int contactCount = 0;
    for (int p = 0; p < proxyCount; ++p) {
        float radius = proxyRadius[p];
        gatherSpherePlaneContact(p, radius - position[p].y, float3(0,1,0),
                                 contacts, contactCount);
        if (u.floor_size < 0.0f) continue;
        gatherSpherePlaneContact(p, -u.floor_size + radius - position[p].x,
                                 float3(1,0,0), contacts, contactCount);
        gatherSpherePlaneContact(p, position[p].x + radius - u.floor_size,
                                 float3(-1,0,0), contacts, contactCount);
        gatherSpherePlaneContact(p, -u.floor_size + radius - position[p].z,
                                 float3(0,0,1), contacts, contactCount);
        gatherSpherePlaneContact(p, position[p].z + radius - u.floor_size,
                                 float3(0,0,-1), contacts, contactCount);
    }
    for (int c = 0; c < contactCount; ++c)
        scatterSphereContact(gid, 0u, false, contacts[c], particle, correction,
                             voxel,partial,amr,control, u);
    if (contactCount > 0)
        atomic_fetch_add_explicit(&aabb->contact_count, uint(contactCount),
                                  memory_order_relaxed);

    if (u.static_collider_count <= 0) return;

    float3 boundsMin(INFINITY), boundsMax(-INFINITY);
    for (int p = 0; p < proxyCount; ++p) {
        boundsMin = min(boundsMin, position[p] - float3(proxyRadius[p]));
        boundsMax = max(boundsMax, position[p] + float3(proxyRadius[p]));
    }
    int3 cellMin = int3(floor(boundsMin / u.voxel_size));
    int3 cellMax = int3(floor(boundsMax / u.voxel_size));
    int3 cellSpan = cellMax - cellMin + 1;
    if (any(cellSpan <= int3(0)) || any(cellSpan > int3(64))) {
        atomic_store_explicit(&aabb->overflow, 1u, memory_order_relaxed);
        return;
    }
    bool surfaceMode = atomic_load_explicit(&collisionControl[4], memory_order_relaxed) != 0u;
    int seen[128]; int seenCount = 0;
    device const uint *rows = reinterpret_cast<device const uint *>(aabb + 1);
    for (int z = cellMin.z; z <= cellMax.z; ++z)
    for (int y = cellMin.y; y <= cellMax.y; ++y)
    for (int x = cellMin.x; x <= cellMax.x; ) {
        if (aabb->static_row_words != 0u) {
            int3 cell = periodicCell(int3(x, y, z), u.voxel_size, u);
            uint bit = uint(cell.x) & 31u;
            int run = min(cellMax.x - x + 1, 32 - int(bit));
            if (u.floor_size < 0.0f)
                run = min(run, int(round(-u.floor_size / u.voxel_size)) - cell.x);
            uint row = hashCoord(int3(cell.x & ~31, cell.y, cell.z), int(aabb->static_row_words));
            uint mask = rows[row] >> bit;
            int skip = mask == 0u ? run : min(int(ctz(mask)), run);
            x += skip;
            if (skip == run) continue;
        }
        int item = findStaticCell(int3(x++,y,z), staticCell, u);
        int guard = 0;
        while (item != -1 && guard++ < u.static_collider_count + 1) {
            int sid = item;
            if (!surfaceMode && item <= -2) sid = -item - 2;
            if (sid < 0 || sid >= u.static_collider_count) break;
            StaticCollider box = periodicCollider(staticCollider[sid],position[8],u);
            int patchId = surfaceMode ? as_type<int>(box.bounds_min.w) : sid;
            bool duplicate = false;
            for (int s = 0; s < seenCount; ++s) duplicate = duplicate || seen[s] == patchId;
            if (!duplicate) {
                if (seenCount < 128) seen[seenCount++] = patchId;
                float3 boxMin = box.bounds_min.xyz, boxMax = box.bounds_max.xyz;
                float skin = max(1e-4f, 0.002f * u.voxel_size);
                for (int d = 0; d < 3; ++d) if (boxMax[d] - boxMin[d] < 2.0f * skin) {
                    float middle = 0.5f * (boxMin[d] + boxMax[d]);
                    boxMin[d] = middle - skin; boxMax[d] = middle + skin;
                }
                contactCount = 0;
                for (int p = 0; p < proxyCount; ++p) {
                    float radius = proxyRadius[p];
                    float3 nearest = clamp(position[p], boxMin, boxMax);
                    float3 delta = position[p] - nearest;
                    float distanceSquared = dot(delta, delta);
                    if (distanceSquared >= radius * radius) continue;
                    float distance = sqrt(max(distanceSquared, 0.0f));
                    SphereContact contact;
                    contact.aProxy = ushort(p); contact.bProxy = 0;
                    if (distance > 1e-6f) {
                        contact.normal = delta / distance;
                        contact.depth = radius - distance;
                    } else {
                        float distanceToFace[6] = {
                            position[p].x-boxMin.x, boxMax.x-position[p].x,
                            position[p].y-boxMin.y, boxMax.y-position[p].y,
                            position[p].z-boxMin.z, boxMax.z-position[p].z
                        };
                        int face = 0;
                        for (int f = 1; f < 6; ++f)
                            if (distanceToFace[f] < distanceToFace[face]) face = f;
                        const float3 normal[6] = {
                            float3(-1,0,0),float3(1,0,0),float3(0,-1,0),
                            float3(0,1,0),float3(0,0,-1),float3(0,0,1)
                        };
                        contact.normal = normal[face];
                        contact.depth = radius + distanceToFace[face];
                    }
                    insertSphereContact(contacts, contactCount, contact);
                }
                for (int c = 0; c < contactCount; ++c)
                    scatterSphereContact(gid, 0u, false, contacts[c], particle, correction,
                                         voxel,partial,amr,control, u);
                if (contactCount > 0)
                    atomic_fetch_add_explicit(&aabb->contact_count, uint(contactCount),
                                              memory_order_relaxed);
            }
            if (!surfaceMode || item <= -2) break;
            item = as_type<int>(box.center.w);
        }
        if (guard >= u.static_collider_count + 1 && item != -1)
            atomic_store_explicit(&aabb->overflow, 1u, memory_order_relaxed);
    }
}

inline bool amrMeasure(uint stage, device const ParticleState *particle, VoxelState v,
                       device const uint *partial, device const int *control,
                       constant GpuUniforms &u, thread float values[6]) {
    if (v.pos_rest_edge.w <= 0.0f) return false;
    float3 p[8];
    for (int i = 0; i < 8; ++i) {
        uint id = voxelParticle(v, i);
        if (id >= uint(controlLoad(control, 0))) return false;
    }
    amrLoadCorners(stage,particle,v,partial,control,u,false,p);
    float3 axis[3];
    axis[0] = ((p[1]-p[0])+(p[3]-p[2])+(p[5]-p[4])+(p[7]-p[6]))*0.25f;
    axis[1] = ((p[2]-p[0])+(p[3]-p[1])+(p[6]-p[4])+(p[7]-p[5]))*0.25f;
    axis[2] = ((p[4]-p[0])+(p[5]-p[1])+(p[6]-p[2])+(p[7]-p[3]))*0.25f;
    float3 lengths(length(axis[0]), length(axis[1]), length(axis[2]));
    values[0] = (lengths.x-v.pos_rest_edge.w)/v.pos_rest_edge.w;
    values[1] = (lengths.y-v.pos_rest_edge.w)/v.pos_rest_edge.w;
    values[2] = (lengths.z-v.pos_rest_edge.w)/v.pos_rest_edge.w;
    values[3] = lengths.x > 1e-8f && lengths.y > 1e-8f ?
        dot(axis[0],axis[1])/(lengths.x*lengths.y) : 0.0f;
    values[4] = lengths.x > 1e-8f && lengths.z > 1e-8f ?
        dot(axis[0],axis[2])/(lengths.x*lengths.z) : 0.0f;
    values[5] = lengths.y > 1e-8f && lengths.z > 1e-8f ?
        dot(axis[1],axis[2])/(lengths.y*lengths.z) : 0.0f;
    return true;
}

inline bool amrDeformed(uint stage, device const ParticleState *particle, VoxelState v,
                        device const uint *partial, device const int *control,
                        device const AmrControl *amr,
                        float rootEdge, constant GpuUniforms &u) {
    float values[6];
    if (!amrMeasure(stage,particle, v, partial, control,u, values)) return false;
    float level = log2(max(rootEdge / max(v.pos_rest_edge.w, u.vgs_epsilon), 1.0f));
    float levelFraction = clamp(level / max(float(amr->levels), 1.0f), 0.0f, 1.0f);
    float fraction = mix(amr->deformation_coarse_fraction,
                         amr->deformation_fine_fraction, levelFraction);
    float maxStrain = max(max(fabs(values[0]), fabs(values[1])), fabs(values[2]));
    float maxShear = max(max(fabs(values[3]), fabs(values[4])), fabs(values[5]));
    return maxStrain > fraction*u.strain_threshold || maxShear > fraction*u.shear_threshold;
}

inline void amrClear(uint gid, device AmrState *state, device AmrControl *amr,
                     device int *control, device uint *dispatchArgs) {
    if (gid != 0u) return;
    amr->constraint_count = 0u;
    amr->frame_refine_count = 0u;
    amr->frame_coarsen_count = 0u;
    amr->changed = 0u;
    control[1] = 0;
    dispatchArgs[8] = 0u;
}

inline void amrSample(uint gid, device const ParticleState *particle,
                      device const VoxelState *voxel, device AmrState *state,
                      device const uint *partial,
                      device const uint *dispatchArgs,
                      device const int *control, device const AmrControl *amr,
                      constant GpuUniforms &u) {
    if (gid >= amr->constraint_count) return;
    uint base = 16u + gid * 4u;
    if (dispatchArgs[base] != 0u) return;
    uint stage = dispatchArgs[base + 1u];
    if (stage >= amr->total_stage_count) return;
    state[stage].previous[7] = as_type<float>(0u);
    VoxelState v = voxel[stage];
    if (v.flags.w == 0 || !amrRepresented(v)) return;
    float values[6];
    if (!amrMeasure(stage,particle, v, partial, control,u, values)) return;
    float curvature = 0.0f;
    if (amr->sample_count >= 2u && u.dt > 0.0f) {
        float invDtSquared = 1.0f/(u.dt*u.dt);
        for (int i = 0; i < 6; ++i)
            curvature = max(curvature, fabs(values[i]-2.0f*state[stage].latest[i]+
                                             state[stage].previous[i])*invDtSquared);
    }
    for (int i = 0; i < 6; ++i) {
        state[stage].previous[i] = state[stage].latest[i];
        state[stage].latest[i] = values[i];
    }
    state[stage].latest[6] = isfinite(curvature) ? curvature : 1000.0f;
}

inline void amrSampleComplete(uint gid, device AmrControl *amr) {
    if (gid == 0u) { amr->sample_count++; amr->changed=0u; }
}

inline void amrSelect(uint gid, device const ParticleState *particle,
                      device VoxelState *voxel, device AmrState *state,
                      device const uint *partial,
                      device const int *control, device AmrControl *amr,
                      device const uint *dispatchArgs,
                      constant GpuUniforms &u) {
    uint activeBase=16u+4u*amr->constraint_capacity;
    if(gid>=dispatchArgs[activeBase])return;
    uint stage=dispatchArgs[activeBase+4u+gid];
    if(stage<uint(u.voxel_count))return;
    VoxelState node = voxel[stage];
    if (node.flags.w == 0) return;
    bool hasChildren = amrHasActiveChildren(node,voxel,amr);
    bool missingChild = false;
    for (int c=0;c<8;++c) {
        uint child=amrChild(node,c);
        if(child<amr->total_stage_count&&amrOccupancy(voxel[child])!=0u&&
           voxel[child].flags.w==0)missingChild=true;
    }
    if (!amrRepresented(node)) {
        if(missingChild){state[stage].previous[7]=as_type<float>(AMR_DECISION_REFINE);
            atomic_store_explicit(reinterpret_cast<device atomic_uint *>(&amr->changed),1u,memory_order_relaxed);}
        return;
    }
    // A broken internal terminal must hand its mass to one child level.  It
    // remains disabled as a constraint and only acts as a topology ancestor.
    if (node.flags.x == 0) {
        if (missingChild) {
            state[stage].previous[7] = as_type<float>(AMR_DECISION_REFINE);
            atomic_store_explicit(reinterpret_cast<device atomic_uint *>(&amr->changed),1u,memory_order_relaxed);
        }
        return;
    }
    uint rootStage = as_type<uint>(state[stage].previous[6]);
    if (rootStage >= amr->total_stage_count) return;
    float rootEdge = voxel[rootStage].pos_rest_edge.w;
    float level = log2(max(rootEdge/max(node.pos_rest_edge.w,u.vgs_epsilon),1.0f));
    float threshold = amr->curvature_threshold * pow(amr->threshold_factor, level);
    bool deformed = u.integer_padding_1 != 0 &&
        amrDeformed(stage,particle,node,partial,control,amr,rootEdge,u);
    if (!hasChildren) {
        bool forced = (node.lifecycle.w & AMR_FORCE_REFINED) != 0u;
        if (forced || ((node.lifecycle.w & AMR_REFINEMENT_FLOOR) == 0u &&
                       (state[stage].latest[6] > threshold || deformed))) {
            state[stage].previous[7] = as_type<float>(AMR_DECISION_REFINE);
            atomic_store_explicit(reinterpret_cast<device atomic_uint *>(&amr->changed),1u,memory_order_relaxed);
        }
        return;
    }
    float childMean = 0.0f;
    uint childCount = 0u;
    bool grandchildren = false, broken = false, childDeformed = false;
    for (int c = 0; c < 8; ++c) {
        uint child = amrChild(node,c);
        if (child >= amr->total_stage_count) continue;
        VoxelState cv = voxel[child];
        if (amrOccupancy(cv) == 0u) continue;
        childCount++;
        broken = broken || cv.flags.x == 0;
        childMean += state[child].latest[6];
        if (u.integer_padding_1 != 0)
            childDeformed = childDeformed || amrDeformed(child,particle,cv,partial,control,amr,rootEdge,u);
        if (child >= uint(u.voxel_count))
            grandchildren = grandchildren || amrHasActiveChildren(cv,voxel,amr);
    }
    if (childCount > 0u) childMean /= float(childCount);
    bool forced = (node.lifecycle.w & AMR_FORCE_REFINED) != 0u;
    if (!forced && !deformed && !childDeformed && state[stage].latest[6] < threshold &&
        childMean < amr->threshold_factor*threshold && !grandchildren && !broken) {
        state[stage].previous[7] = as_type<float>(AMR_DECISION_COARSEN);
        atomic_store_explicit(reinterpret_cast<device atomic_uint *>(&amr->changed),1u,memory_order_relaxed);
    }
}

inline void amrPrepareTransition(uint gid, device uint *dispatchArgs,
                                 device const AmrControl *amr) {
    if(gid!=0u)return;
    uint base=16u+4u*amr->constraint_capacity+4u+amr->total_stage_count;
    dispatchArgs[base]=amr->changed!=0u?(amr->particle_capacity+127u)/128u:0u;
    dispatchArgs[base+1u]=1u;dispatchArgs[base+2u]=1u;
}

inline void amrResolve(uint gid, device const VoxelState *voxel,
                       device AmrState *state, device const AmrControl *amr,
                       device const uint *dispatchArgs,
                       constant GpuUniforms &u) {
    uint activeBase=16u+4u*amr->constraint_capacity;
    if(gid>=dispatchArgs[activeBase])return;
    uint stage=dispatchArgs[activeBase+4u+gid];
    if(stage<uint(u.voxel_count))return;
    uint parent = as_type<uint>(state[stage].latest[7]);
    if (parent < amr->total_stage_count &&
        (as_type<uint>(state[parent].previous[7]) & AMR_DECISION_COARSEN) != 0u)
        state[stage].previous[7] = as_type<float>(0u);
}

inline uint amrGridParticle(VoxelState parent, int r, device const VoxelState *voxel,
                            device const AmrControl *amr) {
    int gx=r%3, gy=(r/3)%3, gz=r/9;
    int childCorner=(gx==2)|((gy==2)<<1)|((gz==2)<<2);
    int localCorner=(gx!=0)|((gy!=0)<<1)|((gz!=0)<<2);
    uint child=amrChild(parent,childCorner);
    return child < amr->total_stage_count ? voxelParticle(voxel[child],localCorner) : 0xffffffffu;
}

inline void amrScratchClear(uint gid, device AmrScratch *scratch,
                            device const AmrControl *amr) {
    if (gid >= amr->particle_capacity) return;
    for (int i=0;i<4;++i) {
        atomic_store_explicit(&scratch[gid].position_sum[i],0u,memory_order_relaxed);
        atomic_store_explicit(&scratch[gid].velocity_sum_mass[i],0u,memory_order_relaxed);
    }
}

inline void amrAccumulateTarget(device AmrScratch *scratch, uint id,
                                float3 position, float3 velocity, float weight,
                                device const AmrControl *amr) {
    if (id >= amr->particle_capacity || weight <= 0.0f) return;
    atomicAddFloat(&scratch[id].position_sum[0],position.x*weight);
    atomicAddFloat(&scratch[id].position_sum[1],position.y*weight);
    atomicAddFloat(&scratch[id].position_sum[2],position.z*weight);
    atomicAddFloat(&scratch[id].position_sum[3],weight);
    atomicAddFloat(&scratch[id].velocity_sum_mass[0],velocity.x*weight);
    atomicAddFloat(&scratch[id].velocity_sum_mass[1],velocity.y*weight);
    atomicAddFloat(&scratch[id].velocity_sum_mass[2],velocity.z*weight);
}

inline void amrFullTransitionScatter(uint gid, device const ParticleState *particle,
                                 device const VoxelState *voxel, device const AmrState *state,
                                 device AmrScratch *scratch, device const AmrControl *amr,
                                 device const uint *partial,
                                 device const int *control, constant GpuUniforms &u) {
    if (gid >= amr->hierarchy_count) return;
    uint stage=uint(u.voxel_count)+gid;
    uint decision=as_type<uint>(state[stage].previous[7]);
    if (decision==0u) return;
    VoxelState parent=voxel[stage];
    if ((decision&AMR_DECISION_REFINE)!=0u) {
        float3 coarsePos[8],coarseVel[8];
        for(int c=0;c<8;++c){uint id=voxelParticle(parent,c);if(id>=uint(controlLoad(control,0)))return;coarsePos[c]=particle[id].pos_radius.xyz;coarseVel[c]=particle[id].velocity.xyz;}
        for(int r=0;r<27;++r){int gx=r%3,gy=(r/3)%3,gz=r/9;if(gx!=1&&gy!=1&&gz!=1)continue;uint id=amrGridParticle(parent,r,voxel,amr);if(id>=uint(controlLoad(control,0))||particle[id].predicted_base_inv_mass.w>0.0f)continue;float3 p(0),v(0);for(int c=0;c<8;++c){float w=WELD_A[2*gx+(c&1)]*WELD_A[2*gy+((c>>1)&1)]*WELD_A[2*gz+((c>>2)&1)];p+=coarsePos[c]*w;v+=coarseVel[c]*w;}amrAccumulateTarget(scratch,id,p,v,1.0f,amr);}
    } else if ((decision&AMR_DECISION_COARSEN)!=0u) {
        float3 finePos[27],fineVel[27];
        for(int r=0;r<27;++r){uint id=amrGridParticle(parent,r,voxel,amr);if(id>=uint(controlLoad(control,0)))return;finePos[r]=particle[id].pos_radius.xyz;fineVel[r]=particle[id].velocity.xyz;}
        for(int c=0;c<8;++c){float3 p(0),v(0);for(int r=0;r<27;++r){int gx=r%3,gy=(r/3)%3,gz=r/9;float w=WELD_R[3*(c&1)+gx]*WELD_R[3*((c>>1)&1)+gy]*WELD_R[3*((c>>2)&1)+gz];p+=finePos[r]*w;v+=fineVel[r]*w;}amrAccumulateTarget(scratch,voxelParticle(parent,c),p,v,1.0f,amr);}
    }
}

inline void amrFullDormantScatter(uint gid, device const ParticleState *particle,
                              device const VoxelState *voxel, device AmrScratch *scratch,
                              device const AmrControl *amr, device const uint *partial,
                              device const int *control,
                              constant GpuUniforms &u) {
    if (gid >= uint(u.integer_padding_2)) return;
    uint stage = uint(u.integer_padding_1) + gid;
    if (stage < uint(u.voxel_count) || stage >= amr->total_stage_count) return;
    VoxelState parent = voxel[stage];
    if (!amrRepresented(parent)) return;
    if (parent.flags.w != 0 && amrHasActiveChildren(parent, voxel, amr)) return;
    float3 coarsePos[8], coarseVel[8];
    for (int c=0;c<8;++c) {
        uint id=voxelParticle(parent,c);
        if(id>=uint(controlLoad(control,0))) return;
        coarsePos[c]=particle[id].pos_radius.xyz;
        coarseVel[c]=particle[id].velocity.xyz;
    }
    for(int r=0;r<27;++r) {
        int gx=r%3,gy=(r/3)%3,gz=r/9;
        if(gx!=1&&gy!=1&&gz!=1) continue;
        uint id=amrGridParticle(parent,r,voxel,amr);
        if(id>=uint(controlLoad(control,0))) continue;
        float3 p(0),v(0);
        for(int c=0;c<8;++c) {
            float w=WELD_A[2*gx+(c&1)]*WELD_A[2*gy+((c>>1)&1)]*
                    WELD_A[2*gz+((c>>2)&1)];
            p+=coarsePos[c]*w;v+=coarseVel[c]*w;
        }
        amrAccumulateTarget(scratch,id,p,v,1.0f,amr);
    }
}

inline void amrTransitionScatter(uint gid, device const ParticleState *particle,
                                 device const VoxelState *voxel, device const AmrState *state,
                                 device AmrScratch *scratch, device const AmrControl *amr,
                                 device const uint *partial, device const int *control,
                                 device const uint *dispatchArgs,
                                 constant GpuUniforms &u) {
    if(amr->padding[0]==0u){
        uint activeBase=16u+4u*amr->constraint_capacity;
        if(gid>=dispatchArgs[activeBase])return;
        uint stage=dispatchArgs[activeBase+4u+gid];
        if(stage>=uint(u.voxel_count))
            amrFullTransitionScatter(stage-uint(u.voxel_count),particle,voxel,state,scratch,amr,partial,control,u);
        return;
    }
    if(gid<amr->hierarchy_count) {
        uint stage=uint(u.voxel_count)+gid;
        if(!amrPartial(voxel[stage]))
            amrFullTransitionScatter(gid,particle,voxel,state,scratch,amr,partial,control,u);
    }
    // Fine targets own their relation reduction. This prevents one giant
    // partial node from serializing thousands of refinement writes.
    if(gid<amr->padding[3]) {
        uint offsets=amr->hierarchy_count*PARTIAL_NODE_WORDS+
                     amr->padding[0]*PARTIAL_REL_WORDS;
        uint incidences=offsets+amr->padding[1]+1u;
        uint jobs=incidences+amr->padding[0];
        uint id=partial[jobs+amr->padding[2]+gid];
        if(particle[id].predicted_base_inv_mass.w<=0.0f) {
        float3 p(0.0f),v(0.0f);float count=0.0f;
        for(uint i=partial[offsets+id];i<partial[offsets+id+1u];++i) {
            uint rel=partialRelationBase(partial[incidences+i],partial,amr);
            uint stage=uint(u.voxel_count)+partial[rel+1u];
            if(stage>=amr->total_stage_count||
               (as_type<uint>(state[stage].previous[7])&AMR_DECISION_REFINE)==0u)continue;
            VoxelState parent=voxel[stage];uint base=partialNodeBase(stage,u);
            uint rank=partial[base+2u];
            for(uint a=0u;a<rank;++a){uint anchor=voxelParticle(parent,int(a));
                if(anchor>=uint(controlLoad(control,0)))continue;
                float w=partialFloat(partial,rel+4u+a);
                p+=particle[anchor].pos_radius.xyz*w;
                v+=particle[anchor].velocity.xyz*w;}
            count+=1.0f;
        }
        if(count>0.0f)amrAccumulateTarget(scratch,id,p/count,v/count,1.0f,amr);
        }
    }
    // One lane per coarse anchor performs the pseudoinverse reduction, then
    // writes a single target to the existing transition scratch.
    if(gid<amr->hierarchy_count*8u) {
        uint node=gid/8u,a=gid%8u,stage=uint(u.voxel_count)+node;
        VoxelState parent=voxel[stage];
        if(!amrPartial(parent)||
           (as_type<uint>(state[stage].previous[7])&AMR_DECISION_COARSEN)==0u)return;
        uint base=partialNodeBase(stage,u),rank=partial[base+2u];
        if(a>=rank)return;
        uint begin=partial[base],count=partial[base+1u];
        float3 p(0.0f),v(0.0f);
        for(uint n=0u;n<count;++n){uint rel=partialRelationBase(begin+n,partial,amr);
            uint id=partial[rel];if(id>=uint(controlLoad(control,0)))return;
            float w=partialFloat(partial,rel+12u+a);
            p+=particle[id].pos_radius.xyz*w;
            v+=particle[id].velocity.xyz*w;}
        amrAccumulateTarget(scratch,voxelParticle(parent,int(a)),p,v,1.0f,amr);
    }
}

inline void amrDormantScatter(uint gid, device const ParticleState *particle,
                              device const VoxelState *voxel, device const AmrState *state,
                              device AmrScratch *scratch,
                              device const AmrControl *amr, device const uint *partial,
                              device const int *control, constant GpuUniforms &u) {
    if(gid>=amr->padding[1]||amr->hierarchy_count==0u||
       particle[gid].prev_inv_mass.w>0.0f)return;
    uint ownerBase=partial[partialChunkMaskBase(amr)-1u];
    uint child=partial[ownerBase+2u*gid];
    if(child>=uint(u.voxel_count)||child>=amr->total_stage_count)return;
    uint corner=partial[ownerBase+2u*gid+1u];
    float3 uv=float3(float(corner&1u),float((corner>>1u)&1u),float((corner>>2u)&1u));
    uint parentStage=as_type<uint>(state[child].latest[7]);
    for(uint depth=0u;depth<8u&&parentStage<amr->total_stage_count;++depth) {
        VoxelState parent=voxel[parentStage];
        int octant=-1;
        for(int c=0;c<8;++c)if(amrChild(parent,c)==child){octant=c;break;}
        if(octant<0)return;
        uv=(uv+float3(float(octant&1),float((octant>>1)&1),float((octant>>2)&1)))*0.5f;
        // A zero-mass fine particle has no active DOF of its own. The closest
        // represented ancestor owns it even through an unrepresented child.
        if(parent.flags.w!=0&&amrRepresented(parent)) {
            // A broken terminal is a fracture barrier, never a weld source.
            if(parent.flags.x==0)return;
            float3 p(0.0f),v(0.0f);
            if(amrPartial(parent)) {
                uint offsets=amr->hierarchy_count*PARTIAL_NODE_WORDS+
                             amr->padding[0]*PARTIAL_REL_WORDS;
                uint incidences=offsets+amr->padding[1]+1u;
                uint relation=0xffffffffu;
                for(uint i=partial[offsets+gid];i<partial[offsets+gid+1u];++i) {
                    uint rel=partialRelationBase(partial[incidences+i],partial,amr);
                    if(uint(u.voxel_count)+partial[rel+1u]==parentStage){relation=rel;break;}
                }
                if(relation==0xffffffffu)return;
                uint rank=partial[partialNodeBase(parentStage,u)+2u];
                for(uint a=0u;a<rank;++a){uint anchor=voxelParticle(parent,int(a));
                    if(anchor>=uint(controlLoad(control,0)))return;
                    float w=partialFloat(partial,relation+4u+a);
                    p+=particle[anchor].pos_radius.xyz*w;
                    v+=particle[anchor].velocity.xyz*w;}
            } else {
                for(int c=0;c<8;++c){uint anchor=voxelParticle(parent,c);
                    if(anchor>=uint(controlLoad(control,0)))return;
                    float w=((c&1)?uv.x:1.0f-uv.x)*
                            ((c&2)?uv.y:1.0f-uv.y)*
                            ((c&4)?uv.z:1.0f-uv.z);
                    p+=particle[anchor].pos_radius.xyz*w;
                    v+=particle[anchor].velocity.xyz*w;}
            }
            amrAccumulateTarget(scratch,gid,p,v,1.0f,amr);
            return;
        }
        child=parentStage;
        parentStage=as_type<uint>(state[child].latest[7]);
    }
}

inline float amrLoadFloat(device atomic_uint *value) {
    return as_type<float>(atomic_load_explicit(value,memory_order_relaxed));
}

inline void amrTransitionApply(uint gid, device ParticleState *particle,
                               device AmrScratch *scratch, device const AmrControl *amr,
                               device const int *control) {
    if(gid>=uint(controlLoad(control,0)))return;
    float weight=amrLoadFloat(&scratch[gid].position_sum[3]);
    if(weight<=0.0f)return;
    float3 p=float3(amrLoadFloat(&scratch[gid].position_sum[0]),amrLoadFloat(&scratch[gid].position_sum[1]),amrLoadFloat(&scratch[gid].position_sum[2]))/weight;
    float3 v=float3(amrLoadFloat(&scratch[gid].velocity_sum_mass[0]),amrLoadFloat(&scratch[gid].velocity_sum_mass[1]),amrLoadFloat(&scratch[gid].velocity_sum_mass[2]))/weight;
    ParticleState s=particle[gid];s.pos_radius.xyz=p;s.prev_inv_mass.xyz=p;s.predicted_base_inv_mass.xyz=p;s.velocity.xyz=v;particle[gid]=s;
}

inline void amrTopologyApply(uint gid, device const ParticleState *particle,
                             device VoxelState *voxel, device AmrState *state,
                             device AmrControl *amr, device const uint *partial,
                             device const int *control, device const uint *dispatchArgs,
                             constant GpuUniforms &u) {
    uint activeBase = 16u + 4u * amr->constraint_capacity;
    if (gid >= dispatchArgs[activeBase]) return;
    uint stage = dispatchArgs[activeBase + 4u + gid];
    if (stage < uint(u.voxel_count)) return;
    uint decision = as_type<uint>(state[stage].previous[7]);
    if (decision == 0u) return;
    bool refine = (decision & AMR_DECISION_REFINE) != 0u;
    VoxelState parent = voxel[stage];

    // Each newly exposed branch must reach a representable terminal before
    // mass scatter. Sparse internal nodes can require several subdivisions.
    uint branch = stage;
    int c = 0;
    while (true) {
        if (c >= 8) {
            if (branch == stage) break;
            uint completed = branch;
            branch = as_type<uint>(state[completed].latest[7]);
            c = 0;
            while (c < 8 && amrChild(voxel[branch],c) != completed) ++c;
            ++c;
            continue;
        }
        uint child = amrChild(voxel[branch],c++);
        if (child >= amr->total_stage_count) continue;
        VoxelState cv = voxel[child];
        if (amrOccupancy(cv) == 0u) continue;
        if (refine && cv.flags.w != 0) continue; // Already owns its own transition.
        voxel[child].flags.w = refine ? 1 : 0;
        if (!refine) continue;
        // Only deformation history is inherited. Parent/root indices and
        // topology decisions belong to the receiving stage.
        for (int i = 0; i < 6; ++i) {
            state[child].latest[i] = state[stage].latest[i];
            state[child].previous[i] = state[stage].previous[i];
        }
        state[child].latest[6] = state[stage].latest[6];
        state[child].previous[7] = as_type<float>(0u);
        if (child >= uint(u.voxel_count) && !amrRepresented(cv)) {
            branch = child;
            c = 0;
        }
    }
    state[stage].previous[7] = as_type<float>(0u);
    if(refine){atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&amr->frame_refine_count),1u,memory_order_relaxed);atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&amr->total_refine_count),1u,memory_order_relaxed);}else{float values[6];if(amrMeasure(stage,particle,parent,partial,control,u,values)){for(int i=0;i<6;++i){state[stage].latest[i]=values[i];state[stage].previous[i]=values[i];}state[stage].latest[6]=0.0f;}atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&amr->frame_coarsen_count),1u,memory_order_relaxed);atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&amr->total_coarsen_count),1u,memory_order_relaxed);}atomic_store_explicit(reinterpret_cast<device atomic_uint *>(&amr->changed),1u,memory_order_relaxed);atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&amr->topology_generation),1u,memory_order_relaxed);
}

inline void amrMassScatter(uint gid, device const VoxelState *voxel,
                           device const AmrState *state, device AmrScratch *scratch, device const AmrControl *amr,
                           device const uint *partial, device const uint *dispatchArgs,
                           constant GpuUniforms &u) {
    uint activeBase=16u+4u*amr->constraint_capacity;
    if(gid>=dispatchArgs[activeBase])return;
    gid=dispatchArgs[activeBase+4u+gid];
    VoxelState v=voxel[gid];
    if(v.flags.w==0||!amrRepresented(v))return;
    if(gid>=uint(u.voxel_count)&&amrHasActiveChildren(v,voxel,amr))return;
    uint root = as_type<uint>(state[gid].previous[6]);
    if (root >= amr->total_stage_count) return;
    float density = voxel[root].pos_rest_edge.y;
    if(amrPartial(v)) {
        uint base=partialNodeBase(gid,u),rank=partial[base+2u];
        float total=density*v.velocity_rest_volume.w*
                    partialFloat(partial,base+3u);
        for(uint a=0u;a<rank;++a){uint id=voxelParticle(v,int(a));
            if(id<amr->particle_capacity)
                atomicAddFloat(&scratch[id].velocity_sum_mass[3],
                               total*partialFloat(partial,base+4u+a));}
    } else {
        float contribution=density*v.velocity_rest_volume.w*0.125f;
        for(int c=0;c<8;++c){uint id=voxelParticle(v,c);
            if(id<amr->particle_capacity)
                atomicAddFloat(&scratch[id].velocity_sum_mass[3],contribution);}
    }
}

inline void amrCompact(uint gid, device ParticleState *particle, device uint *simId,
                       device AmrScratch *scratch, device int *cloneParent,
                       device int *control, device uint *dispatchArgs,
                       device AmrControl *amr, device const uint *partial) {
    if(gid>=uint(controlLoad(control,0)))return;
    float mass=amrLoadFloat(&scratch[gid].velocity_sum_mass[3]);
    uint owner = partial[partialChunkMaskBase(amr) - 1u] + 2u * gid;
    bool owned = partial[owner] != 0xffffffffu;
    uint membership = partial[owner + 1u];
    if (owned) {
        float inverse = mass > 0.0f ? 1.0f / mass : 0.0f;
        particle[gid].prev_inv_mass.w = inverse;
        particle[gid].predicted_base_inv_mass.w = inverse;
        if (mass <= 0.0f) return;
    }
    if (owned || (membership & 1u) != 0u) {
        uint slot=atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&control[1]),1u,memory_order_relaxed);if(slot<amr->particle_capacity)simId[slot]=gid;else atomic_fetch_or_explicit(reinterpret_cast<device atomic_uint *>(&amr->overflow),AMR_OVERFLOW_PARTICLE,memory_order_relaxed);}
    if(owned ? cloneParent[gid]<0 : (membership & 2u)!=0u){uint collision=atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&dispatchArgs[8]),1u,memory_order_relaxed);if(collision<amr->particle_capacity)simId[amr->particle_capacity+collision]=gid;else atomic_fetch_or_explicit(reinterpret_cast<device atomic_uint *>(&amr->overflow),AMR_OVERFLOW_PARTICLE,memory_order_relaxed);}
}

inline uint amrTerminalMask(VoxelState parent, device const VoxelState *voxel,
                            device const AmrControl *amr) {
    if(parent.flags.x==0||parent.flags.w==0)return 0u;uint mask=0u;for(int c=0;c<8;++c){uint child=amrChild(parent,c);if(child>=amr->total_stage_count)continue;VoxelState cv=voxel[child];if(cv.flags.x==0||cv.flags.w==0||!amrRepresented(cv))continue;if(child>=amr->total_stage_count-amr->hierarchy_count&&amrHasActiveChildren(cv,voxel,amr))continue;mask|=1u<<c;}return mask;
}

inline void amrCompile(uint gid, device const VoxelState *voxel,
                       device uint *dispatchArgs, device AmrControl *amr,
                       device const uint *partial,
                       constant GpuUniforms &u) {
    if(gid>=amr->total_stage_count)return;
    VoxelState v=voxel[gid];
    bool embeddedTerminal=gid<uint(u.voxel_count)&&v.flags.w==0&&
        amr->padding[0]!=0u&&
        amrEmbeddedRelation(voxelParticle(v,0),voxel,partial,amr,u)!=0xffffffffu;
    if((v.flags.w==0&&!embeddedTerminal)||v.flags.y!=0||v.flags.z!=0)return;
    bool represented=amrRepresented(v);
    if(!represented&&(gid<uint(u.voxel_count)||amrOccupancy(v)==0u))return;
    uint activeBase=16u+4u*amr->constraint_capacity;
    uint activeSlot=atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&dispatchArgs[activeBase]),1u,memory_order_relaxed);
    if(activeSlot<amr->total_stage_count)dispatchArgs[activeBase+4u+activeSlot]=gid;
    else atomic_fetch_or_explicit(reinterpret_cast<device atomic_uint *>(&amr->overflow),AMR_OVERFLOW_CONSTRAINT,memory_order_relaxed);
    if(!represented||v.flags.x==0||v.flags.w==0)return;
    bool embedded=amrPartial(v);
    uint mask=gid>=uint(u.voxel_count)?amrTerminalMask(v,voxel,amr):0u;
    uint chunks=0u, chunkBegin=0u, chunkCount=0u;
    if(embedded&&mask!=0u) {
        uint nodeBase=partialNodeBase(gid,u);
        chunkBegin=partial[nodeBase+142u];chunkCount=partial[nodeBase+143u];
        uint maskBase=partialChunkMaskBase(amr);
        for(uint c=0u;c<chunkCount;++c)
            chunks+=(partial[maskBase+chunkBegin+c]&mask)!=0u;
    }
    uint emit=1u+(!embedded&&mask!=0u?1u:0u)+chunks;
    uint slot=atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(&amr->constraint_count),emit,memory_order_relaxed);
    if(slot+emit>amr->constraint_capacity){atomic_fetch_or_explicit(reinterpret_cast<device atomic_uint *>(&amr->overflow),AMR_OVERFLOW_CONSTRAINT,memory_order_relaxed);return;}
    uint base=16u+slot*4u;
    dispatchArgs[base]=0u;dispatchArgs[base+1u]=gid;dispatchArgs[base+2u]=0u;dispatchArgs[base+3u]=0u;
    if(!embedded&&mask!=0u){base+=4u;dispatchArgs[base]=1u;dispatchArgs[base+1u]=gid;dispatchArgs[base+2u]=mask;dispatchArgs[base+3u]=0u;}
    if(chunks!=0u){uint maskBase=partialChunkMaskBase(amr);
        for(uint c=0u;c<chunkCount;++c){if((partial[maskBase+chunkBegin+c]&mask)==0u)continue;
            base+=4u;dispatchArgs[base]=3u;dispatchArgs[base+1u]=gid;
            dispatchArgs[base+2u]=c*PARTIAL_WELD_CHUNK;dispatchArgs[base+3u]=0u;}}
}

inline void amrPrepareIndirect(uint gid, device const int *control,
                               device uint *dispatchArgs, device const AmrControl *amr) {
    if(gid!=0u)return;dispatchArgs[0]=(uint(max(controlLoad(control,1),0))+127u)/128u;dispatchArgs[1]=1u;dispatchArgs[2]=1u;dispatchArgs[4]=(dispatchArgs[8]+127u)/128u;dispatchArgs[5]=1u;dispatchArgs[6]=1u;dispatchArgs[13]=(amr->constraint_count+127u)/128u;dispatchArgs[14]=1u;dispatchArgs[15]=1u;uint activeBase=16u+4u*amr->constraint_capacity;dispatchArgs[activeBase+1u]=(dispatchArgs[activeBase]+127u)/128u;dispatchArgs[activeBase+2u]=1u;dispatchArgs[activeBase+3u]=1u;
}

inline int findStaticCell(int3 coord, device int4 *staticCell, constant GpuUniforms &u) {
    coord=periodicCell(coord,u.voxel_size,u);uint h=hashCoord(coord,u.static_hash_size);
    for(int probe=0;probe<u.static_hash_size;++probe){int4 entry=staticCell[h];if(entry.w==-1)return -1;if(all(entry.xyz==coord))return entry.w;h=(h+1u)&uint(u.static_hash_size-1);}return -1;
}

inline float3 pushOutOfBox(float3 pos,float radius,StaticCollider box,constant GpuUniforms &u){
    box=periodicCollider(box,pos,u);float3 bmin=box.bounds_min.xyz,bmax=box.bounds_max.xyz;bool inside=all(pos>=bmin)&&all(pos<=bmax);constexpr float eps=1e-6f;
    if(!inside){float3 closest=clamp(pos,bmin,bmax),delta=pos-closest;float distSq=dot(delta,delta);if(distSq>=radius*radius)return pos;float dist=sqrt(max(distSq,eps));float3 normal=dist>eps?delta/dist:float3(0,1,0);return pos+normal*max(radius-dist,0.0f);}
    float topGap=bmax.y-pos.y,bottomGap=pos.y-bmin.y,verticalBias=u.voxel_size*0.25f;bool preferTop=pos.y>=box.center.y&&topGap<=radius+verticalBias;bool preferBottom=pos.y<box.center.y&&bottomGap<=radius+verticalBias;
    if(preferTop||preferBottom){bool top=preferTop&&(!preferBottom||topGap<=bottomGap);float3 normal=top?float3(0,1,0):float3(0,-1,0);float gap=top?topGap:bottomGap;float penetration=radius-gap;if(penetration<0.0f)penetration=radius;return pos+normal*penetration;}
    float3 low=pos-bmin,high=bmax-pos;float distances[6]={low.x,high.x,low.y,high.y,low.z,high.z};int best=0;for(int i=1;i<6;++i)if(distances[i]<distances[best])best=i;float3 normal(0.0f);if(best==0)normal.x=-1;else if(best==1)normal.x=1;else if(best==2)normal.y=-1;else if(best==3)normal.y=1;else if(best==4)normal.z=-1;else normal.z=1;return pos+normal*(radius+distances[best]);
}

inline float3 pushOutOfPatch(float3 pos,float radius,StaticCollider patch,bool edges){float3 closest=clamp(pos,patch.bounds_min.xyz,patch.bounds_max.xyz),normal=patch.center.xyz,delta=pos-closest;float signedDistance=dot(delta,normal);bool projectedInside;if(normal.x!=0.0f)projectedInside=pos.y>=patch.bounds_min.y&&pos.y<=patch.bounds_max.y&&pos.z>=patch.bounds_min.z&&pos.z<=patch.bounds_max.z;else if(normal.y!=0.0f)projectedInside=pos.x>=patch.bounds_min.x&&pos.x<=patch.bounds_max.x&&pos.z>=patch.bounds_min.z&&pos.z<=patch.bounds_max.z;else projectedInside=pos.x>=patch.bounds_min.x&&pos.x<=patch.bounds_max.x&&pos.y>=patch.bounds_min.y&&pos.y<=patch.bounds_max.y;if(projectedInside==edges)return pos;if(projectedInside&&signedDistance<0.0f&&signedDistance>=-radius)return pos+normal*(radius-signedDistance);if(signedDistance<0.0f)return pos;float distanceSq=dot(delta,delta);if(distanceSq>=radius*radius)return pos;float distance=sqrt(max(distanceSq,1e-6f));float3 direction=distance>1e-6f?delta/distance:normal;return pos+direction*(radius-distance);}

inline void staticCollisions(uint gid,device ParticleState *particle,device uint *collisionId,device atomic_uint *collisionControl,device int4 *staticCell,device StaticCollider *staticCollider,device const atomic_uint *aabbOwner,device const AabbControl *aabb,device const int *refcount,device const int *control,device const int *collisionMeta,constant GpuUniforms &u){
    if(gid>=atomic_load_explicit(&collisionControl[0], memory_order_relaxed))return;uint id=collisionId[gid];if(refcount[id]<=0||(hasHierarchy&&aabb->enabled!=0u&&atomic_load_explicit(aabbOwner+id,memory_order_relaxed)!=0u))return;ParticleState p=particle[id];if(p.prev_inv_mass.w<=0.0f)return;float radius=p.pos_radius.w;float contactRadius=collisionMeta[id*4]>500000000?0.25f*u.voxel_size:0.5f*radius;float3 pos=p.predicted_base_inv_mass.xyz;float terrainLimit=abs(u.floor_size)-radius,floorLimit=collisionMeta[id*4]>500000000?radius:max(0.0f,0.5f*u.voxel_size-radius);bool floorContact=pos.y<floorLimit;pos.y=max(pos.y,floorLimit);if(floorContact){p.prev_inv_mass.xz=pos.xz-(pos.xz-p.prev_inv_mass.xz)*0.05f;p.prev_inv_mass.y=pos.y;}if(u.floor_size>=0)pos.xz=clamp(pos.xz,float2(-terrainLimit),float2(terrainLimit));constexpr float eps=1e-6f;
    for(int i=0;i<u.active_players&&i<28;++i){if(u.players[i].w<0.0f)continue;float3 halfSize=u.player_extents[i].xyz;float3 playerImage=pos+periodicDelta(u.players[i].xyz-pos,u);float3 nearest=clamp(pos,playerImage-halfSize,playerImage+halfSize);float3 delta=pos-nearest;float distSq=dot(delta,delta);if(distSq<radius*radius){float dist=sqrt(max(distSq,eps));float3 normal=dist>eps?delta/dist:float3(0,1,0);pos+=normal*(radius-dist);}}
    bool surfaceMode=atomic_load_explicit(&collisionControl[4], memory_order_relaxed)!=0u;int3 center=int3(floor(pos/u.voxel_size));int reach=0.5f*radius>u.voxel_size?int(ceil(0.5f*radius/u.voxel_size))+1:1;for(int pass=0;pass<(surfaceMode?2:1);++pass){int seen[128];int seenCount=0;for(int z= -reach;z<=reach;++z)for(int y= -reach;y<=reach;++y)for(int x= -reach;x<=reach;++x){int item=findStaticCell(center+int3(x,y,z),staticCell,u);if(!surfaceMode&&item<=-2){int colliderId=-item-2;if(colliderId>=0&&colliderId<u.static_collider_count)pos=pushOutOfBox(pos,contactRadius,staticCollider[colliderId],u);continue;}while(item>=0&&item<u.static_collider_count){StaticCollider patch=periodicCollider(staticCollider[item],pos,u);int patchId=as_type<int>(patch.bounds_min.w);bool duplicate=false;for(int s=0;s<seenCount;++s)duplicate=duplicate||seen[s]==patchId;if(!duplicate&&seenCount<128){seen[seenCount++]=patchId;pos=pushOutOfPatch(pos,contactRadius,patch,pass!=0);}item=as_type<int>(patch.center.w);}}}center=int3(floor(pos/u.voxel_size));int recovery=findStaticCell(center,staticCell,u);if(recovery<=-2){int colliderId=-recovery-2;if(colliderId>=0&&colliderId<u.static_collider_count)pos=pushOutOfBox(pos,contactRadius,staticCollider[colliderId],u);}p.predicted_base_inv_mass.xyz=pos;particle[id]=p;
}

inline int topologyNeighbor(device int4 *topology,int voxelId,int face);

inline uint fractureHash(uint value) {
    value ^= value >> 16;
    value *= 0x7feb352du;
    value ^= value >> 15;
    value *= 0x846ca68bu;
    value ^= value >> 16;
    return value;
}

inline bool fractureProbabilityAccepts(uint identity, constant GpuUniforms &u) {
    uint sampleBits = fractureHash(
        identity ^ u.fracture_evaluation_serial * 0x9e3779b9u);
    float sample = float(sampleBits) * (1.0f / 4294967296.0f);
    return sample < u.fracture_probability;
}

inline void gatherBreakMask(uint gid, device ParticleState *particle,
                            device VoxelState *voxel, device int4 *topology,
                            device const uint *partial,
                            device const int *tetherOwner,
                            device const int *refcount,
                            device const int *control, device const uint *dispatchArgs,
                            device const AmrControl *amr, bool sparse,
                            constant GpuUniforms &u) {
    uint id;
    if(sparse){
        uint activeBase=16u+4u*amr->constraint_capacity;
        if(gid>=dispatchArgs[activeBase])return;
        id=dispatchArgs[activeBase+4u+gid];
    }else{
        if(gid>=uint(u.integer_padding_2))return;
        id=uint(u.integer_padding_1)+gid;
    }
    VoxelState v = voxel[id];
    if (v.flags.x == 0 || v.flags.w == 0 || v.flags.y != 0 || v.flags.z != 0 ||
        (v.lifecycle.w & (0x80000000u | AMR_MIXED)) != 0u || v.pos_rest_edge.w <= 0.0f) {
        voxel[id] = v;
        return;
    }
    for (int i = 0; i < 8; ++i) {
        uint id = voxelParticle(v, i);
        // Owners 28..55 are held gold groups; 56 is the short release settling window.
        if(id<uint(controlLoad(control,0))){int owner=tetherOwner[id];if(owner>=64)owner=(owner&63)-1;if(owner>=28&&owner<=56)return;}
    }
    float3 p[8];
    for (int i = 0; i < 8; ++i) {
        uint id = voxelParticle(v, i);
        if (id >= uint(controlLoad(control, 0))) return;
        p[i] = particle[id].predicted_base_inv_mass.xyz;
    }
    if(hasHierarchy && amrPartial(v))amrLoadCorners(id,particle,v,partial,control,u,true,p);
    float3 axis0 = ((p[1]-p[0])+(p[3]-p[2])+(p[5]-p[4])+(p[7]-p[6]))*0.25f;
    float3 axis1 = ((p[2]-p[0])+(p[3]-p[1])+(p[6]-p[4])+(p[7]-p[5]))*0.25f;
    float3 axis2 = ((p[4]-p[0])+(p[5]-p[1])+(p[6]-p[2])+(p[7]-p[3]))*0.25f;
    float3 lengths(length(axis0), length(axis1), length(axis2));
    float3 strain = fabs(lengths-v.rest_shape.xyz)/v.rest_shape.xyz;
    uint glued = v.lifecycle.z, mask = 0u;
    bool exceeded = false;
    float durability=(v.lifecycle.w & 0x40000000u)!=0u?2.0f:1.0f;
    if (strain.x > u.strain_threshold*durability) { exceeded=true; mask|=glued&3u; }
    if (strain.y > u.strain_threshold*durability) { exceeded=true; mask|=glued&12u; }
    if (strain.z > u.strain_threshold*durability) { exceeded=true; mask|=glued&48u; }
    float3 n0 = lengths.x > u.vgs_epsilon ? axis0/lengths.x : float3(0);
    float3 n1 = lengths.y > u.vgs_epsilon ? axis1/lengths.y : float3(0);
    float3 n2 = lengths.z > u.vgs_epsilon ? axis2/lengths.z : float3(0);
    if (fabs(dot(n0,n1)) > u.shear_threshold*durability) { exceeded=true; mask|=glued&48u; }
    if (fabs(dot(n0,n2)) > u.shear_threshold*durability) { exceeded=true; mask|=glued&12u; }
    if (fabs(dot(n1,n2)) > u.shear_threshold*durability) { exceeded=true; mask|=glued&3u; }
    float hingeCosLimit = cos(0.3490658504f*durability);
    for (int face = 0; face < 6; ++face) {
        if ((glued & (1u << face)) == 0u) continue;
        int sharedCornerCount = 0;
        for (int c = 0; c < 4; ++c) {
            uint sharedId = voxelParticle(v, FACE_CORNERS[face*4+c]);
            if (sharedId < uint(controlLoad(control, 0)) &&
                refcount[sharedId] > 1)
                ++sharedCornerCount;
        }
        if (sharedCornerCount > 1) continue;
        int neighborId = topologyNeighbor(topology, int(id), face);
        if (neighborId < 0 || neighborId >= u.voxel_count) continue;
        VoxelState neighbor = voxel[neighborId];
        if (neighbor.flags.x == 0 || neighbor.flags.y != 0 || neighbor.flags.z != 0) continue;
        float3 q[8];
        for (int i = 0; i < 8; ++i) {
            uint id = voxelParticle(neighbor, i);
            if (id >= uint(controlLoad(control, 0))) return;
            q[i] = particle[id].predicted_base_inv_mass.xyz;
        }
        float3 m0=normalize(((q[1]-q[0])+(q[3]-q[2])+(q[5]-q[4])+(q[7]-q[6]))*0.25f);
        float3 m1=normalize(((q[2]-q[0])+(q[3]-q[1])+(q[6]-q[4])+(q[7]-q[5]))*0.25f);
        float3 m2=normalize(((q[4]-q[0])+(q[5]-q[1])+(q[6]-q[2])+(q[7]-q[3]))*0.25f);
        if (dot(n0,m0)<hingeCosLimit || dot(n1,m1)<hingeCosLimit || dot(n2,m2)<hingeCosLimit) {
            exceeded = true;
            mask |= 1u << face;
        }
    }
    if (exceeded && (!hasHierarchy || (v.lifecycle.w & AMR_BODY_MEMBER) == 0u || fractureProbabilityAccepts(id, u))) {
        v.flags.x = 0; // Deactivate VGS constraint
        v.lifecycle.y = 1u; // wake_source = true
        v.lifecycle.z = 0u; // Clear glued faces
    }
    voxel[id] = v;
}

inline void splitBrokenFaces(uint gid,device ParticleState *particle,device atomic_uint *correction,device int4 *cell,device uint *simId,device uint *collisionId,device atomic_int *collisionMember,device atomic_uint *collisionControl,device VoxelState *voxel,device int *tetherOwner,device int *collisionMeta,device const int *refcount,device const int *control,device int *cloneParent,constant GpuUniforms &u){
    // No-op in VGS-as-glue model: fracture never splits or clones particles.
    (void)gid; (void)particle; (void)correction; (void)cell; (void)simId;
    (void)collisionId; (void)collisionMember; (void)collisionControl;
    (void)voxel; (void)tetherOwner; (void)collisionMeta; (void)refcount;
    (void)control; (void)cloneParent; (void)u;
}

inline int topologyNeighbor(device int4 *topology,int voxelId,int face){return face<4?topology[voxelId*2][face]:topology[voxelId*2+1][face-4];}
inline int topologyRoot(device int4 *topology,int voxelId,constant GpuUniforms &u){int root=voxelId;for(int i=0;i<32;++i){int parent=topology[root*2+1].z;if(parent==root||parent<0||parent>=u.voxel_count)break;root=parent;}return root;}
inline void topologyUnion(device VoxelState *voxel,device int4 *topology,int gid,constant GpuUniforms &u){VoxelState v=voxel[gid];if((v.lifecycle.z&0x80000000u)==0u)return;for(int face=0;face<6;++face){if((v.lifecycle.z&(1u<<face))==0u)continue;int neighbor=topologyNeighbor(topology,gid,face);if(neighbor<0||neighbor>=u.voxel_count||(voxel[neighbor].lifecycle.z&0x80000000u)==0u)continue;int a=topologyRoot(topology,gid,u),b=topologyRoot(topology,neighbor,u);if(a!=b)topology[max(a,b)*2+1].z=min(a,b);}}
inline void assignGroup(device int *collisionMeta,uint id,int group){uint offset=id*4u+3u;int old=collisionMeta[offset];if(old==group||old==-2)return;collisionMeta[offset]=old==-1?group:-2;}
inline void topologyRebuild(uint gid,device ParticleState *particle,device uint *simId,device VoxelState *voxel,device int *collisionMeta,device const int *refcount,device const int *control,device int4 *topology,constant GpuUniforms &u){
    (void)gid; (void)particle; (void)simId; (void)voxel; (void)collisionMeta; (void)refcount; (void)control; (void)topology; (void)u;
}

inline void wakeGather(uint gid,device VoxelState *voxel,device int4 *topology,constant GpuUniforms &u){if(gid>=uint(u.voxel_count))return;VoxelState v=voxel[gid];if(v.flags.x==0||v.flags.y!=0)return;bool wake=v.lifecycle.y!=0u;if(!wake)for(int face=0;face<6;++face){int neighbor=topologyNeighbor(topology,int(gid),face);if(neighbor>=0&&neighbor<u.voxel_count&&voxel[neighbor].flags.y==0&&voxel[neighbor].lifecycle.y!=0u){wake=true;break;}}int timer=max(int(v.bounds_min.w)-1,0);if(wake)timer=30;v.bounds_min.w=float(timer);voxel[gid]=v;}
inline void wakeApply(uint gid,device VoxelState *voxel,constant GpuUniforms &u){(void)gid; (void)voxel; (void)u;}
inline void prepareIndirect(uint gid,device const int *control,device atomic_uint *collisionControl,device uint *dispatchArgs){if(gid!=0u)return;dispatchArgs[0]=(uint(max(controlLoad(control,1),0))+127u)/128u;dispatchArgs[1]=1u;dispatchArgs[2]=1u;dispatchArgs[3]=0u;dispatchArgs[4]=(atomic_load_explicit(&collisionControl[0], memory_order_relaxed)+127u)/128u;dispatchArgs[5]=1u;dispatchArgs[6]=1u;dispatchArgs[7]=0u;}
inline void finalizeParticle(uint gid,device ParticleState *particle,device int4 *cell,device uint *simId,device const int *refcount,device const int *control,constant GpuUniforms &u){if(gid>=uint(controlLoad(control,1)))return;uint id=simId[gid];if(refcount[id]<=0)return;ParticleState p=particle[id];float3 delta=p.predicted_base_inv_mass.xyz-p.prev_inv_mass.xyz;p.velocity.xyz=p.prev_inv_mass.w>0.0f&&u.dt>0.0f?delta/u.dt:float3(0);p.pos_radius.xyz=p.predicted_base_inv_mass.xyz;if(cell[id].w>0)cell[id].w--;particle[id]=p;}
inline void finalizeVoxel(uint gid,device ParticleState *particle,device VoxelState *voxel,device const int *control,constant GpuUniforms &u){if(gid>=uint(u.voxel_count))return;VoxelState v=voxel[gid];if(v.flags.y!=0||v.flags.z!=0)return;float3 center(0),previous(0);for(int i=0;i<8;++i){uint id=voxelParticle(v,i);if(id>=uint(controlLoad(control,0)))return;center+=particle[id].predicted_base_inv_mass.xyz;previous+=particle[id].prev_inv_mass.xyz;}center*=0.125f;previous*=0.125f;if(v.lifecycle.x==0u&&u.dt>0.0f)v.velocity_rest_volume.xyz=(center-previous)/u.dt;else if(v.lifecycle.x>0u)v.lifecycle.x--;v.pos_rest_edge.xyz=center;voxel[gid]=v;}

struct SkeletonConstraint { uint4 corner[3]; float4 weight[2]; float4 target; float4 parameters; float4 previous_target; };
static_assert(sizeof(SkeletonConstraint)==128,"Skeleton constraint layout");
inline void solveSkeleton(uint gid,device ParticleState *particle,device atomic_uint *correction,device const int *control,constant GpuUniforms &u){
 if(gid>=uint(control[4]))return;
 device const SkeletonConstraint *records=reinterpret_cast<device const SkeletonConstraint *>(control+8);
 SkeletonConstraint c=records[gid];uint id=c.corner[0].x;if(id>=uint(controlLoad(control,0)))return;
 float3 target=c.target.xyz,previous=c.previous_target.xyz;float denom=particle[id].prev_inv_mass.w+c.parameters.x/(u.dt*u.dt);
 for(int k=0;k<8;k++){uint j=c.corner[(k+1)/4][(k+1)%4];float w=c.weight[k/4][k%4];if(j<uint(controlLoad(control,0))){target+=particle[j].predicted_base_inv_mass.xyz*w;previous+=particle[j].pos_radius.xyz*w;denom+=particle[j].prev_inv_mass.w*w*w;}}
 if(denom<=0)return;
 float3 delta=target-particle[id].predicted_base_inv_mass.xyz-((particle[id].predicted_base_inv_mass.xyz-particle[id].pos_radius.xyz)-(target-previous))*(20.0*u.dt/12.0);float len=length(delta);if(len>c.parameters.y)delta*=c.parameters.y/len;delta/=denom;
 accumulate(correction,control,id,delta*particle[id].prev_inv_mass.w,1.0f);
 for(int k=0;k<8;k++){uint j=c.corner[(k+1)/4][(k+1)%4];float w=c.weight[k/4][k%4];if(j<uint(controlLoad(control,0)))accumulate(correction,control,j,-delta*w*particle[j].prev_inv_mass.w,1.0f);}
}
kernel void pbd_pipeline_amr_coupled_tether(
    device ParticleState *particle [[buffer(0)]],
    device atomic_uint *correction [[buffer(1)]],
    device int4 *cell [[buffer(2)]],
    device uint *simId [[buffer(3)]],
    device VoxelState *voxel [[buffer(4)]],
    device atomic_int *hashHead [[buffer(5)]],
    device int *hashNext [[buffer(6)]],
    device int4 *staticCell [[buffer(7)]],
    device int *tetherOwner [[buffer(8)]],
    device int *collisionMeta [[buffer(9)]],
    device StaticCollider *staticCollider [[buffer(10)]],
    device const int *refcount [[buffer(11)]],
    device int *control [[buffer(12)]],
    device int *cloneParent [[buffer(13)]],
    device uint *dispatchArgs [[buffer(14)]],
    device int4 *topology [[buffer(15)]],
    device AmrState *amrState [[buffer(16)]],
    device AmrScratch *amrScratch [[buffer(17)]],
    device AmrControl *amrControl [[buffer(18)]],
    device AabbState *aabbState [[buffer(19)]],
    device atomic_uint *aabbOwner [[buffer(20)]],
    device AabbControl *aabbControl [[buffer(21)]],
    device const uint *partial [[buffer(22)]],
    constant GpuUniforms &u [[buffer(23)]],
    uint gid [[thread_position_in_grid]]) {
    device uint *collisionId=simId+uint(controlLoad(control,2));
    device atomic_int *collisionMember=reinterpret_cast<device atomic_int *>(cloneParent);
    device atomic_uint *collisionControl=reinterpret_cast<device atomic_uint *>(dispatchArgs+8);
    if (sphereMode == MODE_AMR_SPHERE_STATIC_COLLISIONS) {
        amrSphereStaticCollisions(gid,particle,correction,voxel,staticCell,staticCollider,amrState,partial,aabbControl,amrControl,collisionControl,control,dispatchArgs,u);
        return;
    }
    if (sphereMode == MODE_AMR_SPHERE_TREE_COLLISIONS) {
        amrSphereTreeCollisions(gid,particle,correction,voxel,collisionMeta,amrState,aabbState,partial,aabbControl,amrControl,control,dispatchArgs,u);
        return;
    }
    if(u.mode==MODE_WRAP_GATHER || u.mode==MODE_WRAP_APPLY) {
        if(gid>=uint(controlLoad(control,1)))return;
        uint id=simId[gid];
        if(u.mode==MODE_WRAP_GATHER) {
            uint anchor=uint(round(particle[id].velocity.w));float3 p=particle[anchor].pos_radius.xyz;
            float3 shift=periodicDelta(p,u)-p;
            for(int k=0;k<3;k++)atomic_store_explicit(&correction[id*4+k],as_type<uint>(shift[k]),memory_order_relaxed);
        } else {
            float3 shift;
            for(int k=0;k<3;k++)shift[k]=as_type<float>(atomic_load_explicit(&correction[id*4+k],memory_order_relaxed));
            particle[id].pos_radius.xyz+=shift;particle[id].prev_inv_mass.xyz+=shift;particle[id].predicted_base_inv_mass.xyz+=shift;
        }
        return;
    }
    switch(u.mode){
        case MODE_RESET:resetCorrections(gid,correction,simId,refcount,control);return;
        case MODE_SKELETON:solveSkeleton(gid,particle,correction,control,u);return;
        case MODE_INTEGRATE:integrateParticle(gid,particle,tetherOwner,simId,refcount,control,u);return;
        case MODE_HASH_CLEAR:clearHash(gid,hashHead,u);return;
        case MODE_HASH_BUILD:buildHash(gid,particle,cell,collisionId,collisionControl,hashHead,hashNext,refcount,aabbOwner,aabbControl,control,u);return;
        case MODE_PAIR_COLLISIONS:pairCollisions(gid,particle,correction,cell,collisionId,collisionControl,hashHead,hashNext,collisionMeta,aabbOwner,aabbControl,refcount,control,u);return;
        case MODE_APPLY:applyCorrections(gid,particle,correction,simId,refcount,control,u);return;
        case MODE_SKELETON_SHAPE:if(gid<uint(u.voxel_count) && voxel[gid].rest_shape.w<0.1f)solveVgs(gid,false,particle,correction,voxel,partial,control,u);return;
        case MODE_VGS:
            if (!hasHierarchy) { if (gid < uint(u.voxel_count)) solveVgs(gid,false,particle,correction,voxel,partial,control,u); }
            else if (gid < uint(u.integer_padding_2) && gid < amrControl->constraint_count) {
                uint base = 16u + gid * 4u;
                uint kind = dispatchArgs[base], voxelId = dispatchArgs[base + 1u];
                if (kind == 0u) solveVgs(voxelId,voxelId >= uint(u.voxel_count),particle,correction,voxel,partial,control,u);
                else if(kind==3u) scatterPartialWeld(voxelId,dispatchArgs[base+2u],
                    particle,correction,voxel,partial,amrControl,control,u);
                else scatterHierarchyWeld(voxelId,particle,correction,voxel,control,
                                          dispatchArgs[base + 2u],kind == 2u);
            }
            return;
        case MODE_STATIC_COLLISIONS:staticCollisions(gid,particle,collisionId,collisionControl,staticCell,staticCollider,aabbOwner,aabbControl,refcount,control,collisionMeta,u);return;
        case MODE_BREAK_MASK:gatherBreakMask(gid,particle,voxel,topology,partial,tetherOwner,refcount,control,dispatchArgs,amrControl,false,u);return;
        case MODE_FINALIZE_PARTICLES:finalizeParticle(gid,particle,cell,simId,refcount,control,u);return;
        case MODE_FINALIZE_VOXELS:finalizeVoxel(gid,particle,voxel,control,u);return;
        case MODE_SPLIT_BREAKS:splitBrokenFaces(gid,particle,correction,cell,simId,collisionId,collisionMember,collisionControl,voxel,tetherOwner,collisionMeta,refcount,control,cloneParent,u);return;
        case MODE_PREPARE_INDIRECT:prepareIndirect(gid,control,collisionControl,dispatchArgs);return;
        case MODE_WAKE_GATHER:wakeGather(gid,voxel,topology,u);return;
        case MODE_WAKE_APPLY:wakeApply(gid,voxel,u);return;
        case MODE_TOPOLOGY_REBUILD_SERIAL:return;
    }
    if (!hasHierarchy) return;
    switch(u.mode){
        case MODE_AMR_BREAK_MASK:gatherBreakMask(gid,particle,voxel,topology,partial,tetherOwner,refcount,control,dispatchArgs,amrControl,true,u);break;
        case MODE_HIERARCHY_MASK:propagateHierarchyMask(gid,voxel,u);break;
        case MODE_AMR_CLEAR:amrClear(gid,amrState,amrControl,control,dispatchArgs);break;
        case MODE_AMR_SAMPLE:amrSample(gid,particle,voxel,amrState,partial,dispatchArgs,control,amrControl,u);break;
        case MODE_AMR_SAMPLE_COMPLETE:amrSampleComplete(gid,amrControl);break;
        case MODE_AMR_SELECT:amrSelect(gid,particle,voxel,amrState,partial,control,amrControl,dispatchArgs,u);break;
        case MODE_AMR_RESOLVE:amrResolve(gid,voxel,amrState,amrControl,dispatchArgs,u);break;
        case MODE_AMR_TRANSITION_CLEAR:amrScratchClear(gid,amrScratch,amrControl);break;
        case MODE_AMR_TRANSITION_SCATTER:amrTransitionScatter(gid,particle,voxel,amrState,amrScratch,amrControl,partial,control,dispatchArgs,u);break;
        case MODE_AMR_TRANSITION_APPLY:amrTransitionApply(gid,particle,amrScratch,amrControl,control);break;
        case MODE_AMR_TOPOLOGY_APPLY:amrTopologyApply(gid,particle,voxel,amrState,amrControl,partial,control,dispatchArgs,u);break;
        case MODE_AMR_ACTIVE_CLEAR:if(gid==0u)dispatchArgs[16u+4u*amrControl->constraint_capacity]=0u;break;
        case MODE_AMR_PREPARE_TRANSITION:amrPrepareTransition(gid,dispatchArgs,amrControl);break;
        case MODE_AMR_MASS_SCATTER:amrMassScatter(gid,voxel,amrState,amrScratch,amrControl,partial,dispatchArgs,u);break;
        case MODE_AMR_COMPACT:amrCompact(gid,particle,simId,amrScratch,cloneParent,control,dispatchArgs,amrControl,partial);break;
        case MODE_AMR_COMPILE:amrCompile(gid,voxel,dispatchArgs,amrControl,partial,u);break;
        case MODE_AMR_PREPARE_INDIRECT:amrPrepareIndirect(gid,control,dispatchArgs,amrControl);break;
        case MODE_AMR_DORMANT_SCATTER:amrDormantScatter(gid,particle,voxel,amrState,amrScratch,amrControl,partial,control,u);break;
        case MODE_AMR_DORMANT_FULL_SNAPSHOT:if (gid < uint(u.integer_padding_2)) {
            uint stage = uint(u.integer_padding_1) + gid;
            if (stage < amrControl->total_stage_count && !amrPartial(voxel[stage]))
                amrFullDormantScatter(gid,particle,voxel,amrScratch,amrControl,partial,control,u);
        } break;
        case MODE_AABB_CLEAR:aabbClear(gid,aabbOwner,aabbState,aabbControl,amrControl,simId,control);break;
        case MODE_AABB_BOUNDS:aabbBounds(gid,particle,voxel,collisionMeta,amrState,aabbOwner,aabbState,aabbControl,amrControl,control,u);break;
        case MODE_AABB_HASH_BUILD:aabbHashBuild(gid,aabbState,hashHead,hashNext,aabbControl,u);break;
        case MODE_AABB_COLLISIONS:aabbCollisions(gid,particle,correction,voxel,hashHead,hashNext,aabbState,aabbControl,amrControl,control,u);break;
        case MODE_AABB_STATIC_COLLISIONS:aabbStaticCollisions(gid,particle,correction,voxel,staticCell,staticCollider,aabbState,aabbControl,amrState,amrControl,collisionControl,control,u);break;
        case MODE_AABB_REDUCE:aabbReduce(gid,voxel,aabbState,aabbControl,u);break;
        case MODE_AABB_TREE_COLLISIONS:aabbTreeCollisions(gid,particle,correction,voxel,aabbState,aabbControl,amrControl,control,u);break;
        case MODE_AMR_SPHERE_SETUP:amrSphereSetup(gid,voxel,amrState,particle,aabbState,partial,control,aabbOwner,aabbControl,amrControl,dispatchArgs,u);break;
    }
}
