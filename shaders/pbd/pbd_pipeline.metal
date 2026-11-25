#include <metal_stdlib>
using namespace metal;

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

struct GpuUniforms {
    int particle_count, sim_count, voxel_count, static_collider_count;
    int hash_size, static_hash_size, active_players, break_damp_frames;
    int mode;
    int vgs_color, integer_padding_1, integer_padding_2;
    float dt, voxel_size, floor_size, gravity;
    float velocity_damping, sor, collision_relaxation, vgs_alpha;
    float vgs_beta, vgs_epsilon, strain_threshold, shear_threshold;
    float tether_spring, tether_damping, rest_grid_step, padding;
    float4 players[28];
    float4 player_extents[28];
    float4 tether_targets[28];
};

inline float3 periodicDelta(float3 d,constant GpuUniforms &u) {
    if(u.floor_size<0)d.xz-=floor((d.xz-u.floor_size)/(-2*u.floor_size))*(-2*u.floor_size);
    return d;
}
inline int3 periodicCell(int3 c,constant GpuUniforms &u) {
    if(u.floor_size<0){int h=int(round(-u.floor_size/u.voxel_size)),n=2*h;c.x=((c.x+h)%n+n)%n-h;c.z=((c.z+h)%n+n)%n-h;}return c;
}
inline StaticCollider periodicCollider(StaticCollider b,float3 pos,constant GpuUniforms &u) {
    float3 center=(b.bounds_min.xyz+b.bounds_max.xyz)*.5f;
    float3 shift=pos+periodicDelta(center-pos,u)-center;
    b.bounds_min.xyz+=shift;b.bounds_max.xyz+=shift;return b;
}
static_assert(sizeof(ParticleState) == 64, "ParticleState layout mismatch");
static_assert(sizeof(VoxelState) == 144, "VoxelState layout mismatch");
static_assert(sizeof(StaticCollider) == 48, "StaticCollider layout mismatch");
static_assert(sizeof(GpuUniforms) == 1456, "GpuUniforms layout mismatch");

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
constant int MODE_WRAP_GATHER = 17;
constant int MODE_WRAP_APPLY = 18;
constant int MODE_SKELETON = 19;
constant int MODE_SKELETON_SHAPE = 20;
constant int MODE_REINFORCED_SHAPE = 21;
constant int MODE_REINFORCED_AND_SKELETON = 22;
constant int CONTROL_FLAG_OVERFLOW = 1;
constant int CONTROL_FLAG_TOPOLOGY_DIRTY = 2;
constant int CONTROL_FLAG_BREAK_OCCURRED = 4;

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
                      device const int *control, constant GpuUniforms &u) {
    if (gid >= atomic_load_explicit(&collisionControl[0], memory_order_relaxed)) return;
    uint id = collisionId[gid];
    if (refcount[id] <= 0) return;
    int3 c = int3(floor(particle[id].predicted_base_inv_mass.xyz / u.voxel_size));
    c=periodicCell(c,u);cell[id].xyz = c;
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

    int3 ac = cell[aid].xyz;
    for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
        if (dz < 0 || (dz == 0 && dy < 0) || (dz == 0 && dy == 0 && dx < 0)) continue;
        int3 nc = periodicCell(ac + int3(dx, dy, dz),u);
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

inline void solveVgs(uint gid, device ParticleState *particle,
                     device atomic_uint *correction, device VoxelState *voxel,
                     device const int *control, constant GpuUniforms &u) {
    if (gid >= uint(u.voxel_count)) return;
    VoxelState v = voxel[gid];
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
    float restEdge = v.pos_rest_edge.w, restVolume = v.velocity_rest_volume.w;
    bool reinforced = (v.lifecycle.w & 0x50000000u) == 0x40000000u;
    float relaxation = reinforced ? 1.6 : 1.0;
    float shapeBeta=v.rest_shape.w >= 0.0 ? v.rest_shape.w : u.vgs_beta; // Zero targets the full rest length.
    for (int iteration = 0; iteration < 3; ++iteration) {
        float3 centerPos(0.0f);
        for (int i = 0; i < 8; ++i) centerPos += p[i];
        centerPos *= 0.125f;
        float3 v0=((p[1]-p[0])+(p[3]-p[2])+(p[5]-p[4])+(p[7]-p[6]))*0.25f;
        float3 v1=((p[2]-p[0])+(p[3]-p[1])+(p[6]-p[4])+(p[7]-p[5]))*0.25f;
        float3 v2=((p[4]-p[0])+(p[5]-p[1])+(p[6]-p[2])+(p[7]-p[3]))*0.25f;
        float3 u0=v0-u.vgs_alpha*(projectOnto(v1,v0,u)+projectOnto(v2,v0,u));
        float3 u1=v1-u.vgs_alpha*(projectOnto(v2,v1,u)+projectOnto(v0,v1,u));
        float3 u2=v2-u.vgs_alpha*(projectOnto(v0,v2,u)+projectOnto(v1,v2,u));
        float target0=mix(v.rest_shape.x,length(v0),shapeBeta);
        float target1=mix(v.rest_shape.y,length(v1),shapeBeta);
        float target2=mix(v.rest_shape.z,length(v2),shapeBeta);
        if(length(u0)>u.vgs_epsilon)u0*=target0/length(u0);
        if(length(u1)>u.vgs_epsilon)u1*=target1/length(u1);
        if(length(u2)>u.vgs_epsilon)u2*=target2/length(u2);
        float volume=dot(cross(u0,u1),u2);
        if(fabs(volume)>u.vgs_epsilon){float scale=restVolume/volume;float root=pow(fabs(scale),1.0f/3.0f)*(scale<0.0f?-1.0f:1.0f);u0*=0.5f*root;u1*=0.5f*root;u2*=0.5f*root;}
        p[0]=centerPos-u0-u1-u2;p[1]=centerPos+u0-u1-u2;p[2]=centerPos-u0+u1-u2;p[3]=centerPos+u0+u1-u2;
        p[4]=centerPos-u0-u1+u2;p[5]=centerPos+u0-u1+u2;p[6]=centerPos-u0+u1+u2;p[7]=centerPos+u0+u1+u2;
        if(reinforced)for(int i=0;i<8;++i)if(applyWeight[i]==0.0f)p[i]=original[i];
    }
    for (int i = 0; i < 8; ++i) {
        if (applyWeight[i] > 0.0f) {
            accumulate(correction, control, voxelParticle(v, i), (p[i] - original[i])*relaxation, applyWeight[i]);
        }
    }
}

inline int findStaticCell(int3 coord, device int4 *staticCell, constant GpuUniforms &u) {
    coord=periodicCell(coord,u);uint h=hashCoord(coord,u.static_hash_size);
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

inline void staticCollisions(uint gid,device ParticleState *particle,device uint *collisionId,device atomic_uint *collisionControl,device int4 *staticCell,device StaticCollider *staticCollider,device const int *refcount,device const int *control,device const int *collisionMeta,constant GpuUniforms &u){
    if(gid>=atomic_load_explicit(&collisionControl[0], memory_order_relaxed))return;uint id=collisionId[gid];if(refcount[id]<=0)return;ParticleState p=particle[id];if(p.prev_inv_mass.w<=0.0f)return;float radius=p.pos_radius.w;float3 pos=p.predicted_base_inv_mass.xyz;float terrainLimit=abs(u.floor_size)-radius,floorLimit=collisionMeta[id*4]>500000000?radius:max(0.0f,0.5f*u.voxel_size-radius);bool floorContact=pos.y<floorLimit;pos.y=max(pos.y,floorLimit);if(floorContact){p.prev_inv_mass.xz=pos.xz-(pos.xz-p.prev_inv_mass.xz)*0.05f;p.prev_inv_mass.y=pos.y;}if(u.floor_size>=0)pos.xz=clamp(pos.xz,float2(-terrainLimit),float2(terrainLimit));constexpr float eps=1e-6f;
    for(int i=0;i<u.active_players&&i<28;++i){if(u.players[i].w<0.0f)continue;float3 halfSize=u.player_extents[i].xyz;float3 playerImage=pos+periodicDelta(u.players[i].xyz-pos,u);float3 nearest=clamp(pos,playerImage-halfSize,playerImage+halfSize);float3 delta=pos-nearest;float distSq=dot(delta,delta);if(distSq<radius*radius){float dist=sqrt(max(distSq,eps));float3 normal=dist>eps?delta/dist:float3(0,1,0);pos+=normal*(radius-dist);}}
    bool surfaceMode=atomic_load_explicit(&collisionControl[4], memory_order_relaxed)!=0u;int3 center=int3(floor(pos/u.voxel_size));for(int pass=0;pass<(surfaceMode?2:1);++pass){int seen[128];int seenCount=0;for(int z=-1;z<=1;++z)for(int y=-1;y<=1;++y)for(int x=-1;x<=1;++x){int item=findStaticCell(center+int3(x,y,z),staticCell,u);if(!surfaceMode&&item<=-2){int colliderId=-item-2;if(colliderId>=0&&colliderId<u.static_collider_count)pos=pushOutOfBox(pos,0.25f*u.voxel_size,staticCollider[colliderId],u);continue;}while(item>=0&&item<u.static_collider_count){StaticCollider patch=periodicCollider(staticCollider[item],pos,u);int patchId=as_type<int>(patch.bounds_min.w);bool duplicate=false;for(int s=0;s<seenCount;++s)duplicate=duplicate||seen[s]==patchId;if(!duplicate&&seenCount<128){seen[seenCount++]=patchId;pos=pushOutOfPatch(pos,0.25f*u.voxel_size,patch,pass!=0);}item=as_type<int>(patch.center.w);}}}center=int3(floor(pos/u.voxel_size));int recovery=findStaticCell(center,staticCell,u);if(recovery<=-2){int colliderId=-recovery-2;if(colliderId>=0&&colliderId<u.static_collider_count)pos=pushOutOfBox(pos,0.25f*u.voxel_size,staticCollider[colliderId],u);}p.predicted_base_inv_mass.xyz=pos;particle[id]=p;
}

float breakScale(uint flags) {
    uint tier = (flags >> 29) & 3u;
    return tier == 1u ? 0.65 : tier == 2u ? 2.0 : 1.0;
}


inline int topologyNeighbor(device int4 *topology,int voxelId,int face);

inline void gatherBreakMask(uint gid, device ParticleState *particle,
                            device VoxelState *voxel, device const int *tetherOwner,
                            device int4 *topology,
                            device const int *refcount,
                            device const int *control, constant GpuUniforms &u) {
    if (gid >= uint(u.voxel_count)) return;
    VoxelState v = voxel[gid];
    if (v.flags.x == 0 || v.flags.y != 0 || v.flags.z != 0 ||
        (v.lifecycle.w & 0x80000000u) != 0u || v.pos_rest_edge.w <= 0.0f) {
        voxel[gid] = v;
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
    float3 axis0 = ((p[1]-p[0])+(p[3]-p[2])+(p[5]-p[4])+(p[7]-p[6]))*0.25f;
    float3 axis1 = ((p[2]-p[0])+(p[3]-p[1])+(p[6]-p[4])+(p[7]-p[5]))*0.25f;
    float3 axis2 = ((p[4]-p[0])+(p[5]-p[1])+(p[6]-p[2])+(p[7]-p[3]))*0.25f;
    float3 lengths(length(axis0), length(axis1), length(axis2));
    float3 strain = fabs(lengths-v.rest_shape.xyz)/v.rest_shape.xyz;
    uint glued = v.lifecycle.z, mask = 0u;
    bool exceeded = false;
    float durability=breakScale(v.lifecycle.w);
    if (strain.x > u.strain_threshold*durability) { exceeded=true; mask|=glued&3u; }
    if (strain.y > u.strain_threshold*durability) { exceeded=true; mask|=glued&12u; }
    if (strain.z > u.strain_threshold*durability) { exceeded=true; mask|=glued&48u; }
    float3 n0 = lengths.x > u.vgs_epsilon ? axis0/lengths.x : float3(0);
    float3 n1 = lengths.y > u.vgs_epsilon ? axis1/lengths.y : float3(0);
    float3 n2 = lengths.z > u.vgs_epsilon ? axis2/lengths.z : float3(0);
    if (fabs(dot(n0,n1)) > u.shear_threshold*durability) { exceeded=true; mask|=glued&48u; }
    if (fabs(dot(n0,n2)) > u.shear_threshold*durability) { exceeded=true; mask|=glued&12u; }
    if (fabs(dot(n1,n2)) > u.shear_threshold*durability) { exceeded=true; mask|=glued&3u; }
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
        int neighborId = topologyNeighbor(topology, int(gid), face);
        if (neighborId < 0 || neighborId >= u.voxel_count) continue;
        VoxelState neighbor = voxel[neighborId];
        float hingeCosLimit = cos(0.3490658504 * min(durability,breakScale(neighbor.lifecycle.w)));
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
    if (exceeded) {
        v.flags.x = 0; // Deactivate VGS constraint
        v.lifecycle.y = 1u; // wake_source = true
        v.lifecycle.z = 0u; // Clear glued faces
    }
    voxel[gid] = v;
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
kernel void pbd_pipeline_coupled_tether(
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
    device const int *control [[buffer(12)]],
    device int *cloneParent [[buffer(13)]],
    device uint *dispatchArgs [[buffer(14)]],
    device int4 *topology [[buffer(15)]],
    constant GpuUniforms &u [[buffer(16)]],
    uint gid [[thread_position_in_grid]]) {
    device uint *collisionId=simId+uint(controlLoad(control,2));
    device atomic_int *collisionMember=reinterpret_cast<device atomic_int *>(cloneParent);
    device atomic_uint *collisionControl=reinterpret_cast<device atomic_uint *>(dispatchArgs+8);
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
        case MODE_RESET:resetCorrections(gid,correction,simId,refcount,control);break;
        case MODE_SKELETON:solveSkeleton(gid,particle,correction,control,u);break;
        case MODE_INTEGRATE:integrateParticle(gid,particle,tetherOwner,simId,refcount,control,u);break;
        case MODE_HASH_CLEAR:clearHash(gid,hashHead,u);break;
        case MODE_HASH_BUILD:buildHash(gid,particle,cell,collisionId,collisionControl,hashHead,hashNext,refcount,control,u);break;
        case MODE_PAIR_COLLISIONS:pairCollisions(gid,particle,correction,cell,collisionId,collisionControl,hashHead,hashNext,collisionMeta,refcount,control,u);break;
        case MODE_APPLY:applyCorrections(gid,particle,correction,simId,refcount,control,u);break;
        case MODE_REINFORCED_SHAPE:
        case MODE_REINFORCED_AND_SKELETON:{
            uint mask = u.mode == MODE_REINFORCED_SHAPE ? 0x40000000u : 0x50000000u;
            if(gid<uint(u.voxel_count) && (voxel[gid].lifecycle.w & mask))solveVgs(gid,particle,correction,voxel,control,u);
            break;
        }
        case MODE_SKELETON_SHAPE:if(gid<uint(u.voxel_count) && (voxel[gid].lifecycle.w & 0x10000000u) != 0u)solveVgs(gid,particle,correction,voxel,control,u);break;
        case MODE_VGS:solveVgs(gid,particle,correction,voxel,control,u);break;
        case MODE_STATIC_COLLISIONS:staticCollisions(gid,particle,collisionId,collisionControl,staticCell,staticCollider,refcount,control,collisionMeta,u);break;
        case MODE_BREAK_MASK:gatherBreakMask(gid,particle,voxel,tetherOwner,topology,refcount,control,u);break;
        case MODE_FINALIZE_PARTICLES:finalizeParticle(gid,particle,cell,simId,refcount,control,u);break;
        case MODE_FINALIZE_VOXELS:finalizeVoxel(gid,particle,voxel,control,u);break;
        case MODE_SPLIT_BREAKS:splitBrokenFaces(gid,particle,correction,cell,simId,collisionId,collisionMember,collisionControl,voxel,tetherOwner,collisionMeta,refcount,control,cloneParent,u);break;
        case MODE_PREPARE_INDIRECT:prepareIndirect(gid,control,collisionControl,dispatchArgs);break;
        case MODE_WAKE_GATHER:wakeGather(gid,voxel,topology,u);break;
        case MODE_WAKE_APPLY:wakeApply(gid,voxel,u);break;
        case MODE_TOPOLOGY_REBUILD_SERIAL:break;
    }
}
