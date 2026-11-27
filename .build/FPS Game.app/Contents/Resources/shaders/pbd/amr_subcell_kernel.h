#ifndef FPS_AMR_SUBCELL_KERNEL_H
#define FPS_AMR_SUBCELL_KERNEL_H

#ifdef __METAL_VERSION__
#include <metal_stdlib>
using namespace metal;
#define AMR_FINE_PATCH device
#define AMR_FINE_GRID threadgroup
#define AMR_FINE_SQRT sqrt
#else
#include <math.h>
#define AMR_FINE_PATCH
#define AMR_FINE_GRID
#define AMR_FINE_SQRT sqrtf
#endif

typedef struct { float pos[3], pad; } AmrFineVec;
typedef struct {
    int side;
    float edge, dt;
    int pad;
    AmrFineVec cage[8], reaction[8], nodes[125], velocity[125];
} AmrFineSolve;

#ifdef __METAL_VERSION__
static_assert(sizeof(AmrFineSolve) == 4272, "AMR subcell buffer layout");
#else
_Static_assert(sizeof(AmrFineSolve) == 4272, "AMR subcell buffer layout");
#endif

static inline AmrFineVec amr_fine_zero(void) {
    AmrFineVec result = {{0, 0, 0}, 0};
    return result;
}

static inline AmrFineVec amr_fine_add(AmrFineVec a, AmrFineVec b, float scale) {
    for (int k = 0; k < 3; ++k) a.pos[k] += scale * b.pos[k];
    return a;
}

static inline float amr_fine_corner_weight(int corner, int x, int y, int z, int side) {
    int wx = corner & 1 ? x : side - x;
    int wy = corner & 2 ? y : side - y;
    int wz = corner & 4 ? z : side - z;
    return (float)(wx * wy * wz) / (side * side * side);
}

// Use cage-relative coordinates so distant structures retain subcell precision.
static inline AmrFineVec amr_fine_reference(AMR_FINE_PATCH const AmrFineSolve *p, int n) {
    int pitch = p->side + 1;
    AmrFineVec base = amr_fine_zero();
    for (int c = 1; c < 8; ++c) {
        float w = amr_fine_corner_weight(c, n % pitch, n / pitch % pitch, n / (pitch * pitch), p->side);
        base = amr_fine_add(base, amr_fine_add(p->cage[c], p->cage[0], -1), w);
    }
    return base;
}

// The macro element supplies the affine part of the material stiffness. Fit its
// three edge vectors by averaging the four cage edges parallel to each axis.
static inline AmrFineVec amr_fine_affine(AMR_FINE_PATCH const AmrFineSolve *p, int n) {
    int pitch = p->side + 1;
    AmrFineVec result = amr_fine_zero();
    for (int axis = 0; axis < 3; ++axis) {
        int bit = 1 << axis;
        float weight = (float)(n % pitch) / (4 * p->side);
        for (int c = 0; c < 8; ++c) {
            if ((c & bit) == 0)
                result = amr_fine_add(result, amr_fine_add(p->cage[c | bit], p->cage[c], -1), weight);
        }
        n /= pitch;
    }
    return result;
}

// Number of hexahedra contributing one eighth of their mass to this node.
static inline int amr_fine_node_mass(int x, int y, int z, int s) {
    return (1 + (x > 0 && x < s)) * (1 + (y > 0 && y < s)) * (1 + (z > 0 && z < s));
}

static inline AmrFineVec amr_fine_project(AMR_FINE_GRID const AmrFineVec *world,
                                          int n, int s, float edge) {
    int pitch = s + 1, x = n % pitch, y = n / pitch % pitch, z = n / (pitch * pitch);
    int mass = amr_fine_node_mass(x, y, z, s);
    AmrFineVec total = amr_fine_zero();
    for (int dz = -1; dz <= 1; ++dz) {
        if (z + dz < 0 || z + dz > s) continue;
        for (int dy = -1; dy <= 1; ++dy) {
            if (y + dy < 0 || y + dy > s) continue;
            for (int dx = -1; dx <= 1; ++dx) {
                if (x + dx < 0 || x + dx > s || !(dx || dy || dz)) continue;
                int neighbor = n + dx + pitch * (dy + pitch * dz);
                AmrFineVec d = amr_fine_add(world[neighbor], world[n], -1);
                float length = AMR_FINE_SQRT(d.pos[0]*d.pos[0] + d.pos[1]*d.pos[1] + d.pos[2]*d.pos[2]);
                if (!(length > edge * 1e-6f) || !isfinite(length)) continue;
                float rest = edge * AMR_FINE_SQRT((float)(dx*dx + dy*dy + dz*dz));
                float error = length - rest;
                if (error > edge) error = edge;
                if (error < -edge) error = -edge;
                int other_mass = amr_fine_node_mass(x+dx, y+dy, z+dz, s);
                // A common relaxation factor preserves pairwise momentum at the boundary.
                total = amr_fine_add(total, d, (error / length) * ((float)other_mass / (mass + other_mass)) / 26.f);
            }
        }
    }
    return total;
}

static inline void amr_fine_finish(AMR_FINE_PATCH AmrFineSolve *p, int n, AmrFineVec base,
                                   AmrFineVec current, int mass) {
    AmrFineVec residual = mass == 8 ? amr_fine_add(current, base, -1) : amr_fine_zero();
    p->velocity[n] = amr_fine_add(amr_fine_zero(), amr_fine_add(residual, p->nodes[n], -1), 0.92f / p->dt);
    p->nodes[n] = residual;
}

static inline AmrFineVec amr_fine_reaction(AMR_FINE_GRID const AmrFineVec *forces, int side, int corner) {
    AmrFineVec sum = amr_fine_zero();
    int pitch = side + 1;
    for (int z = 0; z < pitch; ++z) for (int y = 0; y < pitch; ++y) for (int x = 0; x < pitch; ++x) {
        int mass = amr_fine_node_mass(x, y, z, side);
        if (mass == 8) continue;
        float fraction = mass / (8.f * side * side * side);
        float w = amr_fine_corner_weight(corner, x, y, z, side);
        sum = amr_fine_add(sum, forces[x + pitch * (y + pitch*z)], fraction * w);
    }
    return sum;
}

#ifndef __METAL_VERSION__
static inline void amr_fine_solve(AmrFineSolve *p) {
    int s = p->side;
    if ((s != 2 && s != 4) || !(p->dt > 0) || !(p->edge > 0)) return;
    int pitch = s + 1, count = pitch * pitch * pitch;
    AmrFineVec world[125], base[125], forces[125], corrections[125], affine[125], coarse[125];
    for (int n = 0; n < count; ++n) {
        affine[n] = amr_fine_affine(p, n);
        base[n] = amr_fine_reference(p, n);
        world[n] = base[n];
        if (amr_fine_node_mass(n % pitch, n / pitch % pitch, n / (pitch*pitch), s) == 8)
            world[n] = amr_fine_add(world[n], amr_fine_add(p->nodes[n], p->velocity[n], p->dt), 1);
        forces[n] = amr_fine_zero();
    }
    for (int n = 0; n < count; ++n) coarse[n] = amr_fine_project(affine, n, s, p->edge);
    for (int iter = 0; iter < 3; ++iter) {
        for (int n = 0; n < count; ++n)
            corrections[n] = amr_fine_add(amr_fine_project(world, n, s, p->edge), coarse[n], -1);
        for (int n = 0; n < count; ++n) {
            if (amr_fine_node_mass(n % pitch, n / pitch % pitch, n / (pitch*pitch), s) == 8)
                world[n] = amr_fine_add(world[n], corrections[n], 1);
            else forces[n] = amr_fine_add(forces[n], corrections[n], 1);
        }
    }
    for (int n = 0; n < count; ++n)
        amr_fine_finish(p, n, base[n], world[n], amr_fine_node_mass(n % pitch, n / pitch % pitch, n / (pitch*pitch), s));
    for (int c = 0; c < 8; ++c) p->reaction[c] = amr_fine_reaction(forces, s, c);
}
#else
kernel void amr_fine_material(device AmrFineSolve *patches [[buffer(0)]],
                              uint patch [[threadgroup_position_in_grid]],
                              uint lane [[thread_index_in_threadgroup]]) {
    device AmrFineSolve *p = patches + patch;
    int s = p->side;
    if ((s != 2 && s != 4) || !(p->dt > 0) || !(p->edge > 0)) return;
    int pitch = s + 1, count = pitch * pitch * pitch, n = (int)lane;
    threadgroup AmrFineVec world[125], forces[125];
    AmrFineVec base = amr_fine_zero(), current = base, force = base, coarse = base;
    int mass = 0;
    if (n < count) {
        world[n] = amr_fine_affine(p, n);
        base = amr_fine_reference(p, n);
        current = base;
        mass = amr_fine_node_mass(n % pitch, n / pitch % pitch, n / (pitch*pitch), s);
        if (mass == 8) current = amr_fine_add(base, amr_fine_add(p->nodes[n], p->velocity[n], p->dt), 1);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (n < count) coarse = amr_fine_project(world, n, s, p->edge);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (int iter = 0; iter < 3; ++iter) {
        if (n < count) world[n] = current;
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (n < count) {
            AmrFineVec delta = amr_fine_add(amr_fine_project(world, n, s, p->edge), coarse, -1);
            if (mass == 8) current = amr_fine_add(current, delta, 1);
            else force = amr_fine_add(force, delta, 1);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (n < count) {
        amr_fine_finish(p, n, base, current, mass);
        forces[n] = force;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (n < 8) p->reaction[n] = amr_fine_reaction(forces, s, n);
}
#endif
#undef AMR_FINE_PATCH
#undef AMR_FINE_GRID
#undef AMR_FINE_SQRT
#endif
