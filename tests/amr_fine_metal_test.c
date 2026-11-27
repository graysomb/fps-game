// Run at the repository root on macOS:
// clang -O2 -DFPS_GPU_METAL tests/amr_fine_metal_test.c physics_gpu_metal.m -framework Metal -framework Foundation -o /tmp/amr_fine && /tmp/amr_fine
#include "../physics_gpu_metal.h"
#include <stdio.h>
#include <string.h>

static float max_difference(const AmrFineVec *a, const AmrFineVec *b, int count) {
    float largest = 0;
    for (int n = 0; n < count; ++n) for (int axis = 0; axis < 3; ++axis) {
        float difference = fabsf(a[n].pos[axis] - b[n].pos[axis]);
        if (!isfinite(difference)) return INFINITY;
        largest = fmaxf(largest, difference);
    }
    return largest;
}

int main(void) {
    char error[1024] = {0};
    if (!fps_metal_initialize("shaders/pbd/pbd_pipeline.metallib", NULL, error, sizeof(error))) {
        fprintf(stderr, "%s\n", error);
        return 1;
    }
    AmrFineSolve metal[5] = {0}, cpu[5];
    for (int i = 0; i < 5; ++i) {
        AmrFineSolve *patch = &metal[i];
        patch->side = i == 0 ? 2 : 4;
        patch->edge = 0.5f / patch->side;
        patch->dt = 1.f / 60;
        for (int c = 0; c < 8; ++c) for (int k = 0; k < 3; ++k)
            patch->cage[c].pos[k] = i*7 + ((c >> k) & 1) * 0.5f;
        if (i < 2) patch->cage[7].pos[2] += 0.15f;
        if (i >= 3) {
            for (int c = 0; c < 8; ++c)
                patch->cage[c].pos[2] += 0.125f * ((c >> 2) & 1);
        }
        if (i == 4) patch->nodes[62].pos[2] = 0.03f;
    }
    memcpy(cpu, metal, sizeof(cpu));
    float displacement = 0, velocity = 0, reaction = 0;
    for (int step = 0; step < 20; ++step) {
        if (!fps_metal_solve_fine_cells(metal, 5)) {
            fprintf(stderr, "Metal subcell dispatch failed at step %d\n", step);
            return 1;
        }
        for (int i = 0; i < 5; ++i) {
            amr_fine_solve(&cpu[i]);
            int pitch = cpu[i].side + 1, nodes = pitch * pitch * pitch;
            displacement = fmaxf(displacement, max_difference(cpu[i].nodes, metal[i].nodes, nodes));
            velocity = fmaxf(velocity, max_difference(cpu[i].velocity, metal[i].velocity, nodes));
            reaction = fmaxf(reaction, max_difference(cpu[i].reaction, metal[i].reaction, 8));
        }
    }
    fps_metal_shutdown();
    printf("CPU/Metal max errors: displacement %.9g, velocity %.9g, cage reaction %.9g\n",
           displacement, velocity, reaction);
    if (displacement > 2e-6f || velocity > 2e-5f || reaction > 2e-6f) return 1;
    // Both distorted cubes must pull back on the displaced corner and deform inside.
    for (int i = 0; i < 2; ++i) {
        int pitch = metal[i].side + 1;
        int center = (pitch*pitch*pitch) / 2;
        if (!(metal[i].reaction[7].pos[2] < -1e-5f) || fabsf(metal[i].nodes[center].pos[2]) < 1e-5f) return 1;
    }
    AmrFineVec zero[125] = {0};
    for (int i = 2; i <= 3; ++i)
        if (max_difference(metal[i].reaction, zero, 8) > 1e-6f ||
            max_difference(metal[i].nodes, zero, 125) > 1e-6f) {
            fprintf(stderr, "Pure affine stretch generated fine material forces\n");
            return 1;
        }
    return max_difference(metal[4].reaction, zero, 8) < 1e-7f;
}
