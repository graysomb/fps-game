# Gameplay AMR integration

The integration combines `sp-working2` at `52efe80` with the AMR work at
`726869b`. It retains chunk-local static collision rebuilds, cached support
topology, debris activation and sleep processing, and batched Metal golem physics.

## Gameplay

The Metal debug harness ran all 45 names from the original registry. On the
original engine, 28 passed before calibration. Changing only the harness brought
the reference to 45 passes. The integrated release also passed all 45 without
backend fallback. The 17 revised scenarios cover the following behaviors.

| Area | Revised scenarios |
| --- | --- |
| Activation and restoration | `activation-floating`, `sleep-snap-original`, `tall-pillar-snap`, `sleep-snap-no-rebuild`, `three-leg-cut-platform` |
| Impact and tether | `pillar-impact-drift`, `tether-throw-floating`, `tether-active-then-static`, `tether-active-glued-static` |
| Gold tether and Matter costs | `gold-tether-group`, `gold-tether-strained-release`, `gold-tether-static` |
| Fluid, fracture and enemies | `pbf-container`, `pbf-dynamic-container`, `voxel-strain-shear-fracture`, `goliath-behavior`, `swarmer-pack` |

The pillar comparison wakes all 500 cells before applying the same four-degree
tilt and angular velocity. The original engine needed 68 activation calls and the
integration needed one. Both started at a peak speed of 5.889 m/s and retained
all 500 cells through frame 360. The integrated cut platform kept all 196 cells
through sleep at frame 601 and recycled them at frame 900.

## AMR checks

| Check | Observed result |
| --- | --- |
| Multiple gameplay bodies | A 32³ cube and an 8³ cube acquired distinct owners. A separate 2³ group used the regular solver. |
| Automatic backend selection | A normal physics step with 33,280 AMR leaves and 43 active particles dispatched to Metal. |
| Scale | On both CPU and Metal, pinning an 8³ group at 0.5, 1, 2 and 4 m produced 512, 64, 8 and 1 terminal cells respectively. |
| Minimum scale under load | At 25% tensile strain on CPU, the control refined to 0.5 m, a 2 m floor stopped at eight children, and a 4 m floor kept the root. |
| Sparse collision | A probe swept across a coarsened frame generated zero contacts through the opening and 7,424 through the solid beam on both CPU and Metal. |
| Body lifetime | Two bodies collided after 2,048 retirement and replacement cycles. Split fragments returned to the regular solver below the admission threshold. |
| Large drops | Metal completed 480 steps with 32³ and 64³ occupied leaves. The 262,144-leaf case uses an increased build capacity. CPU-ST also completed the 64³ drop. |
| Fracture at the floor | A fractured leaf with all corners above the floor generated no static contact. Moving one corner below the floor produced one upward correction on Metal. |
| OpenGL | The compute shader compiled and passed the shared layout validator. Runtime measurements used Metal. |

## Stress methodology

The first nine-pair Metal comparison put the regular 24³ cube at 6.327 ms
against 5.726 ms on the reference (+10.5%). Metal now specializes the regular
solver at pipeline creation. Driver reflection showed the regular pipeline
accesses zero AMR buffers. Hierarchy-free batches also skip the coarse-cell
material calculations. The final measurements use the specialized build.

| Backend | Workload | Pairs | Reference ms [range] | Integrated ms [range] | Change |
| --- | --- | ---: | ---: | ---: | ---: |
| Metal | cube-stress, 4,096 | 9 | 1.939 [1.881–2.371] | 1.946 [1.923–2.022] | +0.3% |
| Metal | cube-stress, 13,824 | 9 | 5.912 [5.101–6.920] | 5.490 [5.144–6.530] | -7.1% |
| Metal | pbf-scaling, 4,096 | 9 | 1.251 [1.195–1.304] | 0.985 [0.948–1.146] | -21.3% |
| Metal | pbf-scaling, 13,824 | 9 | 7.871 [7.731–7.914] | 7.928 [7.872–7.981] | +0.7% |
| CPU-ST | pbf-scaling, 4,096 | 5 | 16.946 [16.424–17.173] | 16.913 [16.329–16.974] | -0.2% |
| CPU-ST | pbf-scaling, 13,824 | 5 | 61.686 [60.117–62.548] | 62.854 [62.531–65.214] | +1.9% |

All six fixtures met the 10% median physics-time budget. Timings are from one
Apple M2 Pro, macOS 26.7.3, native ARM64 release builds.

Use the same release flags and raylib archive for both builds. Run from each
build's source directory so the executable loads its matching shaders.
`tools/compare_debug_scenarios.py stress` alternates build order between
repetitions, checks the backend and particle workload, and saves raw reports
alongside the timing summary. Pass `--max-regression-percent 10` to enforce the
budget for each fixture. The suite command reads the reference registry so donor
scenarios cannot replace any of the 45 original names.

The cube metric is the median physics-step time sampled at frames 15, 30, 45 and
60. The PBF fixture averages 90 frames after 30 warm-up frames. Baseline sampling
on the 12-core Apple M2 Pro showed Metal completion waits dominated the larger
cube. Sleep and activation bookkeeping dominated the larger PBF fixture.
The PBF workloads on Metal exercise particle handling and rendering. CPU runs
exercise the fluid solver.

The CPU-ST dynamic container still misses its original quality targets of 52
escaped particles and 1.25 m/s mean final speed. The reference recorded 101
escapes and 1.788 m/s. The integration recorded 54 and 1.481 m/s, with zero
floor penetrations on both builds. The report exposes these targets separately
from the CPU-ST regression limits.
