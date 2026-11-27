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

## Match tests

The macOS match tests build against both engines. They add tagged cover to the
map, wake it through the gameplay tether activation path, then check ownership,
terminal counts, the eight-voxel regular group, and an actual Metal step.

- Foundry Firefight starts Wave 12 with a 291-cell golem and two solid blocks of
  4,096 and 512 voxels. The stationary player is protected while enemy AI,
  projectiles, physics and rendering run. Scripted damage finishes the roster.
  The test checks kill credit, victory, checkpoint retry and a fresh boss.
- Couch Versus drives the Crosscut split-screen loop through two kills, a natural
  respawn and an Enter rematch. It checks the rendered views and fires through
  the opening, into the perforated wall and into the separate 512-voxel block.
  The latter shot checks the identity of the hit block and the target's Matter.
- LAN Versus drives two processes over ENet loopback. The remote player fires
  through the aperture, destroys map cover and wins. Both peers observe the
  score and the restored map on rematch.

To reproduce on a Metal-capable Mac, set `RAYLIB_SRC` to the raylib build's
`src` directory containing `libraylib.a`. Run from the integration checkout.

```sh
validation=$(mktemp -d)
reference="$validation/reference"
mkdir "$reference"
git archive 52efe80 | tar -x -C "$reference"
tests/build_match_amr_macos.sh "$reference" "$validation/baseline"
tests/build_match_amr_macos.sh "$PWD" "$validation/candidate"
python3 tools/compare_match_frames.py \
    --baseline-root "$reference" --baseline-bin "$validation/baseline" \
    --candidate-root "$PWD" --candidate-bin "$validation/candidate" \
    --output "$validation/timings"
```

The comparison runs five pairs per match, alternates which build goes first,
and launches each executable from its engine directory. It saves per-frame
logs and reports the median of the five run medians and the median of the five
run p95s. A match executable exits 3 when gameplay completes but the fixture
fails its AMR check. The comparison retains those samples and exits nonzero
when either the AMR requirement or the 10% frame-time budget fails.

### Measured on the 12-core M2 Pro

The reference was `52efe80` and the candidate engine was `45ee802`. Times are
milliseconds per frame. The offline windows cover 180 frames at 960×540 for
Firefight and 144 frames at 1280×720 for split-screen, through GPU completion.

| Match | Median reference → AMR | p95 reference → AMR | Median change | p95 change |
| --- | ---: | ---: | ---: | ---: |
| Firefight, Wave 12 | 25.01 → 29.82 | 34.31 → 50.94 | +19.2% | +48.5% |
| Versus, split-screen | 12.85 → 12.90 | 24.99 → 24.59 | +0.4% | −1.6% |
| Versus, LAN host | 11.55 → 14.19 | 13.80 → 16.63 | +22.9% | +20.5% |
| Versus, LAN client | 3.13 → 3.00 | 4.80 → 4.73 | −4.2% | −1.5% |

Firefight missed the budget in four of five paired comparisons of run medians. Reference
medians ranged from 21.92 to 26.18 ms and AMR medians from 28.04 to 32.75 ms.
AMR p95s varied from 38.85 to 89.63 ms. A separate two-second profile sampled
the main thread waiting for the Metal physics command buffer in 233 of 428
samples on AMR, versus 113 of 420 on the reference. This identifies the wait
to investigate. Individual kernel costs were not measured.

The solid Firefight blocks became separate AMR bodies with one terminal each.
In Crosscut the 512-voxel block became an AMR body and stopped a shot. The
16×16×16 wall with a 4×4 tunnel woke all 3,840 occupied voxels in one activation
but kept all 3,840 on the regular solver. A separate reproduction found 30
conflicting particle references at shared rest-grid corners before the first
physics step. The hierarchy builder rejects these conflicts. The aperture
and ordinary hit, respawn, scoring and rematch checks passed on both engines.

For LAN, both peers ran on the same Mac at 480×270. Each peer timed 120
rendered frames after the first respawn, with the awakened structures present
and the second shot held until both observation windows completed. Frame
pacing and the test's cross-process comparisons ran outside the timer.
The client checked the identity and center of a secondary-block voxel against
the host at the same snapshot tick, then checked its removal at rematch. The
host showed the winner screen on both builds. The clients received the 2–0
score and rematch but stayed in the playing state until reset.

## Local match follow-up

Crosscut's 16³ cover now enters AMR with all 3,840 occupied voxels and a 4×4
passage through all 16 layers. Activation welds equivalent corners across
reciprocally glued faces and preserves anchors already shared with older
geometry. The test checks every slot, fires through the opening, and verifies
that the wall and a second, independent 8³ block stop shots. An eight-voxel
group stays on the regular solver. When a corner changes ownership on impact,
the engine retires the affected tree before using its old constraints. Geometry
that can no longer form a valid hierarchy runs at fine resolution on Metal.

The collision passes use conservative bounds from the occupied terminal
spheres and a row bitmap of static surface cells. The fine collision tests
still resolve individual contacts. Direct Metal sweeps reported zero contacts
through the opening and 7,424 through the beam. Accelerated and exhaustive
static queries produced identical corner corrections at a negative-coordinate
word boundary, across a periodic seam, and after collider removal.

A separate capacity probe ran 32 independent 8³ groups and eight regular
voxels together for four physics steps on both CPU-ST and Metal. All 32
structures fell and retained one active terminal each. Metal completed four
synchronizations with 283 solver particles. The registry has 1,024 slots and
the stock world holds 131,072 voxels including terrain. This probe measures
simultaneous operation. The full matches below exercise two AMR bodies.

Five alternating pairs on the same M2 Pro compared the local matches with
untouched `sp-working2` at `52efe80`. Values are the median of the five run
medians or run p95s. Each window includes gameplay, rendering, and GPU
completion.

| Match | Median reference → AMR | Median change | p95 reference → AMR | p95 change |
| --- | --- | ---: | --- | ---: |
| Foundry Firefight, Wave 12 | 24.94 → 23.58 ms | −5.5% | 34.22 → 35.71 ms | +4.4% |
| Crosscut, local split-screen | 13.37 → 13.16 ms | −1.5% | 25.53 → 22.28 ms | −12.7% |

Every measured frame executed on Metal. Firefight verified golem attacks,
kill credit, wave victory, and checkpoint restart. Versus verified both views,
damage, respawn, final score, and rematch. Firefight still varies by run. Its
slowest candidate pair recorded a 46.50 ms p95 against 37.27 ms on the
reference. The five-pair aggregate met the 10% budget in both modes.

All 45 original named scenarios passed on Metal. Seven additional AMR
scenarios passed, including the 480-step crossed-tunnel, L-shaped drop,
and rip tests. CPU-MT also passed the 480-step rip test. Its crossed-tunnel
run completed 480 steps but missed the 0.5 m drop threshold at step 60.
The previous integration commit also missed that threshold on CPU-MT.

Median Metal physics times in the regular stress tests changed by −2.8%
for the 24³ cube, −16.9% for PBF side 8, and +1.1% for PBF side 12 over
five pairs each. The 16³ cube showed +27.9% over the first five pairs and
−4.2% over ten further pairs. Pooling all fifteen gave 2.112 ms on the
reference and 2.067 ms on the integration (−2.1%).
