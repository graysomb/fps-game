# Versus champagne celebration

The winner automatically sprays champagne for ten real-time seconds. The winner's configured mouse, keyboard look, or controller look steers the bottle. All seats and LAN peers see one third-person camera. Bots sweep the bottle automatically. Scores are frozen, gameplay actions are blocked, and replay/menu controls appear after the spray ends.

`versus_victory.inc` owns the scene, temporary world, result snapshot, timer, input, and fluid lifetime. Both graphics builds use the existing CPU PBF density solver for this bounded presentation world. The normal match physics backend remains selected. At most 120 eight-particle fluid cells exist, and cells expire after 2.7 simulation seconds. Particle radius, spacing, and smoothing support are one third of normal water; mass is one twenty-seventh. These parameters are scoped to emission and solver calls, then restored. Static podium and loser body proxies collide with the liquid. Celebration particles use their actual radius for ground contact. Normal world fluid parameters and material remain unchanged.

The host replicates phase, clock, winner, frozen results, and bottle aim; liquid simulates locally. Only the peer owning the winner can change aim. Restart accepts either START or WORLD_BEGIN first, enters loading, and rejects retired celebration packets. Protocol version 39 requires matching builds.

## Reproduction

From the repository root in PowerShell, with the build dependencies on PATH:

```powershell
./tools/test_versus_victory.ps1 -Test versus_victory_test
./.build/stair_versus_victory_test.exe --physics=cpu-st
./.build/stair_versus_victory_test.exe --physics=gpu
$env:VSWIN_CAPTURE='1'
./.build/stair_versus_victory_test.exe --physics=cpu-st
Remove-Item Env:VSWIN_CAPTURE
python tools/versus_victory_media.py
```

Capture output is `artifacts/versus-victory/celebration-surface.gif` and 200 production-rendered PNGs. The scripted bottle sweeps left/right during the capture. The harness checks every winner in two-, three-, and four-player matches, ownership and session rejection, restart packet order, frozen scores/Matter, PBF density, finite positions, floor and loser contact, bounded counts, timer completion, and cleanup. Firefight rejects scene entry.

For actual ENet loopback integration, compile using `./tools/test_versus_victory.ps1 -Test versus_victory_lan`. Run `.build/stair_versus_victory_lan.exe host` and then `.build/stair_versus_victory_lan.exe client` in separate processes. It verifies the remote winner's aim, host-authoritative ten-second result transition, and restart world transfer. It uses port 27942.

## Decisions and validation

The initial coarse occupancy hull hid the mice. The current renderer uses screen-space PBF surface reconstruction: floating-point front depth, additive thickness, two bilateral depth-smoothing passes, and reconstructed surface normals. Actual particle density and velocity blend sparse/fast white foam into denser/slower translucent pale-yellow liquid. Spray droplets remain visible while nearby droplets form connected surfaces. Both front depth and thickness discard fragments hidden behind the stage or mice; the final composite also checks scene depth. Render targets resize with the window and are released on scene reset.

The GPU gameplay solver did not pass the fluid floor-contact check. The scene therefore runs the existing CPU PBF substeps directly on both builds, leaving the gameplay backend untouched. The CPU and GPU-selected harnesses both verified hundreds of thousands of nonzero density samples, contacts with the floor and the targeted losing mouse, no nonfinite transforms, and no fluid after cleanup. This is not a claim of GPU-computed fluid.

The original ENet loopback host/client validation accepted remote winner aim, entered results at 10.000 seconds, and received the restarted world. This surface update does not change networking.

The focused surface regression is reproducible with:

```powershell
./tools/test_versus_victory.ps1 -Test versus_fluid_test -Backend 43 -Run
./tools/test_versus_victory.ps1 -Test versus_fluid_test -Backend 33 -Run
```

It verifies the actual scaled kernel/mass/radius/spacing, restores normal water, checks both density and speed material cases, reads floating-point front/thickness buffers with visible and fully occluded liquid, preserves an enclosing render target, and checks resize/shutdown cleanup. Visible fluid produced 124 front-depth and 124 thickness pixels in the GL43 fixture; the occluding slab reduced both to zero.
The emitter retains 40 cells per second with a 120-cell cap. A higher-rate prototype made the CPU PBF work unnecessarily expensive; the final rate keeps connected dense liquid and visible spray without increasing the original particle budget. The standard water shader is restored unchanged.

Final 40-cell/second validation peaked at 872 simulation particles. The fixed-aim run reached the center opponent, preserved both material states, and kept all particles above their actual radius floor boundary. One isolated GPU-selected run took 7.65 seconds for 600 CPU-PBF simulation ticks without rendering or image capture (a simulation-harness timing, not a game FPS measurement).
