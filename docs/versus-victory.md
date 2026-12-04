# Versus champagne celebration

The winner automatically sprays champagne for ten real-time seconds. The winner's configured mouse, keyboard look, or controller look steers the bottle. All seats and LAN peers see one third-person camera. Bots sweep the bottle automatically. Scores are frozen, gameplay actions are blocked, and replay/menu controls appear after the spray ends.

`versus_victory.inc` owns the scene, temporary world, result snapshot, timer, input, and fluid lifetime. Both graphics builds use the existing CPU PBF density solver for this bounded presentation world. The normal match physics backend remains selected. At most 120 eight-particle fluid cells exist, and cells expire after 2.7 simulation seconds. Static podium and loser body proxies collide with the liquid. White droplet rendering is scoped to this scene and does not recolor normal water.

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

Capture output is `artifacts/versus-victory/celebration.gif` and 200 production-rendered PNGs. The scripted bottle sweeps left/right during the capture. The harness checks every winner in two-, three-, and four-player matches, ownership and session rejection, restart packet order, frozen scores/Matter, PBF density, finite positions, floor and loser contact, bounded counts, timer completion, and cleanup. Firefight rejects scene entry.

For actual ENet loopback integration, compile using `./tools/test_versus_victory.ps1 -Test versus_victory_lan`. Run `.build/stair_versus_victory_lan.exe host` and then `.build/stair_versus_victory_lan.exe client` in separate processes. It verifies the remote winner's aim, host-authoritative ten-second result transition, and restart world transfer. It uses port 27942.

## Decisions and validation

The first surface-rendering prototype hid the mice inside large reconstructed fluid hulls. The final presentation renders small white droplets at the PBF positions and shrinks settled foam. This retains actual fluid density interactions while keeping the characters visible.

The GPU gameplay solver did not pass the fluid floor-contact check. The scene therefore runs the existing CPU PBF substeps directly on both builds, leaving the gameplay backend untouched. The CPU and GPU-selected harnesses both verified hundreds of thousands of nonzero density samples, contacts with the floor and all three losing mice, no nonfinite transforms, and no fluid after cleanup. This is not a claim of GPU-computed fluid.

Final local validation passed on CPU and GPU-selected runs. Both peaked at 872 particles and recorded 449,144 positive-density samples during the ten-second run. All three losing mice and the floor received liquid. The actual ENet loopback host and client both accepted the remote winner aim, entered results at 10.000 seconds, and received the restarted world.
