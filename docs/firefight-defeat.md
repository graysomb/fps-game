# Firefight defeat

A true squad defeat plays a ten-second shared third-person scene before the existing defeat statistics and retry/menu choices. Players can move their mice with their configured movement keys or left stick during the opening. Movement is camera-relative and bounded to keep everyone on screen; walking slows during the squash and stops at 3.2 seconds. All mice flatten together at their final positions. The console then starts parallel zero-fill commands and black zero glyphs replace their ground images. The glyphs fade completely before `NO BACKUP FOUND` appears.

The commands are display strings. They never reach a shell, filesystem, or game simulation.

| Seconds | Presentation |
| --- | --- |
| 0–0.6 | Open console over squad |
| 0.6–2 | Type flatten command |
| 2–3.2 | Squash and project complete rat models onto the floor |
| 3.2–4.8 | Type parallel zero-fill commands |
| 4.8–8.6 | Replace rat pixels with black zeros |
| 8.6–9.6 | Fade zeros away |
| 9.6–10 | Empty ground and no-backup message |

`firefight_defeat.inc` owns the local presentation state, frozen result rows, four cached transparent rat images, erasure shader, and quiet synthesized typing tick. The character renderer's optional `flatten` pose value is zero during gameplay. The stage does not add, remove, or simulate world voxels. Arms, feet, tails, ears, and scouters use the existing character renderer.

The existing authoritative `DEFEAT` match state triggers the scene independently on each peer. Cosmetic movement is relayed by the host with ownership, session, generation, sequence, and bounds checks. LAN protocol 40 requires matching builds; the movement never changes gameplay positions or physics. Checkpoint retries, practice, Enemy Lab, and individual downs bypass it. Input cannot skip the scene. Results support keyboard and controller. Only the host can restart an online match; clients can wait or return to the menu. Restart, generation changes, disconnect, completion, and shutdown release scene resources. Shader/texture failure falls back to the results screen.

## Reproduce

From the repository root on Windows, with the existing MSYS2 compiler and raylib builds:

```powershell
./tools/test_firefight_defeat.ps1 -Backend 43 -Run -Capture
./tools/test_firefight_defeat.ps1 -Backend 33 -Run
python tools/firefight_defeat_media.py
```

The runner accepts `-Compiler` and `-RaylibRoot` overrides. Captures land in `artifacts/firefight-defeat/`: `defeat.gif`, `sequence.png`, six milestone PNGs, and `small.png` at 640×360. All captures call the production scene renderer, with deterministic times and colors.

`tests/firefight_defeat_test.c` covers one through four mice, high/low frame-rate timing, frozen world and statistics, input blocking, resource cleanup, client retry authority, disconnect/restart handoff, and checkpoint/lab/practice exclusions. `tests/firefight_defeat_lan.c` exercises actual localhost host/client defeat and restart replication; compile it with `-Test firefight_defeat_lan` and run separate `host` and `client` processes.

Shader assets are copied by the existing shader-directory packaging paths. Firefight victory credits and versus celebration are unchanged.

## Validation on Windows

- Movement checks cover configured keyboard/controller input, disabled combat, camera-relative movement bounds, frozen gameplay positions, and stopping when fully flat. The controls regression suite also passes.
- OpenGL 3.3 and 4.3 regression runs passed, including missing-shader fallback and offline keyboard/controller retry and menu selection.
- The 4.3 capture run compared the final ground pixels against the same stage with zero participants. They matched exactly below the console, with no residual body, scouter, shadow, or glyph pixels.
- Actual localhost host/client processes both observed each other's movement, played the scene, reached results, and resumed the next authoritative match generation. The host waits long enough for the client's local presentation before restarting in this test.
- Existing Firefight victory and versus victory regressions passed independently.
- Windows CPU and GPU builds and their physics smoke tests passed. Other operating systems were not tested.

The shader intentionally missing during the fallback test produces a raylib warning. The existing mesh initialization also emits three VAO reload warnings; both runs still pass.
