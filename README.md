


This is a vibe coded physics engine I made. Its kinda like Minecraft but fully simulated. I wanted it to be an FPS game but i'm not sure if thats going to work out. Writing the physics was fun though! its currently a jacobi style PBD simulation with [voxel gram-schmidt shape corrections](https://dl.acm.org/doi/10.1145/3677388.3696322) and glue. The voxels have a life cycle where they are greedily meshed (just like minecraft) until physically active, after which they enter the PBD loop.

Currently the game motives interaction with the physics by requiring environment based kills or melee

runs in linux and windows so far

# Warning SLOP


# Raylib Split-Screen FPS with Voxel PBD Physics

## Couch sessions and Firefight

### Hologram decoys and persistent upgrades

Deploy a walking copy with **LB**, **V** (keyboard P1), or **/** (keyboard P2).
It copies your rat colors and weapon, walks in your aim direction, follows terrain,
and stops at walls. Enemies perceive and attack it normally. It has **50 damage
capacity**, lasts eight seconds, and has a 15-second cooldown with no Matter cost.
It cannot attack, harvest, block projectiles, or grant kill rewards. Revive now uses
**hold X / Square**; keyboard revive remains X/comma. Enemy Lab next-case is D-pad Right.

After each Firefight wave, each player chooses a personal upgrade. Every rank adds
5 Matter per harvest, 10 Matter capacity and current Matter, or 5% movement speed.
Each upgrade caps at eight ranks and persists through retries. A new run resets ranks.

A drawn sword adds 25% movement speed. The shotgun fires eight 12.5-damage pellets.
A fully charged railgun pierces cover and defeats every vulnerable non-boss on its
line. Aim down sights to see hostiles through walls. Grapple a hostile to reel it in,
or grapple a Goliath or boss to pull yourself toward it.

Attached Goliath armor blocks regular bullets. Use melee, explosives, tethering, or
thrown debris to remove it. The Foundry HUD identifies its two-support requirement,
blocked core hits, and the exposed-core phase.

Crosscut's twelve route slabs and central slab are registered drop traps with orange
release cells. Their footprints and routes remain in place; overhead clearance and
support spacing allow the payloads to fall. The damage sweep includes the physics
particle radius, so physical contact cannot stop a lethal drop just outside its damage bounds.
`tests/playtest_fixes_test.c` releases all 19 arena traps over enemies, checks a miss
outside the impact zone, restores them, and repeats the physical kills on CPU/GPU.

### Combat clarity and grenades

The main menu scans a slowly rotating rat and enemy roster. Left/right browses the
entries; each explains its ability and counter. Scans advance automatically every ten
seconds without spawning gameplay actors.

Throw a grenade with **C** (keyboard P1), **period** (keyboard P2), or **D-pad Up**.
Carry two, start with one, and receive at least one at Firefight intermissions.
Reviving does not grant ammunition. Grenades detonate half a second after their first bounce, but never before
1.5 seconds after release. Later bounces do not reset the countdown; grenades still
in flight wait for their first impact. Orange supply stations add one grenade and refill after 30 seconds. Grenades
work in offline combat and LAN PvP; creative, paused, and downed players cannot throw.

With the adhesive upgrade, D-pad Down / Tab / semicolon cycles between Regular,
Sticky, Gravity and Igloo grenades (skipping unavailable types). Regular and Sticky
share the same grenade ammo; Regular deals up to 75 damage and Sticky up to 100.
The grenade HUD highlights the selected mode.

**Explosions hurt everyone**, including the thrower, teammates, and other enemies.
Sticky grenades deal up to 100 damage, regular grenades 75, and Sapper charges 60,
all falling linearly to zero at four units. They share cover checks before terrain
destruction, a two-unit demolition radius, and a four-unit debris impulse.
Blast-driven debris retains friendly fire for ten seconds or until it sleeps.
Enemies abandon work and retreat from nearby live bombs; the Walking Foundry holds its
position. Sapper charges retain their four-second fuse and remain shootable to disarm.

Melee removes one of a Shieldbearer's four vertical shield sections per swing. The
shield has translucent blue panels and opaque outlines. Lobbers compute a damped arc
from the held structure's center, lock their target during wind-up, and reposition if
cover blocks the arc. Swept collision checks ignore the projectile's own glued group.
Standard 60 Hz physics damping is preserved.

Deaths produce a brief flash and collapsing angular fragments, distance-based sound,
and kill confirmation. Enemy activity uses a 32-voice spatial sound pool; split-screen
plays each cue once for the nearest living local listener. Swarmers have a bright top
marking. When one to three enemies remain without reinforcements, radar hints start
after eight seconds and refresh last known positions every four seconds.
Debug particle spheres stay off unless explicitly enabled.

Foundry supplies occupy health stations at (0, +/-10), Matter at (+/-12, 0), charged
shots at (-14, +/-20), gold tethers at (14, +/-20), and grenades at (0, +/-28).
Crosscut retains four outer Matter stations and central gold tether, with four grenade
stations based on (18, 6) and four charged-shot stations based on (9, 6), rotated by
quarter turns. Supported clear positions are chosen within two units; supplies drop
when support is destroyed. Custom layouts and weapon loadouts remain unchanged.

In Enemy Lab, **F8 / D-pad Down** cycles grenade range, bomb avoidance, death feedback,
close shield melee, and elevated Lobber fixtures. F4 resets the selected fixture.
`tools/validate_firefight.ps1` (and `-Gpu`) checks real structure flights, damage,
supplies, inventory, events, and two-process LAN late join with dropped snapshots and
duplicate inputs, alongside the existing Firefight regressions.
LAN peers require protocol 37; use the same build on every machine.

### Specialist enemies and Enemy Lab

Specialists use destructible equipment and telegraphed abilities rather than the
normal enemy's automatic fire. Goliaths harvest material to restore armor;
Shieldbearers turn their shields toward threats; Sappers plant disarmable
four-second demolition charges that launch surrounding debris; Lobbers seek and throw
real 8–24-voxel groups using gold tethers; Builders construct
harvestable barricades and ramps; Anchors brace nearby allies against knockback.
Break two of the Walking Foundry's four orange support assemblies to open its core
permanently. Its HUD health bar can be depleted with bullets, melee, or thrown debris;
it continues attacking with group throws, a telegraphed stomp, and bounded reinforcements.
Constructors search and approach clear building sites. Scrapper encounters now use Goliaths;
the legacy `scrapper` debug name aliases `goliath`.
Lobbers never generate replacement ammunition: control the arena's scrap supplies.

Open **Enemy Lab** from the couch menu or advanced setup (`L`). It has isolated
fixtures and a mixed encounter, a fixed seed, and invulnerability enabled by
default. `F3` / D-pad Right selects the next case; `F4` / top face resets it; `F5` / left
face pauses; `F6` / RB advances one simulation step; `F7` / Back toggles
invulnerability; Escape leaves. The overlay shows the ability state, target,
timers, equipment count, and intended counterplay. Normal movement, shooting,
melee, and tether controls remain available.

The first local keyboard seat also uses mouse aim: left-click fires, hold
right-click to tether, and middle-click melees. Existing keyboard actions and
look keys remain available. Mouse aim is direct (0.15 degrees per mouse unit at
1x sensitivity), uses the seat's Look sensitivity and Invert Y settings, and has
no acceleration or aim assist. Other seats keep their controls. Menus, pause,
console and focus loss release the cursor; leaving capture cancels a mouse-seat
tether without throwing debris. Creative supports mouse aiming while keeping
its existing editing keys. LAN mouse aim uses authoritative absolute angles.

Aim at a hostile within eight units and hold the tether control to grapple.
Ordinary enemies and versus opponents are reeled toward the shooter. Goliaths,
the Foundry boss and the golem anchor the line and pull the shooter toward them.
Release the control to detach. Cover, excessive separation, or a downed target
breaks the line. Actor grapples are free. Gold charges extend voxel grab range.

Enemy AI in Firefight, Versus and Enemy Lab remembers specific attackers for four
seconds, investigates their last observed position, and reacts to damage, shield
hits, nearby bullets and gunfire (24 units in sight, 8 through cover). Targets are
held for 1.5 seconds before a visible opponent at least 30% closer can replace them;
damage can override that commitment once per second. Cover prevents firing and
live position tracking. Specialist wind-ups keep their committed action.

Ordinary enemy guns fire at most three rounds per second. Easy/Medium/Hard use
0.6/0.4/0.3-second reactions, 2/3/3-round bursts, and 1.2/1.0/0.8-second recovery.
Aim settles over a second; movement, taking a hit and target reversals reduce
accuracy. Human weapon cadence and specialist ability cooldowns are unchanged.
F8 / D-pad Down also cycles seven AI fixtures after the original eight: rear fire,
near misses, shield alerts, alternating attackers, occlusion, stationary targets
and reversing strafes. The overlay shows threat source, visibility, memory, aim
cone, burst count and firing timers. `tests/ai_combat_test.c` exercises cadence at
30/60/120 Hz, stalls, threat selection, occlusion, memory and specialist commitment;
it runs through `tools/validate_firefight.ps1` on both physics backends.

Launch directly with `--enemy-lab=sapper`, `--enemy-lab=mixed`, or
`--enemy-lab=all` (cycles isolated cases every 30 simulation seconds). Valid
enemy names are `goliath`, `shieldbearer`, `sapper`, `lobber`, `builder`,
`anchor`, and `foundry`. The offline Firefight console also accepts `spawn NAME`
and uses reserved enemy slots rather than replacing human seats.

`--enemy-smoke=all` runs deterministic behavior checks and a mixed physics/render
stress scenario, returns nonzero on failure, writes enemy previews under
`artifacts/`, and reports four-view timing. A single name selects its behavior
checks before the mixed scenario. Run from the repository root so shaders are
available; select `--physics=cpu-mt` or `--physics=gpu` explicitly. The normal
`tools/validate_firefight.ps1` build workflow runs these checks too, plus autonomous
Constructor/Lobber scenarios inside the full arena, controller hot-plug tests,
power-up replenishment, boss lifecycle, and demolition impulse checks.

Specialists and the lab are offline-only. Ordinary enemies retain player-count
scaling; specialist introductions stay at one, with one specialist active in
waves 5–10 and at most two in wave 11. Endless repeats the twelve-wave cycle.

Firefight ramps from swarmers to normals to Goliaths. Solo opening wave totals are
3 swarmers; 6 swarmers; 6 swarmers plus 1 normal; then 6 swarmers plus 2 normals and
1 Goliath. Wave 5 repeats a Goliath patrol. Waves 6–10 introduce Shieldbearer, Sapper,
Lobber, Builder, then Anchor alongside six swarmers and a normal. Wave 11 mixes
those five specialists with nine swarmers, two normals, and two Goliaths. Wave 12 pits
the team against the Walking Foundry and at most six swarmer reinforcements.
The first three waves
cap simultaneous solo enemies at 2, 3, and 4 respectively, and the opening two
waves space reinforcements four seconds apart. Totals scale with player count.

Local Versus defaults to **Crosscut**, a symmetric quarry for 2–4 players.
Crosscut occupies a 64×64-unit arena; Foundry Holdout occupies 80×80 units, with
reinforced factory bays, roofed side routes, and staggered full-height cover. Other worlds retain their
original bounds. LAN peers must use the same build (protocol 8 includes human collision bounds).
Use left/right in the lobby to cycle arenas; Tab or the top face button toggles
the custom map slot selected in advanced setup. Crosscut is also world 9 there.
Four raised terraces surround short bridges on orange breakable supports.
The ground circuit remains available after the crossings collapse. Contest the
central gold tether or collect Matter at four equally spaced outer supplies.
Screened perimeter respawns favor cover and distance from living opponents.
Rematch restores the selected arena and its destructible geometry.

The offline menu offers Firefight, Local Versus, Learn Combat, controller settings,
and the existing advanced world/LAN tools. Local menus automatically select a connected
controller (D-pad/left stick, bottom face to confirm, right face to go back), or use
keyboard arrows/Enter/Escape when none is connected. Menu hot-plugging does not change
existing gameplay seats; entering a new lobby assigns its initiating device to player one.
Additional controllers join the lobby with Start. `K` adds a second keyboard seat;
keyboard seats ready with Enter and Right Shift. Up to four humans can play
alongside twelve active firefight enemies. Controller disconnects pause offline
play; reconnect or press Start on an unused controller to explicitly reassign it.

Foundry Holdout contrasts solid central platforms, stairs and entrance pylons with
one-voxel factory walls/roofs, narrow piers and hollow flank machinery. Practice
retains its original geometry; Crosscut is unchanged. Six orange-marked traps cover
the lower routes: two falling choke-point slabs, two suspended bay plates, and two
cargo stacks that tip toward the arena. Shoot or melee the orange release blocks (any orange section of a support post
works with the default gun, Glob, or Glock), blast the assembly, or tether its payload to release it. Floor outlines mark the
fall/tipping zone; each moving payload contains at most 160 voxels (hard cap 256).

A connected trap piece of at least eight voxels must actually hit an actor while
moving at least 2.5 units/second to crush them. Invulnerability and cooperative
downing still apply. A Walking Foundry keeps its core protection and takes 100 core
damage per activation when exposed. Environmental credit goes to the activator;
small fragments retain ordinary debris behavior. Traps rearm after normal chunk
regeneration restores every payload/trigger cell and the previous debris is gone.

`tests/foundry_traps_test.c` exercises solid volume, fragile counts, all six releases,
CPU/GPU falling motion, regeneration/rearming, swept hits, misses, invulnerability,
co-op downing, boss protection and kill credit. It also writes three arena captures
to `artifacts/foundry-traps-*.png`. It is included in `tools/validate_firefight.ps1`.

Firefight defaults to twelve authored waves on **Foundry Holdout**, with a victory
screen and rematch. Left/right in the lobby selects Endless Survival; in Endless,
Tab or the top face button switches between Foundry and the current advanced map.
The arena has a raised holdout, two stair approaches, a lower circulation route,
and two heavy slabs on orange breakable supports. Match destruction persists
between waves; rematching rebuilds the arena. Weapons and upgrades come from
defeated enemy carriers, not timed map spawners.
Eight real scrap bundles restock between waves only where their supply sites are clear.
Ordinary walls/roofs are thicker and supports are redundant; marked demolition points
remain vulnerable without changing global material strength.

In cooperative Firefight, downed players remain revivable while a teammate is alive.
Hold X / Square on the controller (keyboard P1 `X`, P2 comma) within two units and clear
sight for three seconds. Reviving is free, including at zero Matter, and restores
35 Matter plus two seconds of invulnerability. Animated bands and a progress ring
show the revive; taking damage, moving away, or releasing interrupts it. A team
wipe spends shared respawn reserves; with none remaining, the match ends unless
checkpoints are enabled. Solo
players use reserves directly. Wave clears restore the team.

Early waves introduce Goliaths (2), Sappers (3), Shieldbearers and Builders (4),
Lobbers (5), and Anchors (6). Riflemen appear in waves 2, 4, 5, and 7–10, with at
most one per wave through wave 10. They are Easy before wave 5, Normal from wave
5, and Hard from wave 10 onward. Specialist wave totals scale with team size:
a single specialist becomes 1/2/2/3 for 1/2/3/4 players. Concurrent specialist
limits stay unchanged, so extras enter as reinforcements; Foundry bosses remain
one per boss wave. Dead Sappers leave a live four-second bomb; planted
bombs remain active. Lobbers acquire targets across the map and tear connected
8–64 voxel pieces from destructible structures before throwing them along a clear
ballistic arc. Screen-edge damage cues indicate incoming direction. Large rat and
grenade HUD icons show availability, cooldown, and grenade count. LAN peers must
use matching protocol 25 builds for progression, death feedback, and bomb snapshots.
Deaths and downs show the fatal hit's cause and attacker in the player's viewport.
The Firefight defeat screen shows team-wipe status, final wave/score, player stats,
and last-hit causes, with Retry and Lobby choices.

Firefight equipment progression is run-local:

| First wave | Carrier equipment | Tier |
|---|---|---|
| 1 | Default guns only | D |
| 2 | Glob Gun, reinforced building | E |
| 3 | Glock, regular grenade supply | C |
| 4 | Adhesive grenade upgrade | C |
| 5 | Shotgun, igloo grenade supply | B |
| 6 | Cutter, DMR | B |
| 7 | Voxel launcher, sword | A |
| 8 | Black hole grenade supply | A |
| 9 | Gold tether upgrade | S |
| 10 | Railgun | S |
| 11 | Rocket launcher | S |
| 12+ | Previously introduced equipment mixes | All |

Each introduction guarantees a carrier. Starting at wave 3, one repeat carrier
for one/two humans or two for three/four humans rotates through earlier equipment.
These replace ordinary enemies, preserving the wave total and specialist/boss counts.
Carriers use the same weapon costs, damage and terrain effects as players, with
existing enemy reaction and aim error. Grenadiers have two throws and a supply drop;
builders use reinforced cover, and gold-tether carriers grab and throw scrap.

A carrier's death releases one copy immediately. Dropped guns, upgrades and grenade
supplies despawn after 60 seconds on the ground. Multiple death drops spread into a
small ring so upgrades stay visible beside guns. Replacing a gun drops the old copy
with a fresh timer. Walking over a gun already in either slot consumes it and grants
25 Matter, capped at the player's maximum. Downing, revival and intermissions
preserve owned equipment. Ground items have gold radar markers and safe placement.

The first team pickup of each type unlocks it for the current run and shows a queued
**WEAPON UNLOCKED!** banner. A blue equipment cache near the initial player spawn
provides all collected weapons, upgrades and grenade supplies. Approach a blue stand
and press the equipment interaction key (B/Y, or hold X on controller) to claim a
copy or replace the selected gun. Cache stands persist and require interaction;
they never automatically collect or convert duplicate guns to Matter. Unlocks are
shared by the team, survive Continue/checkpoint restoration, and reset on New Game.
Wave-start disk saves give restored ground drops a fresh 60-second timer.
Console `wave n` and `nextwave` also unlock equipment introduced in earlier waves
for the shared cache; equipment introduced in the selected wave still needs collecting.

**Checkpoints** default OFF. Toggle with `C` or controller `X` in the Firefight lobby
before starting. When ON, exhausting the team's respawn reserves restarts the current
wave after a three-second message. The checkpoint restores wave-start equipment,
grenades, upgrades, team lives, scores and unlocks, rebuilds a fresh arena, and
places living players safely with full Matter. Failed-attempt loot is rolled back;
revives and individual reserve respawns do not trigger a checkpoint. The LAN host
owns the checkpoint and changes the session generation to reject old input/snapshots.

**Continue / New Game:** selecting Firefight opens a menu with both options. Offline
solo and split-screen runs automatically save at the start of each wave, even when
the retry Checkpoints option is OFF. Continue restarts that wave with its saved
equipment, grenades, upgrades, lives, scores, unlocks, player count and world settings.
Terrain is rebuilt and players return to safe spawns; combat, loot and changes made
since the wave began are replayed. Reconnect the saved players' controllers before
continuing. New Game replaces the save when the new match actually starts. Victory
or a final defeat clears it. Practice, Enemy Lab, LAN and world previews do not
overwrite an offline run. The advanced Firefight setup also offers Continue (`V`).

The save is `firefight.sav` in `~/Library/Application Support/FPS Game` on macOS,
`%APPDATA%/FPS Game` on Windows, or `$XDG_DATA_HOME/fps-game` on Linux (default
`~/.local/share/fps-game`). Custom-map saves refer to the existing map slot, so keep
that map available. Saves use a versioned, checked format and replace the previous
file only after a successful write. `FPS_FIREFIGHT_SAVE` overrides the file location
for isolated testing. `tests/build_firefight_save_macos.sh` builds and runs save,
progression and integration regressions, including a separate-process Continue check.

`tests/firefight_progression_test.c` covers schedules, shared enemy combat, copy
conservation, repeated checkpoint restoration and controller/keyboard settings.
`tests/firefight_progression_lan.c` checks real host/client inventory transfer,
carrier state, charging, individual wave choices, retry synchronization and stale input rejection.

After the last enemy dies, a 30-second loot period lets players explore and pick
up dropped equipment before regrouping. A countdown shows when regrouping starts;
the upgrade menu stays closed. Press bottom face (`A`), `Space` (keyboard seat 1),
or `Right Shift` (keyboard seat 2) to toggle ready to skip looting. When everyone
is ready, regrouping starts immediately. The HUD shows the vote count, and ready
votes reset when preparation begins. This works in local and LAN sessions.
Players then gather at the camp for a separate 30-second preparation period.
Choose a personal upgrade using D-pad left/right and bottom face to ready.
Everyone can ready to skip the remaining break after five seconds. At timeout each
player receives their highlighted upgrade. Top face (keyboard `V`/`N`) toggles the
upgrade panel so combat bindings remain available for building and harvesting;
keyboard players use their look keys and jump.

Between waves, players gather facing a low-poly cooking pot on a short stand,
with leafy stew, animated fire and wispy smoke. The camp is decorative: it cannot
damage, heal, block or be tethered. Players can leave it freely. Placement checks
ground and standing clearance, searching outward if the central platform is
blocked; if no shared safe site exists, ordinary spawns are retained. The camp
disappears at the next wave. Maxed upgrades still get the break and ready-up.
The camp uses cached meshes and shaders, no physics voxels or debug particles.
`tests/camp_test.c` checks timing, placement, resources and split-screen rendering;
captures are written to `artifacts/camp-*.png` by the Firefight validation script.

Learn Combat teaches harvesting, exposure, melee finishing, and debris finishing
through completed actions. Leave through the pause menu at any time. Per-seat
sensitivity, deadzone, and invert-Y settings are saved in `couch_settings.cfg`.
Firefight supports local split-screen and LAN (up to four humans). In the Firefight
lobby, `H` hosts with the current local seats; clients join through the existing LAN
connection flow. All peers must use the same protocol 25 build. PvP and creative
remain four-player modes.

For a quick check without raylib or a display, run
`python tools/validate_headless.py` with Python 3.9+ and GCC on your PATH.
This compiles and runs the Firefight rules and network protocol tests, then
checks the shared GPU shader layouts. Use `--cc clang` to select another C
compiler, or `--sanitize` where AddressSanitizer and UndefinedBehaviorSanitizer
are available. CI runs these checks with sanitizers on Linux for pushes and
pull requests.

After building raylib with `build.ps1`, run `tools/validate_firefight.ps1` and
`tools/validate_firefight.ps1 -Gpu` to build and check CPU/OpenGL variants. These
also produce `.build/couch/fps_ray_cpu.exe` and
`.build/couch/fps_ray_gpu.exe`, alongside the matching shaders and runtime. Run
these from `.build/couch` (or run the normal game from the repository root).
Tests cover wave scaling, personal upgrades, combatant
capacity, revives/reserves, solo play, tutorial progression, rendering layouts,
and returning to PvP. `tools/validate_gpu_layout.py` checks shared shader layouts;
Metal execution and real-controller couch play still require platform/device QA.

This project is a split-screen First Person Shooter (FPS) prototype built using [Raylib](https://www.raylib.com/). It features a custom Voxel-based Position Based Dynamics (PBD) physics engine that supports destructible environments, multiscale voxels, and structural integrity.

## Physics Engine Overview

The core of the game is a custom physics engine implemented in `fps_ray.c`. It uses a **Position Based Dynamics (PBD)** approach, which modifies particle positions directly to satisfy constraints, resulting in stable and controllable simulations.

### The Simulation Loop
The physics simulation follows a standard PBD loop:
1.  **Prediction:** Particles move based on their current velocity and external forces (gravity).
2.  **Constraint Solving:** The solver iteratively corrects particle positions to satisfy physical constraints (Shape, Glue, Collision).
3.  **Integration:** Velocities are updated based on the corrected positions.

### Physics backend architecture

The solver has four platform implementations behind three runtime tiers: OpenGL
4.3 compute on Windows/Linux, Metal compute on macOS, a persistent CPU worker pool,
and single-threaded CPU. They implement the same ordered PBD stages. The CPU-owned
voxel and particle arrays remain canonical, so a failed GPU
dispatch can be validated, read back, and continued by the CPU without restarting
the frame.

The GPU path packs only particles referenced by active voxels into SSBOs. Stable
particle-pool IDs are mapped to compact indices, preserving shared corners created
by glue. Particle and fluid state stays resident across both substeps and unchanged
frames; static voxels are uploaded only when the static-grid generation changes.
The dynamic hash is sized to the active population instead of clearing the maximum
262,144 buckets. Each substep dispatches prediction, dynamic hash construction,
scene and particle collisions, Jacobi apply passes, VGS iterations, static collisions,
glue-break evaluation, GPU particle splitting, topology rebuilding, wake propagation,
and velocity finalization. PBF builds one 64-entry neighbor cache per particle and
reuses it for density, position correction, and viscosity, with a full hash scan only
for dense particles that overflow the cache. Fluid-only scenes omit the solid pair,
VGS, and glue-break passes. The compact result is committed back to the canonical CPU
arrays once per rendered-frame batch. Topology mutations such as actually breaking
glue or converting a sleeping cluster back to static remain ordered CPU commits.

The CPU PBD loop uses a lightweight, persistent thread pool to avoid per-frame
thread creation.
Key ideas:
*   **Parallel-for dispatcher:** A small worker pool runs chunked ranges over arrays (particles/voxels).
*   **Jacobi-style accumulators:** Constraints write into per-particle correction accumulators (`corr_sum`, `corr_weight`) using atomic float adds. A later “apply” pass updates positions, preserving determinism within a single iteration.
*   **Stable particle snapshots:** Each constraint iteration snapshots `active_particles` into a local array before building the spatial hash and gathering collisions, avoiding concurrent mutation while workers read.
*   **Thread-safe spatial hash:** Only buckets touched by the previous CPU step are cleared; inserts use atomic exchange for lock-free binning.
*   **Execution order:** Integrate → Hash Clear/Build → Collisions → Apply → VGS/Apply iterations → Static collisions → Glue/lifecycle commit → Velocity update.

This layout mirrors a GPU compute pipeline and keeps contention low while remaining safe on CPU.

### Key Global Definitions & Tuning
The physics behavior is controlled by several preprocessor definitions in `fps_ray.c`. Tweaking these values allows you to trade off performance for simulation quality.

*   **`PBD_SUBSTEPS` (Default: 2)**
    *   Number of physics sub-steps per frame.
    *   **Effect:** Higher values increase simulation stability and collision accuracy but cost more CPU time.
*   **`PBD_CONSTRAINT_ITERS` (Default: 6)**
    *   Number of solver iterations per sub-step.
    *   **Effect:** Higher values make materials "stiffer" (less rubbery) but increase computational cost.
*   **`VOXEL_SIZE` (Default: 0.5f)**
    *   The world-space size of a single voxel unit.
*   **`VGS_ALPHA` (0.75) & `VGS_BETA` (0.35)**
    *   Parameters for the Voxel Gram-Schmidt (VGS) shape matching.
    *   **Effect:** Control how strictly voxels maintain their cubic shape and volume.
*   **`GLUE_BREAK_STRAIN` (Default: 0.4f)**
    *   The amount of stretching allowed before a glue bond breaks.
    *   **Effect:** Lower values make structures more fragile; higher values make them tougher.
*   **`GLUE_BREAK_HINGE_ANGLE_DEG` (Default: 20.0f)**
    *   The angle of bending allowed before a glue bond snaps.
    *   **Effect:** Controls the rotational structural integrity.
*   **`COLLISION_RELAXATION` (Default: 0.99f)**
    *   Collision response factor.
    *   **Effect:** Controls how "bouncy" collisions are (1.0 is perfectly elastic).

## Constraints & Solvers

The engine implements three primary types of constraints:

### 1. Shape Matching (VGS)
*   **Function:** `solve_voxel_shape`
*   **Description:** Ensures that the 8 particles forming a voxel maintain a cubic shape.
*   **Method:** Uses **Voxel Gram-Schmidt (VGS)** orthogonalization. It computes the best-fit rotation and volume for the deformed particles and pulls them back towards a valid cube configuration.
*   **Simplifications:** Assumes uniform mass distribution for stability.

### 2. Voxel Glue
*   **Function** `glue_neighbor_faces_for_voxel`
*   **Description** forces voxels sharing a glue constraint to share corner particles

### 3. Collision Constraints
*   **Function:** `solve_particle_collisions`
*   **Description:** Handles interactions between dynamic voxels, the static environment, and players.
*   **Method:**
    *   **Particle-vs-Static:** Checks dynamic particles against the static voxel grid map.
    *   **Particle-vs-Player:** Pushes particles out of player bounding boxes (and deals damage).
    *   **Particle-vs-Particle:** Simple sphere-based collision between dynamic voxels.

## Optimizations & Assumptions

*   **Static "Sleeping" System:** Voxels that come to rest on the ground or against static walls are "frozen" and removed from the active simulation list to save performance. They wake up if their support is destroyed.
*   **Early Outs:**
    *   Shape matching skips if the voxel is not deformed.
*   **Approximations:** Collisions use predicted positions for stability, effectively "looking ahead" to prevent tunneling.

## Controls and Settings profiles

Open **Controls & Settings** from the main/pause menu, the Creative session menu,
or the console command `controls`. Use Tab / LB / RB for tabs, arrows / D-pad to
navigate, Enter / A to select, and F5 / Start to apply. Escape / B cancels the draft.
During binding capture, Escape cancels so B can itself be assigned.

Each local seat can select a named profile containing primary and secondary keyboard,
mouse and controller bindings for gameplay, Creative, and Enemy Lab. Conflicts offer
Swap, Replace or Cancel. Modifier chords are supported; wheel bindings are restricted
to discrete actions. Escape and Start recovery remain available.
During a match, the backtick key opens the debug console even when Player 1 uses a controller.

Mouse tuning includes separate horizontal/vertical and zoom sensitivity, inversion,
acceleration and smoothing. Controller tuning adds movement/look deadzones, response
curves, trigger threshold, acceleration, stopping speed, stick swapping and aim assist.
Keyboard look has separate tuning. Aim and tether support hold/toggle modes. Combined
tap-switch/hold-interact is optional; a nearby downed teammate takes revive priority.

Apply saves profiles and seat assignments to `controls.cfg` in the working directory;
startup loads it automatically. The Profiles tab supports reload, creation, duplication,
renaming, deletion and reset. Sharing a profile applies its settings to every assigned
seat. Old `couch_settings.cfg` values migrate on first use. Invalid files leave safe
defaults available; failed saves preserve the previous file. Copy `controls.cfg` to
back up or transfer profiles. These local settings files are gitignored.

The Profiles tab also sets **Vertical FOV** for each assigned profile. It defaults
to 60° and ranges from 45° to 90° in 5° steps. Weapon aim magnifies the selected view.

Menu/focus changes and respawns require held controls to be released before reuse.
Opening settings during LAN play leaves the match running and cancels local attacks.
The defaults listed below remain available through profile reset.

## Controls

### Player 1 (Keyboard)
*   **Move:** WASD
*   **Look:** F/H (yaw), T/G (pitch)
*   **Jump:** Space
*   **Shoot:** Left Ctrl (Cost: 1 Matter)
*   **Melee:** Z (Harvests 10 Matter from voxels)
*   **Build:** E (Cost: 10 Matter)
*   **Gravity Tether:** R (Hold to grab, release to throw)

### Player 2 (Keyboard)
*   **Move:** IJKL
*   **Look:** Arrow Keys
*   **Jump:** Right Shift
*   **Shoot:** Right Ctrl (Cost: 1 Matter)
*   **Melee:** M (Harvests 10 Matter from voxels)
*   **Build:** O (Cost: 10 Matter)
*   **Gravity Tether:** P (Hold to grab, release to throw)

### Gamepad
*   **Move:** Left Stick
*   **Look:** Right Stick
*   **Jump:** B / Right Face Button
*   **Shoot:** Right Trigger
*   **Melee:** A / Down Face Button
*   **Build:** RB / Right Bumper
*   **Gravity Tether:** LT / Left Trigger

### Global
*   **Reset Game:** R (Main Menu / Game Over)
*   **Settings:** +/- (Active Players), 1-4 (Input Type), [ / ] (Winning Score), D (Drone Intro)
*   **Creative Mode:** C (from Main Menu)

## Creative Mode

Creative mode lets you fly around an empty world and build voxel maps that can be saved and loaded for multiplayer.

### Creative Controls
*   **Move:** WASD
*   **Look:** F/H (yaw), T/G (pitch)
*   **Up/Down:** E / Q
*   **Faster Fly:** Left Shift
*   **Brush Size:** [ / ] (1–20)
*   **Place Voxels:** Left Ctrl (grid-aligned)
*   **Remove Voxels:** Left Alt
*   **Cycle Block Color:** V (next) / B (prev)
*   **Cycle Pickup Type:** Tab
*   **Place Pickup:** P
*   **Remove Nearest Pickup:** Backspace
*   **Activate Structure (Make Dynamic):** K
*   **Save Map Slot:** Ctrl + 1/2/3
*   **Load Map Slot:** Alt + 1/2/3
*   **Exit Creative:** M or Esc

### Creative Controls (Player 2 Keyboard)
*   **Move:** IJKL
*   **Look:** Arrow Keys
*   **Up/Down:** O / U
*   **Brush Size:** Numpad - / +
*   **Cycle Block Color:** Numpad 1/2
*   **Cycle Pickup Type:** Numpad *
*   **Place Voxels:** Right Ctrl
*   **Remove Voxels:** Right Shift
*   **Place Pickup:** Numpad 0
*   **Remove Nearest Pickup:** Numpad .
*   **Activate Structure:** Numpad Enter

### Creative Controls (Gamepad)
*   **Move:** Left Stick
*   **Look:** Right Stick
*   **Up/Down:** RB / LB
*   **Faster Fly:** RT (hold)
*   **Brush Size:** D-pad Left/Right
*   **Cycle Block Color:** D-pad Up/Down
*   **Cycle Pickup Type:** A
*   **Place Voxels:** RT (press)
*   **Remove Voxels:** LT (press)
*   **Place Pickup:** X
*   **Remove Nearest Pickup:** B
*   **Activate Structure:** Y

### Custom Map in Multiplayer
*   **Toggle Custom Map:** U (Main Menu)
*   **Cycle Slot:** L (Main Menu)

## Constructor-Brawler Gameplay Loop

This section outlines the planned "Constructor-Brawler" gameplay loop.

### Phase 1: Matter Core & Melee Harvest
*   **Player Stats:** Health and Ammo are replaced by a single **Matter** resource (0-100).
*   **Exposed State:** When Matter reaches 0, the player becomes **Exposed**.
*   **Melee:** Short-range raycast. 
    *   Hitting a voxel destroys it and grants +10 Matter.
    *   Hitting an enemy applies knockback. If the enemy is Exposed, they are killed.
*   **HUD:** Large Matter bar. Flashes transparent blue on damage to shields (Matter > 0) and transparent red when Exposed.

### Phase 2: Gun & Build Mechanics
*   **Shooting:** Consumes Matter. Prevented if Matter is 0.
    *   Bullets deal damage to enemy Matter.
    *   Bullets deal 0 damage to Exposed players (must use Melee or Physics).
*   **Building:** Consumes 10 Matter to place a static voxel. Edits regenerate through the recycle pipeline but last longer than dynamic debris.

### Phase 3: Physics Finisher (Gravity Tether)
*   **Gravity Tether:** 
    *   **Grab:** Raycast to find a dynamic voxel or pull a chunk off a static structure. Applies spring force towards the player's hand.
    *   **Throw:** Release to apply a massive impulse in the look direction.
*   **Physics Damage:** High-velocity objects hitting an Exposed player will kill them.

## Building

The release layout contains a launcher plus GPU-capable and CPU-only game binaries.
The launcher tries the platform-native GPU backend first, then multithreaded CPU,
then single-threaded CPU. Windows/Linux use OpenGL 4.3 compute. macOS uses Metal
compute alongside raylib's OpenGL 3.3 renderer.

### Windows (MSYS2/UCRT64)

Point `RAYLIB_SOURCE_DIR` at a raylib 5.5 source tree or pass `-RaylibSource`:

```powershell
$env:RAYLIB_SOURCE_DIR = "D:\raylib-master\raylib-master"
.\build.ps1 -Configuration release
```

### Linux

```bash
RAYLIB_SOURCE_DIR=/path/to/raylib ./build.sh release
```

### macOS

Install the Xcode command-line tools and point `RAYLIB_SOURCE_DIR` at raylib 5.5:

```bash
export RAYLIB_SOURCE_DIR=/path/to/raylib
sh ./build-macos.sh release native
open ".build/FPS Game.app"
```

Use `universal` instead of `native` to build arm64 and x86_64 slices together:

```bash
sh ./build-macos.sh release universal
```

The Mac GPU binary links Metal physics with the same CPU MT and CPU ST fallbacks.
The app bundle is ad-hoc signed for local play; distribution outside the local Mac
still requires a Developer ID signature and notarization.

## Bullet and tether gun

The shared bullet/tether gun is generated from beveled low-poly meshes and uses
the GLSL 330 shaders in `shaders/weapon*`. It appears in first-person views and on
standard players/bots; claw opening and cyan energy intensify while tethering.
Successful shots drive muzzle flash and recoil. Gold tether uses amber energy.
For human players, the tether upgrade persists through throws, downs and revives;
true death or a new match removes it.
While Gold Tether is charged or held, two pulsing gold ribbons orbit the gun through
its vertex/fragment shaders. They follow recoil and melee on either gun, remain
visible with bloom disabled, and disappear when the charge is spent. The charged
state also travels in the existing LAN player-state flags byte.
Dynamic Shot immediately equips a larger charcoal-and-silver launcher with a
hollow octagonal barrel, transparent chamber and three glowing yellow cubes that
drift and rotate inside it. These cubes are visual particles; the power-up still
fires the existing gold physics voxels. The launcher also supports tethering and
grip-butt melee, and returns to the standard gun when the power-up clears. Its
appearance uses the existing LAN power-up flag without a protocol change.
Projectile collision, damage, and tether forces retain
their existing behavior.

Weapon bloom is isolated per viewport and respects world occlusion. Pass
`--no-weapon-bloom` to disable its extra render passes. Melee rotates the gun around
the grip and strikes with the grip heel. Attacks, mining and misses use the
same 0.32-second swing; the heel follows the existing hit sweep during its active
window. Rigid pose transforms preserve the flat colors, edge lines and glow, and
the tether follows the animated muzzle. Hit detection, damage, mining and cooldown
are unchanged. Goliaths retain their arm attack. The gun is hidden in creative mode
and respawn. LAN peers must all use protocol
version 5, which adds successful-shot sequence/age and powered-shot visual state.

Human players now have two gun slots (default plus one empty at spawn). New gun
pickups require holding X / Square, or keyboard B (second keyboard: Y). They fill an
empty slot or replace the selected weapon when full. Switch with a tap of X, D-pad Left / Q (second
keyboard: U), or the mouse wheel. Duplicates remain on the map. Switching takes
0.25 seconds and cancels beams/charging without resetting cooldowns. Ranged guns use
Matter; empty Matter does not remove equipment. Tether and melee remain free.

Shotgun, cutter, railgun, rocket, sword and voxel launcher occupy weapon slots.
Adhesive grenades and reinforced building are separate upgrades. Reinforced building
places a solid reinforced 5x5x5 block for the same Matter cost as the standard
3x3x3 block (10 Matter). Hold the build button to aim
a wireframe preview, then release to build. Invalid placement is red and spends
nothing; menus, downing, focus loss, and device disconnect cancel the preview.
The cutter has a 96-metre range and cuts 24 voxels/second for 4 Matter/second, with a thicker visible beam.
The sword alternates two 100-degree diagonal slashes (fire/trigger), costing 25 Matter per successful swing, with a
0.8-second attack cycle and 0.6-second animation. A blue wave grows from the blade
and reaches 24 metres, killing unprotected enemies and cutting terrain when it
arrives. Each wave cuts at most 96 voxels and hits each actor once. Intact cover
blocks sections that cannot be cut. Switching and revives preserve the next swing
direction; true death resets it. Emitted waves finish even if their owner dies.
The luminous blade edge leads both swing directions; all viewports and LAN peers
share the same swing direction and wave state.
Invulnerability, friendly fire and closed Foundry cores retain their protection.
Railgun shots bore through terrain along their 400-metre path and leave a luminous trail.
Hold to charge the railgun and release to defeat aligned non-boss hostiles. Bosses take 50 damage through their normal shield and core phases. Hold the cutter to cut. Rockets kill when their damage depletes Matter. Shotgun and cutter damage now also kills
on Matter depletion, while retaining armor, cover, invulnerability and team protection. Equipment survives downs, revives and
intermissions; true death and new matches reset it. Bots retain their old loadouts.
Central tuning is in `equipment.h`.

Shotgun pellets activate struck structures using dynamic-voxel impact resistance
and push connected debris away from the shooter. Eight pellets deal up to 100
damage. A complete volley has the normal tether throw impulse, shared across
the struck mass; partial hits contribute proportionally, without distance falloff. Each volley batches terrain activation and
resolves all hits before removing cover; it cannot shoot through a wall it just
activated. Attached enemy armor still blocks the pellets.

Foundry and Crosscut have authored equipment placements, with fourfold symmetry in
versus. Equipment respawns in 30 seconds; railguns/rockets take 60 seconds and are
not replenished between waves. All pickups are in the world-builder palette.
Enter `weaponlab` in the debug console for a repeatable equipment arena (F4 resets,
F7 toggles invulnerability). Network protocol 23 requires matching builds.

The shotgun, cutter, railgun, rocket launcher, adhesive grenade and building tool
use cached layered meshes with faceted metal lighting, recessed energy panels,
and animated mechanical parts. The shotgun chambers refill over cooldown, cutter
forks focus while cutting, rail capacitors fill with charge, and the rocket inside
the launcher assembles during cooldown. Adhesive pads extend on attachment and
keep their fuse warning lit independently of the thrower's Matter. The building
tool opens during the held preview, pulses only after a successful build, then
folds away; cancellation only retracts it. This state is also visible to LAN peers.
Default, voxel-launcher and sword visuals and all combat tuning are unchanged.
Powered guns lose emission at zero Matter; already-fired effects finish normally.
New models stay below 2,000 triangles each and allocate no meshes during gameplay.
Run `tests/render_weapon_polish.c` for geometry, zero-Matter emission, world-depth
occlusion, resource cleanup and deterministic action/paw previews. Compile it with
`character_renderer.c` and raylib (it includes `weapon_renderer.c` itself); pass
an existing output directory, optionally followed by `--checks-only` to skip the
full 72-frame sequences. `tests/weapon_polish_benchmark.c` measures a warmed,
synchronized four-player Foundry render at 1280x720 with bloom enabled.

Toggle aiming with right-stick click (R3), Left Shift for keyboard player 1,
or Enter for keyboard player 2, including the mouse owner. Zoom is 1.5x default,
1.25x voxel launcher, 1.2x shotgun, 2x cutter, 4x railgun, and 1.75x rocket.
Transitions take 0.15 seconds; look sensitivity scales with magnification.
Aiming changes camera FOV and sights, not weapon damage, spread, speed, or costs.
Other combat actions and switching cancel it; firing and charging do not.

Controller X uses a 0.25-second tap/hold threshold: release before the threshold
to switch weapons, or hold to pick up/replace nearby equipment. Without a nearby
pickup, holding X revives. Each hold interacts once and never switches on release.
D-pad Right is no longer a gameplay pickup action. Menus, creative mode and the
regular Enemy Lab retain their existing controls; Weapon Lab uses gameplay binds.
Pause, focus loss, disconnection and death clear aiming. Scope overlays are cached,
work with bloom disabled, and fall back to drawn reticles if the shader fails.
Aiming uses transparent reticles without scope masks or edge darkening. HUD icons keep their normal screen-space size. The railgun viewmodel fades while zooming; other guns shift inward.

The procedural meshes in `weapon_concepts.inc` share the existing edge and bloom
shaders. Charge, beam activity, grenade warning lights and builder deployment now
follow gameplay. Run `tools/validate_equipment.ps1` for combat, inventory, map,
rendering and loopback LAN checks. Captures are `artifacts/equipment-*.png`.

After building raylib with `build.ps1`, run the Windows visual checks from the
repository root:

```powershell
.\tools\validate_weapon.ps1
```

This compiles and runs OpenGL 3.3/4.3 previews, shot-state and network serialization
tests, melee pose/hit checks, and the actual gameplay renderer with one through four
viewports, swing phases and remote-player swings. PNGs are
saved beneath `artifacts/weapon`; logs and executables are in `.build/weapon`.
The preview includes wall occlusion, extreme pitch, gold tether, firing, resize,
and a rendering-only four-view bloom comparison. Launcher checks cover transparent
glass, cube containment over two minutes, pickup/reversion and replicated state.
Gameplay captures also include launcher floating, firing, tethering and melee
animation frames. Timing excludes gameplay physics.
On other platforms, compile `tests/render_weapon_preview.c` with
`weapon_renderer.c` and raylib, then run it from the repository root with an
existing output directory as its first argument (optional second: `--no-bloom`).

## LAN multiplayer

LAN play uses a host-authoritative ENet session with up to four players total;
each machine may contribute one or more local split-screen players. The host
alone runs voxel physics; clients receive the
static world and compact dynamic-voxel transforms. Player input and snapshots run
at 60 Hz. Clients predict only their own movement/look, then reconcile and replay
unacknowledged inputs. Shooting, melee, building, tethering, creative edits,
pickups, scores, and voxel physics remain authoritative on the host.
Dynamic voxel poses use the same finest-leaf visibility rule as host rendering.
A joining client receives a reliable complete dynamic-pose bootstrap after the
static world, and reliable identity-based delete messages remove fractured or
mined leaves from every client. The network protocol version is bumped whenever
this stream changes, so older binaries fail the handshake instead of decoding a
different voxel format.

Choose the number of LAN-local players with `-`/`+` on the main menu, then press
`H` to create a lobby on port 27015 or `J` to join a host on the same machine. Clients
can toggle ready with `R`; the host starts the match
with `Enter` after everyone has joined. Direct-IP and alternate-port startup is
available from the command line:

```text
fps_ray --lan-host
fps_ray --lan-host=27125
fps_ray --lan-connect=192.168.1.25:27125
fps_ray --lan-host --lan-local-players=2
fps_ray --lan-connect=192.168.1.25:27125 --lan-local-players=2
fps_ray --lan-host --lan-creative
fps_ray --lan-connect=192.168.1.25:27015 --lan-creative
```

Add `--net-stats` to print per-second tick, peer, RTT, and byte counters. The wire
format uses explicit endian-safe field encoding, so Windows, Linux, Intel macOS,
and Apple Silicon macOS can share a session. ENet 1.3.18 is vendored under
`third_party/enet` and built by all three platform scripts.

The build scripts place `fps_ray`, `fps_ray_gpu`, `fps_ray_cpu`, and the shader assets in
`.build/bin` (with `.exe` suffixes on Windows).

### Physics backend controls

```bash
fps_ray --physics=auto --physics-report
fps_ray --physics=gpu
fps_ray --physics=gpu-gl43
fps_ray --physics=gpu-metal
fps_ray --physics=cpu-mt
fps_ray --physics=cpu-st
```

`gpu` selects the native GPU implementation (`gpu-gl43` or `gpu-metal`). `auto` is
the normal fallback chain. An explicitly forced GPU mode fails instead of silently
selecting another backend. CPU MT still degrades to CPU ST when no worker can be
created. The active backend and its last-step time are displayed beside the FPS
counter.

The GPU backend keeps compact dynamic particle and voxel state resident between
frames. It uploads static colliders only when the static hash changes, executes every
fixed step due for the rendered frame as one batch, and performs one synchronized
readback for that batch. Use the legacy compact-upload path for A/B comparisons and
print cumulative transfer timings at shutdown with:

```bash
fps_ray --physics=gpu --gpu-transfer-mode=legacy --gpu-transfer-stats
fps_ray --physics=gpu --gpu-transfer-mode=resident --gpu-transfer-stats
```

### Position-based fluids

Creative mode can place runtime PBF cells that reuse the voxel corner-particle
storage. Press `C` for player one, keypad `3` for player two, or the left stick
button on a controller to switch the creative brush between `SOLID` and `FLUID`.
Fluid cells are intentionally excluded from saved map occupancy, glue, solid-voxel
sleep, activation, projectile, and recycle paths. They collide with immutable static
geometry without waking it and exchange collision corrections with solids that
are already active. A settled fluid-only scene runs at one quarter rate after a
conservative stability window and immediately returns to full rate when a player
approaches or any solid physics particle becomes active.

The implementation follows the density constraint, artificial-pressure surface
correction, and XSPH viscosity stages from Macklin and Mueller's *Position Based
Fluids*. A 2 m fluid cell contains eight independent particles on a 1 m
lattice. Each physics substep runs two PBF Jacobi iterations with rest density
1000 kg/m3, `k=0.2`, `n=4`, `dq=0.2h`, and XSPH viscosity 0.15. The same stages
run through the normal GPU -> CPU MT -> CPU ST fallback chain.

Press `F5` to switch between low-poly particle spheres and a faceted approximate
hull. Surface mode bins particles into 1 m cells, builds a coarse scalar density
field, averages its edge crossings into one surface-net vertex per boundary cell,
and connects those vertices with flat-shaded triangles. With GPU physics the four
surface-net passes consume the resident particle SSBO and write renderable vertex
buffers directly; CPU backends retain the cached CPU mesh builder. The startup mode
can also be selected with:

```bash
fps_ray --fluid-render=particles
fps_ray --fluid-render=surface
```
Smoke runs still create a short-lived window because the GPU backend needs a
graphics context:

```bash
fps_ray --physics=gpu --physics-smoke=60 --physics-smoke-voxels=256
fps_ray --physics=cpu-mt --physics-smoke=60 --physics-smoke-voxels=256
fps_ray --physics=gpu --physics-smoke=80 --physics-smoke-voxels=4096 \
  --physics-smoke-batch=8 --gpu-transfer-stats
```

Runtime GPU failures immediately continue on CPU, then retry the GPU after 5,
15, and 60 seconds. A successful retry repacks state from the CPU and must pass
one GPU step before fallback status is cleared. Validation failures receive one
retry; transient dispatch/upload failures receive three. Permanent startup
failures are not retried.

`FPS_FORCE_GPU_INIT_FAILURE`, `FPS_FORCE_GPU_STEP_FAILURE`,
`FPS_FORCE_GPU_STEP_FAILURE_ONCE`, `FPS_FORCE_GPU_VALIDATION_FAILURE_ONCE`,
`FPS_GPU_RETRY_IMMEDIATE`, and `FPS_FORCE_CPU_ST` are available for testing the
fallback and recovery paths.

Collision filtering can be measured independently on every backend. Set
`FPS_COLLISION_DYNAMIC_LEGACY=1` to put every simulated particle back into the
dynamic pair/static-collision passes, or `FPS_COLLISION_STATIC_LEGACY=1` to use
per-voxel static AABBs instead of the shared greedy surface cache. Setting both
provides the pre-filter baseline. Debug JSON samples report simulated versus
collision particles and static occupied-cell, surface-cell, patch, and patch-reference
counts.

High-speed voxels released by the tether use a short-lived nine-ray CCD
pass against the static and active voxel grids. It is enabled by default and shared by the
GPU, CPU MT, and CPU ST paths. Use `--no-tether-throw-ccd` for an endpoint-only
A/B run, or `--tether-throw-ccd` to enable it explicitly. Tracked tether impactors
remain outside the structural glue graph when their target wakes and rebound with
15% normal restitution. The swept response queues the projectile's equal-and-opposite
impulse for a static hit cell, then distributes it by mass across the activated wall
island as soon as that island has dynamic particles.

### Automated visual physics debugging

Named debug scenarios build isolated voxel structures, run a deterministic fixed-step
simulation, capture diagnostic PNGs, write a JSON report, and exit without requiring
gameplay input. The window is hidden by default but a graphics context is still
created for off-screen rendering.

AMR activation is bounded by the hierarchy's representable region: at most 32 authored
cells per axis and 32³ occupied map cells. Activation is collected and checked before the
static cells are removed, so the boundary stays attached when a connected structure
would exceed one hierarchy.

Separate face-connected groups can own separate AMR hierarchies at the same time.
Groups below `FPS_AMR_MIN_GROUP` (default 128 occupied cells) use the regular
voxel solver. A tether grab can wake a whole connected region within the admission
limits above. Empty cells in a partial hierarchy stay empty.

Set `FPS_AMR_MIN_SCALE` and `FPS_AMR_MAX_SCALE` to select the range of intact
terminal edge lengths in metres. Each authored map voxel spans 2 m. An active
AMR voxel can refine to eight 1 m cells or sixty-four 0.5 m cells. Coarser
levels span 4, 8, 16, 32 and 64 m. For example, setting both limits to 8
pins an intact full 8³ group to eight terminals. Partial geometry can require
finer cells. Map files and gameplay coordinates retain their original grid.
One simulation unit now represents 4 m for map geometry, movement and range.
Refinement adds internal material deformation and feeds forces back to the
welded corners. The authored voxel remains the unit of collision, destruction
and map editing.

AMR bodies sleep from mass-weighted kinetic energy and volume-weighted deformation,
with hard per-particle and per-cell ceilings. After ten calm frames, a body whose
original cells remain available and whose normalized pose error has RMS at most one
and maximum at most two is restored atomically. Other supported bodies retain their
exact particle pose and sleep in place.

```bash
fps_ray --physics=gpu --debug-scenario=sleep-wake-floating
fps_ray --physics=cpu-st --debug-scenario=activation-floating --debug-show-window
fps_ray --physics=cpu-mt --debug-scenario=dynamic-freefall --debug-steps=120 \
  --debug-capture-steps=0,1,30,60,120 --debug-output=debug-artifacts/custom-run
fps_ray --physics=gpu --debug-scenario=falling-pillar-sleep --debug-steps=1250 \
  --debug-gif --debug-gif-fps=20 --debug-output=debug-artifacts/pillar-video
```

The [AMR integration results](docs/amr-integration.md) cover the original gameplay suite,
large structures, and stress timings.

Available scenarios are:

* `dynamic-freefall`: creates an already-dynamic cluster to isolate basic integration.
* `creative-reset-cache`: populates the shared static surface cache, enters the empty
  creative world, and verifies that no render or collision patches survive the reset.
* `activation-floating`: activates an unsupported static cluster through the tether path.
* `amr-gameplay-groups` wakes 32³, 8³, and 2³ voxel groups in one scene and checks
  both separate AMR owners and the eight regular voxels every frame.
* `amr-gameplay-scale` checks the active terminal sizes and volume of a falling 8³
  cube. Run with equal minimum and maximum scales to pin the resolution.
* `amr-gameplay-lifecycle` activates a 6³ cube through the static tether path,
  verifies frame-boundary AMR discovery and finest-leaf ownership, removes one leaf
  through the gameplay voxel removal path, verifies transactional body replacement,
  then checks that a world reset releases all bodies, nodes, histories, and particles.
* `forerunner-collapse`: rasterizes the generated Crucible pedestal, gravity core, and
  smaller lintel as one static structure, activates it through the gameplay tether
  path, and drops the resulting AMR body until the lintel crumples on impact. Run
  with `--physics=gpu --debug-scenario=forerunner-collapse --debug-steps=360
  --debug-gif --debug-gif-fps=20`; set `FPS_DEBUG_GIF_ALL_FRAMES=1` to keep every frame.
* `amr-atomic-snap`: checks the full 32³ activation admission limit, rejects a
  33-cell extent, and restores a calm supported AMR body to static atomically.
* `sleep-wake-floating`: sleeps a supported dynamic cluster, removes its support, then
  activates it through the tether path.
* `sleep-snap-original` starts a calm 4×4×6 dynamic pillar on a static base and
  verifies that all 96 voxels return to their original cells.
* `tall-pillar-snap` checks that the upper seven layers of a supported 2×2 pillar settle.
* `sleep-snap-no-rebuild` continues the restored pillar test beyond the delayed
  restoration deadline and verifies that its already-correct static cells are not removed
  and rebuilt from obsolete activation snapshots.
* `sleep-recycle`: ages a sleeping dynamic island into the delayed restoration queue and
  verifies that the complete island is removed atomically.
* `falling-pillar-sleep`: tips a 90-voxel pillar, lets it bend and settle, then runs past
  the legacy 10-second dynamic lifetime boundary to catch pose-snapping conversions.
* `tether-throw-floating`: sleeps a supported cluster, removes its support, then releases
  a tether-held voxel toward it through the same proximity-activation path used by gameplay.
* `overhang-impact`: drops an ordinary active voxel onto the unsupported end of a static
  cantilever and checks that the overhang activates and deflects while its root stays supported.
* `pillar-impact-drift`: drops a 500-voxel undercut pillar and bounds its late sliding speed
  and displacement.
* `single-corner-hinge`: checks one-corner glue beyond the configured hinge-angle
  limit; with the temporary VGS deactivation switch enabled, the glue stays intact.
* `tether-active-then-static`: tethers an active voxel and then a static cluster voxel,
  verifying that activation/array compaction does not lose or redirect the tether target.
* `tether-active-glued-static` pulls a voxel under subthreshold strain and checks
  that its static glue anchor holds.
* `tether-thin-wall-ccd`: throws a tether voxel fast enough to cross a one-voxel-thick
  wall between endpoint samples and verifies that swept particle rays stop it, rebound
  it, transfer forward momentum to the wall, and do not join their constraint graphs.
* `cube-stress`: stress test with scalable dynamic cube (size set by `FPS_CUBE_SIZE`).
* `active-cube-drop`: creates a static 10×10×10 cube above the floor, converts
  the entire cube to PBD cells, and drops it for 120 steps by default. Compile
  with `-DDEBUG_PBD_VOXEL_SIZE=0.25f` to change only this scenario's target PBD
  size in simulation units. The default is 0.5 units (2 m). The cells per axis round up to the next power of two
  so they form a complete VGS octree. The effective cell size is
  `5 / next_power_of_two(ceil(5 / requested size))`; for example, a request for 2 units (8 m)
  uses a 4×4×4 grid with 5 m cells. On CPU and GPU, all active VGS scales
  and parent-child weld constraints scatter corrections from the same position
  snapshot, followed by one apply pass per solver iteration. Each active
  parent welds its 19 noncorner fine-grid points to trilinear parent positions
  and fits its eight corners to all 27 fine points with the left pseudoinverse
  `R = (A^T A)^-1 A^T`. These are positional constraints; they do not transfer
  velocities or change the octree topology. Dormant child cells skip welding.
  VGS fracture is enabled by default. Each leaf and hierarchy node breaks
  independently when its strain or shear exceeds 0.2; a broken child also
  loses its parent weld and prevents coarsening across that child. VGS shear
  strength `alpha`, stretch strength `1-beta`, and volume restoration strength
  are each multiplied by `(finest PBD cell size / constraint edge size)^2`.
  A level-indexed modulus fit, calibrated at 15% strain, additionally scales
  `alpha` separately from `1-beta` and volume restoration to match the measured
  finest-level shear and compression moduli. The runtime finest cell is the
  material reference, and its original values (`0.9`, `0.1`, and `1.0`) remain
  unchanged.
  Active cells are colored by the largest absolute second time derivative of
  their three signed VGS strains and three signed shears. Each component uses
  three consecutive fixed physics steps; the color scale is green at 0,
  yellow at 50 s^-2, and red at 100 s^-2 or higher.
  Build with `-DPBD_DISABLE_VGS_DEACTIVATION=1` to disable fracture for
  diagnostic comparisons.
  Resolutions that round beyond the voxel or particle caps fail before activation.
  The JSON report includes both sizes, voxel count, and octree diagnostics.
* `adaptive-cube-drop`: runs the same drop with the complete octree stored but
  only the root VGS active initially. After each PBD substep, an active terminal
  node whose six-component strain/shear time curvature exceeds its level's
  threshold enables all eight children. Set `FPS_AMR_CORNER_DROP=1` to rotate
  the initial cube 45 degrees about X and Z for a corner-first landing.
  The root threshold defaults to 1 s^-2
  and quadruples at every finer level. A parent coarsens when its curvature is
  below its own threshold, the mean child curvature is below the child level's
  threshold, no grandchildren remain active, and none of its children has
  broken. Refinement
  initializes child positions and velocities with trilinear interpolation;
  coarsening fits parent positions and velocities with the precomputed left
  pseudoinverse. The GPU receives a compact, flat list of active VGS constraints
  and parent-to-terminal-child trilinear welds for each substep. Gameplay rendering,
  ray interaction, damage, mining, and network replication keep using every intact
  finest voxel; AMR activity only selects physics constraints. The coarse terminal
  view remains available to adaptive debug scenarios. The report records transition and
  enabled constraint counts; `curvature-by-level.csv` records per-scale curvature
  distributions. `FPS_AMR_TEST_BREAK_CHILD=1` seeds an overstretched child to
  check that it breaks without disabling its parent and blocks coarsening.
  `FPS_AMR_TEST_BREAK_PARENT=1` refines and disables the root to check that a
  broken parent emits neither VGS nor weld constraints while its children stay
  independently enabled.
  With size-squared VGS strength scaling, the earlier
  [uniform-threshold sweep](docs/vgs-amr-h2-threshold/README.md) found a
  phase-change-like jump between root thresholds 34 and 33 s^-2. The
  [level-scaled sweep](docs/vgs-amr-h2-level-threshold/README.md) records the
  earlier 2x response, including the dense range from 10 to 30 s^-2. The
  [4x active-resolution sweep](docs/vgs-amr-h2-quad-threshold/README.md)
  records the curvature rule. Current AMR also refines when VGS strain or shear
  exceeds a level-scaled fraction of its fracture threshold. The fraction rises
  linearly by octree depth from 25% at the root to 75% at the finest cells.
  Curvature participates after every PBD
  substep, while current strain/shear participates only in the final AMR decision
  of each fixed physics frame; no deformation state is cached between decisions.
  Set `FPS_AMR_DEFORMATION_FRACTION` to override both endpoints with one uniform
  fraction for comparison runs (0 refines on any nonzero measured deformation).
  On that once-per-frame deformation decision, it
  coarsens only when parent curvature and mean child curvature are low and
  deformation is below the refinement threshold for the parent and every child.
  There is no hysteresis, so
  cells can change level on consecutive substeps. Dormant descendants follow trilinear
  parent motion and do not provide an independent fine-scale curvature signal
  until they become active.
  AMR permits a 6-connected partial node to become a terminal. It
  selects real descendant particles as generalized coordinates, reconstructs
  an algebraic eight-corner cage with a mass-weighted pseudoinverse (relative
  eigenvalue cutoff `1e-4`). Each virtual corner must reproduce affine motion
  with at most threefold amplification of anchor displacement. A thin pillar or
  platform that fails this check subdivides. The accepted cage must also stay
  within 5% RMS and 15% maximum projection error. VGS and weld corrections are scaled by the
  occupied volume fraction, while terminal mass equals the exact occupied leaf
  mass. Rendering and collision continue to use the embedded finest leaves;
  collision corrections on dormant leaves scatter back to the anchors. Set
  `FPS_AMR_DISABLE_PARTIAL_COARSENING=1` for the previous refined-seam behavior.
  Fracturing an internal terminal activates one child level at the next AMR
  decision. The parent remains constraint-disabled while its descendants take
  over the same material mass, so mass ownership is independent of VGS and weld
  enablement.
  Resident GPU runs upload the partial embedding once per hierarchy rebuild;
  partial-node decisions, transfers, constraints, mass, and embedded-leaf
  collision response then run alongside solid nodes without a substep readback.
  On Metal and OpenGL 4.3, curvature sampling, AMR decisions, refinement/coarsening transfers,
  mass reconstruction, active particle compaction, and flat VGS/weld constraint
  compilation remain GPU resident between PBD substeps. Both substeps are encoded
  without an intervening CPU readback and CPU state is mirrored once at the end of the frame.
  The CPU implementation remains the reference and runtime fallback. Dynamic voxels outside the AMR mesh traverse the octree
  directly. Each query uses its eight corner spheres plus an algebraic center sphere.
  Active and sleeping groups keep stable 64-bit body identities. When a group is
  retired or split, frame-boundary registry maintenance transactionally compacts
  the live forest, remaps node and voxel ownership, and frees retired leaf maps.
  The 1024-body limit therefore applies to simultaneously live bodies rather than
  cumulative body churn.
  Tethering marks the complete owning AMR body as held for the frame. CPU and GPU
  fracture checks skip its leaf and hierarchy VGS constraints, and the tether force
  is applied only to currently massive particles; dormant particles continue to
  follow their algebraic hierarchy transfer. Releasing the tether restores ordinary
  fracture evaluation on the next frame.
  Full nodes reject queries with six sphere-versus-deformed-hexahedron projection
  tests, partial nodes descend through nonempty children, and refined full nodes
  descend through active children. Full terminal cells test all 81 pairs between
  eight corner spheres using the particles' existing radii and one algebraic center
  sphere with radius `h/2`, then keep the four deepest contacts. This keeps the center
  sphere inscribed without expanding coarse corners beyond the cell by `h/2`. Center
  contacts scatter equally to all eight VGS corners. Static voxels, the floor, and
  terrain side walls use the same nine terminal proxies. Ordinary contacts are discrete; tracked
  high-speed voxels use the existing DDA with an added center ray. Every particle owned
  by the AMR hierarchy, including dormant and internal particles, skips the ordinary
  sphere path; terminal cells are its only collision surface. Fluid, bullets, broken
  cells, and unrelated PBD particles retain the ordinary path. Set
  `FPS_AMR_COLLISION_AABB=1` for the previous AABB tree,
  `FPS_AMR_COLLISION_HASH=1` for the earlier multilevel AABB hash, or
  `FPS_AMR_COLLISION_PARTICLES=1` for particle-only AMR collisions. The two
  legacy AABB comparison switches apply to CPU and Metal; resident OpenGL uses
  the production nine-sphere hierarchy.
* `adaptive-large-corner-drop`: builds a connected 64×64×64 AMR cube with 2 m
  finest voxels as a debug-only stress case beyond the 32³ gameplay admission
  limit, rotates it 45° about X and Z, and drops it in a debug-only
  256 m half-width arena. Build with `CPPFLAGS=-DFPS_MAX_VOXELS=280000` on
  macOS or Linux to fit its 262,144 leaves. The default capacity is 131,072.
  The standard 20-unit arena half-width represents 80 m. Run with
  `--physics=gpu --debug-scenario=adaptive-large-corner-drop --debug-steps=480
  --debug-gif --debug-gif-fps=20`; set `FPS_DEBUG_GIF_ALL_FRAMES=1` to retain
  all 481 simulation frames and `FPS_AMR_RECORD_TIMINGS=1` for a per-frame CSV.
* `adaptive-32-corner-drop`: runs the same corner-drop setup with a 32×32×32
  cube, 2 m finest voxels, and the same adaptive solver settings.
* `adaptive-cube-gameplay-drop`: uses the ordinary adaptive cube drop with the
  gameplay renderer. AMR bodies draw their occupied, unbroken fine voxels at
  every refinement level; dormant fine positions are reconstructed once per frame.
  Resident Metal AMR reads back only active voxel state when the active list is
  sparse and the topology did not change during the frame. Set
  `FPS_AMR_FULL_STATE_READBACK=1` to force bulk state readback for comparison;
  `FPS_AMR_ACTIVE_LIST_DIAGNOSTICS=1` prints the active stage count.
* `amr-projectile-impact`: fires one finest-scale voxel at 160 m/s into an initially
  coarse adaptive cube. The check requires a nine-ray DDA impact, projectile slowdown,
  target momentum transfer, no far-face tunneling, and no traversal overflow.
  `FPS_AMR_PROJECTILE_SPEED`, `FPS_AMR_PROJECTILE_START_X`, and
  `FPS_AMR_PROJECTILE_OFFSET_Y/Z` provide deterministic traversal probes.
  `FPS_AMR_PROJECTILE_L_SHAPE=1` uses the occupancy-masked L hierarchy so the probe
  must descend partial nodes.
* `rip-test`: activates the same 20 m cube, starts with its eight root children,
  and translates every particle in the outer 5 m on each X side symmetrically,
  including dormant particles that may become simulated after refinement. AMR
  remains free to refine and coarsen. The grip prescribes only X position and
  X velocity; Y/Z motion and particle mass remain dynamic. Gravity is disabled. Over the default
  480 steps, prescribed whole-cube strain
  grows linearly from 0 to 0.4, reaching the 0.2 VGS break threshold by face
  displacement at step 240. Normal adaptive refinement and fracture remain
  active. `rip-history.csv` records grip positions, measured VGS strain,
  refinement, and broken constraints; the JSON report records the first break.
* `vgs-refinement`: drops a 20 m cube with one root VGS constraint and eight
  dormant 10 m child cells. At fixed step 120 (2 seconds), it enables the
  eight child constraints while keeping the root constraint active. The children
  share a 3×3×3 grid of 27 particles. Before refinement, only the root's eight
  corners have mass and the fine grid follows their positions and velocities by
  trilinear interpolation; only the root cube is drawn. Refinement restores the
  saved particle masses and draws the eight child cells. The scenario checks the
  shared grid, mobile particle count, child constraints, and total mass at the
  transition. Run `fps_ray --physics=cpu-mt --debug-scenario=vgs-refinement
  --debug-gif` (or choose `--physics=gpu` for Metal).
* `vgs-coarsening`: starts with the eight 10 m child VGS constraints and
  their shared 27-particle grid. At fixed step 120 (2 seconds), it fits one
  20 m root cube to all fine positions and velocities using the precomputed
  left pseudoinverse `R = (A^T A)^-1 A^T` of the 27×8 trilinear refinement
  matrix. The children stop solving and rendering; the root starts solving and
  renders as one cube. The demo verifies `R A` reproduces root corners and
  checks the transition's mobile particle count and total mass. Run it with
  `fps_ray --physics=cpu-mt --debug-scenario=vgs-coarsening --debug-gif`.
* `pbf-container`: drops 512 fluid particles into a tall immutable voxel container, captures
  both render modes, and checks particle membership, density, settling, containment, and that
  fluid never activates the container.
* `pbf-dynamic-container`: drops the same fluid volume onto an elevated active PBD floor and
  checks fluid containment against the deformed floor. Both PBF container reports
  identify which backend ran the fluid solver. Metal checks geometry, particle
  membership, and containment. CPU and OpenGL also check fluid motion and settling.
* `pbf-scaling`: benchmarks a configurable cubic PBF volume with convex-hull rendering on every
  step. Use `--debug-pbf-side=N`; the particle count is `8 * N^3`. Reports include average
  physics, hull-render, and total frame times plus derived unthrottled FPS after warm-up.
  GPU reports also include timer-query compute/hull time, packing/upload/readback wall time,
  bytes transferred per frame, dispatch count, hull backend, and maximum neighbor overflow.
* `pbf-dense-neighbors`: compresses 512 particles into one smoothing neighborhood and verifies
  that GPU cache overflow is detected and routed through the complete hash-scan fallback.

Run the cube drop with `fps_ray --physics=cpu-mt --debug-scenario=active-cube-drop`.

For example, benchmark 4,096 particles across all three backends with:

```bash
fps_ray --debug-matrix --debug-scenario=pbf-scaling --debug-pbf-side=8 \
  --debug-steps=120 --debug-capture-steps=0
```

Without `--debug-output`, artifacts are written beneath
`.build/bin/debug-artifacts/<scenario>/<active-backend>`. Each backend directory contains
`report.json`, named setup-phase images when applicable, and images for simulation steps
`0,1,5,15,30,60` by default. Debug runs require at least 60 steps so the report can make
a meaningful fall assertion.

Pass `--debug-gif` to additionally stream a 640x360 looping `simulation.gif` into the
backend output directory. `--debug-gif-fps=N` selects 1-60 playback frames per second
(20 by default) and automatically enables GIF recording. The encoder is built into the
harness, so it does not require FFmpeg, Python, or ImageMagick.

Run all backends sequentially through the launcher with:

```bash
fps_ray --debug-matrix --debug-scenario=sleep-wake-floating
```

Matrix mode creates `gpu-gl43` (Windows/Linux) or `gpu-metal` (macOS), `cpu-mt`, and `cpu-st` subdirectories plus a combined
`matrix.json`. An unavailable GPU is reported as `UNAVAILABLE`; assertion, capture, or
execution failures from an available backend fail the matrix. The per-backend reports
include activation and sleep-transition results, centroid motion, particle mass and
simulation membership checks, static glue counts, hash generations, backend fallback
details, collision-shell and static-surface counts, timing samples, failures, and capture
paths. GPU scenario reports also read back
the first-step SSBOs and record static-hash differences or stale cluster cells, uploaded
`simId` mismatches or missing corners, and zero-mass tagged corners. The same counters
appear in the capture overlay. Overhang reports additionally compare root and tip motion
at step 30, require a retained static root anchor, and assert measurable relative bending.

### Rat player characters

Human-controlled characters use procedural low-poly rats with small black eyes, a transparent one-eye scouter,
and player-colored gear. Bots retain their original appearances. Rat bodies, status flashes,
walking/airborne/downed poses, and first-person weapon paws share the same renderer.
Human feet sit one unit below the unchanged eye anchor. Their collision and damage box
is 0.78 units wide and 1.12 units tall; bot bounds are unchanged. Walking follows distance
traveled with planted feet, short terrain adjustments, and a landing blend. The scouter
rim and gear share weapon bloom and remain luminous with `--no-weapon-bloom`.
LAN peers must use protocol 10, which also synchronizes chunk regeneration previews.

Run `tools/validate_character.ps1` on Windows after building raylib. It checks both
OpenGL versions, shader fallback, mesh data, emission occlusion, split-screen play,
ground contact, swept walls/ceilings, platform landings, and a loopback host/client snapshot.
Reference views and weapon-paw captures are
written to `artifacts/rat`; logs and preview executables are in `.build/rat`.

### Combat feedback tuning

Shield sections absorb six ordinary projectile hits; one melee strike breaks a section.
Anchors restore 8 Matter/second to up to three visible allies within eight units, without
stacking. Exposed allies get a two-second finishing window before protection returns.
Healing never rebuilds lost armor or shield sections.

Enemy deaths leave one neutral, tetherable body voxel. Up to 32 remain for 45 seconds;
held bodies are protected from cleanup. Footsteps use quiet, grounded movement-driven
noise taps. Grenade and Sapper explosions show a brief four-unit blast envelope and
light smoke; cover still blocks damage. Tether throws converge on the reticle target
without carrying residual sideways velocity, while gravity still affects their flight.

Enemy Lab F8 / D-pad Down cycles through fifteen fixtures, including Anchor recovery,
footstep audition, and an offset tether throw. Regression runs export blast previews and
three footstep WAV samples under `artifacts/`.


### Chunk regeneration and destruction profiling

Terrain retains its existing restoration deadlines. Eligible missing cells are grouped
by the 32-cell (64-metre) rendering chunk, previewed with a 0.6-second reconstruction
scan, then restored together. Newer damage waits for its own deadline. Intact terrain
and construction are preserved. Actors and dynamic debris can delay an overlapping
chunk without preventing free chunks from regenerating. Collision, support and mesh
updates are coalesced per batch; the preview is non-solid.

On Windows, after building raylib, run:

```powershell
.\tools\profile_destruction.ps1 -Map foundry -Backend gpu
.\tools\profile_destruction.ps1 -Map versus -Backend gpu
.\tools\profile_destruction.ps1 -ActivateStructure -Frames 1800
.\tools\profile_destruction.ps1 -ActivateStructure -Activation tether -Frames 360
.\tools\profile_destruction.ps1 -ActivateStructure -Backend cpu-st -Frames 360 -StateChecksums
```

The hidden-window harness disables AI and injects 24 grenades by default. Reports in
`artifacts/profile-*` include phase averages, individual regeneration commits and
frame-time percentiles. `-RestorationOnly` isolates restoration and rendering without
physics; its numbers are not whole-game frame times. The full workload separates the
quiet tail (frames 2401 onward) from active destruction. Large active-physics costs
and occasional global collision/support refresh spikes can still remain.

Activation removes static voxels in a support-invalidation batch, then retains the
existing full support refresh. Tether activation invalidates only affected mesh chunks.
Activation reports include removal/support timings, column-scan counts and individual
activation-window frames. `-StateChecksums` compares captured voxel, particle, support,
glue and restoration state outside measured intervals; use `cpu-st` for deterministic
follow-on physics comparisons. Profiling counters compile only into the test harness.
`tests/activation_batch_test.c` checks nesting, empty/failed operations, index compaction
and preserved restoration deadlines; the mesh regression checks tether chunk seams.

Static support now caches face connections by voxel identity and recomputes beliefs
for affected connected components. Collision patches and GPU collider ranges persist
per chunk; normal edits update affected cells and buffer ranges before physics runs.
Interior contacts resolve before edge contacts so chunk seams do not add sideways
impulses. Cache allocations are reused and cleared on world/backend reset.

`cache-frame` lines report support nodes, neighbor rebuilds, collision chunks, patch
counts, static upload bytes, and cache timing. GPU static timing includes CPU cache
work when it is first requested there; do not add these overlapping timings.
Set `FPS_SUPPORT_FULL_REBUILD=1` or `FPS_COLLISION_CACHE_FULL=1` to use the original
full support or surface-cache builders for comparison. Unexpected bulk edits and
incremental-cache capacity failures use synchronous full rebuilds.
`tests/static_cache_test.c` compares support against the full calculation, checks
exposed-face coverage, probes chunk seams and hash deletion, verifies GPU readbacks,
and exercises allocation reuse, restoration, and full-cache recovery. It runs in
both CPU and GPU variants of the validation script.

`tools/validate_firefight.ps1` includes chunk geometry and regeneration regressions.
`tests/chunk_regeneration_test.c` covers deadlines, boundaries, occupancy, cancellation,
capacity, preview depth and multipart network messages. Set `FPS_REGEN_SHADER_FALLBACK=1`
to exercise the translucent fallback. `tests/combat_clarity_lan.c` additionally checks
preview resynchronization and the authoritative terrain commit over loopback ENet.

### Cellular voxel surfaces

Solid voxel faces share four GPU-simulated second-order binary patterns, updated
at 20 Hz in a 256x256 atlas. The rule uses each cell's previous state as well as
its current neighborhood, with short fading activity trails. It follows the default
rule in https://xcont.com/cell/single_2nd.js. Each cube gets an atlas offset and
rotation from its original grid position; remote dynamic proxies use their stable
network identity. Local face coordinates keep the pattern attached when
voxels activate or rotate; static greedy meshes are not rebuilt for animation.
Material colors and black outlines remain intact, and fine patterns fade with
screen-space distance. Patterns are cosmetic and not synchronized over LAN.
Use `--no-voxel-ca` for the original plain surfaces. Shader/resource failures fall
back automatically; `FPS_VOXEL_CA_FALLBACK=1` exercises that fallback explicitly.
`tests/voxel_ca_test.c` compares GPU steps against a CPU reference, checks update
limits, sustained activity and resource reinitialization, exports eight seconds of
animation frames, and measures one/four-view rendering. The chunk-mesh regression
checks static/dynamic visual continuity and rotated sleeping cubes with the
simulation held fixed.

### Periodic arenas

Foundry Firefight and Crosscut Versus wrap horizontally in X/Z. Crossing an edge
continues into the opposite side with velocity intact; the floor and vertical
limits remain. Map geometry is unchanged. Crosscut's initial spawns use the
inward side of their existing screens to retain cover across the new sightlines.
Other maps, custom maps, Creative and Enemy Lab remain bounded.

Terrain, players, projectiles, grenades, tethered islands, AI distances, damage,
pickups, audio and revives share periodic coordinates. CPU and GPU physics use
the same seam rules. GPU wrapping uses two compute passes and existing buffers,
without additional readbacks. Connected objects move together; incompatible
glue loops spanning an entire world circumference are rejected.

Nearby images reuse the same meshes and simulation, with frustum/range culling.
Gray-blue fog fades from 24 to 56 world units, with distant factory silhouettes
drawn as sky scenery. The original generated space texture (glowing stars, blue nebulae and spiral
galaxies) spans the sky on all maps, drawn
once per viewport and anchored to viewing direction rather than player position.
It shares the cached texture with the original bounded-map ceiling.
The original fog bank and megastructure silhouettes stay visible around the
horizon, gradually giving way to stars high overhead. Stars remain continuous
across periodic boundaries;
the existing depth-aware fog still hides distant terrain. The first-person weapon
and HUD remain clear. Set
`FPS_BOUNDED_WORLD=1` before launching to restore the bounded arenas for comparison.
LAN protocol 13 adds absolute mouse aim; host and client need matching builds.

`tests/periodic_world_test.c` runs in `tools/validate_firefight.ps1` for CPU/GPU.
It checks seams/corners, collision-cache contact, rays, moving characters and
grenades, connected islands, non-aligned chunk ownership and destructive stress.
It exports center/edge/corner images and one/four-player previews to `artifacts/`,
and reports bounded/periodic render timings. Metal has matching compute code;
runtime validation requires macOS hardware.

`tests/night_sky_test.c` checks shader loading, visible stars at full/split viewport
sizes, translation invariance and cleanup, and captures both fogged arenas.

The generated sky also has occasional shooting stars: one varied event about every
five seconds, lasting 1.4 seconds with a long, bright blue-white trail and glowing head. All local
viewports share the same event, anchored overhead and blended into the horizon fog.

The HUD radar has a 256-pixel diameter (twice its previous size), capped to fit
small split-screen viewports. Weapon slots remain above it; detection range is unchanged.

Upgraded tether grabs cost 25 Matter on successful acquisition. Holding and
throwing are free; below 25 Matter, ordinary tether rules and range apply. The
upgrade remains owned until true death, and actor Matter-draining stays free.
At zero Matter, gun energy turns off and the world view dims and gently flickers;
the HUD, reticle, sword effects, and free tether remain readable.
Sword cuts now create detached, active debris instead of deleting terrain. Cut
contacts are deduplicated per wave, remain tetherable, and wake nearby supports
through the existing localized activation path.

Fire/trigger with the sword performs a 25-Matter energy slash. The melee button
always performs the ordinary free melee attack and harvests normally, even with
the sword equipped and zero Matter. Failed or cooldown-blocked slash attempts
spend nothing. Spending the last 25 Matter lets that slash finish.


### Weapon expansion visual lab

The Glob Gun, Black Hole Bomb, Glock, chimney Igloo Grenade, and DMR have cached
procedural models, materials, rigid animations, and reusable visual effects.
They are available in normal matches and the weapon lab. The standalone visual
sandbox remains useful for inspecting the models without gameplay simulation.

On Windows, with the existing raylib builds and GCC available:

```powershell
./tools/preview_weapon_expansion.ps1
./tools/preview_weapon_expansion.ps1 -Mode checks -Backend 33
./tools/preview_weapon_expansion.ps1 -Mode checks -Backend 43
./tools/preview_weapon_expansion.ps1 -Mode fallback
./tools/preview_weapon_expansion.ps1 -Mode capture
python tools/weapon_expansion_media.py
./tools/preview_weapon_expansion.ps1 -Mode benchmark -Output artifacts/weapon-expansion
```

The interactive lab uses **1–5/Tab** to select, **Space** to pause, **Left/Right**
to scrub, **R** to reset, **V** for camera views, **B** for bloom, **P** for depleted
power, **C** for the igloo cutaway, and **O** for an occluding wall. The DMR demo
uses a clear 2x world zoom with a fixed hand projection and pixel-sized HUD.
These timings and zoom values are preview settings, not gameplay tuning.

Captures go to `artifacts/weapon-expansion/rendered`: four model views, full and
quarter-size first-person views, four-player sheets, bloom-off/depleted/fallback
variants, igloo exterior/cutaway, 160 deterministic frames per item, five GIFs,
and a concept comparison sheet. The GIF packager requires Pillow. Generated
captures are ignored by Git and can be reproduced with the commands above.

Integration entry points are in `weapon_renderer.h`. New visual IDs are appended
at 9–13; the original IDs remain unchanged. `weapon_anchors` supplies local grip,
support and muzzle points for the five new kinds. `weapon_draw` accepts a supplied
world/held/thrown transform. Glob, gravity, construction, and impact interfaces
consume `WeaponEffect` samples; attachment transforms are composed by the caller.
Pass one sampled frame time to every viewport and both color/emission passes.
Effects own no simulation and allocate no meshes or entities during drawing.
The igloo is a cached exposed-face mesh with a continuous chimney flue; connected
cells are shared with gameplay and checked for connectivity. Activated stability
is covered by the CPU/GPU gameplay regression.

The renderer loads `weapon_glock.frag` and `weapon_effect.vert/.frag` alongside
the existing shaders. Existing Windows/Linux/macOS packaging copies the whole
shader directory. The visual lab checks geometry budgets, finite positions and
normals, mesh connectivity, depleted emission, wall occlusion, effect expiration,
and shutdown/reinitialization. Shader failure has a static vertex-color fallback.
Windows OpenGL 3.3 and 4.3 have been exercised; Linux/macOS execution is unverified.

The recorded Windows Quadro RTX 4000 preview benchmark uses three paired runs,
four 640×360 viewports, depth-aware bloom and GPU synchronization: effects add
**0.314 ms median / 0.196 ms aggregate p95** across 540 samples per condition.
Individual-run tail timings vary (one p95 increment reached 1.23 ms). Raw samples,
per-run statistics and validation results are in
`artifacts/weapon-expansion/benchmark.csv`, `benchmark.json`, and `validation.json`.
This measures the scripted visual effects, not gameplay physics.


### Weapon expansion gameplay

Foundry and Crosscut now have symmetric authored pickups for all five items.
Glob, Glock and DMR use the existing two-slot gun inventory. Empty slots fill on
contact; with two guns, hold X (keyboard B / second player Y) to replace the
selected gun. Duplicates stay on the ground. Guns and igloo supplies respawn in
30 seconds; DMR and gravity supplies take 60 seconds. Wave completion does not
restock the new supplies.

| Item | Initial gameplay tuning |
| --- | --- |
| Glob Gun | Full auto, 6 shots/s, 1 Matter/shot, 18 damage, 240 m range. Body hits block all Matter restoration for 5 seconds; further hits refresh the timer. |
| Glock | Semi-auto, up to 4 shots/s, 1 Matter/shot, 15 damage, 240 m range. Can execute exposed targets. |
| DMR | Semi-auto, 2.5 shots/s, 3 Matter/shot, 25 damage, 300 m range, clear-view 3x zoom. Four hits kill an unprotected 100-Matter target. Cuts one contacted voxel and stops; activates adjacent terrain and shares a quarter of normal tether impulse across nearby loose islands. |
| Black Hole Bomb | Regular minimum/bounce fuse, then a stationary 24 m field for 5 seconds. Pulls everyone, including its owner, with no direct damage. Pulled debris uses normal collision damage. Goliaths resist pull; Foundries are immovable. |
| Igloo Grenade | Deploys a connected 2 m voxel shelter, entrance facing the launch position, with an open square chimney. Reinforced shell persists until destroyed. Requires a supported footprint and clear shell/doorway; failed placement refunds one grenade to the same living player incarnation. |

Grenade counts are separate: up to two regular, two gravity and two igloo.
**D-pad Down / Tab / semicolon** cycles stocked types. Existing throw controls
remain **D-pad Up / C / period**. Last-use selection advances to another stocked
type. Adhesive upgrades affect regular grenades only. Downs and revives preserve
equipment; true death resets special supplies. Reviving clears Glob suppression.

Glob and Glock stop at armor/shields. A DMR hit on equipment removes the contacted
voxel without also damaging the actor behind it. All guns respect invulnerability,
Firefight friendly-fire rules and Foundry core vulnerability. Suppressed Matter
pickups remain available; mining still cuts terrain but awards no Matter.

Use `weaponlab` in the console, or `give glob`, `give glock`, `give dmr`,
`give gravity`, `give igloo` in an offline session. `help` lists these commands.
The world-builder pickup palette includes the five items. Enemy Lab's fixture
controls are unchanged; use Weapon Lab to test grenade cycling on a controller.

Gameplay is host authoritative. Protocol **24** requires matching builds.
Glob projectiles (128), splats (64), fields (4; one per owner including in-flight
reservations) and construction highlights (8) use fixed pools. Gravity admits
at most 256 terrain units per field and 32 units globally per frame. It preserves
foundation cells and batches localized activation. Igloo placement validates and
reserves the complete shell before committing; capacity failures do not consume
Matter or partially build shelters.

Run `tools/validate_weapon_expansion.ps1 -Backend 33` or `-Backend 43` for gameplay
and LAN checks; add `-Stress` for the four-player Foundry test. Gameplay screenshots
are written to `artifacts/expansion-gameplay-*.png` and stress screenshots to
`artifacts/expansion-four-*.png`. See `docs/weapon-expansion-validation.md` for the
measured costs and validation limits.

Railgun charging transfers up to 15 Matter from the bar into its capacitor over
0.65 seconds. Releasing early or canceling (switching, replacing, melee, or losing
focus) refunds the loaded amount, capped at the Matter bar maximum. A full charge
fires on release even if the remaining bar has been drained to zero, without a
second payment. Death discards the charge. The loaded railgun retains its glow.

The default voxel tether exchanges equal-and-opposite impulses with its human
holder. The player weighs sixteen standard voxels for this interaction: a loose
cube comes mainly toward you, while a heavy or anchored structure supports
rapid grappling. Shared corners retain the material mass of all their owning
cells, and the spring damps relative motion rather than world velocity. The
existing grab range, activation, face attachment and powered release remain.

Loose cubes retain normal ground braking. A heavy or fixed anchor uses finite
48 m/s² ground drag so it can overcome braking; there is no friction exemption
for standing with a loose cube. Grapple momentum carries through an airborne
release until landing restores walking brakes. Pull is limited to 120 m/s² player
acceleration, 240 m/s² free-group acceleration and 48 m/s relative closing speed.
Gold grabs and Matter-drain links do not grapple. Unaffordable gold grabs still
fall back to the free weak tether.

`tools/validate_tether_coupling.ps1 -Backend 43` runs movement, isolated physical
momentum, CPU comparison, forced GPU fallback, and host/client tests. Use
`-Backend 33` for the OpenGL 3.3 CPU build. Protocol **28** replicates target mass,
velocity and airborne carry; all LAN players require matching builds. See
[implementation and measured validation](docs/tether-coupling.md).

### Swimming mallard visual preview

`tools/preview_duck.ps1` opens the standalone low-poly mallard preview. Space
pauses, arrows scrub, M toggles swimming/idle, W toggles the floor wake, and R
restarts. The duck glides on a solid floor with folded wings, no visible feet,
a small paddling roll, counterbalanced head, and tail sway.

Four ambient mallards swim in the open perimeter spaces between repeated arenas
on Foundry Holdout and Crosscut. Their 24-metre-wide loops cross the periodic
seams smoothly; bounded maps keep the loops inside the walls.
Weapon/tether hits, explosions, player/enemy
contact, and moving debris make them disappear into a short puff of feathers.
They return after 90 seconds of gameplay; blocked respawn spots wait until clear.
They do not award points, drop equipment, or count toward Firefight waves.
Feathers are bounded cosmetic geometry, not dynamic voxel bodies. LAN state is
host authoritative; protocol **28** requires matching builds.

`tools/validate_ducks.ps1 -Backend 33` (or `43`) validates authored routes, hit
paths, cover occlusion, respawn timing, pause behavior, periodic seams, and network
state validation. Set `FPS_DUCK_LAN=host` / `client` when running the resulting
`.build/duck/gameplay-43.exe` to exercise real loopback late join, feather puffs,
and respawns on port 27946.

Run `tools/preview_duck.ps1 -Mode capture` to render four inspection views and
160 deterministic swimming frames under `artifacts/duck`. Then run
`python tools/duck_media.py` (requires Pillow) to create `mallard-swimming.gif`.
Use `-Mode checks` or `-Mode fallback` with `-Backend 33` / `43` for geometry,
occlusion, shader fallback, and resource lifecycle checks.

`duck_renderer.h` accepts a floor position, yaw, scale, speed, and caller-sampled
animation time. All 976 mesh triangles are cached once. Call `duck_draw_floor`
on an exposed flat surface for the optional soft shadow/wake, then `duck_draw`
for the opaque mallard. The renderer allocates no meshes per frame and does not
change simulation itself; `duck_gameplay.inc` supplies map behavior. Shader assets live in
`shaders/duck*`; missing shaders fall back to the vertex-colored duck and omit
the floor effect. Link `duck_renderer.c` with raylib to use it elsewhere.

### Foundry golem visual prototype

The complete design also has an offline physical fixture:
`--enemy-lab=golem`. Its 283 actual dynamic cells follow breakable skeleton
mounts, detach under damage/tether forces, and regenerate after obstructions
clear. See [physical golem controls and validation](docs/foundry-golem-physics.md).

`tools/preview_golem.ps1` opens the separate voxel golem animation lab: planted
walking/turning, slam, sweep, thrown forearm, limb-loss reactions, kneeling,
exposed reactor, and cyan regeneration. Tab selects a scenario; Space pauses;
arrows scrub; S shows the skeleton. This is presentation-only and does not replace
the existing Foundry fight. See [preview instructions](docs/foundry-golem-preview.md)
for captures, shader fallback, renderer integration, and measured cost.

The wave 12 golem crushes structure blocks and loose debris touching its body or
blocking its next step. If enclosed, it pushes through a route toward its target.
The arena floor, its own body, and held attack payloads are preserved.
