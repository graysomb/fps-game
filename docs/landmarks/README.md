# Walk the landmarks

From the main menu, open **Creative editor**, choose **Walk a landmark**, and select a building. Walk through the entrance using your usual movement controls. Press **F10** or **Back + Start** to return to the picker. The 41 m bridge has a 6 m central arch and six smaller openings under its approaches. Together, 23 m of its length are clear at ground level across the full deck width. Use jump to climb to the deck.

Each landmark is twice its original width, height and depth. The map still uses 0.5 m voxels. The finer geometry includes a riveted bridge truss, a ribbed dome with a copper lantern, a timber-framed gable roof and recessed courses on the pyramid.

[Watch all ten activation GIFs](animations/index.html). The first simulated second plays at one-third speed.

| Landmark | Concept | Ten seconds after activation |
|---|---|---|
| [Castle GIF](animations/castle.gif) | [![Castle concept](concepts/castle.jpg)](concepts/castle.jpg) | [![Castle in the physics test](captures/castle.jpg)](captures/castle.jpg) |
| [Bridge GIF](animations/bridge.gif) | [![Bridge concept](concepts/bridge.jpg)](concepts/bridge.jpg) | [![Bridge in the physics test](captures/bridge.jpg)](captures/bridge.jpg) |
| [Skyscraper GIF](animations/skyscraper.gif) | [![Skyscraper concept](concepts/skyscraper.jpg)](concepts/skyscraper.jpg) | [![Skyscraper in the physics test](captures/skyscraper.jpg)](captures/skyscraper.jpg) |
| [House GIF](animations/house.gif) | [![House concept](concepts/house.jpg)](concepts/house.jpg) | [![House in the physics test](captures/house.jpg)](captures/house.jpg) |
| [Dome GIF](animations/dome.gif) | [![Dome concept](concepts/dome.jpg)](concepts/dome.jpg) | [![Dome in the physics test](captures/dome.jpg)](captures/dome.jpg) |
| [Pantheon GIF](animations/pantheon.gif) | [![Pantheon concept](concepts/pantheon.jpg)](concepts/pantheon.jpg) | [![Pantheon in the physics test](captures/pantheon.jpg)](captures/pantheon.jpg) |
| [Aqueduct GIF](animations/aqueduct.gif) | [![Aqueduct concept](concepts/aqueduct.jpg)](concepts/aqueduct.jpg) | [![Aqueduct in the physics test](captures/aqueduct.jpg)](captures/aqueduct.jpg) |
| [Spire GIF](animations/spire.gif) | [![Spire concept](concepts/spire.jpg)](concepts/spire.jpg) | [![Spire in the physics test](captures/spire.jpg)](captures/spire.jpg) |
| [Colossus GIF](animations/colossus.gif) | [![Colossus concept](concepts/colossus.jpg)](concepts/colossus.jpg) | [![Colossus in the physics test](captures/colossus.jpg)](captures/colossus.jpg) |
| [Pyramid GIF](animations/pyramid.gif) | [![Pyramid concept](concepts/pyramid.jpg)](concepts/pyramid.jpg) | [![Pyramid in the physics test](captures/pyramid.jpg)](captures/pyramid.jpg) |

## The Spillway Firefight arena

Choose **Firefight → New Game**, open the map library with **Tab** or the controller’s top face button, select **The Spillway**, and ready up. Previous Seven Arches checkpoints load this arena.

The crest road crosses the gorge 10 m above its bed. Bank stairs lead down to a second crossing at 4 m and a maintenance gallery cut into the west cliff. Three outlets feed the current below. A fall into the water costs a team life in co-op when one is available.

The blue-gray ribs in the crest arches, the service bridge girders and piles, and the cores of the dam outlets use the **Structural** voxel material. It retains its finest-cell shape stiffness when AMR coarsens a region. The service bridge has a broad maintenance landing on a riverbed pier, with an expansion joint at each end. To place Structural voxels in Creative, select the voxel tool and choose **Structural** under Material.

![The Spillway in the game](seven-arches.jpg)

[Original Spillway concept](concepts/seven-arches-spillway.png)

## What passed

The ten maps contain 36,437 cells, up from 4,543. Each map runs for 600 fixed steps (ten seconds) on both Metal and single-threaded CPU. The harness releases every authored cell through gameplay activation and counts broken cell constraints, AMR parent constraints and glued faces cumulatively. It walks the player route before release and at the end of the simulation. On the bridge it also walks and jumps the 46 m approach, deck and descent.

The larger structures flex under gravity. The harness records each cell’s greatest displacement and checks whether the building settles. It requires at least 85% of authored height to remain and limits each cell’s motion during the final second to 0.125 m from its position at the start of that second. The original tests used a 0.5 m cap on peak displacement throughout activation.

All twenty release runs finished with zero breaks and walkable routes. The regular voxel solver handled every building under the default AMR admission rules. The largest transient displacement was 1.75 m on the bridge.

[Per-building dimensions and physics measurements](stability.json)

## Why the landmarks use fixed-scale physics

Gameplay tries to build one AMR body per connected group of active, glued cells. A body can span 32 cells (16 m) on each axis. The bridge spans 82 cells, the aqueduct 70, and the spire 36. They exceed that limit. Gameplay falls back for the whole group.

The other seven landmarks fit. In each one, the AMR builder finds two separate physics particles at one rest-grid corner. The regular solver can represent both, while the AMR lattice stores one particle per vertex. It rejects the group to preserve its connectivity. Empty cells and hollow interiors are supported. Set `FPS_AMR_BODY_DIAGNOSTICS=1` when running the checks to see the first rejected vertex or extent.

## Repeat the stability checks

Run the game executable against all ten scenarios from the repository root. The runner creates a fresh directory with a JSON report, game log and frame captures for each building.

```sh
python3 tools/check_landmarks.py ".build/FPS Game.app/Contents/MacOS/fps_ray_gpu"
```

Use `--only bridge` to check one design. Use `--backend cpu-st` for the single-threaded CPU solver.
