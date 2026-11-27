# Walk the landmarks

From the main menu, open **Creative editor**, choose **Walk a landmark**, and select a building. Walk through the entrance using your usual movement controls. Press **F10** or **Back + Start** to return to the picker. The bridge has a ground passage and stairs on both banks. Use jump to climb to the deck.

| Landmark | Concept | Ten seconds after activation |
|---|---|---|
| Castle | [![Castle concept](concepts/castle.jpg)](concepts/castle.jpg) | [![Castle in the physics test](captures/castle.jpg)](captures/castle.jpg) |
| Bridge | [![Bridge concept](concepts/bridge.jpg)](concepts/bridge.jpg) | [![Bridge in the physics test](captures/bridge.jpg)](captures/bridge.jpg) |
| Skyscraper | [![Skyscraper concept](concepts/skyscraper.jpg)](concepts/skyscraper.jpg) | [![Skyscraper in the physics test](captures/skyscraper.jpg)](captures/skyscraper.jpg) |
| House | [![House concept](concepts/house.jpg)](concepts/house.jpg) | [![House in the physics test](captures/house.jpg)](captures/house.jpg) |
| Dome | [![Dome concept](concepts/dome.jpg)](concepts/dome.jpg) | [![Dome in the physics test](captures/dome.jpg)](captures/dome.jpg) |
| Pantheon | [![Pantheon concept](concepts/pantheon.jpg)](concepts/pantheon.jpg) | [![Pantheon in the physics test](captures/pantheon.jpg)](captures/pantheon.jpg) |
| Aqueduct | [![Aqueduct concept](concepts/aqueduct.jpg)](concepts/aqueduct.jpg) | [![Aqueduct in the physics test](captures/aqueduct.jpg)](captures/aqueduct.jpg) |
| Spire | [![Spire concept](concepts/spire.jpg)](concepts/spire.jpg) | [![Spire in the physics test](captures/spire.jpg)](captures/spire.jpg) |
| Colossus | [![Colossus concept](concepts/colossus.jpg)](concepts/colossus.jpg) | [![Colossus in the physics test](captures/colossus.jpg)](captures/colossus.jpg) |
| Pyramid | [![Pyramid concept](concepts/pyramid.jpg)](concepts/pyramid.jpg) | [![Pyramid in the physics test](captures/pyramid.jpg)](captures/pyramid.jpg) |

## What passed

The native macOS release activated all 4,543 cells across the ten maps. Each map ran for 600 fixed steps, or ten simulated seconds, on both Metal and single-threaded CPU. The test counts broken cell constraints, AMR parent constraints and glued faces cumulatively. All twenty runs recorded zero breaks. It also checks every cell before and after sleep processing and walks the player route at the beginning and end.

Metal kept every design awake through step 600. On CPU the buildings settled and returned to static after 25 to 56 awake frames. The largest cell displacement was 0.486 m on the bridge. Its deck supported a 23 m crossing after activation. All ten selected designs used the regular fixed-scale voxel solver under the default gameplay admission rules. [Per-building measurements](stability.json)

The first castle and skyscraper fractured in their second Metal frame. The first Pantheon fractured in its first frame. The revisions shortened the castle walls, braced the tower and deepened the portico piers. The aqueduct gained wider piers, the house gained roof support, and the pyramid gained bonded, chamfered terraces.

## Repeat the stability checks

Run the game executable against all ten scenarios from the repository root. The runner creates a fresh directory with a JSON report, game log and frame captures for each building.

```sh
python3 tools/check_landmarks.py ".build/FPS Game.app/Contents/MacOS/fps_ray_gpu"
```

Use `--only bridge` to check one design. Use `--backend cpu-st` for the single-threaded CPU solver.
