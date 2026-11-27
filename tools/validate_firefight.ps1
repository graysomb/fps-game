param([switch]$Gpu)
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
Push-Location $root
try {
    $raylib = if ($Gpu) { '.build/raylib-gl43/src' } else { '.build/raylib-gl33/src' }
    $variant = if ($Gpu) { 'gpu' } else { 'cpu' }
    $sources = @('weapon_renderer.c','character_renderer.c','duck_renderer.c','net_protocol.c','net_transport.c')
    $sources += @('callbacks','compress','host','list','packet','peer','protocol','win32') | ForEach-Object { "third_party/enet/$_.c" }
    $flags = @('-std=c11','-O1','-g',"-I$raylib",'-Ithird_party/enet/include',"-L$raylib",'-lraylib','-lopengl32','-lgdi32','-lwinmm','-lws2_32','-lpthread','-lm')
    if ($Gpu) { $flags += '-DGRAPHICS_API_OPENGL_43' }
    & gcc tests/firefight_rules_test.c -std=c11 -o .build/firefight_rules_test.exe
    if ($LASTEXITCODE -ne 0) { throw 'Rules build failed' }
    & .build/firefight_rules_test.exe
    if ($LASTEXITCODE -ne 0) { throw 'Rules test failed' }
    & gcc tests/firefight_integration.c @sources @flags -o ".build/firefight_integration_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Integration build failed' }
    $backend = if ($Gpu) { 'gpu' } else { 'cpu-mt' }
    & gcc tests/grenade_selection_test.c @sources @flags -o ".build/grenade_selection_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Grenade selection build failed' }
    & ".build/grenade_selection_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Grenade selection checks failed' }
    & gcc tests/firefight_cache_test.c @sources @flags -o ".build/firefight_cache_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Cache build failed' }
    & ".build/firefight_cache_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Cache and drop checks failed' }
    & gcc tests/firefight_sticky_drop_test.c @sources @flags -o ".build/firefight_sticky_drop_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Sticky drop build failed' }
    & ".build/firefight_sticky_drop_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Sticky death-drop checks failed' }
    & gcc tests/firefight_save_test.c @sources @flags -o ".build/firefight_save_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Save build failed' }
    & ".build/firefight_save_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Save checks failed' }
    & ".build/firefight_save_$variant.exe" --read
    if ($LASTEXITCODE -ne 0) { throw 'Cross-process Continue failed' }
    & gcc tests/firefight_progression_test.c @sources @flags -o ".build/firefight_progression_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Progression build failed' }
    & ".build/firefight_progression_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Progression checks failed' }
    & gcc tests/camp_test.c @sources @flags -o ".build/camp_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Camp build failed' }
    & ".build/camp_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Camp checks failed' }
    & gcc tests/combat_feedback_test.c @sources @flags -o ".build/combat_feedback_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Combat feedback build failed' }
    & ".build/combat_feedback_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Combat feedback regression failed' }
    & gcc tests/playtest_fixes_test.c @sources @flags -o ".build/playtest_fixes_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Playtest fixes build failed' }
    & ".build/playtest_fixes_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Playtest fixes regression failed' }
    & gcc tests/menu_preview.c @sources @flags -o ".build/menu_preview_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Menu preview build failed' }
    & ".build/menu_preview_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Menu preview regression failed' }
    & gcc tests/mouse_input_test.c @sources @flags -o ".build/mouse_input_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Mouse input build failed' }
    & ".build/mouse_input_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Mouse input regression failed' }
    & gcc tests/tether_drain_test.c @sources @flags -o ".build/tether_drain_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Tether drain build failed' }
    & ".build/tether_drain_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Tether drain regression failed' }
    & gcc tests/ai_combat_test.c @sources @flags -o ".build/ai_combat_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'AI combat build failed' }
    & ".build/ai_combat_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'AI combat regression failed' }
    & gcc tests/foundry_traps_test.c @sources @flags -o ".build/foundry_traps_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Foundry traps build failed' }
    & ".build/foundry_traps_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Foundry traps regression failed' }
    & gcc tests/launcher_recycling_test.c @sources @flags -o ".build/launcher_recycling_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Launcher recycling build failed' }
    & ".build/launcher_recycling_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Launcher recycling regression failed' }
    & gcc tests/static_cache_test.c @sources @flags -o ".build/static_cache_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Static cache build failed' }
    & ".build/static_cache_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Static cache regression failed' }
    & gcc tests/activation_batch_test.c @sources @flags -o ".build/activation_batch_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Activation batching build failed' }
    & ".build/activation_batch_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Activation batching regression failed' }
    & gcc tests/chunk_mesh_test.c @sources @flags -o ".build/chunk_mesh_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Chunk mesh build failed' }
    & ".build/chunk_mesh_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Chunk mesh regression failed' }
    & gcc tests/voxel_ca_test.c @sources @flags -o ".build/voxel_ca_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Voxel CA build failed' }
    & ".build/voxel_ca_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Voxel CA regression failed' }
    & gcc tests/chunk_regeneration_test.c @sources @flags -o ".build/chunk_regeneration_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Chunk regeneration build failed' }
    & ".build/chunk_regeneration_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Chunk regeneration regression failed' }
    & gcc tests/night_sky_test.c @sources @flags -o ".build/night_sky_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Night sky build failed' }
    & ".build/night_sky_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Night sky regression failed' }
    & gcc tests/amr_aperture_test.c @sources @flags -o ".build/amr_aperture_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'AMR aperture build failed' }
    & ".build/amr_aperture_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'AMR aperture collision regression failed' }
    & gcc tests/periodic_world_test.c @sources @flags -o ".build/periodic_world_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Periodic world build failed' }
    & ".build/periodic_world_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Periodic world regression failed' }
    & ".build/firefight_integration_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Integration test failed' }
    & gcc tests/firefight_playtest.c @sources @flags -o ".build/firefight_playtest_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Playtest regression build failed' }
    & ".build/firefight_playtest_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Playtest regression failed' }
    & gcc tests/combat_clarity_test.c @sources @flags -o ".build/combat_clarity_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Combat clarity build failed' }
    & ".build/combat_clarity_$variant.exe" "--physics=$backend"
    if ($LASTEXITCODE -ne 0) { throw 'Combat clarity regression failed' }
    & gcc tests/combat_clarity_lan.c @sources @flags -o ".build/combat_clarity_lan_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'LAN regression build failed' }
    $lanHost = Start-Process -FilePath (Join-Path $root ".build/combat_clarity_lan_$variant.exe") -ArgumentList 'host' -WindowStyle Hidden -PassThru -RedirectStandardOutput ".build/clarity-lan-host-$variant.log" -RedirectStandardError ".build/clarity-lan-host-$variant.err"
    $null = $lanHost.Handle # Retain the process handle so Windows PowerShell can read ExitCode after exit.
    & ".build/combat_clarity_lan_$variant.exe" client
    $clientExit = $LASTEXITCODE
    $lanHost.WaitForExit()
    if ($clientExit -ne 0 -or $lanHost.ExitCode -ne 0) { throw 'LAN regression failed' }
    & gcc tests/firefight_progression_lan.c @sources @flags -o ".build/firefight_progression_lan_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Progression LAN build failed' }
    foreach ($joinMode in @('host','late-host')) {
    $progressionHost = Start-Process -FilePath (Join-Path $root ".build/firefight_progression_lan_$variant.exe") -ArgumentList $joinMode -WorkingDirectory $root -WindowStyle Hidden -PassThru
    $null = $progressionHost.Handle
    & ".build/firefight_progression_lan_$variant.exe" client
    $progressionClientExit = $LASTEXITCODE
    $progressionHost.WaitForExit()
    if ($progressionClientExit -ne 0 -or $progressionHost.ExitCode -ne 0) { throw 'Progression LAN checks failed' }
    }
    $gameDir = '.build/couch'
    New-Item -ItemType Directory -Force -Path $gameDir | Out-Null
    Copy-Item -LiteralPath shaders -Destination $gameDir -Recurse -Force
    Copy-Item -LiteralPath '.build/bin/libwinpthread-1.dll' -Destination $gameDir -Force
    Copy-Item -LiteralPath 'game_song.mp3' -Destination $gameDir -Force
    & gcc fps_ray.c @sources @flags -o "$gameDir/fps_ray_$variant.exe"
    if ($LASTEXITCODE -ne 0) { throw 'Game build failed' }
    & "$gameDir/fps_ray_$variant.exe" "--physics=$backend" --enemy-smoke=all
    if ($LASTEXITCODE -ne 0) { throw 'Enemy behavior tests failed' }
} finally { Pop-Location }
