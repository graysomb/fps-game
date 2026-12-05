#!/bin/sh
set -eu

project_root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
raylib_source=${RAYLIB_SOURCE_DIR:-}
configuration=${1:-release}
architecture=${2:-native}
deployment_target=${MACOSX_DEPLOYMENT_TARGET:-12.0}

if [ -z "$raylib_source" ] || [ ! -d "$raylib_source/src" ]; then
    if [ -d "$project_root/.build/raylib-macos/src" ]; then
        raylib_source="$project_root/.build/raylib-macos"
    else
        echo "Set RAYLIB_SOURCE_DIR to a raylib source tree" >&2
        exit 2
    fi
fi
if [ "$configuration" != release ] && [ "$configuration" != debug ]; then
    echo "Usage: ./build-macos.sh [release|debug] [native|universal]" >&2
    exit 2
fi
if [ "$architecture" = universal ]; then
    arch_flags="-arch arm64 -arch x86_64"
elif [ "$architecture" = native ]; then
    arch_flags="-arch $(uname -m)"
else
    echo "Unknown architecture '$architecture' (expected native or universal)" >&2
    exit 2
fi

command -v xcrun >/dev/null 2>&1 || { echo "Install the Xcode command-line tools" >&2; exit 2; }
command -v clang >/dev/null 2>&1 || { echo "clang is required" >&2; exit 2; }
if command -v python3 >/dev/null 2>&1; then
    python3 "$project_root/tools/validate_gpu_layout.py"
fi

build_root="$project_root/.build"
bin_dir="$build_root/bin"
raylib_build="$build_root/raylib-macos"
app_dir="$build_root/FPS Game.app"
mkdir -p "$bin_dir" "$raylib_build" "$app_dir/Contents/MacOS" "$app_dir/Contents/Resources"

# Bundle a native CHIMERA library beside each game executable.
narrator_target="$build_root/narrator"
if [ "$architecture" = universal ]; then
    for target in aarch64-apple-darwin x86_64-apple-darwin; do
        rustup target add "$target"
        cargo build --locked --release --manifest-path "$project_root/narrator/Cargo.toml" --target-dir "$narrator_target" --target "$target"
    done
    lipo -create "$narrator_target/aarch64-apple-darwin/release/libfps_narrator.dylib" \
        "$narrator_target/x86_64-apple-darwin/release/libfps_narrator.dylib" -output "$bin_dir/libfps_narrator.dylib"
else
    cargo build --locked --release --manifest-path "$project_root/narrator/Cargo.toml" --target-dir "$narrator_target"
    cp "$narrator_target/release/libfps_narrator.dylib" "$bin_dir/"
fi
cp "$bin_dir/libfps_narrator.dylib" "$app_dir/Contents/MacOS/"

if [ ! -f "$raylib_build/src/Makefile" ]; then
    cp -R "$raylib_source/." "$raylib_build/"
fi

make -C "$raylib_build/src" clean PLATFORM=PLATFORM_DESKTOP GRAPHICS=GRAPHICS_API_OPENGL_33 RAYLIB_LIBTYPE=STATIC
make -C "$raylib_build/src" PLATFORM=PLATFORM_DESKTOP GRAPHICS=GRAPHICS_API_OPENGL_33 RAYLIB_LIBTYPE=STATIC \
    CUSTOM_CFLAGS="$arch_flags -mmacosx-version-min=$deployment_target"

if [ "$configuration" = debug ]; then
    opt_flags="-O0 -g"
else
    opt_flags="-O2 -DNDEBUG"
fi

frameworks="-framework Foundation -framework AppKit -framework IOKit -framework CoreVideo -framework CoreGraphics -framework QuartzCore -framework OpenGL -framework GameController"
common_flags="-std=c11 $opt_flags $arch_flags -mmacosx-version-min=$deployment_target -I$project_root -I$raylib_build/src -L$raylib_build/src -lraylib -pthread -lm $frameworks"
enet_sources="$project_root/net_protocol.c $project_root/net_transport.c $project_root/third_party/enet/callbacks.c $project_root/third_party/enet/compress.c $project_root/third_party/enet/host.c $project_root/third_party/enet/list.c $project_root/third_party/enet/packet.c $project_root/third_party/enet/peer.c $project_root/third_party/enet/protocol.c $project_root/third_party/enet/unix.c"
macos_gamepad_o="$raylib_build/macos_gamepad.o"
common_flags="$common_flags -I$project_root/third_party/enet/include"

# shellcheck disable=SC2086
clang -c -fobjc-arc $opt_flags $arch_flags -mmacosx-version-min="$deployment_target" \
    -I"$project_root" -I"$raylib_build/src" "$project_root/macos/macos_gamepad.m" -o "$macos_gamepad_o"

# shellcheck disable=SC2086
clang "$project_root/fps_ray.c" "$project_root/weapon_renderer.c" "$project_root/character_renderer.c" "$project_root/duck_renderer.c" "$project_root/physics_gpu_metal.m" "$macos_gamepad_o" $enet_sources -DFPS_GPU_METAL -o "$bin_dir/fps_ray_gpu" $common_flags -framework Metal
# shellcheck disable=SC2086
clang "$project_root/fps_ray.c" "$project_root/weapon_renderer.c" "$project_root/character_renderer.c" "$project_root/duck_renderer.c" "$macos_gamepad_o" $enet_sources -o "$bin_dir/fps_ray_cpu" $common_flags
# shellcheck disable=SC2086
clang "$project_root/fps_launcher.c" -std=c11 $opt_flags $arch_flags \
    -mmacosx-version-min="$deployment_target" -o "$bin_dir/fps_ray"

mkdir -p "$bin_dir/shaders/pbd"
if xcrun -sdk macosx metal -v >/dev/null 2>&1; then
    xcrun -sdk macosx metal -c "$project_root/shaders/pbd/pbd_pipeline.metal" \
        -o "$build_root/pbd_pipeline.air" -mmacosx-version-min="$deployment_target"
    xcrun -sdk macosx metallib "$build_root/pbd_pipeline.air" \
        -o "$bin_dir/shaders/pbd/pbd_pipeline.metallib"
elif [ -f "$project_root/shaders/pbd/pbd_pipeline.metallib" ]; then
    echo "Metal toolchain not installed; using precompiled shaders/pbd/pbd_pipeline.metallib"
    cp "$project_root/shaders/pbd/pbd_pipeline.metallib" "$bin_dir/shaders/pbd/pbd_pipeline.metallib"
fi
cp -R "$project_root/shaders/." "$bin_dir/shaders/"
mkdir -p "$bin_dir/assets"
cp -R "$project_root/assets/." "$bin_dir/assets/"
if [ -f "$project_root/game_song.mp3" ]; then
    cp "$project_root/game_song.mp3" "$bin_dir/game_song.mp3"
fi

cp "$bin_dir/fps_ray" "$bin_dir/fps_ray_gpu" "$bin_dir/fps_ray_cpu" "$app_dir/Contents/MacOS/"
cp "$project_root/macos/Info.plist" "$app_dir/Contents/Info.plist"
mkdir -p "$app_dir/Contents/Resources/shaders"
cp -R "$bin_dir/shaders/." "$app_dir/Contents/Resources/shaders/"
mkdir -p "$app_dir/Contents/Resources/assets" "$app_dir/Contents/MacOS/assets"
cp -R "$bin_dir/assets/." "$app_dir/Contents/Resources/assets/"
cp -R "$bin_dir/assets/." "$app_dir/Contents/MacOS/assets/"
if [ -f "$project_root/game_song.mp3" ]; then
    cp "$project_root/game_song.mp3" "$app_dir/Contents/Resources/game_song.mp3"
    cp "$project_root/game_song.mp3" "$app_dir/Contents/MacOS/game_song.mp3"
fi
rm -rf "$app_dir/Contents/MacOS/debug-artifacts"
codesign --force --deep --sign - "$app_dir"
ditto -c -k --keepParent "$app_dir" "$build_root/FPS_Game_macOS.zip"

echo "Built $architecture macOS binaries in $bin_dir"
echo "Built app bundle at $app_dir"
echo "Packaged distribution zip at $build_root/FPS_Game_macOS.zip"
