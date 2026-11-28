#!/bin/bash
# Build the same match tests against this checkout or a reference engine.
# Pass material as the third argument to build the AMR material regression.
# RAYLIB_SRC must contain libraylib.a, raylib.h and the raylib internal headers.
set -euo pipefail
tests=$(cd "$(dirname "$0")" && pwd)
engine=$(cd "${1:-$tests/..}" && pwd)
mkdir -p "${2:-$engine/.build/match-tests}"
out=$(cd "${2:-$engine/.build/match-tests}" && pwd)
ray=${RAYLIB_SRC:-$engine/.build/raylib-macos/src}
if [[ ! -f "$ray/libraylib.a" ]]; then
    echo "Set RAYLIB_SRC to the built raylib src directory." >&2
    exit 2
fi
ray=$(cd "$ray" && pwd)
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
cp "$tests"/match_*_amr.c "$tests/match_amr_fixture.h" "$stage/"
cd "$engine"
flags=(-std=c11 -O2 -g -DFPS_GPU_METAL -mmacosx-version-min=13.0 -I"$engine/tests" -I. -I"$ray" -Ithird_party/enet/include)
frameworks=(-framework Foundation -framework AppKit -framework IOKit -framework CoreVideo -framework CoreGraphics -framework QuartzCore -framework OpenGL -framework GameController -framework Metal)
clang "${flags[@]}" -fobjc-arc -c macos/macos_gamepad.m -o "$stage/gamepad.o"
modes=("${@:3}")
if (( ${#modes[@]} == 0 )); then modes=(firefight versus lan); fi
for mode in "${modes[@]}"; do
    case "$mode" in
        firefight|versus|lan) source="$stage/match_${mode}_amr.c" ;;
        material)
            source="$stage/amr_material_test.c"
            cp "$tests/amr_material_test.c" "$source"
            ;;
        *) echo "Unknown mode $mode" >&2; exit 2 ;;
    esac
    clang "${flags[@]}" "$source" weapon_renderer.c character_renderer.c duck_renderer.c physics_gpu_metal.m "$stage/gamepad.o" net_protocol.c net_transport.c third_party/enet/{callbacks,compress,host,list,packet,peer,protocol,unix}.c "$ray/libraylib.a" -pthread -lm "${frameworks[@]}" -o "$out/$mode"
done
