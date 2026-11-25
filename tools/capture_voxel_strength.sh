#!/bin/sh
# Run from the repository root with a compiled tests/voxel_strength_demo binary.
set -eu
demo=${1:?Pass the voxel_strength_demo binary}
out=${2:-artifacts/voxel-strength}
frames=$(mktemp -d)
trap 'rm -rf "$frames"' EXIT
mkdir -p "$out"
for scene in load rocket; do
    for tier in 2 0 1; do
        mkdir "$frames/$scene-$tier"
        STRENGTH_SCENE="$scene" STRENGTH_TIER="$tier" STRENGTH_FRAMES="$frames/$scene-$tier" "$demo" --physics=cpu-st
    done
    ffmpeg -v error -y \
        -framerate 20 -i "$frames/$scene-2/frame-%03d.png" \
        -framerate 20 -i "$frames/$scene-0/frame-%03d.png" \
        -framerate 20 -i "$frames/$scene-1/frame-%03d.png" \
        -filter_complex 'hstack=inputs=3,split[a][b];[a]palettegen=reserve_transparent=0[p];[b][p]paletteuse=dither=bayer:bayer_scale=4' \
        -loop 0 "$out/$scene.gif"
done
