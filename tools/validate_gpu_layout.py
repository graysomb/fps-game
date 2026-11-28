#!/usr/bin/env python3
"""Fail when the C, GLSL, and Metal pipeline modes/buffer slots drift apart."""

import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]


def constants(path: pathlib.Path, pattern: str) -> dict[str, int]:
    text = path.read_text(encoding="utf-8")
    return {name: int(value) for name, value in re.findall(pattern, text)}


layout = constants(ROOT / "physics_gpu_layout.h", r"GPU_MODE_([A-Z_]+)\s*=\s*(\d+)")
glsl = constants(ROOT / "shaders/pbd/pbd_pipeline.comp", r"const int MODE_([A-Z_]+)\s*=\s*(\d+)")
metal = constants(ROOT / "shaders/pbd/pbd_pipeline.metal", r"constant int MODE_([A-Z_]+)\s*=\s*(\d+)")
control = constants(ROOT / "physics_gpu_layout.h", r"FPS_GPU_CONTROL_([A-Z_]+)\s*=\s*(\d+)")

errors: list[str] = []
if len(set(layout.values())) != len(layout):
    errors.append("Multiple GPU pipeline modes share an ID")
for shader_name, shader in (("GLSL", glsl), ("Metal", metal)):
    if shader != layout:
        missing = sorted(set(layout) - set(shader))
        extra = sorted(set(shader) - set(layout))
        wrong = sorted(name for name in set(layout) & set(shader) if layout[name] != shader[name])
        errors.append(f"{shader_name} modes differ: missing={missing} extra={extra} wrong={wrong}")

for shader_name, path, pattern in (
    ("GLSL", ROOT / "shaders/pbd/pbd_pipeline.comp", r"const int CONTROL_FLAG_([A-Z_]+)\s*=\s*(\d+)"),
    ("Metal", ROOT / "shaders/pbd/pbd_pipeline.metal", r"constant int CONTROL_FLAG_([A-Z_]+)\s*=\s*(\d+)"),
):
    shader_flags = constants(path, pattern)
    if shader_flags != control:
        errors.append(f"{shader_name} control flags differ: C={control} shader={shader_flags}")

glsl_text = (ROOT / "shaders/pbd/pbd_pipeline.comp").read_text(encoding="utf-8")
metal_text = (ROOT / "shaders/pbd/pbd_pipeline.metal").read_text(encoding="utf-8")
glsl_slots = {int(value) for value in re.findall(r"binding\s*=\s*(\d+)", glsl_text)}
metal_slots = {int(value) for value in re.findall(r"\[\[buffer\((\d+)\)\]\]", metal_text)}
buffer_count_match = re.search(r"FPS_GPU_BUFFER_COUNT\s*=\s*(\d+)",
                               (ROOT / "physics_gpu_layout.h").read_text(encoding="utf-8"))
if buffer_count_match is None:
    errors.append("C GPU buffer count is missing")
expected_slots = set(range(int(buffer_count_match.group(1)))) if buffer_count_match else set()
if glsl_slots != expected_slots:
    errors.append(f"GLSL buffer slots differ: {sorted(glsl_slots)}")
if not expected_slots.issubset(metal_slots):
    errors.append(f"Metal buffer slots differ: {sorted(metal_slots)}")
if buffer_count_match and int(buffer_count_match.group(1)) not in metal_slots:
    errors.append("Metal uniform slot does not follow GPU buffers")

amr_c = constants(ROOT / "physics_gpu_common.inc", r"GPU_AMR_META_([A-Z_]+)\s*=\s*(\d+)")
amr_glsl = constants(ROOT / "shaders/pbd/pbd_pipeline.comp", r"const uint AMR_([A-Z_]+)\s*=\s*(\d+)u")
amr_metal = constants(ROOT / "shaders/pbd/pbd_pipeline.metal", r"constant uint AMR_([A-Z_]+)\s*=\s*(\d+)u")
for name, c_name in (("OCCUPANCY_SHIFT", "OCCUPANCY_SHIFT"),
                     ("REAL_MASK_SHIFT", "REAL_MASK_SHIFT")):
    expected = amr_c.get(c_name)
    if expected is None or amr_glsl.get(name) != expected or amr_metal.get(name) != expected:
        errors.append(f"AMR metadata {name} differs: C={expected} GLSL={amr_glsl.get(name)} Metal={amr_metal.get(name)}")

for path, pattern in (
    ("physics_gpu_common.inc", r"GPU_AMR_META_([A-Z_]+)\s*=\s*1u\s*<<\s*(\d+)"),
    ("shaders/pbd/pbd_pipeline.comp", r"const uint AMR_([A-Z_]+)\s*=\s*1u\s*<<\s*(\d+)"),
    ("shaders/pbd/pbd_pipeline.metal", r"constant uint AMR_([A-Z_]+)\s*=\s*1u\s*<<\s*(\d+)"),
):
    flags = constants(ROOT / path, pattern)
    for name, shift in (("FORCE_REFINED", 10), ("PARTIAL_EMBEDDED", 11),
                        ("REFINEMENT_FLOOR", 12), ("BODY_MEMBER", 13),
                        ("STRUCTURAL", 14), ("MIXED", 15)):
        if flags.get(name) != shift:
            errors.append(f"{path} AMR metadata {name} must occupy bit {shift}")

for mode in sorted(set(layout) - {"SCENE_COLLISIONS"}):
    if glsl_text.count(f"MODE_{mode}") < 2:
        errors.append(f"GLSL does not dispatch MODE_{mode}")
    if metal_text.count(f"MODE_{mode}") < 2:
        errors.append(f"Metal does not dispatch MODE_{mode}")

common_text = (ROOT / "physics_gpu_common.inc").read_text(encoding="utf-8")
if "gpu_dispatch_indirect_offset(GPU_MODE_VGS, 52)" not in common_text:
    errors.append("resident VGS indirect offset changed from byte 52")
if "dispatchArgs[13]" not in glsl_text or "dispatchArgs[13]" not in metal_text:
    errors.append("shader resident VGS indirect slot changed from dispatchArgs[13]")

# Combatant capacity is separate from the four local/network seats. Check both
# uniform array declarations and the gold-tether offset/settling sentinel.
c_uniforms = (ROOT / "physics_gpu_metal.h").read_text(encoding="utf-8")
game_text = (ROOT / "fps_ray.c").read_text(encoding="utf-8")
capacity = re.search(r"^\s*#define\s+MAX_COMBATANTS\s+(\d+)\s*$", game_text, re.MULTILINE)
if capacity is None or int(capacity.group(1)) <= 0:
    print("Cannot determine positive MAX_COMBATANTS from fps_ray.c", file=sys.stderr)
    raise SystemExit(1)
combatants = int(capacity.group(1))
# Twelve 32-bit integers, twenty scalar words, and three arrays of combatant float4s.
uniform_size = 12 * 4 + 20 * 4 + 3 * combatants * 16
for name, source, struct in (
    ("C", c_uniforms, "FpsGpuUniforms"),
    ("Metal", metal_text, "GpuUniforms"),
):
    assertion = re.search(rf"sizeof\({struct}\)\s*==\s*(\d+)", source)
    if assertion is None or int(assertion.group(1)) != uniform_size:
        errors.append(f"{name} uniform size assertion must be {uniform_size} bytes")

for name, source, declarations in (
    ("GLSL", glsl_text, ("uPlayerExtents", "uPlayerPosHalf", "uTetherTarget")),
    ("Metal", metal_text, ("player_extents", "players", "tether_targets")),
    ("C", c_uniforms, ("player_extents", "players", "tether_targets")),
):
    for declaration in declarations:
        dimensions = rf"\s*\[\s*{combatants}\s*\]"
        if name == "C":
            dimensions += r"\s*\[\s*4\s*\]"
        if re.search(rf"\b{declaration}{dimensions}\s*;", source) is None:
            suffix = "[4]" if name == "C" else ""
            errors.append(f"{name} missing combatant uniform {declaration}[{combatants}]{suffix}")
for name, source in (("GLSL", glsl_text), ("Metal", metal_text)):
    if re.search(rf"\bowner\s*>=\s*{combatants}\s*\?\s*owner\s*-\s*{combatants}\s*:", source) is None:
        errors.append(f"{name} gold tether offset must be {combatants}")

if errors:
    print("\n".join(errors), file=sys.stderr)
    raise SystemExit(1)
print("GPU layout validation passed")
