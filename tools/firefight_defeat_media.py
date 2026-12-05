"""Assemble deterministic captures of the production Firefight defeat renderer."""
from pathlib import Path
from PIL import Image

folder = Path("artifacts/firefight-defeat")
paths = sorted(folder.glob("frame-*.png"))
if len(paths) != 200:
    raise SystemExit("Run tools/test_firefight_defeat.ps1 -Run -Capture first (200 frames required).")
frames = []
for path in paths:
    with Image.open(path) as source:
        frames.append(source.convert("RGB").quantize(colors=128))
frames[0].save(folder / "defeat.gif", save_all=True, append_images=frames[1:],
               duration=50, loop=0, disposal=2)
names = ["standing", "flattening", "flat", "erasing", "zeros", "empty"]
sheet = Image.new("RGB", (1280, 1080))
for index, name in enumerate(names):
    with Image.open(folder / f"{name}.png") as source:
        sheet.paste(source.resize((640, 360)), ((index % 2) * 640, (index // 2) * 360))
sheet.save(folder / "sequence.png")
print(folder / "defeat.gif")
