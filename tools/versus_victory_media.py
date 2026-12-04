"""Assemble VSWIN_CAPTURE PNGs from the production celebration harness."""
from pathlib import Path
from PIL import Image

folder = Path('artifacts/versus-victory')
frames = []
for path in sorted(folder.glob('frame-*.png')):
    with Image.open(path) as source:
        frames.append(source.convert('RGB').quantize(colors=128))
if len(frames) != 200:
    raise SystemExit(f'Expected 200 frames, found {len(frames)}. Run VSWIN_CAPTURE=1 first.')
frames[0].save(folder / 'celebration-surface.gif', save_all=True, append_images=frames[1:], duration=50, loop=0, disposal=2)
print(folder / 'celebration-surface.gif')
