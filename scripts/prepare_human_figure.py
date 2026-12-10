# -*- coding: utf-8 -*-
"""Crop the user-provided central anatomical figure on the authorized server."""
from pathlib import Path
import json
from PIL import Image, ImageEnhance, ImageFilter

src = Path('/mnt/storage/bzhang/morphgen/references/human_beauty_reference.png')
out = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/assets/human_anatomy_glow.png')
out.parent.mkdir(parents=True, exist_ok=True)
im = Image.open(src).convert('RGB')
assert im.size == (1080, 563), im.size
crop_box = (350, 55, 700, 545)  # central human with clean surround for transparent feathering
fig = im.crop(crop_box)
# Cover the small lower-right source watermark with adjacent empty background.
fig.paste(fig.crop((240, 420, 290, 490)), (300, 420))
fig = fig.resize((fig.width * 2, fig.height * 2), Image.Resampling.LANCZOS)
fig = ImageEnhance.Contrast(fig).enhance(1.06)
fig = ImageEnhance.Color(fig).enhance(1.10)
fig = fig.filter(ImageFilter.UnsharpMask(radius=1.2, percent=70, threshold=3))
fig = fig.convert('RGBA')
# Smooth alpha feathering removes the rectangular crop without clipping the anatomy.
def smoothstep(value):
    value = max(0.0, min(1.0, value))
    return value * value * (3.0 - 2.0 * value)

alpha = Image.new('L', fig.size)
pixels = []
for y in range(fig.height):
    vertical = min(y / (fig.height * 0.03), (fig.height - 1 - y) / (fig.height * 0.01), 1.0)
    for x in range(fig.width):
        horizontal = min(x / (fig.width * 0.12), (fig.width - 1 - x) / (fig.width * 0.12), 1.0)
        pixels.append(round(255 * smoothstep(horizontal) * smoothstep(vertical)))
alpha.putdata(pixels)
# A soft body-shaped envelope removes the remaining luminous rectangle while
# retaining the complete head, hands, feet and a restrained natural blue glow.
from PIL import ImageDraw
organic = Image.new('L', fig.size, 0)
draw = ImageDraw.Draw(organic)
for shape in (
    (300, 30, 455, 225),    # head and neck
    (230, 165, 525, 650),   # torso and pelvis
    (150, 180, 600, 655),   # shoulders, arms and hands
    (240, 495, 515, 970),   # legs
    (245, 845, 510, 985),   # feet
):
    draw.ellipse(shape, fill=255)
organic = organic.filter(ImageFilter.GaussianBlur(28))
alpha.putdata([round(a * b / 255) for a, b in zip(alpha.getdata(), organic.getdata())])
fig.putalpha(alpha)
fig.save(out, optimize=True)
meta = {'source': 'user-provided human_beauty_reference.png', 'source_size': list(im.size),
        'crop_box': list(crop_box), 'output_size': list(fig.size), 'mode': fig.mode,
        'processing': '2x Lanczos, contrast 1.06, color 1.10, unsharp mask; edge feather plus soft anatomical alpha envelope; no generated anatomy',
        'usage': 'navigation illustration only; not measured anatomy'}
(out.with_suffix('.json')).write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(meta, ensure_ascii=False, indent=2))
print('WROTE', out)
