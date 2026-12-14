# -*- coding: utf-8 -*-
"""Prepare the original skeletal navigation illustration on the authorized server."""
import json
from pathlib import Path
import numpy as np
from PIL import Image

src = Path('/mnt/storage/bzhang/morphgen/runs/atlas_assets/atlas_human_skeletal_source.png')
out = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/assets/human_skeletal_scan.png')
out.parent.mkdir(parents=True, exist_ok=True)
im = Image.open(src).convert('RGB')
assert im.size == (1024, 1536), im.size
# Remove only the generator mark below the feet; retain the complete original figure.
crop_box = (0, 0, 1024, 1460)
fig = im.crop(crop_box)
# Estimate the plain background from the four corners and turn only that field
# transparent. The skeletal and muscular pixels are not redrawn or recoloured.
rgb = np.asarray(fig, dtype=np.float32)
corner = 64
border = np.concatenate([
    rgb[:corner, :corner].reshape(-1, 3), rgb[:corner, -corner:].reshape(-1, 3),
    rgb[-corner:, :corner].reshape(-1, 3), rgb[-corner:, -corner:].reshape(-1, 3),
])
background = np.median(border, axis=0)
distance = np.sqrt(((rgb - background) ** 2).sum(axis=2))
alpha = np.clip((distance - 3.0) / 24.0, 0.0, 1.0)
rgba = np.dstack([rgb.astype(np.uint8), np.round(alpha * 255).astype(np.uint8)])
fig = Image.fromarray(rgba, 'RGBA')
fig.save(out, optimize=True)
meta = {
    'source': 'Original AI-generated anatomical illustration; user reference used for style only, not shipped as an asset',
    'source_size': list(im.size),
    'crop_box': list(crop_box),
    'output_size': list(fig.size),
    'mode': fig.mode,
    'background_rgb_estimate': background.round(3).tolist(),
    'processing': 'Bottom generator-mark crop; corner-estimated background alpha only; no anatomy redraw, recolouring or reference-image pixels',
    'usage': 'Navigation illustration only; not measured human anatomy',
}
out.with_suffix('.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(meta, ensure_ascii=False, indent=2))
print('WROTE', out)
