# -*- coding: utf-8 -*-
"""Seeded 3D Voronoi texture for display-only cellular shading; no cell objects."""
from pathlib import Path
import json
import numpy as np
from scipy.spatial import cKDTree

OUT = Path('/mnt/storage/bzhang/morphgen/runs/hybrid_web')
N = 64
CELLS = 8
rng = np.random.default_rng(20261210)
grid = np.arange(CELLS, dtype=float)
base = np.stack(np.meshgrid(grid, grid, grid, indexing='ij'), axis=-1).reshape(-1, 3)
seeds = (base + 0.18 + 0.64 * rng.random(base.shape)) % CELLS
coords = np.stack(np.meshgrid(np.arange(N), np.arange(N), np.arange(N), indexing='ij'), axis=-1).reshape(-1, 3)
points = coords / N * CELLS
d, _ = cKDTree(seeds, boxsize=CELLS).query(points, k=2, workers=-1)
f1 = d[:, 0].astype(np.float32)
gap = (d[:, 1] - d[:, 0]).astype(np.float32)
height = np.clip(1.0 - 0.72 * f1, 0, 1)
nucleus = np.exp(-np.square(f1 * 3.4))
membrane = np.exp(-np.square(gap * 9.0))
variation = np.clip(0.5 + 0.25 * np.sin(base[:, 0] * 1.7 + base[:, 1] * 2.3 + base[:, 2] * 2.9).repeat(len(coords) // len(base)), 0, 1)
# Nearest seed identity provides stable cell-to-cell variation.
_, nearest = cKDTree(seeds, boxsize=CELLS).query(points, k=1, workers=-1)
cell_tone = rng.random(len(seeds))[nearest]
rgba = np.stack([height, nucleus, membrane, cell_tone], axis=1)
rgba = np.clip(rgba * 255 + 0.5, 0, 255).astype(np.uint8)
rgba.tofile(OUT / 'cellular_display_64.bin')
meta = {
    'size': [N, N, N], 'format': 'RGBA8', 'seed': 20261210,
    'voronoi_cells_per_axis': CELLS,
    'channels': {'r': 'cell bulge height', 'g': 'nucleus-like shading', 'b': 'membrane-like rim', 'a': 'cell tone variation'},
    'note': 'Display-only procedural texture. Not a single-cell segmentation, nucleus detection, or measured molecular channel.',
}
(OUT / 'cellular_display_64.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(meta, ensure_ascii=False), flush=True)
