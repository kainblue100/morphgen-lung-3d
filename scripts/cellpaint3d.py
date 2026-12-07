#!/usr/bin/env python
"""Paint a cell-level 3D volume from a generated tissue volume (v2).

Density driver = hematoxylin optical density of the slice itself
(color deconvolution works on blurry texture), with a stromal floor so
connective cells scatter through pale regions. Cell types = local
HoverNet PanNuke argmax (tp_map from cellmaps_zstack.py) with priors.

Cells are 3D-consistent ellipsoid nuclei (persist 1-4 slices with
ellipsoid cross-section profile), rasterized at 2x XY onto the tissue.

Outputs:
  <outvol>.rgb / .json   uint8 RGB volume (Z, H*2, W*2) for the viewer
  <points>.bin / .json   N x float32 (x, y, z, r, type) point layer + meta
  <outvol>_qc_z*.png     painted slices for inspection
"""
import json, os, sys, time
import numpy as np
import torch
from PIL import Image, ImageDraw, ImageFilter
from skimage.color import rgb2hed
from scipy import ndimage as ndi

VOL, MAPS, OUTVOL, POINTS = sys.argv[1:5]
SS = 2
rng = np.random.default_rng(7)

TYPE_NAMES = ["tumor", "epithelial", "inflammatory", "connective", "necrotic"]
LABELS = ["肿瘤细胞", "上皮细胞", "炎症细胞", "结缔组织", "坏死"]
COLORS_CSS = ["#dc2626", "#2563eb", "#16a34a", "#eab308", "#9333ea"]
STYLE = {
    1: dict(r=(3.5, 6.0), ar=(0.70, 1.00), col=(72, 30, 96),    life=(2, 4)),
    2: dict(r=(3.0, 4.6), ar=(0.60, 0.95), col=(88, 44, 112),   life=(2, 3)),
    3: dict(r=(1.9, 2.8), ar=(0.85, 1.00), col=(52, 22, 78),    life=(2, 3)),
    4: dict(r=(2.6, 4.2), ar=(0.30, 0.55), col=(112, 74, 128),  life=(2, 4)),
    5: dict(r=(1.5, 2.4), ar=(0.70, 1.00), col=(96, 84, 100),   life=(1, 2)),
}
GLOBAL_T = [0.55, 0.15, 0.15, 0.10, 0.05]
STROMA_T = [0.05, 0.05, 0.20, 0.65, 0.05]   # floor cells: mostly fibroblast-like

vol = torch.load(VOL, map_location="cpu")["volume"]
Z, C, H, W = vol.shape
maps = np.load(MAPS)
tp_map = maps["tp_map"]                      # (Z,246,246)
GH = tp_map.shape[1]
OFF = 11.5                                   # 246-grid offset in slice px

cells = []
t0 = time.time()
for z in range(Z):
    base = ((vol[z] + 1) / 2 * 255).clamp(0, 255).byte().permute(1, 2, 0).numpy()
    hed = rgb2hed(base / 255.0)
    hch = hed[..., 0]
    h_med, h99 = np.percentile(hch, 50), np.percentile(hch, 99)
    h01 = np.clip((hch - h_med) / max(h99 - h_med, 1e-3), 0, 1)
    h01 = ndi.gaussian_filter(h01, 1.2)
    od = hed[..., 0] + hed[..., 1]
    tissue = (od > np.percentile(od, 30)).astype(np.float32)
    dens256 = np.maximum(h01, 0.045 * tissue)   # stromal floor
    target = int(dens256.sum() / 70.0)
    if target <= 0:
        continue
    prob = dens256 ** 1.3
    prob /= prob.sum() + 1e-9
    idx = rng.choice(prob.size, size=target * 3, replace=True, p=prob.ravel())
    ys, xs = np.divmod(idx, W)
    occ = {}
    G = 14.0    # occupancy grid, px at SS2

    def far_enough(sx, sy, r):
        cx0, cy0 = int(sx // G), int(sy // G)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for (px, py, pr) in occ.get((cx0 + dx, cy0 + dy), ()):  # noqa
                    if (px - sx) ** 2 + (py - sy) ** 2 < ((pr + r) * 0.55) ** 2:
                        return False
        return True

    born = 0
    for gy, gx in zip(ys, xs):
        if born >= target:
            break
        dense_here = h01[gy, gx] > 0.10
        my, mx = int(gy - OFF), int(gx - OFF)
        t = int(tp_map[z, my, mx]) if (0 <= my < GH and 0 <= mx < GH) else 0
        if t == 0:
            t = int(rng.choice(5, p=GLOBAL_T if dense_here else STROMA_T)) + 1
        st = STYLE[t]
        r = rng.uniform(*st["r"]) * SS
        sx = (gx + rng.normal(0, 0.5)) * SS
        sy = (gy + rng.normal(0, 0.5)) * SS
        if not (4 < sx < W * SS - 4 and 4 < sy < H * SS - 4):
            continue
        if not far_enough(sx, sy, r):
            continue
        bc = np.array(st["col"], np.float32)
        col = tuple(np.clip(bc + rng.normal(0, 10, 3), 20, 200).astype(int).tolist())
        cells.append((sx, sy, z, int(rng.integers(st["life"][0], st["life"][1] + 1)),
                      t, r, rng.uniform(*st["ar"]), rng.uniform(0, np.pi), col))
        occ.setdefault((int(sx // G), int(sy // G)), []).append((sx, sy, r))
        born += 1
    if z % 32 == 0 or z == Z - 1:
        print(f"sample z {z}/{Z} cells {len(cells)} {time.time()-t0:.0f}s", flush=True)

H2, W2 = H * SS, W * SS
out = np.zeros((Z, H2, W2, 3), np.uint8)
by_z = [[] for _ in range(Z)]
for ci, c in enumerate(cells):
    for z in range(c[2], min(Z, c[2] + c[3])):
        by_z[z].append(ci)

def ellipse_poly(cx, cy, rx, ry, ang, n=14):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ca, sa = np.cos(ang), np.sin(ang)
    x = rx * np.cos(t); y = ry * np.sin(t)
    return list(zip(cx + x * ca - y * sa, cy + x * sa + y * ca))

qc_zs = {Z // 8, Z // 2, (7 * Z) // 8}
t0 = time.time()
for z in range(Z):
    base = ((vol[z] + 1) / 2 * 255).clamp(0, 255).byte().permute(1, 2, 0).numpy()
    im = Image.fromarray(base).resize((W2, H2), Image.BILINEAR).convert("RGB")
    if by_z[z]:
        ov = Image.new("RGBA", (W2, H2), (0, 0, 0, 0))
        d = ImageDraw.Draw(ov)
        for ci in by_z[z]:
            sx, sy, z0, life, t, r2, ar, ang, col = cells[ci]
            ph = (z - z0 + 0.5) / life
            prof = np.sqrt(max(0.12, 1.0 - (2 * ph - 1) ** 2))
            rr = max(1.2, r2 * prof)
            d.polygon(ellipse_poly(sx, sy, rr, rr * ar, ang), fill=col + (225,))
        ov = ov.filter(ImageFilter.GaussianBlur(0.7))
        im = Image.alpha_composite(im.convert("RGBA"), ov).convert("RGB")
    out[z] = np.asarray(im)
    if z in qc_zs:
        im.save(f"{OUTVOL}_qc_z{z}.png")
    if z % 32 == 0 or z == Z - 1:
        print(f"paint z {z}/{Z} {time.time()-t0:.0f}s", flush=True)

out.tofile(OUTVOL + ".rgb")
with open(OUTVOL + ".json", "w") as f:
    json.dump({"w": W2, "h": H2, "z": Z}, f)

rec = np.array([(c[0], c[1], c[2] + c[3] / 2.0, c[5], c[4]) for c in cells], np.float32)
rec.tofile(POINTS + ".bin")
counts = [int((rec[:, 4] == i + 1).sum()) for i in range(5)]
meta = {"n": int(len(rec)), "types": TYPE_NAMES, "labels": LABELS,
        "colors": [[0.86, 0.15, 0.15], [0.15, 0.39, 0.92], [0.13, 0.64, 0.29],
                   [0.92, 0.70, 0.03], [0.58, 0.20, 0.92]],
        "colorsCss": COLORS_CSS, "counts": counts}
with open(POINTS + ".json", "w", encoding="utf-8") as f:
    json.dump(meta, f, ensure_ascii=False, indent=1)
print(json.dumps({"n_cells": len(rec), "counts": counts}), flush=True)
print("CELLPAINT_DONE", flush=True)
