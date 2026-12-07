#!/usr/bin/env python
"""Segment vessels & gland/airway lumens from the generated H&E tissue volume
and export smooth surface meshes (marching cubes) for the 3D viewer.  v2

Method: white corridors in 3D. Lumens = bright low-saturation voxels that do
NOT touch the volume border (border-touching = slide background). Surviving
components are classified by shape:
  elongated (major/mid bbox axis > 2.2) and large -> vessel-like tube
  otherwise                                       -> gland/duct-like lumen

Usage: vesselseg.py <volume3d.rgb> <out_prefix>
Outputs:
  <out>_vessels3d.bin/.json   mesh: verts f32 Nx3, normals f32 Nx3, faces u32 Mx3
  <out>_ducts3d.bin/.json     coords = painted-volume px (x,y scaled x2, z slice)
  <out>_qc.png                overlay QC (3 slices + z projections)
"""
import json, sys, time
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import marching_cubes, label
from skimage.color import rgb2hsv
from PIL import Image

RGB, OUT = sys.argv[1], sys.argv[2]
t0 = time.time()

meta = json.load(open(RGB[:-4] + ".json"))
W, H, Z = meta["w"], meta["h"], meta["z"]
vol = np.fromfile(RGB, np.uint8)
assert vol.size == W * H * Z * 3, f"size mismatch {vol.size} vs {W*H*Z*3}"
vol = vol.reshape(Z, H, W, 3).astype(np.float32) / 255.0
print(f"vol {Z}x{H}x{W} {time.time()-t0:.0f}s", flush=True)

# ── white corridors: bright, unsaturated ──
hsv = rgb2hsv(vol)
sat, val = hsv[..., 1], hsv[..., 2]
white = (val > 0.85) & (sat < 0.16)
white = ndi.binary_opening(white, iterations=1)
white = ndi.binary_closing(white, structure=np.ones((3, 1, 1)))   # bridge z gaps
print(f"white voxels {int(white.sum())} {time.time()-t0:.0f}s", flush=True)

# ── 3D components; drop slide background (touches border) ──
lab, ncomp = label(white, connectivity=3, return_num=True)
border = set(np.unique(np.concatenate([
    lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(), lab[:, -1].ravel(),
    lab[:, :, 0].ravel(), lab[:, :, -1].ravel()])))
sizes = np.bincount(lab.ravel(), minlength=ncomp + 1)
print(f"components {ncomp} {time.time()-t0:.0f}s", flush=True)

masks = {"vessels": np.zeros_like(white), "ducts": np.zeros_like(white)}
nv = nd = 0
for k in range(1, ncomp + 1):
    if k in border or sizes[k] < 150:
        continue
    comp = lab == k
    # ring check: a true lumen is enclosed by more-saturated tissue
    ring = ndi.binary_dilation(comp, iterations=2) & ~comp
    if ring.sum() < 50 or sat[ring].mean() < sat[comp].mean() + 0.02:
        continue
    zz, yy, xx = np.where(comp)
    dims = np.sort([np.ptp(zz) + 1, np.ptp(yy) + 1, np.ptp(xx) + 1])
    elong = dims[2] / max(dims[1], 1)
    if elong > 2.2 and sizes[k] > 800:
        masks["vessels"] |= comp; nv += 1
    else:
        masks["ducts"] |= comp; nd += 1
print(f"vessel comps {nv} duct comps {nd} {time.time()-t0:.0f}s", flush=True)

# ── marching cubes per class -> viewer coords (x,y xSS; z slice) ──
SS = 512 // W
COLORS = {"vessels": [0.75, 0.12, 0.12], "ducts": [0.16, 0.45, 0.72]}
summary = {}
for name, m in masks.items():
    if m.sum() < 500:
        print(f"{name}: empty, skipped", flush=True)
        continue
    ms = ndi.gaussian_filter(m.astype(np.float32), 1.2)
    verts, faces, normals, _ = marching_cubes(ms, level=0.3, spacing=(1.0, 1.0, 1.0))
    v = np.stack([verts[:, 2] * SS, verts[:, 1] * SS, verts[:, 0]], 1).astype(np.float32)
    nrm = np.stack([normals[:, 2], normals[:, 1], normals[:, 0]], 1).astype(np.float32)
    f = faces.astype(np.uint32)
    with open(f"{OUT}_{name}3d.bin", "wb") as fh:
        v.tofile(fh); nrm.tofile(fh); f.tofile(fh)
    j = {"n_verts": int(len(v)), "n_faces": int(len(f)), "label": name,
         "color": COLORS[name], "n_components": int(nv if name == "vessels" else nd)}
    with open(f"{OUT}_{name}3d.json", "w") as fh:
        json.dump(j, fh)
    summary[name] = j
    print(f"{name}: verts {len(v)} faces {len(f)} {time.time()-t0:.0f}s", flush=True)

# ── QC: 3 slice overlays + z projections ──
rows = []
for mid in (Z // 8, Z // 2, (7 * Z) // 8):
    base = (vol[mid] * 255).astype(np.uint8).copy()
    ov = base.copy()
    mv = masks["vessels"][mid]; md = masks["ducts"][mid]
    ov[mv] = (0.35 * ov[mv] + 0.65 * np.array([220, 30, 30])).astype(np.uint8)
    ov[md] = (0.35 * ov[md] + 0.65 * np.array([40, 110, 200])).astype(np.uint8)
    rows.append(np.concatenate([base, ov], 1))
pj = np.full((H, W, 3), 255, np.uint8)
pj[masks["ducts"].any(0)] = [40, 110, 200]
pj[masks["vessels"].any(0)] = [220, 30, 30]
rows.append(np.concatenate([pj, pj], 1))
Image.fromarray(np.concatenate(rows, 0)).save(f"{OUT}_qc.png")
print("QC saved", flush=True)
print(json.dumps(summary), flush=True)
print("VESSELSEG_DONE", flush=True)
