#!/usr/bin/env python
"""Turn a generated 3D volume into a cell-level representation.

Per z-slice of volume3d.pt (Z,3,H,W in [-1,1]):
  upscale x4 -> 1024x1024 (0.25um/px equivalent), tile 6x6 through the
  TorchScript PanNuke HoverNet, watershed on nuclear prob -> cell instances
  with majority-vote PanNuke type.

Outputs (next to the volume):
  cells3d.npz        pos (N,3) float32 [x,y,z] in original voxels,
                     ctype (N,) uint8 1..5, radius (N,) float32 (orig px)
  cells3d_stats.json
  cells_qc_z*.png    centroid overlays for 3 slices
"""
import json, os, sys, time
import numpy as np
import torch
from PIL import Image
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from skimage.segmentation import watershed

WEIGHTS = "/mnt/storage/bzhang/morphgen/weights/torchscript_model.pt"
VOL = sys.argv[1] if len(sys.argv) > 1 else "runs/zstack_hi/volume3d.pt"
OUT_PREFIX = sys.argv[2] if len(sys.argv) > 2 else VOL.rsplit("/", 1)[0] + "/cells3d"
TILE, OUT = 256, 164
STARTS = [0, 164, 328, 492, 656, 768]
N_T = len(STARTS) ** 2
BATCH = int(os.environ.get("HN_BATCH", "8"))
TYPE_NAMES = ["tumor", "epithelial", "inflammatory", "connective", "necrotic"]
PALETTE = np.array([[220, 38, 38], [37, 99, 235], [22, 163, 74],
                    [234, 179, 8], [147, 51, 234]], np.uint8)

# wait for a GPU slice
def gpu_ready():
    try:
        free, _ = torch.cuda.mem_get_info(0)
        return free / 2**30 >= 1.5
    except Exception:
        return False

while not gpu_ready():
    print("waiting for GPU memory...", flush=True)
    time.sleep(60)

model = torch.jit.load(WEIGHTS, map_location="cuda").eval()
print("model loaded", flush=True)

def run_slice(arr):
    tiles = [arr[sy:sy + TILE, sx:sx + TILE] for sy in STARTS for sx in STARTS]
    side = 6 * OUT
    np_acc = torch.zeros(side, side)
    tp_acc = torch.zeros(6, side, side)
    with torch.no_grad():
        i = 0
        while i < N_T:
            chunk = tiles[i:i + BATCH]
            x = torch.from_numpy(np.stack(chunk)).permute(0, 3, 1, 2).contiguous().cuda()
            out = model(x)
            np_prob = torch.softmax(out["np"].float(), 1)[:, 1].cpu()
            tp_prob = torch.softmax(out["tp"].float(), 1).cpu()
            for j in range(len(chunk)):
                t = i + j
                gy, gx = (t // 6) * OUT, (t % 6) * OUT
                np_acc[gy:gy + OUT, gx:gx + OUT] = np_prob[j]
                tp_acc[:, gy:gy + OUT, gx:gx + OUT] = tp_prob[j]
            i += len(chunk)
    return np_acc.numpy(), tp_acc.numpy()

def instances(np_prob, tp_prob):
    binary = np_prob > 0.5
    if binary.sum() < 50:
        return []
    dist = ndi.distance_transform_edt(binary)
    coords = peak_local_max(dist, min_distance=4, threshold_abs=1.5)
    if len(coords) == 0:
        return []
    markers = np.zeros(dist.shape, np.int32)
    for k, (y, x) in enumerate(coords, 1):
        markers[y, x] = k
    lab = watershed(-dist, markers, mask=binary)
    tmap = tp_prob.argmax(0)
    cells = []
    for k in range(1, len(coords) + 1):
        ys, xs = np.nonzero(lab == k)
        if len(ys) < 16:
            continue
        tvals, tcnt = np.unique(tmap[ys, xs], return_counts=True)
        keep = tvals > 0
        if not keep.any():
            continue
        t = int(tvals[keep][tcnt[keep].argmax()])
        cells.append((float(xs.mean()), float(ys.mean()), t, int(len(ys))))
    return cells

vol = torch.load(VOL, map_location="cpu")["volume"]  # (Z,3,H,W) [-1,1]
Z, C, H, W = vol.shape
print(f"volume {tuple(vol.shape)}", flush=True)

pos, ctype, radius = [], [], []
qc_zs = {Z // 8, Z // 2, (7 * Z) // 8}
qc_imgs = {}
t0 = time.time()
for z in range(Z):
    img = ((vol[z] + 1) / 2 * 255).clamp(0, 255).byte().permute(1, 2, 0).numpy()
    up = np.asarray(Image.fromarray(img).resize((1024, 1024), Image.BILINEAR), np.float32)
    np_prob, tp_prob = run_slice(up)
    cells = instances(np_prob, tp_prob)
    for cx, cy, t, area in cells:
        # 984-grid -> +46 valid-conv offset in 1024 input -> /4 to orig slice px
        ox, oy = (cx + 46) / 4.0, (cy + 46) / 4.0
        pos.append((ox, oy, float(z)))
        ctype.append(t)
        radius.append(float(np.sqrt(area / np.pi) / 4.0))
    if z in qc_zs:
        vis = up.astype(np.uint8).copy()
        for cx, cy, t, area in cells:
            col = PALETTE[t - 1].tolist()
            yy, xx = int(cy + 46), int(cx + 46)
            vis[max(0, yy - 2):yy + 3, max(0, xx - 2):xx + 3] = col
        qc_imgs[z] = vis
    if z % 16 == 0 or z == Z - 1:
        print(f"z {z}/{Z} cells so far {len(pos)} {time.time()-t0:.0f}s", flush=True)

pos = np.asarray(pos, np.float32).reshape(-1, 3)
ctype = np.asarray(ctype, np.uint8)
radius = np.asarray(radius, np.float32)
np.savez_compressed(OUT_PREFIX + ".npz", pos=pos, ctype=ctype, radius=radius)

counts = {TYPE_NAMES[i]: int((ctype == i + 1).sum()) for i in range(5)}
stats = {"volume": VOL, "n_cells": int(len(ctype)), "counts": counts,
         "types_order": TYPE_NAMES}
with open(OUT_PREFIX + "_stats.json", "w") as f:
    json.dump(stats, f, indent=1)
for z, vis in qc_imgs.items():
    Image.fromarray(vis).save(f"{OUT_PREFIX}_qc_z{z}.png")
print(json.dumps(stats), flush=True)
print("CELLIFY_DONE", flush=True)
