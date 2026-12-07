#!/usr/bin/env python
"""Per-slice HoverNet maps for a generated volume (fast, no instances).

Saves <out_prefix>.npz:
  np_prob  (Z,246,246) uint8   nuclear prob *255, 984->246 downsample
  tp_map   (Z,246,246) uint8   argmax type 0..5 (0=bg)
Coordinates: 246 grid covers the 984 valid field of the 1024 input
(input = slice x4; +46px valid-conv offset applies when mapping back).
"""
import os, sys, time
import numpy as np
import torch
from PIL import Image

WEIGHTS = "/mnt/storage/bzhang/morphgen/weights/torchscript_model.pt"
VOL = sys.argv[1]
OUT_PREFIX = sys.argv[2]
TILE, OUT = 256, 164
STARTS = [0, 164, 328, 492, 656, 768]
N_T = len(STARTS) ** 2
BATCH = int(os.environ.get("HN_BATCH", "8"))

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

vol = torch.load(VOL, map_location="cpu")["volume"]
Z, C, H, W = vol.shape
SIDE = 6 * OUT          # 984
DS = SIDE // 246        # 4
np_all = np.zeros((Z, 246, 246), np.uint8)
tp_all = np.zeros((Z, 246, 246), np.uint8)

t0 = time.time()
for z in range(Z):
    img = ((vol[z] + 1) / 2 * 255).clamp(0, 255).byte().permute(1, 2, 0).numpy()
    arr = np.asarray(Image.fromarray(img).resize((1024, 1024), Image.BILINEAR), np.float32)
    tiles = [arr[sy:sy + TILE, sx:sx + TILE] for sy in STARTS for sx in STARTS]
    np_acc = torch.zeros(SIDE, SIDE)
    tp_acc = torch.zeros(6, SIDE, SIDE)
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
    np_ds = np_acc.numpy().reshape(246, DS, 246, DS).mean((1, 3))
    tp_ds = tp_acc.numpy().reshape(6, 246, DS, 246, DS).mean((2, 4))
    tp_all[z] = tp_ds.argmax(0).astype(np.uint8)
    np_all[z] = (np.clip(np_ds, 0, 1) * 255).astype(np.uint8)
    if z % 32 == 0 or z == Z - 1:
        print(f"z {z}/{Z} {time.time()-t0:.0f}s", flush=True)

np.savez_compressed(OUT_PREFIX + ".npz", np_prob=np_all, tp_map=tp_all)
print("CELLMAPS_DONE", flush=True)
