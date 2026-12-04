"""Extract cell conditions for ALL patches with the TorchScript PanNuke HoverNet.

Per 512px @0.5um/px patch:
  - upscale 2x to 1024 (0.25um/px, model's training spacing)
  - 6x6 tiles of 256px (stride 164), batch through GPU
  - outputs: np (nuclear prob), tp (6-class type prob)
  - aggregate -> density map (64x64) + 5-type fraction vector
Type order (model config): [tumor, epithelial, inflammatory, connective, necrotic]

Output: data/conditions_hn/<slide>__<x>_<y>.npz  (same schema as hcd version)
"""
import glob
import os
import sys
import time

import numpy as np
import torch
from PIL import Image

WEIGHTS = "/mnt/storage/bzhang/morphgen/weights/torchscript_model.pt"
PATCH_DIR = "/mnt/storage/bzhang/morphgen/data/patches"
OUT_DIR = "/mnt/storage/bzhang/morphgen/data/conditions_hn"
BATCH = int(os.environ.get("HN_BATCH", "16"))
DENS = 64
os.makedirs(OUT_DIR, exist_ok=True)

# wait until a GPU has >= 3.5GB free
def gpu_ready():
    try:
        free, total = torch.cuda.mem_get_info(0)
        return free / 2**30 >= 1.5
    except Exception:
        return False

while not gpu_ready():
    print("waiting for GPU memory...", flush=True)
    time.sleep(60)

model = torch.jit.load(WEIGHTS, map_location="cuda").eval()
print("model loaded", flush=True)

paths = sorted(glob.glob(os.path.join(PATCH_DIR, "*", "*.jpg")))
todo = []
for p in paths:
    rel = os.path.basename(os.path.dirname(p)) + "__" + os.path.basename(p)[:-4] + ".npz"
    out_path = os.path.join(OUT_DIR, rel)
    if not os.path.exists(out_path):
        todo.append((p, out_path))
print(f"total {len(paths)}, todo {len(todo)}", flush=True)
_limit = int(os.environ.get("HN_LIMIT", "0"))
if _limit:
    todo = todo[:_limit]
    print(f"LIMIT mode: {_limit}", flush=True)
_shard = int(os.environ.get("HN_SHARD", "0"))
_nshard = int(os.environ.get("HN_NSHARD", "1"))
todo = todo[_shard::_nshard]
_max = int(os.environ.get("HN_MAX", "0"))
if _max and len(todo) > _max:
    step = len(todo) / _max
    todo = [todo[int(i * step)] for i in range(_max)]  # stride-sample across all slides
print(f"shard {_shard}/{_nshard}: {len(todo)} patches", flush=True)

TILE, STRIDE, OUT = 256, 164, 164
STARTS = [0, 164, 328, 492, 656, 768]  # 6x6, covers 1024 minus a 46px border
N_T = len(STARTS) ** 2

BATCH_STATE = [BATCH]

def run_patch(model, arr, batch):
    """arr: (1024,1024,3) float32 [0,1] -> density (64,64), types (5,)"""
    tiles = [arr[sy:sy+TILE, sx:sx+TILE] for sy in STARTS for sx in STARTS]
    nuc_acc = torch.zeros(6*OUT, 6*OUT)
    tp_acc = torch.zeros(6, 6*OUT, 6*OUT)
    with torch.no_grad():
        i = 0
        while i < N_T:
            bs = min(BATCH_STATE[0], N_T - i)
            chunk = tiles[i:i+bs]
            x = torch.from_numpy(np.stack(chunk)).permute(0, 3, 1, 2).contiguous().cuda()
            try:
                out = model(x)
            except RuntimeError as e:
                if "out of memory" in str(e).lower() and BATCH_STATE[0] > 2:
                    BATCH_STATE[0] = max(2, BATCH_STATE[0] // 2)
                    torch.cuda.empty_cache()
                    print("OOM -> batch down to", BATCH_STATE[0], flush=True)
                    continue
                raise
            base = i
            i += bs
            np_prob = torch.softmax(out["np"].float(), dim=1)[:, 1].cpu()
            tp_prob = torch.softmax(out["tp"].float(), dim=1).cpu()
            for j in range(len(chunk)):
                t = base + j
                gy, gx = (t // 6) * OUT, (t % 6) * OUT
                nuc_acc[gy:gy+OUT, gx:gx+OUT] = np_prob[j]
                tp_acc[:, gy:gy+OUT, gx:gx+OUT] = tp_prob[j]
    # density 64x64: block means over the covered 984x984 field, renormalized
    side = 6 * OUT  # 984
    cell = side // DENS  # 15 (984/64=15.375) -> use reshape with trimming
    trim = (side // (DENS * cell)) * DENS * cell
    nuc_t = nuc_acc[:trim, :trim]
    dens = nuc_t.reshape(DENS, cell, DENS, cell).mean(dim=(1, 3)).numpy()
    # type fractions over confident nuclear pixels
    mask = (nuc_acc > 0.5)[None].expand_as(tp_acc)
    tsum = (tp_acc * mask).sum(dim=(1, 2))      # 6, incl background at idx 0
    fg = tsum[1:]
    total = float(fg.sum()) + 1e-6
    tvec = (fg / total).numpy().astype(np.float32)
    return dens.astype(np.float32), tvec

t0 = time.time()
from concurrent.futures import ThreadPoolExecutor
pool = ThreadPoolExecutor(max_workers=8)

def load_patch(p):
    img = Image.open(p).convert("RGB").resize((1024, 1024), Image.BILINEAR)
    return np.asarray(img, dtype=np.float32)  # model divides by 255 internally

PF = 64  # prefetch lookahead
futs = {}
for i in range(min(PF, len(todo))):
    futs[i] = pool.submit(load_patch, todo[i][0])

for idx, (p, out_path) in enumerate(todo):
    try:
        arr = futs.pop(idx).result()
        nxt = idx + PF
        if nxt < len(todo):
            futs[nxt] = pool.submit(load_patch, todo[nxt][0])
        dens, tvec = run_patch(model, arr, BATCH)
        np.savez_compressed(out_path, density=dens, types=tvec,
                            centroids=np.zeros((0, 3), dtype=np.float32))
    except Exception as e:
        print("FAIL", p, repr(e)[:200], flush=True)
    if idx % 200 == 0 and idx > 0:
        dt = time.time() - t0
        eta = dt / idx * (len(todo) - idx) / 3600
        print(f"{idx}/{len(todo)}  {dt/60:.1f}min  ETA {eta:.1f}h", flush=True)

print("EXTRACT_HN_DONE", flush=True)
