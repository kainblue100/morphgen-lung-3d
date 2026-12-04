"""Stage 2: cell-type aware conditioning for every patch.

For each 512px patch we produce:
  - density map  (density_size x density_size, float32 in [0,1]): nuclei density
  - type vector  (n_types, float32): fraction of nuclei per class
  - centroids    (N,3 int): y, x, type  (kept for Z-axis structure transfer)

Two backends:
  hovernet : subprocess call into the existing hover_net repo (PanNuke 5-type)
  hcd      : hematoxylin color deconvolution + local-maxima nuclei detection
             (fast CPU fallback, type vector estimated from stain/color features)
"""
import argparse
import glob
import os
import subprocess

import cv2
import numpy as np
from skimage.color import rgb2hed
from skimage.feature import peak_local_max
from scipy import ndimage as ndi

TYPE_NAMES = ["neoplastic", "inflammatory", "connective", "dead", "epithelial"]


# ----------------------------- hcd backend ---------------------------------

def hcd_condition(rgb, density_size):
    """Color-deconvolution nuclei detection -> density map + pseudo type vector."""
    hed = rgb2hed(rgb / 255.0)
    h = hed[..., 0]  # hematoxylin channel
    h = (h - h.min()) / (np.ptp(h) + 1e-8)
    # nuclei are local maxima in H channel
    coords = peak_local_max(h, min_distance=4, threshold_abs=0.25)
    density = np.zeros((density_size, density_size), np.float32)
    cell = rgb.shape[0] / density_size
    for y, x in coords:
        density[min(int(y / cell), density_size - 1),
                min(int(x / cell), density_size - 1)] += 1.0
    if density.max() > 0:
        density /= density.max()

    # pseudo typing from local appearance (rough but cell-aware):
    # eosin-rich & pale -> connective; dark small round -> inflammatory; rest -> epithelial
    e = hed[..., 1]
    types = np.zeros((len(coords),), np.int64)
    for i, (y, x) in enumerate(coords):
        patch_h = h[max(0, y - 8):y + 8, max(0, x - 8):x + 8].mean()
        patch_e = e[max(0, y - 8):y + 8, max(0, x - 8):x + 8].mean()
        if patch_h > 0.6 and patch_e < 0.4:
            types[i] = 1  # inflammatory-like
        elif patch_e > 0.5 and patch_h < 0.4:
            types[i] = 2  # connective-like
        else:
            types[i] = 4  # epithelial-like (default tumor region cell)
    frac = np.bincount(types, minlength=5).astype(np.float32)
    frac = frac / frac.sum() if frac.sum() else frac
    centroids = np.stack([coords[:, 0], coords[:, 1], types], 1) if len(coords) else np.zeros((0, 3), np.int64)
    return density, frac, centroids


# --------------------------- hovernet backend -------------------------------

def hovernet_condition_batch(cfg, patch_paths, tmp_dir):
    """Run hover_net tile-mode inference on a batch; returns dict path->(density, frac, cents)."""
    repo = cfg["cell"]["hovernet_repo"]
    weights = cfg["cell"]["hovernet_weights"]
    in_dir = os.path.join(tmp_dir, "in")
    out_dir = os.path.join(tmp_dir, "out")
    os.makedirs(in_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)
    for p in patch_paths:
        dst = os.path.join(in_dir, os.path.basename(os.path.dirname(p)) + "__" + os.path.basename(p))
        if not os.path.exists(dst):
            os.link(p, dst)
    cmd = [
        "/home/bzhang/miniforge3/envs/hovernet/bin/python",
        os.path.join(repo, "run_infer.py"),
        "--gpu", "0", "--nr_types", "6",
        "--type_info_path", os.path.join(repo, "type_info.json"),
        "--model_path", weights,
        "--model_mode", "fast",
        "tile", "--input_dir", in_dir, "--output_dir", out_dir,
        "--batch_size", str(cfg["cell"]["gpu_batch"]),
    ]
    subprocess.run(cmd, cwd=repo, check=True, capture_output=True)
    results = {}
    ds = cfg["cell"]["density_size"]
    for mat in glob.glob(os.path.join(out_dir, "mat", "*.mat")):
        from scipy.io import loadmat
        m = loadmat(mat)
        inst_type = m.get("inst_type")
        inst_centroid = m.get("inst_centroid")
        if inst_centroid is None or len(inst_centroid) == 0:
            continue
        cents = np.asarray(inst_centroid, np.float32)  # (N,2) x,y
        types = np.asarray(inst_type).ravel().astype(np.int64) - 1  # 1..5 -> 0..4
        types = np.clip(types, 0, 4)
        H = W = 512  # hovernet tile input size used by our patches (resized upstream if needed)
        density = np.zeros((ds, ds), np.float32)
        cell = H / ds
        for (x, y) in cents:
            density[min(int(y / cell), ds - 1), min(int(x / cell), ds - 1)] += 1.0
        if density.max() > 0:
            density /= density.max()
        frac = np.bincount(types, minlength=5).astype(np.float32)
        frac = frac / frac.sum() if frac.sum() else frac
        results[os.path.basename(mat)[:-4]] = (
            density, frac,
            np.stack([cents[:, 1], cents[:, 0], types], 1).astype(np.int64),
        )
    return results


# -------------------------------- driver ------------------------------------

def process_one(args):
    path, out_path, cfg = args
    if os.path.exists(out_path):
        return
    bgr = cv2.imread(path)
    if bgr is None:
        return
    rgb = cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)
    density, frac, cents = hcd_condition(rgb, cfg["cell"]["density_size"])
    np.savez_compressed(out_path, density=density, types=frac, centroids=cents)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--limit", type=int, default=0, help="debug: only N patches")
    args = ap.parse_args()
    from morphgen.utils import load_cfg
    from concurrent.futures import ProcessPoolExecutor
    cfg = load_cfg(args.config)
    patch_dir, cond_dir = cfg["data"]["patch_dir"], cfg["data"]["cond_dir"]
    os.makedirs(cond_dir, exist_ok=True)

    patches = sorted(glob.glob(os.path.join(patch_dir, "*", "*.jpg")))
    patches = [p for p in patches if "metadata" not in p]
    if args.limit:
        patches = patches[:args.limit]
    print(f"{len(patches)} patches to condition (backend={cfg['cell']['backend']})", flush=True)

    jobs = []
    for p in patches:
        rel = os.path.basename(os.path.dirname(p)) + "__" + os.path.basename(p)[:-4] + ".npz"
        jobs.append((p, os.path.join(cond_dir, rel), cfg))
    with ProcessPoolExecutor(cfg["data"]["workers"]) as ex:
        for i, _ in enumerate(ex.map(process_one, jobs, chunksize=32)):
            if (i + 1) % 2000 == 0:
                print(f"  {i+1}/{len(jobs)}", flush=True)
    print("CONDITION_DONE", flush=True)


if __name__ == "__main__":
    main()
