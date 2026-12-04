import os
import random

import numpy as np
import torch
import yaml


def load_cfg(path):
    with open(path) as f:
        return yaml.safe_load(f)


def set_seed(seed=42):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def ensure_dir(p):
    os.makedirs(p, exist_ok=True)
    return p


def dataset_color_stats(cfg, n=500):
    """Per-channel mean/std of the patch dataset (in [-1,1]); cached to npz."""
    cache = os.path.join(cfg["data"]["patch_dir"], "..", "color_stats.npz")
    cache = os.path.abspath(cache)
    if os.path.exists(cache):
        z = np.load(cache)
        return torch.from_numpy(z["mean"]).float(), torch.from_numpy(z["std"]).float()
    import cv2, glob
    files = sorted(glob.glob(os.path.join(cfg["data"]["patch_dir"], "*", "*.jpg")))[:n]
    real = np.stack([cv2.cvtColor(cv2.resize(cv2.imread(f), (256, 256)),
                                  cv2.COLOR_BGR2RGB) for f in files]).astype(np.float32) / 127.5 - 1
    mean, std = real.mean(axis=(0, 1, 2)), real.std(axis=(0, 1, 2))
    np.savez(cache, mean=mean, std=std)
    return torch.from_numpy(mean).float(), torch.from_numpy(std).float()


def color_fix(x, mean, std):
    """Per-image channel mean/std matching to dataset stats. x: (B,3,H,W) in [-1,1]."""
    gm = x.mean(dim=(2, 3), keepdim=True)
    gs = x.std(dim=(2, 3), keepdim=True).clamp(min=1e-4)
    out = (x - gm) / gs * std[None, :, None, None].to(x.device) \
        + mean[None, :, None, None].to(x.device)
    return out.clamp(-1, 1)
