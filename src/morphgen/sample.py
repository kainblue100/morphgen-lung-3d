"""Stage 3b: generate virtual 2D sections with the EMA model.

Conditions are SAMPLED FROM THE LEARNED CONDITION DISTRIBUTION (dataset
statistics), i.e. the seed is the learned pattern — not a real slice.
"""
import argparse
import glob
import os

import numpy as np
import torch
import torchvision.utils as vutils

from morphgen.model import MorphDiffusion
from morphgen.utils import color_fix, dataset_color_stats, ensure_dir, load_cfg


def sample_conditions(cfg, n, device, rng):
    """Empirical condition distribution: sample (density, types) pairs from the
    condition bank, then jitter — this IS the learned pattern prior."""
    cond_dir = cfg["data"]["cond_dir"]
    files = np.array(sorted(glob.glob(os.path.join(cond_dir, "*.npz"))))
    idx = rng.choice(len(files), size=n, replace=len(files) < n)
    densities, types = [], []
    for f in files[idx]:
        z = np.load(f)
        densities.append(z["density"])
        types.append(z["types"].astype(np.float32))
    density = torch.from_numpy(np.stack(densities))[:, None].float()
    types = torch.from_numpy(np.stack(types)).float()
    types = (types + torch.from_numpy(rng.normal(0, 0.02, types.shape)).float()).clamp(0)
    types = types / types.sum(dim=1, keepdim=True).clamp(min=1e-6)
    return density.to(device), types.to(device)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--ckpt", default="")
    ap.add_argument("--n", type=int, default=64)
    ap.add_argument("--out", default="")
    ap.add_argument("--weights", default="raw", choices=["raw", "ema"])
    ap.add_argument("--batch", type=int, default=8)
    args = ap.parse_args()
    cfg = load_cfg(args.config)
    device = "cuda"
    out_dir = ensure_dir(args.out or os.path.join(cfg["diffusion"]["out_dir"], "virtual_sections"))

    ckpt = args.ckpt or os.path.join(cfg["diffusion"]["out_dir"], "latest.pt")
    ck = torch.load(ckpt, map_location=device)
    model = MorphDiffusion(cfg).to(device).eval()
    model.load_state_dict(ck["ema"] if (args.weights == "ema" and "ema" in ck) else ck["model"])
    rng = np.random.default_rng(123)
    mean, std = dataset_color_stats(cfg)

    density, types = sample_conditions(cfg, args.n, device, rng)
    imgs = []
    bs = args.batch
    for i in range(0, args.n, bs):
        with torch.no_grad():
            x = model.sample(density[i:i+bs], types[i:i+bs], num_steps=50)
        imgs.append(color_fix(x, mean, std).cpu())
        print(f"generated {min(i+bs, args.n)}/{args.n}", flush=True)
    imgs = torch.cat(imgs)
    vutils.save_image(imgs, os.path.join(out_dir, "virtual_sections.png"),
                      nrow=8, normalize=True, value_range=(-1, 1))
    torch.save({"imgs": imgs.cpu(), "density": density.cpu(), "types": types.cpu()},
               os.path.join(out_dir, "virtual_sections.pt"))
    print("SAMPLE_DONE", os.path.join(out_dir, "virtual_sections.png"), flush=True)


if __name__ == "__main__":
    main()
