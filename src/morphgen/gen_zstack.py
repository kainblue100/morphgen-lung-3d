"""Stage 5: build a 3D tissue module along Z.

Seed = a condition sampled from the LEARNED condition distribution (the
learned 2D morphological pattern), NOT a real input slice.
z_{k+1} is generated with SDEdit-style partial diffusion from z_k plus a
smoothed/jittered condition, so structures (gland lumens, fibers) persist
across slices while cells vary naturally.
"""
import argparse
import os

import numpy as np
import torch
import torchvision.utils as vutils
from scipy.ndimage import gaussian_filter

from morphgen.model import MorphDiffusion
from morphgen.sample import sample_conditions
from morphgen.utils import color_fix, dataset_color_stats, ensure_dir, load_cfg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--ckpt", default="")
    ap.add_argument("--out", default="")
    ap.add_argument("--weights", default="raw", choices=["raw", "ema"])
    args = ap.parse_args()
    cfg = load_cfg(args.config)
    z = cfg["zstack"]
    device = "cuda"
    out_dir = ensure_dir(args.out or z["out_dir"])

    ckpt = args.ckpt or os.path.join(cfg["diffusion"]["out_dir"], "latest.pt")
    ck = torch.load(ckpt, map_location=device)
    model = MorphDiffusion(cfg).to(device).eval()
    model.load_state_dict(ck["ema"] if (args.weights == "ema" and "ema" in ck) else ck["model"])
    mean, std = dataset_color_stats(cfg)

    rng = np.random.default_rng(7)
    # --- seed from the learned pattern distribution ---
    density, types = sample_conditions(cfg, 1, device, rng)
    slices = []
    cond_d, cond_t = [density[0, 0].cpu().numpy()], [types[0].cpu().numpy()]
    with torch.no_grad():
        img = model.sample(density, types, num_steps=z["num_inference_steps"])
        img = color_fix(img, mean, std)
        slices.append(img[0].cpu())
        for k in range(1, z["n_slices"]):
            # evolve the condition: smooth density + small type jitter
            d_np = density[0, 0].cpu().numpy()
            d_np = gaussian_filter(d_np, z["cond_smooth_sigma"])
            d_np = d_np + rng.normal(0, 0.02, d_np.shape)
            d_np = np.clip(d_np, 0, None)
            if d_np.max() > 0:
                d_np = d_np / d_np.max()
            density = torch.from_numpy(d_np)[None, None].float().to(device)
            t_np = types[0].cpu().numpy() + rng.normal(0, z["cond_jitter"], types.shape[1])
            t_np = np.clip(t_np, 0, None)
            t_np = t_np / max(t_np.sum(), 1e-6)
            types = torch.from_numpy(t_np)[None].float().to(device)
            cond_d.append(density[0, 0].cpu().numpy())
            cond_t.append(types[0].cpu().numpy())
            # SDEdit: partially re-noise previous slice and re-denoise
            img = model.sample(density, types, num_steps=z["num_inference_steps"],
                               start_image=img, start_strength=z["sdedit_strength"])
            img = color_fix(img, mean, std)
            slices.append(img[0].cpu())
            if k % 8 == 0:
                print(f"slice {k}/{z['n_slices']}", flush=True)

    vol = torch.stack(slices)  # (Z, 3, H, W) in [-1,1]
    torch.save({"volume": vol, "cfg": cfg}, os.path.join(out_dir, "volume3d.pt"))
    import numpy as _np
    _np.savez_compressed(os.path.join(out_dir, 'conditions.npz'),
                         density=_np.stack(cond_d), types=_np.stack(cond_t))
    vutils.save_image(vol[:32], os.path.join(out_dir, "zstack_xy.png"),
                      nrow=8, normalize=True, value_range=(-1, 1))
    print("ZSTACK_DONE", os.path.join(out_dir, "volume3d.pt"), flush=True)


if __name__ == "__main__":
    main()
