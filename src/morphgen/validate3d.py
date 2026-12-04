"""Stage 6: orthogonal-section validation of the 3D module.

Slice the generated volume along XY / XZ / YZ, score every section with the
Machine Judge (2D criteria), report pass rates, and save montage figures.
"""
import argparse
import os

import numpy as np
import torch
import torchvision.utils as vutils

from morphgen.train_judge import Judge
from morphgen.utils import ensure_dir, load_cfg


def score_slices(judge, slices, n_types, device, bs=16):
    """slices: list of (3,H,W) tensors in [-1,1]. Condition for each slice is
    estimated from the slice itself with the same hcd pipeline used in training
    (learned-pattern consistency check). Returns scores np.array."""
    from morphgen.cell_maps import hcd_condition
    scores = []
    with torch.no_grad():
        for i in range(0, len(slices), bs):
            batch = torch.stack(slices[i:i + bs])
            B, _, H, W = batch.shape
            densities, types = [], []
            for img in batch:
                rgb = (((img.permute(1, 2, 0).numpy() + 1) / 2) * 255).astype(np.uint8)
                dens, frac, _ = hcd_condition(rgb, 64)
                densities.append(dens)
                types.append(frac)
            density = torch.from_numpy(np.stack(densities))[:, None].float().to(device)
            types = torch.from_numpy(np.stack(types)).float().to(device)
            s = torch.sigmoid(judge(batch.to(device), density, types))
            scores.append(s.cpu().numpy())
    return np.concatenate(scores)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--volume", required=True)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    cfg = load_cfg(args.config)
    device = "cuda"
    out_dir = ensure_dir(args.out or cfg["validate"]["out_dir"])

    vol = torch.load(args.volume, map_location="cpu")["volume"]  # (Z,3,H,W)
    Z, _, H, W = vol.shape
    ck = torch.load(os.path.join(cfg["judge"]["out_dir"], "judge.pt"), map_location=device)
    judge = Judge(cfg["cell"]["n_types"]).to(device).eval()
    judge.load_state_dict(ck["judge"])

    vol_c = vol.permute(1, 0, 2, 3)  # (3,Z,H,W) channel-first volume
    xy = [vol[z] for z in range(Z)]
    xz = [vol_c[:, :, y, :] for y in range(0, H, max(1, H // Z))]    # (3,Z,W)
    yz = [vol_c[:, :, :, x] for x in range(0, W, max(1, W // Z))]    # (3,Z,H)

    thr = cfg["judge"]["pass_threshold"]
    report = {}
    # real control group: judge scores on real patches
    from morphgen.dataset import MorphDataset
    real_ds = MorphDataset(cfg["data"]["patch_dir"], cfg["data"]["cond_dir"],
                           image_size=cfg["judge"]["image_size"], augment=False)
    real_slices = [real_ds[i]["img"] for i in range(0, min(2000, len(real_ds)), max(1, len(real_ds) // Z))][:Z]
    for name, slices in [("REAL", real_slices), ("XY", xy), ("XZ", xz), ("YZ", yz)]:
        s = score_slices(judge, slices, cfg["cell"]["n_types"], device)
        report[name] = {"mean": float(s.mean()), "pass_rate": float((s > thr).mean())}
        print(f"{name}: mean={s.mean():.3f} pass_rate={(s > thr).mean():.3f}", flush=True)

    all_pass = all(report[n]["pass_rate"] >= 0.9 for n in ("XY", "XZ", "YZ"))
    report["valid_3d_module"] = bool(all_pass)
    print("VALID_3D_MODULE" if all_pass else "REJECTED", flush=True)

    vutils.save_image(torch.stack(xy[:: max(1, Z // 16)]), os.path.join(out_dir, "val_xy.png"),
                      nrow=4, normalize=True, value_range=(-1, 1))
    vutils.save_image(torch.stack(xz[:16]), os.path.join(out_dir, "val_xz.png"),
                      nrow=4, normalize=True, value_range=(-1, 1))
    vutils.save_image(torch.stack(yz[:16]), os.path.join(out_dir, "val_yz.png"),
                      nrow=4, normalize=True, value_range=(-1, 1))
    import json
    with open(os.path.join(out_dir, "report.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("VALIDATE_DONE", flush=True)


if __name__ == "__main__":
    main()
