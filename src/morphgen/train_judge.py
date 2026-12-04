"""Stage 4: Machine Judge — conditional discriminator.

Scores (image, density, types) consistency: high = plausible virtual section
that matches its morphological condition; low = fake / inconsistent.
"""
import argparse
import os

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
import torchvision.models as tvm
from torch.utils.data import DataLoader, Dataset

from morphgen.dataset import MorphDataset
from morphgen.model import MorphDiffusion
from morphgen.utils import ensure_dir, load_cfg, set_seed


class Judge(nn.Module):
    """PatchGAN-style conditional discriminator at 256px."""

    def __init__(self, n_types):
        super().__init__()
        self.n_types = n_types
        in_ch = 3 + 1 + n_types
        chs = [64, 128, 256, 512]
        blocks, c_in = [], in_ch
        for c in chs:
            blocks += [nn.utils.spectral_norm(nn.Conv2d(c_in, c, 4, 2, 1)),
                       nn.LeakyReLU(0.2, True)]
            c_in = c
        blocks += [nn.Conv2d(c_in, 1, 4, 1, 1)]
        self.net = nn.Sequential(*blocks)

    def forward(self, img, density, types):
        dmap = F.interpolate(density, size=img.shape[-2:], mode="bilinear", align_corners=False)
        planes = types[:, :, None, None].expand(-1, -1, *img.shape[-2:])
        x = torch.cat([img, dmap, planes], 1)
        return self.net(x).mean(dim=(1, 2, 3))  # (B,)


class FakeDataset(Dataset):
    """Generated images paired with their conditions (from virtual_sections.pt)."""

    def __init__(self, pt_path):
        d = torch.load(pt_path, map_location="cpu")
        self.imgs, self.density, self.types = d["imgs"], d["density"], d["types"]

    def __len__(self):
        return len(self.imgs)

    def __getitem__(self, i):
        return {"img": self.imgs[i], "density": self.density[i], "types": self.types[i]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--fakes", required=True, help="virtual_sections.pt from sample.py")
    ap.add_argument("--max-iters", type=int, default=0, help="cap total iterations")
    args = ap.parse_args()
    cfg = load_cfg(args.config)
    j = cfg["judge"]
    set_seed(0)
    device = "cuda"
    out_dir = ensure_dir(j["out_dir"])

    real_ds = MorphDataset(cfg["data"]["patch_dir"], cfg["data"]["cond_dir"],
                           image_size=j["image_size"], augment=True)
    fake_ds = FakeDataset(args.fakes)
    real_dl = DataLoader(real_ds, batch_size=j["batch_size"], shuffle=True,
                         num_workers=8, drop_last=True)
    fake_dl = DataLoader(fake_ds, batch_size=j["batch_size"], shuffle=True, drop_last=True)

    judge = Judge(cfg["cell"]["n_types"]).to(device)
    opt = torch.optim.AdamW(judge.parameters(), lr=j["lr"], betas=(0.5, 0.9))
    bce = nn.BCEWithLogitsLoss()

    for epoch in range(j["epochs"]):
        for i, rb in enumerate(real_dl):
            try:
                fb = next(fake_it)
            except (StopIteration, UnboundLocalError):
                fake_it = iter(fake_dl)
                fb = next(fake_it)
            ri = rb["img"].to(device); rd = rb["density"].to(device); rt = rb["types"].to(device)
            fi = fb["img"].to(device); fd = fb["density"].to(device); ft = fb["types"].to(device)
            # label smoothing
            lr_real = judge(ri, rd, rt)
            lr_fake = judge(fi, fd, ft)
            loss = (bce(lr_real, torch.full_like(lr_real, 0.9)) +
                    bce(lr_fake, torch.zeros_like(lr_fake)))
            opt.zero_grad(); loss.backward(); opt.step()
            if i % 100 == 0:
                acc = ((lr_real > 0).float().mean() + (lr_fake < 0).float().mean()) / 2
                print(f"e{epoch} it{i} loss {loss.item():.4f} acc {acc.item():.3f}", flush=True)
            if args.max_iters and epoch * len(real_dl) + i + 1 >= args.max_iters:
                torch.save({"judge": judge.state_dict(), "cfg": cfg},
                           os.path.join(out_dir, "judge.pt"))
                print("JUDGE_DONE (early stop)", flush=True)
                return
        torch.save({"judge": judge.state_dict(), "cfg": cfg},
                   os.path.join(out_dir, "judge.pt"))
    print("JUDGE_DONE", flush=True)


if __name__ == "__main__":
    main()
