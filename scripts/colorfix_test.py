import glob

import cv2
import numpy as np
import torch
import torchvision.utils as vutils

from morphgen.model import MorphDiffusion
from morphgen.sample import sample_conditions
from morphgen.utils import load_cfg

cfg = load_cfg("configs/base.yaml")
ck = torch.load("runs/diffusion/latest.pt", map_location="cpu")
m = MorphDiffusion(cfg).eval()
m.load_state_dict(ck["model"])
print("ckpt step:", ck["step"])

files = sorted(glob.glob("data/patches/*/*.jpg"))[:500]
real = np.stack([cv2.cvtColor(cv2.resize(cv2.imread(f), (256, 256)),
                              cv2.COLOR_BGR2RGB) for f in files]).astype(np.float32) / 127.5 - 1
rmean = torch.from_numpy(real.mean(axis=(0, 1, 2))).float()
rstd = torch.from_numpy(real.std(axis=(0, 1, 2))).float()
print("real mean/std:", rmean.numpy().round(3), rstd.numpy().round(3))

rng = np.random.default_rng(3)
d, t = sample_conditions(cfg, 8, "cpu", rng)
x = m.sample(d, t, num_steps=50)
print("raw gen mean/std:", x.mean(dim=(0, 2, 3)).numpy().round(3),
      x.std(dim=(0, 2, 3)).numpy().round(3))

gmean = x.mean(dim=(0, 2, 3), keepdim=True)
gstd = x.std(dim=(0, 2, 3), keepdim=True)
xc = (x - gmean) / gstd.clamp(min=1e-4) * rstd[None, :, None, None] + rmean[None, :, None, None]
xc = xc.clamp(-1, 1)
vutils.save_image(torch.cat([x, xc]), "runs/diffusion/colorfix_test.png", nrow=8,
                  normalize=True, value_range=(-1, 1))
print("COLORFIX_DONE")
