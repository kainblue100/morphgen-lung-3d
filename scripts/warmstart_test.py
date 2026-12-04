import glob

import cv2
import numpy as np
import torch
import torchvision.utils as vutils
from diffusers import DDPMScheduler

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
mean_col = torch.from_numpy(real.mean(axis=(0, 1, 2))).float()

sched = DDPMScheduler(num_train_timesteps=1000, beta_schedule="squaredcos_cap_v2")
sched.set_timesteps(100)
rng = np.random.default_rng(3)
d, t = sample_conditions(cfg, 4, "cpu", rng)
cond = m.build_condition(d, t, 256)

for frac, tag in [(0.70, "t70"), (0.85, "t85")]:
    canvas = mean_col[None, :, None, None].expand(4, 3, 256, 256).clone()
    i0 = int(len(sched.timesteps) * frac)
    x = sched.add_noise(canvas, torch.randn_like(canvas), sched.timesteps[i0])
    with torch.no_grad():
        for tt in sched.timesteps[i0:]:
            pred = m.unet(torch.cat([x, cond], 1), tt).sample
            x = sched.step(pred, tt, x).prev_sample
    x = x.clamp(-1, 1)
    print(tag, "RGB mean:", x.mean(dim=(0, 2, 3)).numpy().round(3))
    vutils.save_image(x, "runs/diffusion/warmstart_%s.png" % tag, nrow=4,
                      normalize=True, value_range=(-1, 1))
print("DONE2")
