"""Stage 3a: train the conditional diffusion model (2D morphological model)."""
import argparse
import copy
import os

import numpy as np
import torch
import torchvision.utils as vutils
from torch.utils.data import DataLoader

from morphgen.dataset import MorphDataset
from morphgen.model import MorphDiffusion
from morphgen.utils import ensure_dir, load_cfg, set_seed


class EMA:
    def __init__(self, model, decay):
        self.decay = decay
        self.shadow = copy.deepcopy(model).eval()
        for p in self.shadow.parameters():
            p.requires_grad_(False)

    @torch.no_grad()
    def update(self, model):
        for s, p in zip(self.shadow.parameters(), model.parameters()):
            s.mul_(self.decay).add_(p.detach(), alpha=1 - self.decay)
        for s, p in zip(self.shadow.buffers(), model.buffers()):
            s.copy_(p)


@torch.no_grad()
def log_samples(model, batch, out_path, device):
    model.eval()
    gen = model.sample(batch["density"][:8], batch["types"][:8], num_steps=50)
    real = batch["img"][:8].to(device)
    grid = vutils.make_grid(torch.cat([real, gen]), nrow=8, normalize=True, value_range=(-1, 1))
    vutils.save_image(grid, out_path)
    model.train()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--resume", default="")
    ap.add_argument("--max-steps", type=int, default=0)
    args = ap.parse_args()
    cfg = load_cfg(args.config)
    d = cfg["diffusion"]
    set_seed(42)
    device = "cuda"
    out_dir = ensure_dir(d["out_dir"])

    ds = MorphDataset(cfg["data"]["patch_dir"], cfg["data"]["cond_dir"],
                      image_size=d["image_size"])
    print(f"dataset: {len(ds)} patches", flush=True)
    dl = DataLoader(ds, batch_size=d["batch_size"], shuffle=True,
                    num_workers=8, pin_memory=True, drop_last=True)

    model = MorphDiffusion(cfg).to(device)
    ema = EMA(model, d["ema_decay"])
    opt = torch.optim.AdamW(model.parameters(), lr=d["lr"], weight_decay=1e-4)
    scaler_enabled = d["mixed_precision"] == "fp16"
    scaler = torch.cuda.amp.GradScaler(enabled=scaler_enabled)
    autocast_dtype = torch.bfloat16 if d["mixed_precision"] == "bf16" else torch.float16

    start_step = 0
    if args.resume and os.path.exists(args.resume):
        ck = torch.load(args.resume, map_location="device")
        model.load_state_dict(ck["model"])
        ema.shadow.load_state_dict(ck["ema"])
        opt.load_state_dict(ck["opt"])
        for g in opt.param_groups:
            g["lr"] = d["lr"]  # apply cfg lr after resume (fine-tuning)
        start_step = ck["step"]
        print(f"resumed from step {start_step}", flush=True)

    max_steps = args.max_steps or d["max_steps"]
    step, accum_loss = start_step, 0.0
    model.train()
    it = iter(dl)
    while step < max_steps:
        try:
            batch = next(it)
        except StopIteration:
            it = iter(dl)
            batch = next(it)
        img = batch["img"].to(device, non_blocking=True)
        density = batch["density"].to(device, non_blocking=True)
        types = batch["types"].to(device, non_blocking=True)
        noise = torch.randn_like(img)
        t = torch.randint(0, d["num_train_timesteps"], (img.shape[0],), device=device).long()

        with torch.autocast("cuda", dtype=autocast_dtype, enabled=d["mixed_precision"] != "off"):
            loss = model(img, density, types, noise, t) / d["grad_accum"]
        scaler.scale(loss).backward()
        accum_loss += loss.item()
        if (step + 1) % d["grad_accum"] == 0:
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            scaler.step(opt)
            scaler.update()
            opt.zero_grad(set_to_none=True)
            ema.update(model)

        if step % 100 == 0:
            print(f"step {step} loss {accum_loss:.4f}", flush=True)
            accum_loss = 0.0
        if (step + 1) % d["sample_every"] == 0:
            log_samples(ema.shadow, batch, os.path.join(out_dir, f"samples_{step+1:06d}.png"), device)
        if (step + 1) % d["save_every"] == 0:
            torch.save({"model": model.state_dict(), "ema": ema.shadow.state_dict(),
                        "opt": opt.state_dict(), "step": step + 1, "cfg": cfg},
                       os.path.join(out_dir, "latest.pt"))
        step += 1
    torch.save({"model": model.state_dict(), "ema": ema.shadow.state_dict(),
                "opt": opt.state_dict(), "step": step, "cfg": cfg},
               os.path.join(out_dir, "final.pt"))
    print("TRAIN_DONE", flush=True)


if __name__ == "__main__":
    main()
