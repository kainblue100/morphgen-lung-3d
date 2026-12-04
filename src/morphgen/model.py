"""Conditional diffusion model for 2D histomorphology.

Design: plain UNet2DModel; conditioning entirely by input concatenation:
  [noisy RGB (3)] + [density map (1)] + [type-fraction planes (n_types)]
This avoids fragile time-embedding surgery and trains stably on a single GPU.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F
from diffusers import DDPMScheduler, UNet2DModel


class MorphDiffusion(nn.Module):
    def __init__(self, cfg):
        super().__init__()
        d = cfg["diffusion"]
        self.n_types = cfg["cell"]["n_types"]
        self.image_size = d["image_size"]
        in_ch = d["in_channels"] + d["cond_map_channels"] + self.n_types
        block_types_down, block_types_up = [], []
        for i in range(len(d["channel_mults"])):
            res = d["image_size"] // (2 ** i)
            attn = res in d["attention_resolutions"]
            block_types_down.append("AttnDownBlock2D" if attn else "DownBlock2D")
        for i in reversed(range(len(d["channel_mults"]))):
            res = d["image_size"] // (2 ** i)
            attn = res in d["attention_resolutions"]
            block_types_up.append("AttnUpBlock2D" if attn else "UpBlock2D")
        self.unet = UNet2DModel(
            sample_size=d["image_size"],
            in_channels=in_ch,
            out_channels=d["in_channels"],
            layers_per_block=d["num_res_blocks"],
            block_out_channels=[d["base_channels"] * m for m in d["channel_mults"]],
            down_block_types=block_types_down,
            up_block_types=block_types_up,
            attention_head_dim=8,
        )
        self.scheduler = DDPMScheduler(
            num_train_timesteps=d["num_train_timesteps"],
            beta_schedule=d["beta_schedule"],
            prediction_type="epsilon",
        )

    def build_condition(self, density, types, image_size):
        """density: (B,1,ds,ds); types: (B,n_types) -> concatenated condition tensor."""
        dmap = F.interpolate(density, size=(image_size, image_size),
                             mode="bilinear", align_corners=False)
        planes = types[:, :, None, None].expand(-1, -1, image_size, image_size)
        return torch.cat([dmap, planes], dim=1)

    def forward(self, img, density, types, noise, timesteps):
        noisy = self.scheduler.add_noise(img, noise, timesteps)
        cond = self.build_condition(density, types, img.shape[-1])
        pred = self.unet(torch.cat([noisy, cond], dim=1), timesteps).sample
        return F.mse_loss(pred, noise)

    @torch.no_grad()
    def sample(self, density, types, num_steps=50, guidance_hint=None, generator=None,
               start_image=None, start_strength=None):
        """DDPM sampling; optionally SDEdit-style partial diffusion from start_image."""
        device = next(self.parameters()).device
        B = density.shape[0]
        sched = DDPMScheduler(num_train_timesteps=self.scheduler.config.num_train_timesteps,
                              beta_schedule=self.scheduler.config.beta_schedule,
                              prediction_type="epsilon")
        sched.set_timesteps(num_steps, device=device)
        cond = self.build_condition(density.to(device), types.to(device), self.image_size)
        if start_image is not None and start_strength is not None:
            # partial noising of previous slice -> structure-preserving variation
            t0 = int(len(sched.timesteps) * start_strength)
            t_start = sched.timesteps[t0]
            noise = torch.randn(start_image.shape, device=device, generator=generator)
            img = sched.add_noise(start_image.to(device), noise, t_start)
            timesteps = sched.timesteps[t0:]
        else:
            img = torch.randn(B, 3, self.image_size, self.image_size,
                              device=device, generator=generator)
            timesteps = sched.timesteps
        for t in timesteps:
            pred = self.unet(torch.cat([img, cond], dim=1), t).sample
            img = sched.step(pred, t, img, generator=generator).prev_sample
        return img.clamp(-1, 1)
