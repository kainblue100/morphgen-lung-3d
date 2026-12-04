"""Render a rotating volume animation (MIP-style, nuclei as dense structures)."""
import numpy as np
import torch
from scipy.ndimage import rotate
from PIL import Image

vol = torch.load("runs/final/zstack/volume3d.pt", map_location="cpu")["volume"]  # (Z,3,H,W)
u8 = (((vol + 1) / 2) * 255).clamp(0, 255).byte().permute(0, 2, 3, 1).numpy().astype(np.float32)
Z, H, W, C = u8.shape
print("volume", u8.shape)

# density: darkness of blue+red channels (hematoxylin) emphasizes nuclei
brightness = u8.mean(axis=-1)
density = (255.0 - brightness)

frames = []
n_frames = 48
for i in range(n_frames):
    ang = 360.0 * i / n_frames
    # rotate in Z-X plane (yaw), keeping H as vertical
    rot = np.stack([rotate(u8[..., c], ang, axes=(0, 2), reshape=False, order=1, mode="constant", cval=235)
                    for c in range(3)], axis=-1)
    dens = rotate(density, ang, axes=(0, 2), reshape=False, order=1, mode="constant", cval=0)
    idx = dens.argmax(axis=2)                    # (Z,H) front-most dense voxel along X
    zz, hh = np.meshgrid(np.arange(Z), np.arange(H), indexing="ij")
    frame = rot[zz, hh, idx].transpose(1, 0, 2)  # (H,Z,3): H vertical, Z horizontal
    frame = np.repeat(frame, 2, axis=1)          # upscale Z for aspect
    # depth shading: closer = brighter
    depth = (idx / (W - 1)).T
    depth = np.repeat(depth, 2, axis=1)
    frame = frame * (0.75 + 0.25 * (1 - depth))[..., None]
    frame = np.clip(frame * 1.15 + 20, 0, 255)   # lift brightness
    frames.append(Image.fromarray(frame.astype(np.uint8)))
    if i % 12 == 0:
        print("frame", i, flush=True)

frames[0].save("runs/final/zstack/volume3d_rotation.gif", save_all=True,
               append_images=frames[1:], duration=80, loop=0)
print("GIF_DONE")
