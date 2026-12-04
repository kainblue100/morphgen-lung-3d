"""Export hi-res zstack with cell-level enhancement.

Post-processing on the float volume before export:
  1. mild Z-axis smoothing (kills inter-slice banding, keeps gland continuity)
  2. per-slice unsharp mask in XY (crisps nuclei / cell borders)
Exports tif / nrrd / raw rgb + json for the web viewer.
"""
import json
import sys

import numpy as np
import torch
from scipy.ndimage import gaussian_filter, gaussian_filter1d

SRC = sys.argv[1] if len(sys.argv) > 1 else "runs/zstack_hi/volume3d.pt"
DST = sys.argv[2] if len(sys.argv) > 2 else "runs/zstack_hi"

vol = torch.load(SRC, map_location="cpu")["volume"].numpy().astype(np.float32)  # (Z,3,H,W) [-1,1]
Z, C, H, W = vol.shape
print("volume:", vol.shape)

# 1) Z-axis smoothing (axis 0), small sigma so 3D structures survive
vol = gaussian_filter1d(vol, sigma=0.8, axis=0, mode="nearest")

# 2) XY unsharp mask per slice/channel
blur = gaussian_filter(vol, sigma=(0, 0, 1.2, 1.2), mode="nearest")
vol = np.clip(vol + 0.6 * (vol - blur), -1.0, 1.0)

u8 = np.clip((vol + 1) / 2 * 255, 0, 255).astype(np.uint8).transpose(0, 2, 3, 1)  # (Z,H,W,3)

import tifffile
tifffile.imwrite(f"{DST}/volume3d.tif", u8, photometric="rgb")
print("tiff saved")

try:
    import nrrd
except ImportError:
    import subprocess
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pynrrd"], check=True)
    import nrrd
nrrd.write(f"{DST}/volume3d.nrrd", u8.transpose(3, 2, 1, 0).copy())
print("nrrd saved")

u8.tofile(f"{DST}/volume3d.rgb")
json.dump({"z": int(Z), "h": int(H), "w": int(W)}, open(f"{DST}/volume3d.json", "w"))
print("raw saved", "EXPORT_HI_DONE")
