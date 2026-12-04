"""Export volume3d.pt to research-friendly 3D formats + raw binary for web viewer."""
import numpy as np
import torch

vol = torch.load("runs/final/zstack/volume3d.pt", map_location="cpu")["volume"]  # (Z,3,H,W) [-1,1]
Z, C, H, W = vol.shape
print("volume:", vol.shape)

u8 = (((vol + 1) / 2) * 255).clamp(0, 255).byte().permute(0, 2, 3, 1).numpy()  # (Z,H,W,3)

import tifffile
tifffile.imwrite("runs/final/zstack/volume3d.tif", u8, photometric="rgb")
print("tiff saved")

try:
    import nrrd
except ImportError:
    import subprocess, sys
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pynrrd"], check=True)
    import nrrd
nrrd.write("runs/final/zstack/volume3d.nrrd", u8.transpose(3, 2, 1, 0).copy())
print("nrrd saved")

# raw binary + meta for web viewer
u8.tofile("runs/final/zstack/volume3d.rgb")
import json
json.dump({"z": Z, "h": H, "w": W}, open("runs/final/zstack/volume3d.json", "w"))
print("raw saved", "EXPORT_DONE")
