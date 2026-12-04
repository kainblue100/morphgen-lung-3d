"""Smoke-test the TorchScript PanNuke HoverNet on real patches.

Pipeline per 512px @0.5um/px patch:
  upscale 2x -> 1024 (now 0.25um/px, matching model training spacing)
  tile into 4x4 windows of 256px, batch through the model
  aggregate: nuclear-pixel density map (64x64) + 5-type fractions
"""
import glob
import os
import sys

import numpy as np
import torch
from PIL import Image

WEIGHTS = "/mnt/storage/bzhang/morphgen/weights/torchscript_model.pt"
PATCH_DIR = "/mnt/storage/bzhang/morphgen/data/patches"
OUT = "/mnt/storage/bzhang/morphgen/runs/hovernet_test"
os.makedirs(OUT, exist_ok=True)

model = torch.jit.load(WEIGHTS, map_location="cuda").eval()
print("model loaded")

paths = sorted(glob.glob(os.path.join(PATCH_DIR, "*", "*.jpg")))[:4]
print("testing", len(paths), "patches")

dens_maps, type_vecs = [], []
with torch.no_grad():
    for p in paths[:2]:
        img = Image.open(p).convert("RGB").resize((1024, 1024), Image.BILINEAR)
        arr = np.asarray(img, dtype=np.float32) / 255.0
        tiles = []
        for iy in range(4):
            for ix in range(4):
                tiles.append(arr[iy*256:(iy+1)*256, ix*256:(ix+1)*256])
        x = torch.from_numpy(np.stack(tiles[:4])).permute(0, 3, 1, 2).contiguous().cuda()
        out = model(x)
        if isinstance(out, (list, tuple)):
            outs = list(out)
        elif isinstance(out, dict):
            outs = list(out.values())
        else:
            outs = [out]
        if p == paths[0]:
            for i, o in enumerate(outs):
                print(f"out[{i}]: {tuple(o.shape)} {o.dtype}")
        # identify branches by channel count: np=2, hv=2, tp=6
        np_b = hv_b = tp_b = None
        for o in outs:
            c = o.shape[1]
            if c == 6:
                tp_b = o
            elif c == 2 and np_b is None:
                np_b = o
            elif c == 2:
                hv_b = o
        np_prob = torch.softmax(np_b, dim=1)[:, 1]          # (B,h,w) nuclear prob
        tp_prob = torch.softmax(tp_b, dim=1)                # (B,6,h,w)
        B, h, w = np_prob.shape
        scale = 256 // h
        # stitch tiles back to full 1024x1024 field (in tile-output coords)
        side = h
        nuc = np_prob.reshape(4, 4, side, side).permute(0, 2, 1, 3).reshape(4*side, 4*side)
        typ = tp_prob.reshape(16, 6, side, side)
        # density map 64x64: mean nuclear prob in each block (over full patch)
        D = 4 * side
        cell = D // 64
        dens = nuc.reshape(64, cell, 64, cell).mean(dim=(1, 3)).cpu().numpy()
        # type fractions over confident nuclear pixels
        mask = (nuc > 0.5).reshape(16, 1, side, side).expand_as(typ)
        tsum = (typ * mask).sum(dim=(0, 2, 3))
        total = float(tsum.sum()) + 1e-6
        tvec = (tsum / total).cpu().numpy()  # order: bg? -> check: 6 classes incl background
        dens_maps.append(dens)
        type_vecs.append(tvec)
        print(os.path.basename(p), "dens_mean=%.3f" % dens.mean(), "tvec=", np.round(tvec, 3))

np.savez(os.path.join(OUT, "hovernet_test.npz"),
         dens=np.stack(dens_maps), types=np.stack(type_vecs))
print("TS_TEST_DONE")
