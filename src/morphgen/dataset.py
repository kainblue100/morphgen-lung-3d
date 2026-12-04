"""Dataset: patch image + (density map, type vector) condition."""
import glob
import os

import cv2
import numpy as np
import torch
from torch.utils.data import Dataset


class MorphDataset(Dataset):
    def __init__(self, patch_dir, cond_dir, image_size=256, augment=True):
        self.image_size = image_size
        self.augment = augment
        self.items = []
        for p in sorted(glob.glob(os.path.join(patch_dir, "*", "*.jpg"))):
            rel = os.path.basename(os.path.dirname(p)) + "__" + os.path.basename(p)[:-4] + ".npz"
            c = os.path.join(cond_dir, rel)
            if os.path.exists(c):
                self.items.append((p, c))
        if not self.items:
            raise RuntimeError(f"no (patch, condition) pairs in {patch_dir} / {cond_dir}")

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        p, c = self.items[i]
        rgb = cv2.cvtColor(cv2.imread(p), cv2.COLOR_BGR2RGB)
        cond = np.load(c)
        density, types = cond["density"], cond["types"].astype(np.float32)

        rgb = cv2.resize(rgb, (self.image_size, self.image_size), cv2.INTER_AREA)
        if self.augment:
            k = np.random.randint(4)
            rgb = np.rot90(rgb, k).copy()
            density = np.rot90(density, k).copy()
            if np.random.rand() < 0.5:
                rgb = rgb[:, ::-1].copy()
                density = density[:, ::-1].copy()

        img = torch.from_numpy(rgb).permute(2, 0, 1).float() / 127.5 - 1.0
        dmap = torch.from_numpy(density)[None].float()
        tvec = torch.from_numpy(types)
        return {"img": img, "density": dmap, "types": tvec, "path": p}
