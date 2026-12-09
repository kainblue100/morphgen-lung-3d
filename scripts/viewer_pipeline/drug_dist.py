# -*- coding: utf-8 -*-
"""Per-vertex distance from tumor meshes to nearest warped CODA vasculature vertex.
Used by viewer for drug delivery gradient exp(-d/L). Runs on server.
"""
import numpy as np, gzip, json, os
from scipy.spatial import cKDTree

BASE = "/mnt/storage/bzhang/morphgen/runs/hybrid_web"
OUT = os.path.join(BASE, "dynamics")

def load_mesh(path):
    with gzip.open(path, "rb") as f:
        buf = f.read()
    nv = np.frombuffer(buf, np.uint32, 1, 0)[0]
    verts = np.frombuffer(buf, np.float32, nv * 3, 8).reshape(-1, 3).copy()
    return verts

vess = load_mesh(os.path.join(BASE, "coda_vasculature_warped.bin.gz"))
print("vasculature verts:", vess.shape, flush=True)
tree = cKDTree(vess)

for key in ["mda_mets488", "mda_mets561", "coda_cancer_warped"]:
    tv = load_mesh(os.path.join(BASE, f"{key}.bin.gz"))
    d, _ = tree.query(tv, k=1, workers=-1)
    d.astype(np.float32).tofile(os.path.join(OUT, f"drugdist_{key}.bin"))
    print(f"{key}: {tv.shape[0]} verts, dist um median {np.median(d):.1f} p10 {np.percentile(d,10):.1f} p90 {np.percentile(d,90):.1f} max {d.max():.1f}", flush=True)
print("DONE")
