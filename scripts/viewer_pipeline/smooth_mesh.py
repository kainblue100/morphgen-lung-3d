# -*- coding: utf-8 -*-
"""Taubin smoothing of measured meshes for realistic rendering (non-shrinking,
volume-preserving smoothing). Originals untouched; new *_smooth.bin.gz outputs.
"""
import numpy as np, gzip, os
import trimesh

BASE = "/mnt/storage/bzhang/morphgen/runs/hybrid_web"

def load_mesh(path):
    with gzip.open(path, "rb") as f:
        buf = f.read()
    nv = np.frombuffer(buf, np.uint32, 1, 0)[0]
    nf = np.frombuffer(buf, np.uint32, 1, 4)[0]
    verts = np.frombuffer(buf, np.float32, nv * 3, 8).reshape(-1, 3).copy()
    faces = np.frombuffer(buf, np.uint32, nf * 3, 8 + nv * 12).reshape(-1, 3).copy()
    return verts, faces

def save_mesh(path, verts, faces):
    buf = bytearray()
    buf += np.array([len(verts), len(faces)], dtype=np.uint32).tobytes()
    buf += verts.astype(np.float32).tobytes()
    buf += faces.astype(np.uint32).tobytes()
    with gzip.open(path, "wb", compresslevel=6) as f:
        f.write(bytes(buf))

def vol(v, f):
    m = trimesh.Trimesh(v, f, process=False)
    return m.volume if m.is_watertight else float("nan")

jobs = [
    ("mda_lobe_silhouette", 30),   # lobe: strong smoothing, blocky marching-cubes
    ("mda_vessel_cast", 8),        # vessel cast: gentle, keep thin branches
]
for key, iters in jobs:
    v, f = load_mesh(os.path.join(BASE, f"{key}.bin.gz"))
    m = trimesh.Trimesh(v, f, process=False)
    v0 = vol(v, f)
    trimesh.smoothing.filter_taubin(m, lamb=0.5, nu=-0.53, iterations=iters)
    out = os.path.join(BASE, f"{key}_smooth.bin.gz")
    save_mesh(out, np.asarray(m.vertices), np.asarray(m.faces))
    v1 = vol(np.asarray(m.vertices), np.asarray(m.faces))
    # centroid shift check (smoothing must not translate the organ)
    shift = np.linalg.norm(np.asarray(m.vertices).mean(0) - v.mean(0))
    print(f"{key}: {len(v)}v {len(f)}f, iters={iters}, volume {v0:.3g}->{v1:.3g} ({(v1/v0-1)*100 if v0==v0 else 0:.2f}%), centroid shift {shift:.2f}um", flush=True)
print("DONE")
