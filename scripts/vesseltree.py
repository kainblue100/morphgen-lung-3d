#!/usr/bin/env python
"""Procedural 3D vascular tree through the generated tissue volume
(space colonization + Murray's law radii), exported as a tapered-tube
surface mesh in the same format as vesselseg.py (viewer loads directly).

Rationale: the 256x256x128 generated H&E volume contains gland-like lumens
but no resolvable vessel network; this scaffold layer provides the
Wirtz-lab CODA-style solid vessel rendering as an explicit placeholder
until real vessel stains (CD31) are available.

Usage: vesseltree.py <volume3d.rgb> <out_prefix>
Outputs: <out>_vessels3d.bin/.json   <out>_qc.png
"""
import json, sys, time
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.color import rgb2hed
from PIL import Image

RGB, OUT = sys.argv[1], sys.argv[2]
t0 = time.time()
rng = np.random.default_rng(11)

meta = json.load(open(RGB[:-4] + ".json"))
W, H, Z = meta["w"], meta["h"], meta["z"]
vol = np.fromfile(RGB, np.uint8).reshape(Z, H, W, 3).astype(np.float32) / 255.0

# tissue mask from hematoxylin+eosin optical density
hed = rgb2hed(vol)
od = hed[..., 0] + hed[..., 1]
tissue = od > np.percentile(od, 45)
tissue = ndi.binary_closing(tissue, structure=np.ones((3, 3, 3)))
tz, ty, tx = np.where(tissue)
print(f"tissue voxels {int(tissue.sum())} {time.time()-t0:.0f}s", flush=True)

# ── space colonization ──
NA = 700
ai = rng.choice(len(tz), size=min(NA, len(tz)), replace=False)
att = np.stack([tz[ai], ty[ai], tx[ai]], 1).astype(np.float32)   # (z,y,x)

# roots: two opposite tissue-border points (min-x and max-x faces)
imin = np.argmin(tx); imax = np.argmax(tx)
roots = [np.array([tz[imin], ty[imin], tx[imin]], np.float32),
         np.array([tz[imax], ty[imax], tx[imax]], np.float32)]

nodes = [r.copy() for r in roots]
parent = [-1, -1]
STEP, KILL, INFL = 9.0, 13.0, 50.0
alive = np.ones(len(att), bool)
for it in range(400):
    if not alive.any():
        break
    A = att[alive]
    tree = cKDTree(nodes)
    d, idx = tree.query(A, k=1)
    near = d < INFL
    if not near.any():
        break
    grow = {}
    for a, ni in zip(A[near], idx[near]):
        dvec = a - nodes[ni]
        nrm = np.linalg.norm(dvec)
        if nrm > 1e-6:
            grow.setdefault(ni, []).append(dvec / nrm)
    if not grow:
        break
    for ni, dirs in grow.items():
        dvec = np.mean(dirs, 0)
        dvec /= np.linalg.norm(dvec) + 1e-9
        nn = nodes[ni] + dvec * STEP
        nn[0] = np.clip(nn[0], 2, Z - 3)
        parent.append(ni)
        nodes.append(nn)
    tree = cKDTree(nodes)
    dkill, _ = tree.query(att[alive], k=1)
    alive[np.where(alive)[0][dkill < KILL]] = False
    if it % 50 == 0:
        print(f"iter {it} nodes {len(nodes)} att {int(alive.sum())} {time.time()-t0:.0f}s", flush=True)

nodes = np.array(nodes, np.float32)
print(f"nodes {len(nodes)} {time.time()-t0:.0f}s", flush=True)

# ── Murray's law radii (tips -> roots) ──
children = [[] for _ in range(len(nodes))]
for i, p in enumerate(parent):
    if p >= 0:
        children[p].append(i)
rad = np.full(len(nodes), 2.2, np.float32)
order = np.argsort([len(np.where(np.array(parent) == i)[0]) for i in range(len(nodes))])
# simple post-order: repeatedly process nodes whose children all done
done = np.zeros(len(nodes), bool)
stack = [i for i in range(len(nodes)) if not children[i]]
while stack:
    i = stack.pop()
    if done[i]:
        continue
    if all(done[c] for c in children[i]):
        if children[i]:
            rad[i] = min(12.0, float(np.sum(rad[children[i]] ** 3) ** (1 / 3)))
        done[i] = True
        if parent[i] >= 0:
            stack.append(parent[i])
    else:
        stack.append(i)
        stack.extend(c for c in children[i] if not done[c])

# ── tapered tube mesh (7-gon rings) ──
SIDES = 7
verts, norms, faces = [], [], []
ang = np.linspace(0, 2 * np.pi, SIDES, endpoint=False)
ca, sa = np.cos(ang), np.sin(ang)

def frame(d):
    d = d / (np.linalg.norm(d) + 1e-9)
    a = np.array([1.0, 0, 0]) if abs(d[0]) < 0.9 else np.array([0.0, 1.0, 0])
    u = np.cross(d, a); u /= np.linalg.norm(u) + 1e-9
    v = np.cross(d, u)
    return u, v

for i, p in enumerate(parent):
    if p < 0:
        continue
    p0, p1 = nodes[p], nodes[i]          # (z,y,x)
    d = p1 - p0
    u, vv = frame(d)
    base = len(verts)
    for pt, rr in ((p0, rad[p]), (p1, rad[i])):
        ring = pt[None, :] + rr * (ca[:, None] * u[None, :] + sa[:, None] * vv[None, :])
        nrm = ca[:, None] * u[None, :] + sa[:, None] * vv[None, :]
        verts.extend(ring.tolist()); norms.extend(nrm.tolist())
    for s in range(SIDES):
        s2 = (s + 1) % SIDES
        faces.append([base + s, base + SIDES + s, base + SIDES + s2])
        faces.append([base + s, base + SIDES + s2, base + s2])

verts = np.array(verts, np.float32)      # (z,y,x)
norms = np.array(norms, np.float32)
faces = np.array(faces, np.uint32)
SS = 512 // W
v = np.stack([verts[:, 2] * SS, verts[:, 1] * SS, verts[:, 0]], 1).astype(np.float32)
nrm = np.stack([norms[:, 2], norms[:, 1], norms[:, 0]], 1).astype(np.float32)
with open(f"{OUT}_vessels3d.bin", "wb") as fh:
    v.tofile(fh); nrm.tofile(fh); faces.tofile(fh)
j = {"n_verts": int(len(v)), "n_faces": int(len(faces)), "label": "vessels",
     "color": [0.72, 0.10, 0.10], "n_components": len(roots),
     "note": "procedural space-colonization scaffold (placeholder for CD31 data)"}
with open(f"{OUT}_vessels3d.json", "w") as fh:
    json.dump(j, fh)
print(f"mesh verts {len(v)} faces {len(faces)} {time.time()-t0:.0f}s", flush=True)

# ── QC: tree skeleton projection over tissue projection ──
pj = np.full((H, W, 3), 255, np.uint8)
pj[tissue.any(0)] = [235, 225, 232]
for i, p in enumerate(parent):
    if p < 0:
        continue
    z0, y0, x0 = nodes[p]; z1, y1, x1 = nodes[i]
    n = int(max(abs(y1 - y0), abs(x1 - x0), 1)) + 1
    ys = np.linspace(y0, y1, n).astype(int); xs = np.linspace(x0, x1, n).astype(int)
    pj[ys, xs] = [200, 20, 20]
Image.fromarray(pj).resize((512, 512), Image.NEAREST).save(f"{OUT}_tree_qc.png")
print("VESSELTREE_DONE", flush=True)
