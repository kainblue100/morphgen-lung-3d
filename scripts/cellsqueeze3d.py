#!/usr/bin/env python
"""CellSqueeze3D-style volumetric unsqueezing of the painted cell layer
(Kong & Lu, Adv. Sci. 2026, e18706).

Each 2D cell (x, y, z_slice, r_nuc, type) becomes a 3D cell:
  - z-offset dz_i in [-ZMAX, +ZMAX] (PSO-optimized, disperses crowding along z)
  - cell-body radius R_i in [1.5, 2.5] * r_nuc (N/C bounds from the paper)
Constraints (paper Eq.1-4):
  P_R radius bounds, P_Z z bounds, P_O non-interpenetration by nuclear radii
PSO: swarm 40, 100 iters, inertia 0.9->0.4, c1 2.5->1.0, c2 1.0->2.6.

Input : <points>.bin/.json  (N x float32: x, y, z, r_nuc, type)
Output: <out>.bin/.json     (N x float32: x, y, z_new, r_nuc, R, type)
        <out>.ply           nucleus vertices, per-vertex radius + type color
Units : x,y in 2x-slice px (0.5um/px); z in slice index (1 slice = 4 px).
"""
import json, sys, time
import numpy as np
from scipy.spatial import cKDTree

BIN_IN, META_IN, OUT_PREFIX = sys.argv[1], sys.argv[2], sys.argv[3]

ZMAX_SLICES = 4.0
Z_PX = 4.0                # 1 slice = 4 px at 2x XY scale
ALPHA, BETA = 1.5, 2.5    # cell/nucleus radius bounds
LAM_R, LAM_Z, LAM_O = 5e4, 1e4, 1e6
SWARM, ITERS = 28, 80
PAIR_CHUNK = 2_000_000
rng = np.random.default_rng(11)

meta = json.load(open(META_IN, encoding="utf-8"))
raw = np.fromfile(BIN_IN, np.float32).reshape(-1, 5)
xy = raw[:, :2]
z0 = raw[:, 2] * Z_PX               # px
rn = raw[:, 3].copy()
rn[rn < 1.0] = 1.0
typ = raw[:, 4].astype(np.uint8)
N = len(raw)
# cap outlier radii (merged-blob artifacts) before neighbor search
rn_cap = float(np.percentile(rn, 95))
tau = 2.0 * BETA * rn_cap
print(f"N={N} rn_p95={rn_cap:.1f} tau={tau:.1f}", flush=True)

tree = cKDTree(xy)
pairs = tree.query_pairs(tau, output_type="ndarray")
pi, pj = pairs[:, 0], pairs[:, 1]
dxy2 = ((xy[pi] - xy[pj]) ** 2).sum(1)
rmin_pair = np.minimum(rn[pi] + rn[pj], 2.0 * BETA * rn_cap)
P = len(pairs)
print(f"pairs={P}", flush=True)

S = SWARM
dz = rng.uniform(-0.5, 0.5, (S, N)).astype(np.float32) * ZMAX_SLICES * Z_PX
Rc = rng.uniform(1.6, 2.4, (S, N)).astype(np.float32) * rn
vel = np.zeros((S, 2 * N), np.float32)

dz_lo, dz_hi = -ZMAX_SLICES * Z_PX, ZMAX_SLICES * Z_PX
R_lo, R_hi_arr = ALPHA * rn, BETA * rn

def loss(dz_, Rc_):
    L = np.zeros(S, np.float64)
    L += LAM_R * (np.clip(ALPHA * rn - Rc_, 0, None).sum(1) + np.clip(Rc_ - BETA * rn, 0, None).sum(1))
    L += LAM_Z * (np.clip(dz_lo - dz_, 0, None).sum(1) + np.clip(dz_ - dz_hi, 0, None).sum(1))
    zi = z0[None, :] + dz_
    for a in range(0, P, PAIR_CHUNK):
        b = min(a + PAIR_CHUNK, P)
        dzp = zi[:, pi[a:b]] - zi[:, pj[a:b]]
        dist = np.sqrt(dxy2[None, a:b] + dzp * dzp)
        L += LAM_O * np.clip(rmin_pair[None, a:b] - dist, 0, None).sum(1)
    return L

pbest_x = np.concatenate([dz, Rc], 1)
pbest_l = loss(dz, Rc)
gb = int(pbest_l.argmin())
gbest_x = pbest_x[gb].copy()
gbest_l = float(pbest_l[gb])
print(f"init loss {gbest_l:.3e}", flush=True)

t0 = time.time()
for t in range(ITERS):
    w = 0.9 - 0.5 * t / ITERS
    c1 = 2.5 - 1.5 * t / ITERS
    c2 = 1.0 + 1.6 * t / ITERS
    X = np.concatenate([dz, Rc], 1)
    r1 = rng.random((S, 2 * N), np.float32)
    r2 = rng.random((S, 2 * N), np.float32)
    vel = w * vel + c1 * r1 * (pbest_x - X) + c2 * r2 * (gbest_x[None, :] - X)
    X = X + vel
    dz = np.clip(X[:, :N], dz_lo, dz_hi)
    Rc = np.clip(X[:, N:], R_lo[None, :], R_hi_arr[None, :])
    l = loss(dz, Rc)
    better = l < pbest_l
    X = np.concatenate([dz, Rc], 1)
    pbest_x[better] = X[better]
    pbest_l[better] = l[better]
    if l.min() < gbest_l:
        gb = int(l.argmin())
        gbest_x = X[gb].copy()
        gbest_l = float(l[gb])
    if t % 20 == 0 or t == ITERS - 1:
        print(f"iter {t} loss {gbest_l:.3e} {time.time()-t0:.0f}s", flush=True)

dz_f = gbest_x[:N] / Z_PX            # back to slice units
R_f = gbest_x[N:]

out = np.stack([raw[:, 0], raw[:, 1], raw[:, 2] + dz_f, rn, R_f, typ], 1).astype(np.float32)
out.tofile(OUT_PREFIX + ".bin")

meta2 = dict(meta)
meta2["fields"] = ["x", "y", "z", "r_nuc", "R", "type"]
meta2["method"] = "CellSqueeze3D-style PSO unsqueeze (Kong&Lu 2026)"
meta2["z_final_loss"] = gbest_l
with open(OUT_PREFIX + ".json", "w", encoding="utf-8") as f:
    json.dump(meta2, f, ensure_ascii=False, indent=1)

# PLY: nucleus vertices with per-vertex radius + type color
PALETTE = [(220, 38, 38), (37, 99, 235), (22, 163, 74), (234, 179, 8), (147, 51, 234)]
with open(OUT_PREFIX + ".ply", "w") as f:
    f.write("ply\nformat ascii 1.0\n")
    f.write(f"element vertex {N}\n")
    f.write("property float x\nproperty float y\nproperty float z\n")
    f.write("property float radius\n")
    f.write("property uchar red\nproperty uchar green\nproperty uchar blue\n")
    f.write("end_header\n")
    for k in range(N):
        r, g, b = PALETTE[int(typ[k]) - 1]
        f.write(f"{out[k,0]:.2f} {out[k,1]:.2f} {out[k,2]:.2f} {rn[k]:.2f} {r} {g} {b}\n")
print("SQUEEZE_DONE", flush=True)
