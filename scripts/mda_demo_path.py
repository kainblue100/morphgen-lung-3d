# -*- coding: utf-8 -*-
"""KIMI-DRUG-DEMO-01-ROI: same-specimen single-lesion schematic route.

Reads only MDA_lung2 ROI01 products/raw channels on the authorized server.
Exports one measured/segmented 561 nm lesion, one continuous 6-connected c3
vessel-mask route, and lesion-mask-constrained diffusion paths in FULL MDA
physical coordinates (x,y,z, um), matching hybrid_web meshes.

This does NOT establish perfusion or flow direction. The route is explicitly
labelled schematic. Any failed geometry/mask check raises and prevents delivery.
"""
import gzip, json, os, time
import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes

T0 = time.time()
def log(msg): print(f"[{time.time()-T0:6.2f}s] {msg}", flush=True)

BASE = "/mnt/storage/bzhang/morphgen"
ROI = os.path.join(BASE, "runs/roi01_web")
OUT = os.path.join(BASE, "runs/hybrid_web")
DYN = os.path.join(OUT, "dynamics")
os.makedirs(DYN, exist_ok=True)
Z0, Y0, X0 = 25, 218, 160
Z, Y, X = 180, 85, 96
SP = np.array([2.92, 32.93, 32.93], dtype=float)  # z,y,x um
ORIGIN = np.array([Z0, Y0, X0], dtype=float)
TARGET_CHANNEL = "561"
TARGET_ID = 4
PATH_ID = "MDA_lung2_ROI01_c3_to_561L3_route001"
SEED = 42


def read_gz(path, dtype):
    with gzip.open(path, "rb") as f:
        return np.frombuffer(f.read(), dtype=dtype)


def full_xyz(vox_zyx):
    """ROI voxel coordinates -> full MDA physical (x,y,z) um."""
    a = (np.asarray(vox_zyx, dtype=float) + ORIGIN) * SP
    return a[..., ::-1]


def mesh_vertices(path):
    raw = read_gz(path, np.uint8)
    nv = np.frombuffer(raw[:4], np.uint32)[0]
    return np.frombuffer(raw[8:8 + nv * 12], np.float32).reshape(-1, 3)


def mask_graph(mask):
    """Six-neighbour graph: each edge lies in the union of two mask voxels."""
    coords = np.argwhere(mask)
    lookup = np.full(mask.shape, -1, dtype=np.int32)
    lookup[tuple(coords.T)] = np.arange(len(coords), dtype=np.int32)
    rows, cols, weights = [], [], []
    for axis in range(3):
        nxt = coords.copy()
        nxt[:, axis] += 1
        valid = nxt[:, axis] < mask.shape[axis]
        src = coords[valid]
        dst = nxt[valid]
        inside = mask[tuple(dst.T)]
        src, dst = src[inside], dst[inside]
        rows.append(lookup[tuple(src.T)])
        cols.append(lookup[tuple(dst.T)])
        weights.append(np.full(len(src), SP[axis]))
    r = np.concatenate(rows); c = np.concatenate(cols); w = np.concatenate(weights)
    graph = csr_matrix((w, (r, c)), shape=(len(coords), len(coords)))
    graph = graph + graph.T
    return coords, lookup, graph


def backtrack(predecessors, source, destination):
    """Dijkstra predecessors from source -> ordered source..destination nodes."""
    out = [int(destination)]
    cur = int(destination)
    while cur != int(source):
        cur = int(predecessors[cur])
        if cur < 0:
            raise RuntimeError("broken predecessor chain")
        out.append(cur)
        if len(out) > len(predecessors):
            raise RuntimeError("predecessor cycle")
    return out[::-1]


log("load MDA_lung2 ROI01 masks and raw c3")
ves = read_gz(os.path.join(ROI, "mask_vessel.bin.gz"), np.uint8).reshape(Z, Y, X) > 0
labels = read_gz(os.path.join(ROI, "labels_tumor.bin.gz"), np.uint16).reshape(Z, Y, X, 2)
target = labels[..., 1] == TARGET_ID
c3 = np.load(os.path.join(BASE, "data/lego/mda_lung2_L3_c3.npy"), mmap_mode="r")[Z0:Z0+Z, Y0:Y0+Y, X0:X0+X]
assert target.sum() == 7748, f"unexpected target voxel count: {target.sum()}"
overlap = np.argwhere(ves & target)
assert len(overlap) > 0, "no vessel/target overlap candidate; delivery must be disabled"
log(f"target 561 label {TARGET_ID}: {target.sum()} voxels; overlap candidates={len(overlap)}")

# Select an overlap site in the largest 6-connected vessel component represented.
vlabels, nvcomp = ndi.label(ves, structure=np.array([[[0,0,0],[0,1,0],[0,0,0]],
                                                      [[0,1,0],[1,1,1],[0,1,0]],
                                                      [[0,0,0],[0,1,0],[0,0,0]]], dtype=np.uint8))
ov_comps = {}
for v in overlap:
    cid = int(vlabels[tuple(v)])
    ov_comps.setdefault(cid, []).append(v)
assert 0 not in ov_comps
best_cid = max(ov_comps, key=lambda cid: int((vlabels == cid).sum()))
site_candidates = np.array(ov_comps[best_cid])
# Deterministic site: highest measured c3 intensity, then lexical voxel ID.
site_candidates = sorted(site_candidates.tolist(),
                         key=lambda v: (-float(c3[tuple(v)]), tuple(v)))
site_vox = np.array(site_candidates[0], dtype=int)
log(f"vessel component {best_cid}: {(vlabels == best_cid).sum()} voxels; site zyx={site_vox.tolist()}")

log("build six-connected vessel graph and select fixed entry")
vcoords, vlookup, vgraph = mask_graph(ves)
site_node = int(vlookup[tuple(site_vox)])
vdist, vpred = dijkstra(vgraph, directed=False, indices=site_node, return_predecessors=True)
veuclid = np.linalg.norm((vcoords - site_vox) * SP, axis=1)
degree = np.diff(vgraph.indptr)
valid = np.isfinite(vdist) & (vdist >= 600) & (vdist <= 2400) & (veuclid >= 250)
assert valid.any(), "no same-specimen continuous route of required length; delivery must be disabled"
directness = veuclid[valid] / np.maximum(vdist[valid], 1)
score = 2 * directness - np.abs(vdist[valid] - 1200) / 1200 + 0.25 * (degree[valid] == 1)
entry_node = int(np.flatnonzero(valid)[int(np.argmax(score))])
route_nodes = backtrack(vpred, site_node, entry_node)[::-1]  # fixed entry -> site
route_vox = vcoords[route_nodes]
delta = np.abs(np.diff(route_vox, axis=0))
assert np.all(delta.sum(axis=1) == 1), "route contains a diagonal or skipped voxel"
assert np.all(ves[tuple(route_vox.T)]), "route leaves vessel mask"
route_xyz = full_xyz(route_vox)
seg = np.linalg.norm(np.diff(route_xyz, axis=0), axis=1)
arc = np.concatenate([[0.0], np.cumsum(seg)])
assert abs(arc[-1] - vdist[entry_node]) < 1e-4
raw_route = np.asarray(c3[tuple(route_vox.T)])
assert raw_route.min() >= 5970
entry_vox = route_vox[0]
log(f"route {PATH_ID}: {len(route_vox)} voxels, L={arc[-1]:.1f}um, raw c3 min={raw_route.min()}")

log("compute diffusion paths wholly inside the declared target mask")
tcoords, tlookup, tgraph = mask_graph(target)
tsite = int(tlookup[tuple(site_vox)])
tdist, tpred = dijkstra(tgraph, directed=False, indices=tsite, return_predecessors=True)
reachable = np.flatnonzero(np.isfinite(tdist) & (tdist > 0))
assert len(reachable) >= 32, "insufficient reachable target-mask voxels for local diffusion"
rng = np.random.default_rng(SEED)
seed_nodes = np.sort(rng.choice(reachable, size=min(240, len(reachable)), replace=False))
diffusion_paths = []
for node in seed_nodes:
    tv = tcoords[backtrack(tpred, tsite, int(node))]
    assert np.all(target[tuple(tv.T)])
    assert np.all(np.abs(np.diff(tv, axis=0)).sum(axis=1) == 1)
    diffusion_paths.append(np.round(full_xyz(tv), 3).tolist())
max_diffusion = float(max(tdist[seed_nodes]))
log(f"diffusion paths={len(diffusion_paths)}, max geodesic={max_diffusion:.1f}um")

log("export unsmoothed single-lesion mesh in full MDA coordinates")
mv, mf, _, _ = marching_cubes(np.pad(target.astype(np.float32), 1), level=0.5)
mv -= 1.0
mesh_xyz = np.ascontiguousarray(full_xyz(mv), dtype=np.float32)
mf = np.ascontiguousarray(mf, dtype=np.uint32)
mesh_path = os.path.join(OUT, "mda_demo_lesion.bin.gz")
with gzip.open(mesh_path, "wb") as f:
    f.write(np.array([len(mesh_xyz), len(mf)], np.uint32).tobytes())
    f.write(mesh_xyz.tobytes())
    f.write(mf.tobytes())
site_xyz = full_xyz(site_vox)
weights = np.exp(-np.linalg.norm(mesh_xyz - site_xyz, axis=1) / 100.0).astype(np.float32)
weights.tofile(os.path.join(DYN, "mda_demo_signal.bin"))

# Coordinate reconciliation against the existing full-specimen display meshes.
full561 = mesh_vertices(os.path.join(OUT, "mda_mets561.bin.gz"))
fullv = mesh_vertices(os.path.join(OUT, "mda_vessel_cast.bin.gz"))
d561, _ = cKDTree(full561).query(mesh_xyz)
dv, _ = cKDTree(fullv).query(route_xyz)
other = ((labels[..., 1] > 0) & ~target) | (labels[..., 0] > 0)
other_xyz = full_xyz(np.argwhere(other))
d_other = float(cKDTree(other_xyz).query(site_xyz)[0]) if len(other_xyz) else None

report = {
    "schema": "kimi-drug-demo-roi-v1",
    "specimen": "MDA_lung2",
    "dataset": "LeGO-3D S-BIAD2145",
    "specimen_kind": "MDA-MB-231 breast-cancer mouse lung metastasis model; not human primary LUAD",
    "target": {
        "id": f"MDA_lung2:ROI01:c2:label-{TARGET_ID}",
        "channel": "c2 / 561nm tdTomato",
        "label_id": TARGET_ID,
        "n_voxels": int(target.sum()),
        "mesh": "mda_demo_lesion.bin.gz",
        "signal": "mda_demo_signal.bin",
        "mesh_smoothing": "none; marching cubes on declared segmented mask",
        "n_mesh_vertices": int(len(mesh_xyz)),
        "n_mesh_faces": int(len(mf)),
    },
    "vessel": {
        "channel": "c3 / 638nm vascular cast",
        "mask": "ROI01 mask_vessel.bin.gz; measured c3>p93 (threshold 5970)",
        "component_id": best_cid,
        "component_voxels": int((vlabels == best_cid).sum()),
    },
    "path_id": PATH_ID,
    "route_status": "示意路径：同标本血管掩膜内连续；真实供血关系与流向未证实",
    "delivery_enabled": True,
    "entry_id": f"MDA_lung2:ROI01:c3:voxel-zyx-{entry_vox.tolist()}",
    "site_id": f"MDA_lung2:ROI01:c3+c2:voxel-zyx-{site_vox.tolist()}",
    "entry": np.round(route_xyz[0], 3).tolist(),
    "site": np.round(site_xyz, 3).tolist(),
    "entry_voxel_zyx": entry_vox.tolist(),
    "site_voxel_zyx": site_vox.tolist(),
    "path": np.round(route_xyz, 3).tolist(),
    "arc": np.round(arc, 3).tolist(),
    "length_um": round(float(arc[-1]), 3),
    "site_arc_um": round(float(arc[-1]), 3),
    "diffusion_paths": diffusion_paths,
    "local_mask": {
        "id": f"MDA_lung2:ROI01:c2:label-{TARGET_ID}",
        "kind": "segmented lesion volume; no synthetic tissue added",
        "diffusion_path_count": len(diffusion_paths),
        "max_geodesic_um": round(max_diffusion, 3),
    },
    "timing_s": {"duration": 6.0, "arrival_threshold": 3.2, "fade_start": 5.2},
    "coordinate_transform": {
        "input": "ROI01 L3 voxel (z,y,x)",
        "output": "full MDA physical (x,y,z), micrometres",
        "formula": "xyz_um = reverse_zyx((voxel_zyx + [25,218,160]) * [2.92,32.93,32.93])",
        "roi_origin_zyx": [Z0, Y0, X0],
        "voxel_zyx_um": SP.tolist(),
    },
    "verification": {
        "route_all_voxels_inside_c3_mask": True,
        "route_all_steps_face_connected": True,
        "route_no_skipped_voxels": True,
        "route_raw_c3_min": float(raw_route.min()),
        "route_raw_c3_median": float(np.median(raw_route)),
        "diffusion_all_voxels_inside_target_mask": True,
        "diffusion_all_steps_face_connected": True,
        "single_lesion_to_existing_full561_surface_um": {
            "median": float(np.median(d561)), "p95": float(np.percentile(d561, 95)), "max": float(d561.max())},
        "route_to_existing_full_vessel_surface_um": {
            "median": float(np.median(dv)), "p95": float(np.percentile(dv, 95)), "max": float(dv.max())},
        "site_to_nearest_other_segmented_lesion_um": d_other,
        "independent_perfusion_validation": "unverified",
        "flow_direction_validation": "unverified",
    },
    "provenance": {
        "script": "/mnt/storage/bzhang/morphgen/scripts/mda_demo_path.py",
        "outputs": "/mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/mda_demo.json; /mnt/storage/bzhang/morphgen/runs/hybrid_web/mda_demo_lesion.bin.gz",
        "seed": SEED,
    },
}
json_path = os.path.join(DYN, "mda_demo.json")
with open(json_path, "w", encoding="utf-8") as f:
    json.dump(report, f, ensure_ascii=False, indent=1)
log(f"wrote {json_path} and {mesh_path}")
log("DONE")
