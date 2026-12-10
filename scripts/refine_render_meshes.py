# -*- coding: utf-8 -*-
"""Create display-only constrained Taubin meshes; preserve raw measured geometry."""
from pathlib import Path
import gzip
import json
import numpy as np
import trimesh

BASE = Path('/mnt/storage/bzhang/morphgen/runs/hybrid_web')

def load_mesh(path):
    with gzip.open(path, 'rb') as f:
        buf = f.read()
    nv = int(np.frombuffer(buf, np.uint32, 1, 0)[0])
    nf = int(np.frombuffer(buf, np.uint32, 1, 4)[0])
    verts = np.frombuffer(buf, np.float32, nv * 3, 8).reshape(-1, 3).copy()
    faces = np.frombuffer(buf, np.uint32, nf * 3, 8 + nv * 12).reshape(-1, 3).copy()
    return verts, faces

def save_mesh(path, verts, faces):
    with gzip.open(path, 'wb', compresslevel=6) as f:
        f.write(np.array([len(verts), len(faces)], dtype=np.uint32).tobytes())
        f.write(np.asarray(verts, dtype=np.float32).tobytes())
        f.write(np.asarray(faces, dtype=np.uint32).tobytes())

def boundary_vertices(mesh):
    edges = mesh.edges_sorted
    _, inverse, counts = np.unique(edges, axis=0, return_inverse=True, return_counts=True)
    open_edges = edges[(counts == 1)[inverse]]
    return np.unique(open_edges.ravel()) if len(open_edges) else np.array([], dtype=int)

jobs = [
    ('mda_vessel_cast.bin.gz', 'mda_vessel_cast_soft.bin.gz', 6, 90.0),
    ('mda_mets488.bin.gz', 'mda_mets488_soft.bin.gz', 5, 60.0),
    ('mda_mets561.bin.gz', 'mda_mets561_soft.bin.gz', 5, 60.0),
    ('mda_demo_lesion.bin.gz', 'mda_demo_lesion_soft.bin.gz', 5, 45.0),
    ('coda_vasculature_warped.bin.gz', 'coda_vasculature_warped_soft.bin.gz', 4, 100.0),
    ('coda_bronchioles_warped.bin.gz', 'coda_bronchioles_warped_soft.bin.gz', 4, 100.0),
    ('coda_cancer_warped.bin.gz', 'coda_cancer_warped_soft.bin.gz', 5, 70.0),
]
report = {
    'method': 'Constrained Taubin display smoothing; open-boundary vertices frozen each iteration; residual outliers restored; vertex order and faces retained; raw meshes untouched',
    'lambda': 0.5,
    'nu': -0.53,
    'units': 'um',
    'note': 'Display geometry only. Smoothing is not new measured anatomy and must not be used as a segmentation measurement.',
    'meshes': {},
}
for src_name, out_name, iterations, max_allowed in jobs:
    src = BASE / src_name
    if not src.exists():
        print(f'MISSING {src}', flush=True)
        continue
    v, f = load_mesh(src)
    raw = v.copy()
    mesh = trimesh.Trimesh(v, f, process=False)
    fixed = boundary_vertices(mesh)
    raw_watertight = bool(mesh.is_watertight)
    raw_volume = float(abs(mesh.volume)) if raw_watertight else None
    for _ in range(iterations):
        trimesh.smoothing.filter_taubin(mesh, lamb=0.5, nu=-0.53, iterations=1)
        if len(fixed):
            mesh.vertices[fixed] = raw[fixed]
    displacement = np.linalg.norm(np.asarray(mesh.vertices) - raw, axis=1)
    outliers = displacement > max_allowed
    if np.any(outliers):
        mesh.vertices[outliers] = raw[outliers]
        displacement = np.linalg.norm(np.asarray(mesh.vertices) - raw, axis=1)
    out = BASE / out_name
    save_mesh(out, mesh.vertices, mesh.faces)
    item = {
        'source': src_name,
        'display': out_name,
        'iterations': iterations,
        'vertices': int(len(v)),
        'faces': int(len(f)),
        'raw_watertight': raw_watertight,
        'display_watertight': bool(mesh.is_watertight),
        'boundary_vertices_frozen': int(len(fixed)),
        'outlier_vertices_restored': int(np.count_nonzero(outliers)),
        'max_allowed_displacement_um': max_allowed,
        'displacement_median_um': float(np.median(displacement)),
        'displacement_p95_um': float(np.percentile(displacement, 95)),
        'displacement_max_um': float(np.max(displacement)),
        'centroid_shift_um': float(np.linalg.norm(np.asarray(mesh.vertices).mean(axis=0) - raw.mean(axis=0))),
        'raw_abs_volume_um3': raw_volume,
        'display_abs_volume_um3': float(abs(mesh.volume)) if mesh.is_watertight else None,
    }
    if raw_volume:
        item['volume_change_percent'] = float((item['display_abs_volume_um3'] / raw_volume - 1) * 100)
    report['meshes'][src_name] = item
    print(json.dumps(item), flush=True)

manifest_path = BASE / 'dynamics/mda_demo.json'
demo = json.loads(manifest_path.read_text(encoding='utf-8'))
demo['target']['raw_mesh'] = demo['target'].get('raw_mesh', demo['target']['mesh'])
demo['target']['display_mesh'] = 'mda_demo_lesion_soft.bin.gz'
demo['target']['display_geometry'] = report['meshes']['mda_demo_lesion.bin.gz']
demo['render_note'] = 'Constrained smooth display surface only; raw measured segmentation mesh retained as raw_mesh. No new cells, necrosis, capillaries, or supplying-vessel claims.'
manifest_path.write_text(json.dumps(demo, ensure_ascii=False, indent=2), encoding='utf-8')
(BASE / 'render_refinement.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
print(f'WROTE {BASE / "render_refinement.json"}', flush=True)
