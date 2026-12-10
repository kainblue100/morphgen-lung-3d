# -*- coding: utf-8 -*-
"""Server-only inspection: lung mesh components and Visium matrix semantics."""
import gzip, json, os
import numpy as np
import anndata as ad
from scipy import sparse
from scipy.sparse.csgraph import connected_components

OUT = '/mnt/storage/bzhang/morphgen/runs/hybrid_web/'
report = {'lung_components': {}, 'visium': {}}

def read_mesh(path):
    with gzip.open(path, 'rb') as f:
        raw = f.read()
    nv, nf = np.frombuffer(raw[:8], dtype='<u4')
    v = np.frombuffer(raw, dtype='<f4', count=int(nv)*3, offset=8).reshape(-1, 3)
    faces = np.frombuffer(raw, dtype='<u4', count=int(nf)*3, offset=8+int(nv)*12).reshape(-1, 3)
    return v, faces

v, f = read_mesh(OUT + 'mda_lobe_silhouette_smooth.bin.gz')
rows = np.concatenate([f[:, 0], f[:, 1], f[:, 2]])
cols = np.concatenate([f[:, 1], f[:, 2], f[:, 0]])
g = sparse.coo_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(len(v), len(v)))
ncomp, labels = connected_components(g, directed=False)
components = []
for i in range(ncomp):
    ids = np.flatnonzero(labels == i)
    face_count = int(np.isin(f[:, 0], ids).sum())
    if face_count < 10:
        continue
    vv = v[ids]
    components.append({'component_id': int(i), 'n_vertices': int(len(ids)), 'n_faces': face_count,
                       'centroid_um': np.round(vv.mean(0), 3).tolist(),
                       'bbox_min_um': np.round(vv.min(0), 3).tolist(),
                       'bbox_max_um': np.round(vv.max(0), 3).tolist()})
components.sort(key=lambda x: x['n_faces'], reverse=True)
report['lung_components'] = {'file': 'mda_lobe_silhouette_smooth.bin.gz', 'n_components_ge_10_faces': len(components),
                             'components': components,
                             'note': 'Geometric connected components of c0-derived lung silhouette; no anatomical lobe labels in source manifest.'}

SD = '/home/bzhang/Kludt/spatial_dyn/'
for tag, filename in [('S5', 'GSM9065344_processed_spatial_1_GEO.h5ad'), ('S7', 'GSM9065345_processed_spatial_2_GEO.h5ad')]:
    a = ad.read_h5ad(SD + filename)
    X = a.X
    sample = X[:min(200, X.shape[0])]
    try:
        sample = sample.toarray()
    except Exception:
        pass
    sample = np.asarray(sample)
    report['visium'][tag] = {
        'path': SD + filename, 'shape': list(a.shape), 'layers': list(a.layers.keys()),
        'obsm': list(a.obsm.keys()), 'obs_columns': list(a.obs.columns),
        'x_dtype': str(X.dtype), 'x_sample_min': float(np.nanmin(sample)), 'x_sample_max': float(np.nanmax(sample)),
        'x_sample_noninteger_fraction': float(np.mean(np.abs(sample - np.round(sample)) > 1e-6)),
        'x_sample_negative_fraction': float(np.mean(sample < 0)),
        'uns_keys': list(a.uns.keys()),
        'first_var_names': [str(x) for x in a.var_names[:12]],
    }
    del a, X, sample

path = OUT + 'spatial_inspection.json'
with open(path, 'w', encoding='utf-8') as fjson:
    json.dump(report, fjson, ensure_ascii=False, indent=2)
print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)
print('WROTE', path, flush=True)
