# -*- coding: utf-8 -*-
"""Build real Visium expression overlays in the MDA_lung2 target ROI.
All expression values are the stored log-normalized h5ad X, never raw-count claims.
Only a documented, forced affine embedding into the target lesion PCA plane is invented.
"""
import gzip, json, os
import numpy as np
import anndata as ad

BASE = '/mnt/storage/bzhang/morphgen/runs/hybrid_web/'
SD = '/home/bzhang/Kludt/spatial_dyn/'
SOURCES = {'S5': 'GSM9065344_processed_spatial_1_GEO.h5ad',
           'S7': 'GSM9065345_processed_spatial_2_GEO.h5ad'}
CANDIDATE_GENES = ['EPCAM', 'KRT19', 'KRT8', 'KRT18', 'MKI67', 'TOP2A', 'PCNA',
                   'HIF1A', 'VEGFA', 'CA9', 'LDHA', 'SLC2A1', 'VIM', 'FN1',
                   'SNAI2', 'ZEB1', 'PECAM1', 'VWF', 'KDR', 'PTPRC', 'CD68',
                   'CSF1R', 'COL1A1', 'COL1A2']

def read_mesh(path):
    with gzip.open(path, 'rb') as f:
        raw = f.read()
    nv, nf = np.frombuffer(raw[:8], dtype='<u4')
    return np.frombuffer(raw, dtype='<f4', count=int(nv)*3, offset=8).reshape(-1, 3)

with open(BASE + 'dynamics/mda_demo.json', encoding='utf-8') as f:
    demo = json.load(f)
target_vertices = read_mesh(BASE + demo['target'].get('display_mesh', demo['target']['mesh']))
center = target_vertices.mean(0).astype(np.float64)
eigvals, eigvecs = np.linalg.eigh(np.cov((target_vertices - center).T))
axes = eigvecs[:, np.argsort(eigvals)[::-1]][:, :2]
if np.linalg.det(np.column_stack([axes, np.cross(axes[:, 0], axes[:, 1])])) < 0:
    axes[:, 1] *= -1
projected = (target_vertices - center) @ axes
target_lo = np.percentile(projected, 1, axis=0)
target_hi = np.percentile(projected, 99, axis=0)
target_span = np.maximum(target_hi - target_lo, 1.0)

index = {'dataset': 'GSE300613 MDA-MB-231 xenograft Visium',
         'expression_scale': 'Stored log-normalized h5ad X; unitless; not raw UMI counts',
         'mapping_status': 'FORCED_CROSS_SPECIMEN_DISPLAY_MAPPING',
         'mapping_note': 'S5/S7 are primary xenograft sections, not MDA_lung2 lung sections. A uniform source-XY scale and target-lesion PCA plane embed measured spots for display only. No expression is interpolated or replicated along Z.',
         'target_roi_id': demo['target']['id'], 'slices': {}}

for tag, filename in SOURCES.items():
    a = ad.read_h5ad(SD + filename)
    xy = np.asarray(a.obsm['X_spatial'] if 'X_spatial' in a.obsm else a.obsm['spatial'], dtype=np.float64)
    source_center = (np.percentile(xy, 1, axis=0) + np.percentile(xy, 99, axis=0)) / 2
    source_span = np.percentile(xy, 99, axis=0) - np.percentile(xy, 1, axis=0)
    source_span = np.maximum(source_span, 1.0)
    scale = 0.76 * float(np.min(target_span / source_span))
    local = (xy - source_center) * scale
    positions = center[None, :] + local @ axes.T
    X = a.X
    genes_upper = np.asarray([str(g).upper() for g in a.var_names])
    gene_to_idx = {g: i for i, g in enumerate(genes_upper)}
    genes = [g for g in CANDIDATE_GENES if g in gene_to_idx]
    expression, stats = {}, {}
    for gene in genes:
        col = X[:, gene_to_idx[gene]]
        try:
            col = col.toarray()
        except Exception:
            pass
        values = np.asarray(col, dtype=np.float64).reshape(-1)
        expression[gene] = np.round(values, 5).tolist()
        stats[gene] = {'min': round(float(values.min()), 5), 'max': round(float(values.max()), 5),
                       'p02': round(float(np.percentile(values, 2)), 5),
                       'p98': round(float(np.percentile(values, 98)), 5),
                       'mean': round(float(values.mean()), 5),
                       'zero_fraction': round(float(np.mean(values == 0)), 5)}
    obs_rows = a.obs['array_row'].to_numpy().astype(int).tolist() if 'array_row' in a.obs else [None] * len(xy)
    obs_cols = a.obs['array_col'].to_numpy().astype(int).tolist() if 'array_col' in a.obs else [None] * len(xy)
    out = {'slice': tag, 'source_file': SD + filename, 'n_spots': int(len(xy)),
           'n_genes_total': int(a.n_vars), 'spot_ids': [str(x) for x in a.obs_names],
           'array_row': obs_rows, 'array_col': obs_cols,
           'positions_um': np.round(positions, 3).tolist(), 'genes': genes,
           'expression': expression, 'gene_stats': stats,
           'expression_scale': index['expression_scale'],
           'mapping': {'status': index['mapping_status'], 'target_roi_id': demo['target']['id'],
                       'source_xy_key': 'X_spatial', 'source_xy_units': 'full-resolution image coordinates stored in h5ad',
                       'source_center_xy': np.round(source_center, 4).tolist(),
                       'target_center_um': np.round(center, 4).tolist(),
                       'target_plane_axes_rows': np.round(axes.T, 8).tolist(),
                       'uniform_um_per_source_unit': round(scale, 10),
                       'source_xy_p01_p99_span': np.round(source_span, 4).tolist(),
                       'target_pc_p01_p99_span_um': np.round(target_span, 4).tolist(),
                       'z_policy': 'One measured section on one target PCA plane; no Z replication'},
           'note': index['mapping_note']}
    outfile = BASE + 'dynamics/spatial_%s_overlay.json' % tag
    with open(outfile, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, separators=(',', ':'))
    index['slices'][tag] = {'file': 'spatial_%s_overlay.json' % tag, 'n_spots': int(len(xy)), 'genes': genes,
                            'source_sample': filename, 'mapping': out['mapping']}
    print(tag, len(xy), 'spots', len(genes), 'genes', 'scale', scale, 'wrote', outfile, flush=True)
    del a, X

with open(BASE + 'dynamics/spatial_overlay_index.json', 'w', encoding='utf-8') as f:
    json.dump(index, f, ensure_ascii=False, indent=2)
print('WROTE', BASE + 'dynamics/spatial_overlay_index.json', flush=True)
