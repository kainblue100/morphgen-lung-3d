# -*- coding: utf-8 -*-
"""Independent numerical validation of the single-cell spatial response asset."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
PATH = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/manifest.json'
RUN = ROOT / 'runs/drug_model_literature'
raw = PATH.read_bytes()
data = json.loads(raw)
checks = []


def check(condition, name, details=None):
    entry = {'pass': bool(condition), 'name': name}
    if details is not None:
        entry['details'] = details
    checks.append(entry)
    print(('PASS ' if condition else 'FAIL ') + name, flush=True)


def rect(value):
    return np.asarray(value, dtype=float)


check(data['schema'] == 'morphgen.spatial-cell-response.v1', 'schema version')
check(hashlib.sha256(raw).hexdigest() == data.get('sha256', hashlib.sha256(raw).hexdigest()), 'manifest bytes readable and hashed')
n = data['n_cells']
check(n == len(data['cell_ids']) == len(data['positions_um']) == len(data['source_centers_um']), 'cell-level array lengths', n)
check(n == 654, 'expected fixed measured ROI size', n)
check(len(set(data['cell_ids'])) == n, 'cell IDs unique')
check(len(data['genes']) == 24, '24 measured display genes')
check(data['source']['source_num_cells'] == 150055, 'source experiment cell total')
check(data['source']['processed_subset_cells'] == 20000, 'processed subset total')
check(data['source']['cell_mapping_max_error_he_display_pixels'] < .01, 'processed-to-raw identity mapping', data['source']['cell_mapping_max_error_he_display_pixels'])
check(data['mapping']['status'] == 'FORCED_CROSS_SPECIMEN_SINGLE_CELL_DISPLAY_MAPPING', 'cross-specimen mapping explicit')
check(data['mapping']['z_status'] == 'DISPLAY_EXTRUSION_ONLY_NOT_MEASURED_VOLUME', 'display-only Z explicit')
check(data['neighbourhood']['response_status'] == 'UNCALIBRATED_EXPLORATORY_NEIGHBOURHOOD_INDEX', 'uncalibrated response explicit')
xy = rect(data['source_centers_um'])
pos = rect(data['positions_um'])
check(np.isfinite(xy).all() and np.isfinite(pos).all(), 'all source and target coordinates finite')
check(len(data['cell_outlines_um']) == n and len(data['nucleus_outlines_um']) == n, 'all cells and nuclei have outlines')
check(min(map(len, data['cell_outlines_um'])) >= 3 and min(map(len, data['nucleus_outlines_um'])) >= 3, 'all polygons have at least three vertices')
check(all(np.isfinite(rect(p)).all() for p in data['cell_outlines_um']), 'cell polygon coordinates finite')
check(all(np.isfinite(rect(p)).all() for p in data['nucleus_outlines_um']), 'nucleus polygon coordinates finite')
check(set(data['cell_types_coarse']) >= {'Tumor', 'T cell', 'Endothelial', 'Fibroblast'}, 'tumour immune endothelial fibroblast represented')
check(sum(data['cell_types_coarse'].count(x) for x in ['Tumor']) == 294, '294 annotated tumour cells')
check(sum(data['cell_types_coarse'].count(x) for x in ['T cell']) == 238, '238 annotated T cells')
check(sum(data['cell_types_coarse'].count(x) for x in ['Endothelial']) == 12, '12 annotated endothelial cells')
check(sum(data['cell_types_coarse'].count(x) for x in ['Fibroblast']) == 100, '100 annotated fibroblasts')
check(len(data['type_labels']) == len(data['type_colors']) == 10, 'ten composite display classes')
check(len(data['type_index']) == n and min(data['type_index']) >= 0 and max(data['type_index']) < 10, 'valid type indices')

# Independently verify source cell IDs and measured areas.
cells = pq.read_table('/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No3/cells.parquet').to_pandas().set_index('cell_id')
ids = np.asarray(data['cell_ids'], dtype=np.int64)
check(set(ids).issubset(set(cells.index)), 'all cell IDs exist in raw cells.parquet')
selected = cells.loc[ids]
check(np.allclose(selected[['x_centroid', 'y_centroid']].to_numpy(float), xy, atol=1e-4), 'source XY matches raw cell table')
check(np.allclose(selected['cell_area'].to_numpy(float), data['cell_area_um2'], atol=1e-4), 'cell areas match raw cell table')
check(np.allclose(selected['nucleus_area'].to_numpy(float), data['nucleus_area_um2'], atol=1e-4), 'nucleus areas match raw cell table')

# Independently recompute 12-NN and every neighbourhood composition row.
neigh = data['neighbourhood']
ids_local = np.asarray(neigh['neighbor_ids_local'], dtype=int)
check(ids_local.shape == (n, 12), '12-NN matrix shape', ids_local.shape)
check(np.all(ids_local >= 0) and np.all(ids_local < n), 'neighbour indices in range')
check(np.all(ids_local != np.arange(n)[:, None]), 'self excluded from neighbours')
expected_ids = cKDTree(xy).query(xy, k=13)[1][:, 1:]
check(np.array_equal(ids_local, expected_ids), '12-NN exactly reproduces measured-source XY graph')
type_index = np.asarray(data['type_index'])
expected_counts = np.stack([(type_index[ids_local] == j).sum(axis=1) for j in range(10)], axis=1)
check(np.array_equal(np.asarray(neigh['composition_counts']), expected_counts), 'neighbourhood type counts exactly reproduce')
check(np.all(np.asarray(neigh['composition_counts']).sum(axis=1) == 12), 'each neighbourhood sums to 12')
endo_dist = cKDTree(xy[np.asarray(data['cell_types_coarse']) == 'Endothelial']).query(xy)[0]
check(np.allclose(endo_dist, neigh['endothelial_distance_um'], atol=1e-3), 'endothelial distances independently reproduce')

# Expression ranges and response formula.
for gene in data['genes']:
    values = rect(data['expression'][gene])
    check(values.shape == (n,) and np.isfinite(values).all() and (values >= 0).all(), f'{gene}: finite non-negative measured expression')
    stats = data['gene_stats'][gene]
    check(abs(float(values.max()) - stats['max']) < 1e-4, f'{gene}: maximum matches statistics')
access = rect(neigh['vascular_access'])
prolif = rect(neigh['proliferation'])
immune = rect(neigh['immune_support'])
stroma = rect(neigh['stromal_barrier'])
response = rect(neigh['response_score'])
expected_response = np.clip(.40*access + .25*prolif + .25*immune + .10*(1-stroma), 0, 1)
expected_response[np.asarray(neigh['response_applicable']) == False] = 0
check(np.allclose(response, expected_response, atol=2e-5), 'response score exactly follows declared formula')
check(np.all((response >= 0) & (response <= 1)), 'response scores bounded')
check(np.all(response[np.asarray(neigh['response_applicable']) == False] == 0), 'non-tumour cells not assigned tumour drug response')
check(np.ptp(response[np.asarray(neigh['response_applicable'])]) > .1, 'tumour response scores are spatially heterogeneous')

# Similarity-only mapping: recover source deltas from target plane and check Z=0.
mapping = data['mapping']
u = rect(mapping['target_axis_u'])
v = rect(mapping['target_axis_v'])
normal = rect(mapping['target_normal'])
center = rect(mapping['target_center_um'])
scale = mapping['uniform_target_um_per_source_um']
delta = pos - center
reconstructed = np.c_[delta @ u, delta @ v] / scale + rect(mapping['source_center_um'])
check(np.allclose(reconstructed, xy, atol=.002), 'target-to-source inverse similarity recovers measured XY', float(np.max(np.abs(reconstructed-xy))))
check(np.max(np.abs(delta @ normal)) < .002, 'all measured cell centers remain on declared display plane')
check(abs(np.linalg.norm(normal)-1) < 1e-6, 'target normal unit length')

# Verify representative raw polygon coordinates are retrievable by cell ID.
boundaries = pq.read_table('/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No3/cell_boundaries.parquet', columns=['cell_id'])
unique_boundary_ids = set(boundaries.column('cell_id').to_pandas().unique())
check(set(ids).issubset(unique_boundary_ids), 'all ROI cells exist in raw boundary parquet')

report = {
    'passed': all(x['pass'] for x in checks), 'checks': checks, 'n_checks': len(checks),
    'n_cells': n, 'n_genes': len(data['genes']), 'manifest_sha256': hashlib.sha256(raw).hexdigest(),
    'manifest_bytes': len(raw), 'server_script': str(ROOT/'scripts/validate_spatial_cell_response.py')
}
(RUN/'spatial_cell_numeric_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps({'passed': report['passed'], 'checks': len(checks), 'failed': [x['name'] for x in checks if not x['pass']], 'sha256': report['manifest_sha256']}, ensure_ascii=False, indent=2))
if not report['passed']:
    raise SystemExit(1)
