# -*- coding: utf-8 -*-
"""Server-only source-to-binary validation of measured Xenium XY outlines."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RAW = Path('/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No3')
OUT = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/transcript_volume'
RUN = ROOT / 'runs/drug_model_literature'
manifest = json.loads((OUT/'cell_outline_manifest.json').read_text())
cell_data = json.loads((ROOT/'docs/viewer/data/hybrid/spatial_cell_response/manifest.json').read_text())
xy = np.fromfile(OUT/'cell_outline_xy_um.f32', dtype=np.float32).reshape(-1, 2)
edges = np.fromfile(OUT/'cell_outline_edges.u32', dtype=np.uint32).reshape(-1, 2)
vertex_cells = np.fromfile(OUT/'cell_outline_vertex_cell_index.u16', dtype=np.uint16)
offsets = np.fromfile(OUT/'cell_outline_offsets.u32', dtype=np.uint32)
report = {'status': 'PASS', 'checks': []}


def check(condition, name, details=None):
    row = {'pass': bool(condition), 'name': name}
    if details is not None:
        row['details'] = details
    report['checks'].append(row)
    print(('PASS ' if condition else 'FAIL ') + name, flush=True)


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8*1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


check(manifest['n_cells'] == len(cell_data['cell_ids']) == 654, 'exactly the existing 654 ROI cells')
check(manifest['cell_ids'] == cell_data['cell_ids'], 'cell ID order matches transcript cell indices')
check(len(xy) == len(vertex_cells) == manifest['n_vertices'] == 8502, 'all measured outline vertices retained', len(xy))
check(len(offsets) == 655 and offsets[0] == 0 and offsets[-1] == len(xy), 'cell offsets cover every vertex once')
check(len(edges) == manifest['n_edges'] == 7848 and edges.min() >= 0 and edges.max() < len(xy), 'edge indices remain inside source vertex array')
check(np.isfinite(xy).all(), 'all measured XY coordinates finite')
check(manifest['source_has_z'] is False and manifest['display_only_extrusion'] is True, 'no measured-Z or 3D membrane claim')
check(sha256(RAW/'cell_boundaries.parquet') == manifest['source']['raw_sha256'], 'raw boundary SHA256 matches manifest')
cell_ids = np.asarray([int(value) for value in cell_data['cell_ids']], dtype=np.int32)
selected = pa.Array.from_pandas(cell_ids)
pf = pq.ParquetFile(RAW/'cell_boundaries.parquet')
parts = []
for group in range(pf.num_row_groups):
    table = pf.read_row_group(group, columns=['cell_id', 'vertex_x', 'vertex_y'])
    table = table.filter(pc.is_in(table['cell_id'], value_set=selected))
    if table.num_rows:
        parts.append(table)
raw = pa.concat_tables(parts)
raw_ids = raw['cell_id'].to_numpy().astype(np.int32)
raw_xy = np.column_stack([raw['vertex_x'].to_numpy(), raw['vertex_y'].to_numpy()]).astype(np.float32)
lookup = {}
for index, cell_id in enumerate(raw_ids):
    lookup.setdefault(int(cell_id), []).append(index)
max_error = 0.0
exact = True
for cell_index, cell_id in enumerate(cell_ids):
    rows = np.asarray(lookup[int(cell_id)], dtype=np.int64)
    expected = raw_xy[rows]
    actual = xy[offsets[cell_index]:offsets[cell_index+1]]
    if expected.shape != actual.shape:
        exact = False
        continue
    max_error = max(max_error, float(np.abs(expected-actual).max()))
    if not np.array_equal(expected, actual):
        exact = False
    if not np.all(vertex_cells[offsets[cell_index]:offsets[cell_index+1]] == cell_index):
        exact = False
check(exact and max_error == 0, 'every binary XY vertex exactly matches its raw cell ID and source order', {'max_xy_error_um': max_error})
check(all(np.array_equal(xy[offsets[i]], xy[offsets[i+1]-1]) for i in range(654)), 'all 654 source polygons remain closed')
check(all(np.all(vertex_cells[edge] == vertex_cells[edge[0]]) for edge in edges), 'no line segment crosses between different cells')
report['summary'] = {'cells': 654, 'vertices': len(xy), 'edges': len(edges), 'max_xy_error_um': max_error, 'source_has_z': False}
report['status'] = 'PASS' if all(row['pass'] for row in report['checks']) else 'FAIL'
(RUN/'xenium_cell_outlines_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps(report['summary'], ensure_ascii=False, indent=2), flush=True)
if report['status'] != 'PASS':
    raise SystemExit(1)
