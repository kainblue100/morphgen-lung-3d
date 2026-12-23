# -*- coding: utf-8 -*-
"""Build measured XY cell-outline reference assets for the LUAD_No3 ROI.

Server-only. Every vertex and cell index comes from cell_boundaries.parquet.
No cells, polygons, Z coordinates, membrane surfaces, or volume are synthesized.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RAW = Path('/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No3')
SOURCE = RAW / 'cell_boundaries.parquet'
CELL_MANIFEST = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/manifest.json'
OUT = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/transcript_volume'
RUN = ROOT / 'runs/drug_model_literature'
OUT.mkdir(parents=True, exist_ok=True)
RUN.mkdir(parents=True, exist_ok=True)


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def write_array(name, array):
    path = OUT / name
    np.ascontiguousarray(array).tofile(path)
    return {'file': name, 'dtype': str(array.dtype), 'length': int(array.size), 'bytes': path.stat().st_size}


cell_data = json.loads(CELL_MANIFEST.read_text())
cell_ids = np.asarray([int(value) for value in cell_data['cell_ids']], dtype=np.int32)
selected_arrow = pa.Array.from_pandas(cell_ids)
pf = pq.ParquetFile(SOURCE)
parts = []
for group in range(pf.num_row_groups):
    table = pf.read_row_group(group, columns=['cell_id', 'vertex_x', 'vertex_y'])
    table = table.filter(pc.is_in(table['cell_id'], value_set=selected_arrow))
    if table.num_rows:
        parts.append(table)
if not parts:
    raise RuntimeError('No ROI cell boundaries found')
table = pa.concat_tables(parts)
raw_ids = table['cell_id'].to_numpy().astype(np.int32)
raw_xy = np.column_stack([table['vertex_x'].to_numpy(), table['vertex_y'].to_numpy()]).astype(np.float32)
lookup = {}
for index, cell_id in enumerate(raw_ids):
    lookup.setdefault(int(cell_id), []).append(index)

xy_parts = []
vertex_cells = []
offsets = [0]
edges = []
closed_rings = 0
missing = []
trace_samples = []
for cell_index, cell_id in enumerate(cell_ids):
    rows = lookup.get(int(cell_id), [])
    if len(rows) < 3:
        missing.append(str(int(cell_id)))
        continue
    start = offsets[-1]
    polygon = raw_xy[np.asarray(rows, dtype=np.int64)]
    xy_parts.append(polygon)
    vertex_cells.extend([cell_index] * len(rows))
    for local in range(len(rows) - 1):
        edges.extend([start + local, start + local + 1])
    if np.allclose(polygon[0], polygon[-1], rtol=0, atol=1e-6):
        closed_rings += 1
    else:
        edges.extend([start + len(rows) - 1, start])
    offsets.append(start + len(rows))
    if len(trace_samples) < 8:
        trace_samples.append({'cell_id': str(int(cell_id)), 'cell_index': cell_index, 'xy_um': polygon.astype(float).tolist()})
if missing or len(offsets) != len(cell_ids) + 1:
    raise RuntimeError(f'Missing/short measured polygons: {missing}')
xy = np.concatenate(xy_parts).astype(np.float32)
vertex_cell_index = np.asarray(vertex_cells, dtype=np.uint16)
offsets = np.asarray(offsets, dtype=np.uint32)
edges = np.asarray(edges, dtype=np.uint32)
if len(xy) != len(vertex_cell_index) or offsets[-1] != len(xy):
    raise RuntimeError('Outline offset/vertex length mismatch')
if not np.isfinite(xy).all():
    raise RuntimeError('Non-finite measured outline coordinates')
files = {
    'xy': write_array('cell_outline_xy_um.f32', xy),
    'edges': write_array('cell_outline_edges.u32', edges),
    'vertex_cell_index': write_array('cell_outline_vertex_cell_index.u16', vertex_cell_index),
    'offsets': write_array('cell_outline_offsets.u32', offsets),
}
manifest = {
    'schema': 'morphgen.xenium-cell-outlines.v1',
    'n_cells': int(len(cell_ids)), 'n_vertices': int(len(xy)), 'n_edges': int(len(edges) // 2),
    'cell_ids': cell_data['cell_ids'],
    'source': {
        'dataset': cell_data['source']['dataset'], 'paper': cell_data['source']['paper'], 'doi': cell_data['source']['doi'],
        'region_name': cell_data['source']['region_name'], 'slide_id': cell_data['source']['slide_id'],
        'experiment_uuid': cell_data['source']['experiment_uuid'], 'raw_path': str(RAW), 'raw_file': SOURCE.name,
        'raw_sha256': sha256(SOURCE), 'units': 'µm', 'columns': ['cell_id', 'vertex_x', 'vertex_y'],
        'source_row_count': int(sum(pf.metadata.row_group(i).num_rows for i in range(pf.num_row_groups))),
    },
    'coverage': {
        'expected_cells': int(len(cell_ids)), 'matched_cells': int(len(cell_ids)), 'missing_cell_ids': [],
        'unexpected_cell_ids': [], 'closed_rings': int(closed_rings), 'nonfinite_coordinate_rows': 0,
        'xy_min_um': xy.min(axis=0).astype(float).tolist(), 'xy_max_um': xy.max(axis=0).astype(float).tolist(),
    },
    'source_has_z': False,
    'display_only_extrusion': True,
    'evidence_note': 'Measured Xenium cell-boundary XY polygons only. Upper/lower reference rings and vertical guides in the browser are display extrusion, not measured 3D membrane geometry or same-specimen registration.',
    'ordering': 'cell_ids order exactly matches spatial_cell_response/manifest.json and transcript_cell_index.u16',
    'files': files,
    'trace_samples': trace_samples,
}
text = json.dumps(manifest, ensure_ascii=False, separators=(',', ':'))
(OUT / 'cell_outline_manifest.json').write_text(text)
summary = {
    'status': 'PASS', 'manifest': str(OUT / 'cell_outline_manifest.json'),
    'manifest_sha256': hashlib.sha256(text.encode()).hexdigest(), 'n_cells': len(cell_ids),
    'n_vertices': len(xy), 'n_edges': len(edges) // 2, 'closed_rings': closed_rings,
    'source_has_z': False, 'display_only_extrusion': True, 'files': files,
    'server_python': '/home/bzhang/anaconda3/bin/python',
}
(RUN / 'xenium_cell_outlines_build.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2))
print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
