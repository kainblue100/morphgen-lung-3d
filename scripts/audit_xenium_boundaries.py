# -*- coding: utf-8 -*-
"""Audit raw Xenium cell-boundary coverage for the existing 654-cell ROI.

Server-only. Reads measured XY boundaries; does not infer or synthesize geometry.
"""
from pathlib import Path
import json
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RAW = Path('/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No3')
CELL_MANIFEST = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/manifest.json'
RUN = ROOT / 'runs/drug_model_literature'
RUN.mkdir(parents=True, exist_ok=True)
SOURCE = RAW / 'cell_boundaries.parquet'

cell_data = json.loads(CELL_MANIFEST.read_text())
cell_ids = np.asarray([int(value) for value in cell_data['cell_ids']], dtype=np.int32)
expected = set(int(value) for value in cell_ids)
selected_arrow = pa.Array.from_pandas(cell_ids)
pf = pq.ParquetFile(SOURCE)
schema_names = list(pf.schema_arrow.names)
required = ['cell_id', 'vertex_x', 'vertex_y']
missing_columns = [name for name in required if name not in schema_names]
if missing_columns:
    raise RuntimeError(f'Missing expected boundary columns: {missing_columns}; schema={schema_names}')
parts = []
source_rows = 0
for group in range(pf.num_row_groups):
    table = pf.read_row_group(group, columns=required)
    source_rows += table.num_rows
    table = table.filter(pc.is_in(table['cell_id'], value_set=selected_arrow))
    if table.num_rows:
        parts.append(table)
if not parts:
    raise RuntimeError('No raw boundaries matched the 654 ROI cell IDs')
boundaries = pa.concat_tables(parts)
raw_ids = boundaries['cell_id'].to_numpy().astype(np.int32)
xy = np.column_stack([boundaries['vertex_x'].to_numpy(), boundaries['vertex_y'].to_numpy()]).astype(float)
unique_ids, counts = np.unique(raw_ids, return_counts=True)
observed = set(int(value) for value in unique_ids)
missing_ids = sorted(expected - observed)
unexpected_ids = sorted(observed - expected)
short = {str(int(cell_id)): int(count) for cell_id, count in zip(unique_ids, counts) if count < 3}
finite = np.isfinite(xy).all(axis=1)
nonfinite_rows = int((~finite).sum())
report = {
    'status': 'PASS' if not missing_ids and not unexpected_ids and not short and not nonfinite_rows else 'FAIL',
    'source': str(SOURCE),
    'schema': [{'name': field.name, 'type': str(field.type)} for field in pf.schema_arrow],
    'source_rows': source_rows,
    'source_row_groups': pf.num_row_groups,
    'source_unique_cells': None,
    'roi_expected_cells': len(expected),
    'roi_matched_cells': len(observed),
    'roi_missing_cell_ids': [str(value) for value in missing_ids],
    'roi_unexpected_cell_ids': [str(value) for value in unexpected_ids],
    'roi_boundary_rows': int(len(raw_ids)),
    'roi_vertices_per_cell': {
        'min': int(counts.min()), 'median': float(np.median(counts)), 'max': int(counts.max()),
    },
    'roi_polygons_with_fewer_than_3_vertices': short,
    'nonfinite_roi_coordinate_rows': nonfinite_rows,
    'roi_xy_min_um': xy[finite].min(axis=0).tolist(),
    'roi_xy_max_um': xy[finite].max(axis=0).tolist(),
    'source_has_z': False,
    'sample_rows': [
        {'cell_id': str(boundaries['cell_id'][i].as_py()), 'vertex_x': boundaries['vertex_x'][i].as_py(), 'vertex_y': boundaries['vertex_y'][i].as_py()}
        for i in range(min(5, boundaries.num_rows))
    ],
    'server_python': '/home/bzhang/anaconda3/bin/python',
}
path = RUN / 'xenium_cell_boundaries_audit.json'
path.write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)
if report['status'] != 'PASS':
    raise SystemExit(1)
