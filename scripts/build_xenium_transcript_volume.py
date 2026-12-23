# -*- coding: utf-8 -*-
"""Build an auditable measured XYZ transcript point cloud for the LUAD_No3 ROI.

Server-only. No Z values, cells, transcripts, or expression measurements are synthesized.
The web viewer may stretch Z visually, but these files always retain source micrometres.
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
CELL_MANIFEST = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/manifest.json'
OUT = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/transcript_volume'
RUN = ROOT / 'runs/drug_model_literature'
OUT.mkdir(parents=True, exist_ok=True)
RUN.mkdir(parents=True, exist_ok=True)
CONTROL_PREFIXES = ('NegControl', 'BLANK', 'Unassigned', 'DeprecatedCodeword')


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
experiment = json.loads((RAW / 'experiment.xenium').read_text())
cell_ids = np.asarray([int(value) for value in cell_data['cell_ids']], dtype=np.int32)
cell_lookup = {int(cell_id): index for index, cell_id in enumerate(cell_ids)}
selected_arrow = pa.Array.from_pandas(cell_ids)
columns = ['transcript_id', 'cell_id', 'feature_name', 'x_location', 'y_location', 'z_location', 'qv']
parts = []
roi_before_qv = 0
roi_after_qv = 0
pf = pq.ParquetFile(RAW / 'transcripts.parquet')
for group in range(pf.num_row_groups):
    table = pf.read_row_group(group, columns=columns)
    in_roi = pc.is_in(table['cell_id'], value_set=selected_arrow)
    table = table.filter(in_roi)
    roi_before_qv += table.num_rows
    if not table.num_rows:
        continue
    table = table.filter(pc.greater_equal(table['qv'], 20.0))
    roi_after_qv += table.num_rows
    if table.num_rows:
        parts.append(table)
if not parts:
    raise RuntimeError('No measured ROI transcripts passed QV >= 20')
transcripts = pa.concat_tables(parts)
feature_bytes = transcripts['feature_name'].to_pylist()
features = np.asarray([value.decode('utf-8') for value in feature_bytes], dtype=object)
keep = np.asarray([not value.startswith(CONTROL_PREFIXES) for value in features], dtype=bool)
if not keep.any():
    raise RuntimeError('All ROI transcripts were excluded as control features')
transcripts = transcripts.filter(pa.array(keep))
features = features[keep]

xyz = np.column_stack([
    transcripts['x_location'].to_numpy(),
    transcripts['y_location'].to_numpy(),
    transcripts['z_location'].to_numpy(),
]).astype(np.float32)
qv = transcripts['qv'].to_numpy().astype(np.float32)
raw_cell = transcripts['cell_id'].to_numpy().astype(np.int32)
cell_index = np.asarray([cell_lookup[int(value)] for value in raw_cell], dtype=np.uint16)
transcript_ids = transcripts['transcript_id'].to_numpy().astype(np.uint64)
unique_genes = sorted(set(features.tolist()))
gene_lookup = {gene: index for index, gene in enumerate(unique_genes)}
gene_index = np.asarray([gene_lookup[value] for value in features], dtype=np.uint16)
order = np.lexsort((transcript_ids, xyz[:, 2]))
xyz, qv, cell_index, gene_index, transcript_ids, features = (
    array[order] for array in (xyz, qv, cell_index, gene_index, transcript_ids, features)
)
id_words = np.empty((len(transcript_ids), 2), dtype=np.uint32)
id_words[:, 0] = (transcript_ids & np.uint64(0xffffffff)).astype(np.uint32)
id_words[:, 1] = (transcript_ids >> np.uint64(32)).astype(np.uint32)

files = {
    'xyz': write_array('transcript_xyz_um.f32', xyz),
    'ids': write_array('transcript_id_words.u32', id_words),
    'cells': write_array('transcript_cell_index.u16', cell_index),
    'genes': write_array('transcript_gene_index.u16', gene_index),
    'qv': write_array('transcript_qv.f32', qv),
}
gene_counts = {gene: int((features == gene).sum()) for gene in unique_genes}
z = xyz[:, 2].astype(float)
sample_indices = np.linspace(0, len(xyz) - 1, min(16, len(xyz)), dtype=int)
trace_samples = []
for index in sample_indices:
    transcript_id = int(transcript_ids[index])
    trace_samples.append({
        'row': int(index), 'transcript_id': str(transcript_id),
        'gene': str(features[index]), 'cell_id': str(cell_ids[cell_index[index]]),
        'cell_index': int(cell_index[index]), 'xyz_um': xyz[index].astype(float).tolist(),
        'qv': float(qv[index]),
    })

manifest = {
    'schema': 'morphgen.xenium-transcript-volume.v1',
    'title': 'LUAD_No3 局部肿瘤 ROI · 实测 XYZ 转录本体',
    'n_transcripts': int(len(xyz)), 'n_cells': int(len(cell_ids)), 'n_genes': len(unique_genes),
    'source': {
        'dataset': cell_data['source']['dataset'], 'paper': cell_data['source']['paper'], 'doi': cell_data['source']['doi'],
        'region_name': experiment['region_name'], 'slide_id': experiment['slide_id'],
        'experiment_uuid': experiment['experiment_uuid'], 'raw_path': str(RAW),
        'raw_file': 'transcripts.parquet', 'raw_sha256': sha256(RAW / 'transcripts.parquet'),
        'experiment_sha256': sha256(RAW / 'experiment.xenium'),
        'units': 'µm', 'pixel_size_um': experiment['pixel_size'], 'z_step_size_um': experiment['z_step_size'],
        'coordinate_note': 'x_location/y_location/z_location are measured Xenium transcript coordinates. z_location is continuous; it is not a stack of duplicated sections.',
        'source_row_count_from_row_groups': int(sum(pf.metadata.row_group(i).num_rows for i in range(pf.num_row_groups))),
    },
    'roi': cell_data['roi'],
    'filter': {
        'cell_ids': 'Exact membership in the existing 654-cell LUAD_No3 ROI',
        'qv_min': 20.0, 'excluded_control_prefixes': list(CONTROL_PREFIXES),
        'roi_before_qv': roi_before_qv, 'roi_after_qv': roi_after_qv,
        'final_after_control_filter': int(len(xyz)), 'sampling': 'NONE — all qualifying transcripts retained',
    },
    'z': {
        'min_um': float(z.min()), 'max_um': float(z.max()), 'span_um': float(np.ptp(z)),
        'median_um': float(np.median(z)), 'quantiles_um': np.quantile(z, [0, .01, .1, .25, .5, .75, .9, .99, 1]).tolist(),
        'continuous': True, 'invented_z_values': 0,
    },
    'xy': {
        'min_um': xyz[:, :2].min(axis=0).astype(float).tolist(),
        'max_um': xyz[:, :2].max(axis=0).astype(float).tolist(),
    },
    'genes': unique_genes, 'gene_counts': gene_counts,
    'type_labels': cell_data['type_labels'], 'type_colors': cell_data['type_colors'],
    'cell_ids': cell_data['cell_ids'], 'cell_type_index': cell_data['type_index'],
    'files': files, 'sort': 'Ascending measured z_location, then transcript_id',
    'display': {
        'mapping': cell_data['mapping'],
        'default_z_stretch': 4.0, 'z_stretch_range': [1, 8],
        'warning': 'The viewer maps this independent human LUAD ROI into the MDA display frame and can stretch Z visually. Neither operation is same-specimen registration or a change to the source coordinates. Cell/nucleus extrusion is not measured 3D membrane morphology.',
        'playback': 'Monotonic reveal along measured Z only; not time, drug delivery, expression dynamics, or cell motion.',
    },
    'trace_samples': trace_samples,
}
text = json.dumps(manifest, ensure_ascii=False, separators=(',', ':'))
(OUT / 'manifest.json').write_text(text)
summary = {
    'status': 'PASS', 'manifest': str(OUT / 'manifest.json'), 'manifest_sha256': hashlib.sha256(text.encode()).hexdigest(),
    'n_transcripts': len(xyz), 'n_cells': len(cell_ids), 'n_genes': len(unique_genes),
    'z_min_um': float(z.min()), 'z_max_um': float(z.max()), 'z_step_size_um': experiment['z_step_size'],
    'roi_before_qv': roi_before_qv, 'roi_after_qv': roi_after_qv,
    'controls_excluded': roi_after_qv - len(xyz), 'sampling': 'none', 'files': files,
    'server_python': '/home/bzhang/anaconda3/bin/python',
}
(RUN / 'xenium_transcript_volume_build.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2))
print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
