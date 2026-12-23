# -*- coding: utf-8 -*-
"""Server-side source-to-product validation for the measured Xenium XYZ volume."""
from pathlib import Path
import json
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
OUT = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/transcript_volume'
RUN = ROOT / 'runs/drug_model_literature'
RAW = Path('/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No3')
manifest = json.loads((OUT / 'manifest.json').read_text())
cell_manifest = json.loads((ROOT / 'docs/viewer/data/hybrid/spatial_cell_response/manifest.json').read_text())
n = manifest['n_transcripts']
xyz = np.fromfile(OUT / 'transcript_xyz_um.f32', dtype=np.float32).reshape(n, 3)
words = np.fromfile(OUT / 'transcript_id_words.u32', dtype=np.uint32).reshape(n, 2)
ids = words[:, 0].astype(np.uint64) | (words[:, 1].astype(np.uint64) << np.uint64(32))
cells = np.fromfile(OUT / 'transcript_cell_index.u16', dtype=np.uint16)
genes = np.fromfile(OUT / 'transcript_gene_index.u16', dtype=np.uint16)
qv = np.fromfile(OUT / 'transcript_qv.f32', dtype=np.float32)
report = {'status': 'PASS', 'checks': [], 'trace_checks': []}


def check(condition, name, details=None):
    entry = {'pass': bool(condition), 'name': name}
    if details is not None:
        entry['details'] = details
    report['checks'].append(entry)
    print(('PASS ' if condition else 'FAIL ') + name, flush=True)


check(len(xyz) == n and len(ids) == n and len(cells) == n and len(genes) == n and len(qv) == n, 'all binary arrays have the declared row count', n)
check(n == manifest['filter']['final_after_control_filter'] and n > 0, 'all qualifying transcripts retained without display sampling', n)
check(np.isfinite(xyz).all() and np.isfinite(qv).all(), 'all source coordinates and QV values are finite')
check(float(xyz[:, 2].min()) == manifest['z']['min_um'] and float(xyz[:, 2].max()) == manifest['z']['max_um'], 'manifest Z range equals binary source range')
check(np.all(np.diff(xyz[:, 2]) >= 0), 'points sorted by measured Z for threshold-safe playback')
check(np.ptp(xyz[:, 2]) > 10 and len(np.unique(xyz[:, 2])) > n * .9, 'Z is genuinely volumetric, not duplicated or constant', {'span_um': float(np.ptp(xyz[:, 2])), 'unique_z': int(len(np.unique(xyz[:, 2])))})
check(float(qv.min()) >= 20, 'every transcript passes QV >= 20', float(qv.min()))
check(int(cells.max()) < 654 and int(genes.max()) < manifest['n_genes'], 'cell and gene indices remain within manifest bounds')
check(len(np.unique(cells)) == 654, 'all 654 ROI cells retain measured transcripts')
check(not any(gene.startswith(tuple(manifest['filter']['excluded_control_prefixes'])) for gene in manifest['genes']), 'control features excluded from gene selector')
check(sum(manifest['gene_counts'].values()) == n, 'gene counts sum to total transcripts')
check(manifest['source']['units'] == 'µm' and manifest['source']['z_step_size_um'] == 3.0, 'physical coordinate units and acquisition Z step recorded')
check(manifest['display']['playback'].startswith('Monotonic reveal'), 'Z playback explicitly distinguished from time and drug response')

# Re-read only the trace IDs from the untouched raw parquet and compare exact source values.
sample_ids = [int(row['transcript_id']) for row in manifest['trace_samples']]
id_arrow = pa.Array.from_pandas(np.asarray(sample_ids, dtype=np.uint64))
columns = ['transcript_id', 'cell_id', 'feature_name', 'x_location', 'y_location', 'z_location', 'qv']
pf = pq.ParquetFile(RAW / 'transcripts.parquet')
parts = []
for group in range(pf.num_row_groups):
    table = pf.read_row_group(group, columns=columns)
    table = table.filter(pc.is_in(table['transcript_id'], value_set=id_arrow))
    if table.num_rows:
        parts.append(table)
raw = pa.concat_tables(parts)
lookup = {int(row['transcript_id']): row for row in raw.to_pylist()}
for sample in manifest['trace_samples']:
    transcript_id = int(sample['transcript_id'])
    source = lookup.get(transcript_id)
    ok = source is not None
    details = {'transcript_id': str(transcript_id)}
    if ok:
        index = sample['row']
        source_xyz = np.asarray([source['x_location'], source['y_location'], source['z_location']], dtype=float)
        error = np.abs(source_xyz - xyz[index].astype(float))
        raw_cell_id = int(cell_manifest['cell_ids'][cells[index]])
        checks = [
            source['feature_name'].decode('utf-8') == manifest['genes'][genes[index]],
            int(source['cell_id']) == raw_cell_id,
            abs(float(source['qv']) - float(qv[index])) < 1e-5,
            np.max(error) < .001,
            int(ids[index]) == transcript_id,
        ]
        ok = all(checks)
        details.update({'max_xyz_error_um': float(error.max()), 'gene': source['feature_name'].decode('utf-8'), 'cell_id': str(raw_cell_id)})
    report['trace_checks'].append({'pass': ok, **details})
    check(ok, f'raw transcript trace {transcript_id}', details)
check(len(lookup) == len(sample_ids), 'every trace ID retrieved from original parquet', len(lookup))

report['summary'] = {
    'n_transcripts': n, 'n_cells': len(np.unique(cells)), 'n_genes': manifest['n_genes'],
    'z_min_um': float(xyz[:, 2].min()), 'z_max_um': float(xyz[:, 2].max()),
    'source_trace_count': len(report['trace_checks']),
}
report['status'] = 'PASS' if all(row['pass'] for row in report['checks']) else 'FAIL'
(RUN / 'xenium_transcript_volume_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps(report['summary'], ensure_ascii=False, indent=2), flush=True)
if report['status'] != 'PASS':
    raise SystemExit(1)
