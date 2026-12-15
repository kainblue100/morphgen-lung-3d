"""Export measured Xenium UMI counts in the exact MorphGen cell order.

Run only on the authorized analysis server. The output contains no patient IDs;
cell identity is represented by replicate name + source row + original cell_id.
"""
from pathlib import Path
import gzip
import hashlib
import json
import time

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

BASE = Path('/mnt/storage/bzhang/breast3d')
OUT = Path('/mnt/storage/bzhang/morphgen/runs/breast_integration')
OUT.mkdir(parents=True, exist_ok=True)
GENES_REQUESTED = [
    'EPCAM', 'KRT19', 'KRT8', 'KRT7', 'KRT14', 'KRT5', 'KRT15',
    'CDH1', 'FOXA1', 'GATA3', 'ACTA2', 'ESR1', 'PGR', 'ERBB2',
    'MKI67', 'TOP2A', 'PECAM1', 'VWF', 'KDR', 'CLDN5', 'PDGFRB',
    'RGS5', 'COL1A1', 'DCN', 'LUM', 'POSTN', 'CD68', 'CD163',
    'PTPRC', 'CD3D', 'CD8A', 'CD4', 'MS4A1', 'CD1C', 'LAMP3', 'IRF7',
]


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def decode(values):
    return [v.decode('utf-8') if isinstance(v, bytes) else str(v) for v in values]


started = time.strftime('%Y-%m-%dT%H:%M:%S%z')
with (BASE / 'docs/data/cells3d.json').open() as handle:
    geometry_meta = json.load(handle)

replicate_reports = []
matrices = []
cell_sources = []
available_by_rep = {}
source_gene_indices = None
selected_genes = None
for rep in ('rep1', 'rep2'):
    root = BASE / 'data/xenium' / rep / 'outs' / 'outs'
    cells_path = root / 'cells.parquet'
    h5_path = root / 'cell_feature_matrix.h5'
    cells = pd.read_parquet(cells_path, columns=['cell_id'])
    with h5py.File(h5_path, 'r') as h5:
        group = h5['matrix']
        shape = tuple(int(x) for x in group['shape'][:])
        barcodes = decode(group['barcodes'][:])
        names = decode(group['features']['name'][:])
        if shape != (len(names), len(barcodes)):
            raise ValueError(f'{rep}: inconsistent matrix shape {shape}')
        source_ids = cells['cell_id'].astype(str).tolist()
        if source_ids != barcodes:
            mismatch = next(i for i, (a, b) in enumerate(zip(source_ids, barcodes)) if a != b)
            raise ValueError(f'{rep}: parquet/H5 barcode mismatch at row {mismatch}')
        if selected_genes is None:
            selected_genes = [g for g in GENES_REQUESTED if g in names]
            source_gene_indices = [names.index(g) for g in selected_genes]
        current_indices = [names.index(g) for g in selected_genes]
        if current_indices != source_gene_indices:
            # Gene order can differ between runs; select by name independently.
            print(f'{rep}: gene indices differ; name-based selection retained')
        available_by_rep[rep] = {g: (g in names) for g in GENES_REQUESTED}
        matrix = sparse.csc_matrix(
            (group['data'][:], group['indices'][:], group['indptr'][:]),
            shape=shape,
        )
        chosen = matrix[current_indices, :].toarray().T
    if not np.isfinite(chosen).all() or (chosen < 0).any():
        raise ValueError(f'{rep}: negative or non-finite UMI value')
    if chosen.max(initial=0) > np.iinfo(np.uint16).max:
        raise ValueError(f'{rep}: UMI value exceeds uint16')
    chosen = np.rint(chosen).astype(np.uint16)
    if chosen.shape != (len(cells), len(selected_genes)):
        raise ValueError(f'{rep}: unexpected export shape {chosen.shape}')
    matrices.append(chosen)
    cell_sources.extend({
        'replicate': rep,
        'source_row': row,
        'cell_id': source_ids[row],
    } for row in range(len(cells)))
    replicate_reports.append({
        'replicate': rep,
        'n_cells': len(cells),
        'matrix_shape_genes_by_cells': list(shape),
        'source_cell_table': str(cells_path),
        'source_matrix': str(h5_path),
        'source_cell_table_sha256': sha256(cells_path),
        'source_matrix_sha256': sha256(h5_path),
        'parquet_h5_barcode_order_exact_match': True,
        'missing_genes': [g for g in GENES_REQUESTED if g not in names],
    })
    print(rep, chosen.shape, 'max UMI', int(chosen.max(initial=0)), flush=True)

expression = np.concatenate(matrices, axis=0)
expected = int(geometry_meta['n_rep1']) + int(geometry_meta['n_rep2'])
if expression.shape[0] != expected or expected != int(geometry_meta['n_cells']):
    raise ValueError('Geometry and expression cell counts differ')
if [r['n_cells'] for r in replicate_reports] != [geometry_meta['n_rep1'], geometry_meta['n_rep2']]:
    raise ValueError('Replicate order/count differs from cells3d geometry')
if expression.shape[0] != len(cell_sources):
    raise ValueError('Source index export mismatch')

bin_path = OUT / 'xenium_expression_umi_uint16.bin.gz'
with bin_path.open('wb') as raw:
    with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=6) as handle:
        handle.write(expression.tobytes(order='C'))

stats = {}
for j, gene in enumerate(selected_genes):
    values = expression[:, j].astype(np.float64)
    logged = np.log1p(values)
    stats[gene] = {
        'min_umi': int(values.min()),
        'max_umi': int(values.max()),
        'mean_umi': float(values.mean()),
        'nonzero_cells': int(np.count_nonzero(values)),
        'nonzero_fraction': float(np.count_nonzero(values) / len(values)),
        'p02_log1p_umi': float(np.percentile(logged, 2)),
        'p98_log1p_umi': float(np.percentile(logged, 98)),
    }

# A compact source index permits exact click-back without relying on bare cell_id,
# which restarts from 1 in each replicate.
source_path = OUT / 'xenium_cell_source_index.json.gz'
with source_path.open('wb') as raw:
    with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=6) as handle:
        handle.write(json.dumps(cell_sources, separators=(',', ':')).encode('utf-8'))

meta = {
    'schema_version': 'morphgen-xenium-expression-1.0',
    'created_at': started,
    'measurement_status': 'measured_transcript_counts',
    'title': '10x Xenium breast cancer rep1/rep2 measured UMI counts',
    'data_file': bin_path.name,
    'source_index_file': source_path.name,
    'dtype': 'uint16',
    'layout': 'row-major N_cells x N_genes; raw UMI counts; no imputation',
    'n_cells': int(expression.shape[0]),
    'n_genes': int(expression.shape[1]),
    'genes': selected_genes,
    'genes_requested': GENES_REQUESTED,
    'genes_missing_from_panel': [g for g in GENES_REQUESTED if g not in selected_genes],
    'availability_by_replicate': available_by_rep,
    'replicate_order': ['rep1', 'rep2'],
    'replicate_offsets': {'rep1': 0, 'rep2': int(geometry_meta['n_rep1'])},
    'replicate_cell_counts': {'rep1': int(geometry_meta['n_rep1']), 'rep2': int(geometry_meta['n_rep2'])},
    'geometry_source': str(BASE / 'docs/data/cells3d.bin.gz'),
    'geometry_manifest': str(BASE / 'docs/data/cells3d.json'),
    'geometry_binary_sha256': sha256(BASE / 'docs/data/cells3d.bin.gz'),
    'geometry_manifest_sha256': sha256(BASE / 'docs/data/cells3d.json'),
    'geometry_row_order_validated': 'rep1 source rows 0..N-1, then rep2 source rows 0..N-1',
    'expression_binary_sha256': sha256(bin_path),
    'source_index_sha256': sha256(source_path),
    'gene_stats': stats,
    'replicates': replicate_reports,
    'limitations': [
        'Two Xenium replicates are adjacent planes, not a measured continuous 3D volume.',
        'The displayed Z stretch is a visualization transform, not measured section thickness.',
        'Raw UMI values are transcript counts within segmented cells, not protein abundance or absolute concentration.',
        'Selection and coloring do not alter the underlying counts.',
    ],
}
meta_path = OUT / 'xenium_expression.json'
meta_path.write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({
    'status': 'PASS',
    'output': str(meta_path),
    'n_cells': meta['n_cells'],
    'n_genes': meta['n_genes'],
    'genes': selected_genes,
    'missing': meta['genes_missing_from_panel'],
    'binary_bytes': bin_path.stat().st_size,
    'elapsed_note': 'server-side export complete',
}, ensure_ascii=False, indent=2))
