"""Build auditable breast-atlas figures, statistics and inferred ROI adjacency.

All numerical work is intended for the authorized server. No expression values or
cell-cell relationships are simulated. Adjacency is a display hypothesis only.
"""
from pathlib import Path
import gzip
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree

RUN = Path('/mnt/storage/bzhang/morphgen/runs/breast_integration')
DATA = RUN / 'assets'
FIG = RUN / 'figures'
FIG.mkdir(parents=True, exist_ok=True)


def load_gzip(path):
    with gzip.open(path, 'rb') as handle:
        return handle.read()


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def savefig(name):
    plt.savefig(FIG / name, dpi=170, bbox_inches='tight', facecolor='white')
    plt.close()


meta = json.loads((DATA / 'cells3d.json').read_text())
expr = json.loads((RUN / 'xenium_expression.json').read_text())
buf = np.frombuffer(load_gzip(DATA / 'cells3d.bin.gz'), dtype='<f4').reshape(-1, 6)
counts = np.frombuffer(load_gzip(RUN / expr['data_file']), dtype='<u2').reshape(expr['n_cells'], expr['n_genes'])
assert len(buf) == len(counts) == meta['n_cells']
rep_bounds = [('rep1', 0, meta['n_rep1']), ('rep2', meta['n_rep1'], meta['n_cells'])]
genes = expr['genes']
colors = [meta['colors'][t] for t in meta['types']]

# Raw registered H&E: preserve the source images, only lay them out for inspection.
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
for ax, rep in zip(axes, ('rep1', 'rep2')):
    image = Image.open(DATA / f'he_{rep}.jpg')
    ax.imshow(image)
    ax.set_title(f'Xenium {rep} | registered H&E | {image.width} x {image.height} px')
    ax.axis('off')
fig.suptitle('Measured source planes (VALIS-registered; adjacent replicates, not a measured Z stack)', fontsize=13)
fig.tight_layout()
savefig('xenium_raw_registered_he.png')

# Measured cell locations and measured MKI67 counts on the same source rows.
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
start, end = rep_bounds[0][1:]
step = max(1, (end - start) // 30000)
idx = np.arange(start, end, step)
xy = buf[idx, :2]
type_ids = buf[idx, 5].astype(int)
for ti, name in enumerate(meta['types']):
    mask = type_ids == ti
    if mask.any():
        axes[0].scatter(xy[mask, 0], xy[mask, 1], s=0.5, c=colors[ti], label=name, linewidths=0, rasterized=True)
axes[0].set_title(f'Rep1 measured cells | every {step}th cell for display')
axes[0].legend(loc='upper center', bbox_to_anchor=(0.5, -0.05), ncol=4, fontsize=6, markerscale=5, frameon=False)
gene_idx = genes.index('MKI67')
vals = np.log1p(counts[idx, gene_idx])
sc = axes[1].scatter(xy[:, 0], xy[:, 1], s=0.7, c=vals, cmap='magma', vmin=0, vmax=expr['gene_stats']['MKI67']['p98_log1p_umi'], linewidths=0, rasterized=True)
axes[1].set_title('Rep1 MKI67 | raw UMI transformed as log1p for color')
fig.colorbar(sc, ax=axes[1], shrink=0.75, label='log1p(UMI)')
for ax in axes:
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.set_xlabel('Registered X (source px)')
    ax.set_ylabel('Registered Y (source px)')
fig.tight_layout()
savefig('xenium_cells_and_mki67.png')

# Full-population type counts, not display subsample counts.
order = np.argsort([-meta['counts'][t] for t in meta['types']])
fig, ax = plt.subplots(figsize=(10, 7))
names = [meta['types'][i] for i in order]
values = [meta['counts'][t] for t in names]
ax.barh(np.arange(len(names)), values, color=[meta['colors'][t] for t in names])
ax.set_yticks(np.arange(len(names)), names, fontsize=8)
ax.invert_yaxis()
ax.set_xscale('log')
ax.set_xlabel('Measured cells (log scale)')
ax.set_title(f'Xenium cell-type composition | N={meta["n_cells"]:,}')
ax.grid(axis='x', alpha=0.2)
fig.tight_layout()
savefig('xenium_cell_type_counts.png')

# Tumour-dense ROI selection and same-replicate kNN display graphs.
radius_um = 450.0
radius_px = radius_um / meta['he_um_per_px']
k = 6
tumor_type_ids = [i for i, t in enumerate(meta['types']) if 'Tumor' in t or t.startswith('DCIS')]
immune_type_ids = [i for i, t in enumerate(meta['types']) if any(x in t for x in ('T_Cell', 'T_Cells', 'Macrophage', 'B_Cells', 'DCs', 'Mast'))]
connectivity = {
    'schema_version': 'breast-inferred-adjacency-1.0',
    'status': 'inferred_spatial_adjacency_not_measured_junctions',
    'source': 'Xenium measured cell centroids and supervised cell types',
    'selection': 'For each replicate, the candidate tumour centroid with the most tumour cells within a 450 um radius defines the ROI.',
    'k_nearest': k,
    'radius_um': radius_um,
    'um_per_px': meta['he_um_per_px'],
    'display_sampling': 'Deterministic seed 20261215; at most 1800 displayed cells per ROI; graph statistics use every ROI cell.',
    'limitations': [
        'Edges are kNN geometric hypotheses, not measured membrane junctions, vessels, ducts, clones or signalling.',
        'No edges are created between replicates; VALIS registration does not make them one physical Z stack.',
        'The full ROI graph is subsampled only for browser display; summary statistics use all ROI cells.',
    ],
    'rois': [],
}
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
for ax, (rep, start, end) in zip(axes, rep_bounds):
    part = buf[start:end]
    tree = cKDTree(part[:, :2])
    tumour_mask = np.isin(part[:, 5].astype(int), tumor_type_ids)
    tumour_points = part[tumour_mask, :2]
    tumour_tree = cKDTree(tumour_points)
    candidates = tumour_points[::37]
    candidate_counts = np.array([len(x) for x in tumour_tree.query_ball_point(candidates, radius_px)])
    center = candidates[int(candidate_counts.argmax())]
    roi_local = np.array(sorted(tree.query_ball_point(center, radius_px)), dtype=int)
    roi = part[roi_local]
    roi_global = roi_local + start
    roi_tree = cKDTree(roi[:, :2])
    distances, neighbors = roi_tree.query(roi[:, :2], k=k + 1)
    all_degrees = (distances[:, 1:] * meta['he_um_per_px'] <= 25.0).sum(axis=1)
    rng = np.random.default_rng(20261215)
    if len(roi_local) > 1800:
        display_local = np.sort(rng.choice(len(roi_local), 1800, replace=False))
    else:
        display_local = np.arange(len(roi_local))
    display_set = set(display_local.tolist())
    local_to_display = {old: new for new, old in enumerate(display_local)}
    edges = []
    edge_lengths = []
    for old_i in display_local:
        for j in range(1, k + 1):
            old_j = int(neighbors[old_i, j])
            if old_j in display_set and old_i < old_j:
                d_um = float(distances[old_i, j] * meta['he_um_per_px'])
                edges.append([local_to_display[int(old_i)], local_to_display[old_j]])
                edge_lengths.append(d_um)
    nodes = []
    for new_i, old_i in enumerate(display_local):
        source_i = int(roi_global[old_i])
        nodes.append({
            'source_index': source_i,
            'x': float(buf[source_i, 0]),
            'y': float(buf[source_i, 1]),
            'z': float(buf[source_i, 2]),
            'type_id': int(buf[source_i, 5]),
        })
    roi_types = roi[:, 5].astype(int)
    summary = {
        'replicate': rep,
        'center_xy_source_px': center.tolist(),
        'n_cells_roi': int(len(roi)),
        'n_tumour_cells_roi': int(np.isin(roi_types, tumor_type_ids).sum()),
        'n_immune_cells_roi': int(np.isin(roi_types, immune_type_ids).sum()),
        'mean_degree_within_25um_full_roi': float(all_degrees.mean()),
        'median_degree_within_25um_full_roi': float(np.median(all_degrees)),
        'n_display_nodes': len(nodes),
        'n_display_edges': len(edges),
        'display_edge_length_um_median': float(np.median(edge_lengths)) if edge_lengths else None,
        'nodes': nodes,
        'edges': edges,
    }
    connectivity['rois'].append(summary)
    xy_roi = roi[display_local, :2]
    tids = roi[display_local, 5].astype(int)
    for a, b in edges:
        ax.plot([xy_roi[a, 0], xy_roi[b, 0]], [xy_roi[a, 1], xy_roi[b, 1]], color='#94a3b8', alpha=0.13, lw=0.3, rasterized=True)
    for ti in np.unique(tids):
        mask = tids == ti
        ax.scatter(xy_roi[mask, 0], xy_roi[mask, 1], s=3, c=colors[ti], label=meta['types'][ti], linewidths=0, rasterized=True)
    ax.set_title(f'{rep}: tumour-dense ROI | {len(roi):,} measured cells\n{len(nodes):,} display nodes, {len(edges):,} inferred kNN edges')
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.axis('off')
fig.suptitle('Spatial adjacency hypothesis — not measured junctions, clones, ducts or vessels', fontsize=13)
fig.tight_layout()
savefig('xenium_inferred_roi_adjacency.png')
(RUN / 'xenium_connectivity.json').write_text(json.dumps(connectivity, separators=(',', ':')))

# Exploratory drug-signature summary; no new fitting and no clinical response claim.
signatures = json.loads((RUN / 'virtual_cell_signatures.json').read_text())
drug_rows = []
for signature in signatures['signatures']:
    response = signature.get('response') or {}
    drug_rows.append({
        'drug_key': signature['drug_key'],
        'drug_name': signature['drug_name'],
        'cell_line': signature['cell_line'],
        'treatment_hours': signature.get('treatment_hours'),
        'concentration': signature.get('concentration'),
        'concentration_unit': signature.get('concentration_unit'),
        'response_score': response.get('response_score'),
        'emax_multiplier': response.get('emax_multiplier'),
        'hash_match': signature.get('source', {}).get('reported_sha256_matches_download'),
        'n_genes': len(signature.get('genes', [])),
    })
valid = [r for r in drug_rows if r['response_score'] is not None]
if valid:
    fig, ax = plt.subplots(figsize=(8, 4.5))
    bars = ax.bar([r['drug_key'] for r in valid], [r['response_score'] for r in valid], color=['#be6c8f', '#6479b8', '#6e9b8a'][:len(valid)])
    ax.bar_label(bars, fmt='%.3f')
    ax.set_ylim(0, max(r['response_score'] for r in valid) * 1.25)
    ax.set_ylabel('Heuristic signature score (not efficacy)')
    ax.set_title('MDA-MB-231 in-vitro L1000 exploration\nsource/download SHA-256 mismatch retained; not same-specimen treatment')
    ax.tick_params(axis='x', labelsize=8)
    ax.grid(axis='y', alpha=0.2)
    fig.tight_layout()
    savefig('breast_virtual_cell_signature_scores.png')

# Cross-case evidence ledger: counts and layer provenance remain explicit.
ht397 = json.loads((DATA / 'ht397/cells3d_codex.json').read_text())
ht206 = json.loads((DATA / 'ht206/cells3d.json').read_text())
p29 = json.loads((DATA / 'p29/spots3d.json').read_text())
evidence = {
    'schema_version': 'morphgen-breast-evidence-1.0',
    'datasets': [
        {'id': 'xenium', 'title': '10x Xenium breast cancer rep1/rep2', 'n_objects': meta['n_cells'], 'object': 'measured cells', 'n_types': len(meta['types']), 'n_genes': len(genes), 'status': 'measured coordinates/types/transcripts; display Z inferred'},
        {'id': 'ht397', 'title': 'HT397B1 CODEX + H&E', 'n_objects': ht397['n_cells'], 'n_measured': ht397['n_real'], 'n_synthetic': ht397['n_cells'] - ht397['n_real'], 'object': 'CODEX cells + inter-plane synthetic fill', 'n_types': len(ht397['types']), 'status': 'mixed measured/synthetic; independent landmark TRE unverified'},
        {'id': 'ht206', 'title': 'HT206B1 DeepSpatial', 'n_objects': ht206['n_cells'], 'object': 'reconstructed objects', 'n_types': len(ht206['types']), 'status': 'DeepSpatial reconstruction; Z spacing not independently verified'},
        {'id': 'p29', 'title': 'P29 Visium rep1/rep2', 'n_objects': p29['n_spots'], 'object': 'measured spots with dominant deconvolved type', 'n_types': len(p29['types']), 'status': 'measured spots; deconvolved labels; assumed 10 um spacing'},
    ],
    'xenium_type_counts': meta['counts'],
    'xenium_gene_stats': expr['gene_stats'],
    'xenium_genes_missing_from_panel': expr['genes_missing_from_panel'],
    'drug_signatures': drug_rows,
    'drug_caution': signatures['meta']['caution'],
    'drug_method': signatures['meta']['method'],
    'figure_files': sorted(p.name for p in FIG.glob('*.png')),
    'artifact_hashes': {p.name: sha256(p) for p in sorted(FIG.glob('*.png'))},
}
(RUN / 'breast_evidence.json').write_text(json.dumps(evidence, ensure_ascii=False, indent=2))
print(json.dumps({'status': 'PASS', 'figures': evidence['figure_files'], 'roi_summaries': [{k: v for k, v in r.items() if k not in ('nodes', 'edges')} for r in connectivity['rois']], 'drug_rows': drug_rows}, ensure_ascii=False, indent=2))
