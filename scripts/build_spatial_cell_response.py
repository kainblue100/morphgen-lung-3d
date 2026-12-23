# -*- coding: utf-8 -*-
"""Build an auditable single-cell spatial neighbourhood layer on the server.

Measured: Xenium LUAD_No3 cell/nucleus boundaries, XY and log1p transcript counts.
Derived: deterministic 12-NN neighbourhood composition and an uncalibrated score.
Display only: similarity mapping into MDA_lung2 and extrusion along target normal.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
BASE = Path('/mnt/storage/bzhang/CellField/data/xenium_multi/Xenium_LUAD_No3')
RAW = Path('/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No3')
OUT = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response'
RUN = ROOT / 'runs/drug_model_literature'
OUT.mkdir(parents=True, exist_ok=True)
RUN.mkdir(parents=True, exist_ok=True)


def log(message):
    print(message, flush=True)


def orient(x, y, code):
    if code % 2:
        x = -x
    turns = code // 2
    if turns == 1:
        x, y = -y, x
    elif turns == 2:
        x, y = -x, -y
    elif turns == 3:
        x, y = y, -x
    return x, y


def transformed_xy(x, y, rec):
    ox, oy = orient(x, y, rec['code'])
    sx0, sx1, sy0, sy1 = rec['src']
    tx0, tx1, ty0, ty1 = rec['dst']
    u = (ox - sx0) / (sx1 - sx0)
    v = (oy - sy0) / (sy1 - sy0)
    px = ((tx0 + tx1) / 2 + (u - .5) * (tx1 - tx0) * rec['scale'] + rec['shift_x'] * (tx1 - tx0)) * rec['step']
    py = ((ty0 + ty1) / 2 + (v - .5) * (ty1 - ty0) * rec['scale'] + rec['shift_y'] * (ty1 - ty0)) * rec['step']
    return np.c_[px, py]


def choose_roi(xy, coarse, fine):
    """Choose a connected tumour–immune–stroma interface without changing cells."""
    tree = cKDTree(xy)
    tumour_xy = xy[coarse == 'Tumor']
    candidates = []
    for radius in (180, 240, 300, 360, 420):
        for center in tumour_xy:
            ids = tree.query_ball_point(center, radius)
            n = len(ids)
            if not 400 <= n <= 1500:
                continue
            tt = coarse[ids]
            tumour = int((tt == 'Tumor').sum())
            immune = int(np.isin(tt, ['T cell', 'B cell', 'Myeloid', 'NK']).sum())
            endothelial = int((tt == 'Endothelial').sum())
            fibroblast = int((tt == 'Fibroblast').sum())
            cd8 = int((fine[ids] == 'T.CD8').sum())
            if tumour < 100 or immune < 20 or endothelial < 1 or fibroblast < 5:
                continue
            score = tumour * .7 + immune * .4 + endothelial * 10 + fibroblast + cd8 * 2 - abs(n - 800) * .05
            candidates.append((float(score), radius, np.asarray(center), np.asarray(ids, dtype=int)))
    if not candidates:
        raise RuntimeError('No mixed Xenium ROI passed the prespecified composition gates')
    score, radius, center, ids = max(candidates, key=lambda row: row[0])
    return ids, {'radius_um': radius, 'center_um': center.tolist(), 'selection_score': score}


def read_outlines(path, selected_ids):
    table = pq.read_table(path, columns=['cell_id', 'vertex_x', 'vertex_y'])
    frame = table.to_pandas()
    frame = frame[frame['cell_id'].isin(selected_ids)]
    grouped = {}
    for cell_id, group in frame.groupby('cell_id', sort=False):
        points = group[['vertex_x', 'vertex_y']].to_numpy(dtype=float)
        if len(points) > 1 and np.allclose(points[0], points[-1]):
            points = points[:-1]
        keep = np.r_[True, np.linalg.norm(np.diff(points, axis=0), axis=1) > 1e-7]
        points = points[keep]
        if len(points) >= 3:
            grouped[str(int(cell_id))] = points
    return grouped


def polygon_area(points):
    p = np.asarray(points, dtype=float)
    return .5 * float(np.sum(p[:, 0] * np.roll(p[:, 1], -1) - p[:, 1] * np.roll(p[:, 0], -1)))


experiment = json.loads((RAW / 'experiment.xenium').read_text())
alignment = json.loads(Path('/mnt/storage/bzhang/morphgate/results/takano/alignment.json').read_text())
align = next(row for row in alignment if row['folder'] == 'Xenium_LUAD_No3')
cells = pq.read_table(RAW / 'cells.parquet').to_pandas()
all_transformed = transformed_xy(cells['x_centroid'].to_numpy(float), cells['y_centroid'].to_numpy(float), align)
coords = np.load(BASE / 'coords.npy')
map_error, map_index = cKDTree(all_transformed).query(coords)
if map_error.max() >= .01:
    raise RuntimeError(f'Processed-to-raw cell mapping failed: max error {map_error.max()}')
coarse = np.load(BASE / 'type_coarse_scclassify.npy', allow_pickle=True).astype(str)
fine = np.load(BASE / 'type_fine_luad_cxg.npy', allow_pickle=True).astype(str)
expr = np.load(BASE / 'expr.npy')
genes_all = (BASE / 'genes.txt').read_text().splitlines()
gene_index = {gene: i for i, gene in enumerate(genes_all)}
raw_xy = cells[['x_centroid', 'y_centroid']].to_numpy(float)[map_index]
roi_ids, roi_selection = choose_roi(raw_xy, coarse, fine)
roi_ids = np.sort(roi_ids)
selected_raw = cells.iloc[map_index[roi_ids]].reset_index(drop=True)
cell_ids = selected_raw['cell_id'].astype(int).to_numpy()
xy = raw_xy[roi_ids]
roi_coarse = coarse[roi_ids]
roi_fine = fine[roi_ids]
roi_expr = expr[roi_ids]
log(f'ROI: {len(roi_ids)} cells; mapping max={map_error.max():.6f} H&E display pixels')

# Composite display annotation: coarse tumour label plus finer T/endothelial labels.
display_type = roi_coarse.copy()
display_type[roi_fine == 'T.CD8'] = 'CD8⁺ T'
display_type[roi_fine == 'T.CD4'] = 'CD4⁺ T'
display_type[roi_fine == 'Treg'] = 'Treg'
display_type[(roi_coarse == 'T cell') & ~np.isin(roi_fine, ['T.CD8', 'T.CD4', 'Treg'])] = '其他 T／ILC'
display_type[roi_coarse == 'B cell'] = 'B／浆细胞'
display_type[roi_coarse == 'Endothelial'] = '内皮细胞'
display_type[roi_fine == 'Pericyte'] = '周细胞'
display_type[roi_coarse == 'Fibroblast'] = '成纤维细胞'
display_type[roi_coarse == 'Myeloid'] = '髓系细胞'
display_type[roi_coarse == 'Tumor'] = '肿瘤细胞'
type_labels = ['肿瘤细胞', 'CD8⁺ T', 'CD4⁺ T', 'Treg', '其他 T／ILC', 'B／浆细胞', '内皮细胞', '周细胞', '成纤维细胞', '髓系细胞']
type_colors = ['#c9828d', '#62c7bd', '#77aeb8', '#c1a16d', '#8fb9aa', '#a99ac5', '#d6a069', '#b98a68', '#7895a6', '#d0b07a']
type_lookup = {name: i for i, name in enumerate(type_labels)}
if set(display_type) - set(type_labels):
    raise RuntimeError(f'Unmapped display types: {set(display_type) - set(type_labels)}')
type_index = np.array([type_lookup[x] for x in display_type], dtype=int)

# Measured expression: the CellField extractor stores log1p(raw transcript counts).
genes = [g for g in ['NKX2-1', 'NAPSA', 'KRT8', 'EGFR', 'MKI67', 'UBE2C', 'ASPM', 'CD274', 'PDCD1', 'CD8A', 'GZMB', 'CXCL9', 'CXCL13', 'PECAM1', 'KDR', 'COL1A1', 'FAP', 'ACTA2', 'VIM', 'SPP1', 'TGFB1', 'CD44', 'ICAM1', 'PTPRC'] if g in gene_index]
expression = {g: roi_expr[:, gene_index[g]].astype(float) for g in genes}
gene_stats = {}
for gene, values in expression.items():
    gene_stats[gene] = {'min': float(values.min()), 'max': float(values.max()), 'p98': float(np.percentile(values, 98)), 'mean': float(values.mean())}

# Neighbourhood calculations use measured source XY, never display coordinates.
k = min(12, len(xy) - 1)
tree = cKDTree(xy)
neighbor_dist, neighbor_ids = tree.query(xy, k=k + 1)
neighbor_ids = neighbor_ids[:, 1:]
neighbor_dist = neighbor_dist[:, 1:]
neighbor_type = type_index[neighbor_ids]
neighbor_counts = np.stack([(neighbor_type == j).sum(axis=1) for j in range(len(type_labels))], axis=1)
tumour_mask = roi_coarse == 'Tumor'
endo_mask = roi_coarse == 'Endothelial'
fibro_mask = roi_coarse == 'Fibroblast'
t_mask = roi_coarse == 'T cell'
endothelial_distance = cKDTree(xy[endo_mask]).query(xy)[0] if endo_mask.any() else np.full(len(xy), np.nan)

def normalized_neighbour_gene(name):
    if name not in expression:
        return np.zeros(len(xy))
    p98 = gene_stats[name]['p98']
    if p98 <= 1e-8:
        return np.zeros(len(xy))
    return np.clip(expression[name][neighbor_ids].mean(axis=1) / p98, 0, 1)

access = np.exp(-endothelial_distance / 180.0)
proliferation = np.clip(sum(normalized_neighbour_gene(g) for g in ('MKI67', 'UBE2C', 'ASPM')) / 3, 0, 1)
immune_support = np.clip(.35 * neighbor_counts[:, type_lookup['CD8⁺ T']] / k + .25 * normalized_neighbour_gene('GZMB') + .20 * normalized_neighbour_gene('CXCL9') + .20 * t_mask[neighbor_ids].mean(axis=1), 0, 1)
stromal_barrier = np.clip(.55 * fibro_mask[neighbor_ids].mean(axis=1) + .25 * normalized_neighbour_gene('COL1A1') + .20 * normalized_neighbour_gene('FAP'), 0, 1)
response_score = np.clip(.40 * access + .25 * proliferation + .25 * immune_support + .10 * (1 - stromal_barrier), 0, 1)
response_score[~tumour_mask] = 0

# Versioned cross-specimen display mapping wholly inside the segmented lesion.
# The server geometry build has already checked every transcript and cell/nucleus
# display vertex against the physical target mask. Source measurements are unchanged.
target_map = json.loads((OUT / 'intratumoral_mapping.json').read_text())
target_center = np.asarray(target_map['target_center_um'], dtype=float)
axis_u = np.asarray(target_map['target_axis_u'], dtype=float)
axis_v = np.asarray(target_map['target_axis_v'], dtype=float)
normal = np.asarray(target_map['target_normal'], dtype=float)
normal /= np.linalg.norm(normal)
source_center = np.asarray(target_map['source_center_um'], dtype=float)
if not np.allclose(source_center, np.asarray(roi_selection['center_um'], dtype=float), atol=1e-6):
    raise RuntimeError('Intratumoral mapping source center does not match the selected measured ROI')
display_scale = float(target_map['uniform_target_um_per_source_um'])

def map_points(points):
    delta = (np.asarray(points) - source_center) * display_scale
    return target_center + delta[..., 0, None] * axis_u + delta[..., 1, None] * axis_v

positions = map_points(xy)
log('Reading measured cell and nucleus polygons')
cell_polygons = read_outlines(RAW / 'cell_boundaries.parquet', set(cell_ids.tolist()))
nucleus_polygons = read_outlines(RAW / 'nucleus_boundaries.parquet', set(cell_ids.tolist()))
missing_cell = [str(int(x)) for x in cell_ids if str(int(x)) not in cell_polygons]
missing_nucleus = [str(int(x)) for x in cell_ids if str(int(x)) not in nucleus_polygons]
if missing_cell or missing_nucleus:
    raise RuntimeError(f'Missing polygons: cells={len(missing_cell)}, nuclei={len(missing_nucleus)}')

cell_outlines = []
nucleus_outlines = []
for cid, center in zip(cell_ids, positions):
    cp = cell_polygons[str(int(cid))]
    npoly = nucleus_polygons[str(int(cid))]
    # Consistent winding is a display operation; no boundary coordinates are invented.
    if polygon_area(cp) < 0:
        cp = cp[::-1]
    if polygon_area(npoly) < 0:
        npoly = npoly[::-1]
    cell_outlines.append(np.round(map_points(cp), 4).tolist())
    nucleus_outlines.append(np.round(map_points(npoly), 4).tolist())

manifest = {
    'schema': 'morphgen.spatial-cell-response.v2',
    'title': 'LUAD_No3 单细胞空间邻域与药物响应探索',
    'n_cells': len(roi_ids),
    'source': {
        'dataset': 'Takano et al. LUAD_No3 Xenium; human primary lung adenocarcinoma',
        'paper': 'Takano Y et al. Spatially resolved gene expression profiling of tumor microenvironment reveals key steps of lung adenocarcinoma development. Nature Communications 2024;15:10637.',
        'doi': 'https://doi.org/10.1038/s41467-024-54671-7',
        'region_name': experiment['region_name'], 'slide_id': experiment['slide_id'],
        'experiment_uuid': experiment['experiment_uuid'], 'panel': experiment['panel_name'],
        'pixel_size_um': experiment['pixel_size'], 'source_num_cells': experiment['num_cells'],
        'processed_subset_cells': int(len(coords)),
        'raw_path': str(RAW), 'processed_path': str(BASE),
        'annotation_files': ['type_coarse_scclassify.npy', 'type_fine_luad_cxg.npy'],
        'annotation_note': 'Composite display annotation from existing scClassify and LUAD-reference outputs; not a new pathology annotation.',
        'expression_scale': 'log1p(raw transcript counts), unitless display values; not normalized UMI fractions',
        'cell_mapping_max_error_he_display_pixels': float(map_error.max()),
        'raw_cell_id_traceability': 'Processed cells mapped back to raw cells.parquet by exact deterministic forward transform and nearest-neighbour identity check.'
    },
    'roi': {**roi_selection, 'selection': 'Deterministic mixed tumour–immune–stroma ROI; all measured cells inside radius retained; no cell synthesis.'},
    'mapping': {
        'status': target_map['status'],
        'display_mapping_schema': target_map['schema'],
        'display_mapping_file': 'spatial_cell_response/intratumoral_mapping.json',
        'target_roi_id': target_map['target_roi_id'],
        'source_specimen': 'Human LUAD_No3', 'target_specimen': 'MDA_lung2 NSG mouse / MDA-MB-231 lung metastasis',
        'source_units': 'µm (Xenium cell table and boundaries)',
        'target_units': 'µm (MDA_lung2 physical xyz)',
        'uniform_target_um_per_source_um': float(display_scale),
        'source_center_um': source_center.tolist(), 'target_center_um': target_center.tolist(),
        'target_axis_u': axis_u.tolist(), 'target_axis_v': axis_v.tolist(), 'target_normal': normal.tolist(),
        'source_z_reference_um': target_map['source_z_reference_um'],
        'supported_transcript_z_stretch': target_map['supported_transcript_z_stretch'],
        'containment': target_map['containment'],
        'z_status': 'MEASURED_XYZ_FOR_TRANSCRIPTS; DISPLAY_EXTRUSION_ONLY_FOR_CELL_AND_NUCLEUS_XY_BOUNDARIES',
        'cell_display_height_um': 5.0, 'nucleus_display_height_um': 6.5,
        'warning': target_map['warning'] + ' Cell/nucleus thickness is a display glyph; measured transcript Z is retained separately in transcript_xyz_um.f32.'
    },
    'type_labels': type_labels, 'type_colors': type_colors,
    'type_index': type_index.tolist(), 'cell_types_coarse': roi_coarse.tolist(), 'cell_types_fine': roi_fine.tolist(),
    'cell_ids': [str(int(x)) for x in cell_ids], 'positions_um': np.round(positions, 4).tolist(),
    'source_centers_um': np.round(xy, 5).tolist(),
    'cell_area_um2': selected_raw['cell_area'].astype(float).round(5).tolist(),
    'nucleus_area_um2': selected_raw['nucleus_area'].round(5).tolist(),
    'cell_outlines_um': cell_outlines, 'nucleus_outlines_um': nucleus_outlines,
    'genes': genes, 'expression': {g: np.round(v, 5).tolist() for g, v in expression.items()}, 'gene_stats': gene_stats,
    'neighbourhood': {
        'method': '12 nearest cells by Euclidean distance in measured source XY; self excluded',
        'k': k, 'neighbor_ids_local': neighbor_ids.tolist(),
        'mean_distance_um': np.round(neighbor_dist.mean(axis=1), 4).tolist(),
        'composition_counts': neighbor_counts.tolist(),
        'endothelial_distance_um': np.round(endothelial_distance, 4).tolist(),
        'vascular_access': np.round(access, 5).tolist(),
        'proliferation': np.round(proliferation, 5).tolist(),
        'immune_support': np.round(immune_support, 5).tolist(),
        'stromal_barrier': np.round(stromal_barrier, 5).tolist(),
        'response_score': np.round(response_score, 5).tolist(),
        'response_applicable': tumour_mask.tolist(),
        'response_formula': '0.40 vascular access + 0.25 proliferation + 0.25 immune support + 0.10 (1-stromal barrier); clipped to [0,1]',
        'response_status': 'UNCALIBRATED_EXPLORATORY_NEIGHBOURHOOD_INDEX',
        'warning': 'Weights are explicit display hypotheses, not fitted or externally validated drug-response parameters. Endothelial distance is distance to annotated cells, not a measured perfused vessel lumen. This score is not a clinical prediction.'
    }
}
text = json.dumps(manifest, ensure_ascii=False, separators=(',', ':'))
(OUT / 'manifest.json').write_text(text)
sha = hashlib.sha256(text.encode()).hexdigest()
summary = {
    'manifest': str(OUT / 'manifest.json'), 'sha256': sha, 'n_cells': len(roi_ids),
    'cell_types': {name: int((display_type == name).sum()) for name in type_labels},
    'genes': genes, 'roi': roi_selection,
    'source_num_cells': experiment['num_cells'], 'processed_subset_cells': len(coords),
    'map_error_max': float(map_error.max()),
    'tumour_response_score_range': [float(response_score[tumour_mask].min()), float(response_score[tumour_mask].max())],
    'limitations': [manifest['mapping']['warning'], manifest['neighbourhood']['warning']],
    'server_python': '/home/bzhang/anaconda3/bin/python'
}
(RUN / 'spatial_cell_build_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2))
log(json.dumps(summary, ensure_ascii=False, indent=2))
