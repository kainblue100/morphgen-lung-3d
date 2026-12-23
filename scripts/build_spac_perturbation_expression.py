#!/usr/bin/env python3
"""Build auditable SPAC-seq control/perturbation spatial-expression maps on the server.

RNA is normalized as log1p(10,000 * UMI / total UMI), following the authors'
published preprocessing. Groups are independent spatial positions, not paired cells.
"""
from pathlib import Path
import argparse
import json
import re

import h5py
import numpy as np
from scipy.sparse import csr_matrix, hstack as sparse_hstack
from scipy.spatial import cKDTree

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN = ROOT / 'runs/spac_perturbation'
RAW = RUN / 'raw'
OUT = ROOT / 'docs/viewer/data/hybrid/dynamics/spac_perturbation'
OUT.mkdir(parents=True, exist_ok=True)
GENES = ['Icam1','Cd44','Spp1','Ifng','Cd8a','Cd8b1','Cxcl9','Cxcl10','Itgal','Itgb2','H2-Ab1','Cd163','Mrc1','Arg1','Nos2','Mki67']
CAP = 4000
K = 25
RNG = np.random.default_rng(20261223)


def strings(handle, path):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in handle[path][:]])


def matrix_from_group(handle, path='X'):
    group = handle[path]
    if isinstance(group, h5py.Dataset):
        return csr_matrix(group[:])
    return csr_matrix((group['data'][:], group['indices'][:], group['indptr'][:]), shape=tuple(group.attrs['shape']))


def guide_labels(path, combine_replicates, min_umi):
    with h5py.File(path, 'r') as handle:
        names = strings(handle, 'var/_index')
        matrix = matrix_from_group(handle)
        xy = handle['obsm/spatial'][:, :2]
        if combine_replicates:
            families = np.array(['sgnon-targeting' if x.startswith('sgnon-targeting') else re.sub(r'_\d+$', '', x) for x in names])
            levels = np.unique(families)
            family_index = np.searchsorted(levels, families)
            grouping = csr_matrix((np.ones(len(families)), (np.arange(len(families)), family_index)), shape=(len(families), len(levels)))
            combined = (matrix @ grouping).tocsr()
            names = levels
            matrix = combined
        total = np.asarray(matrix.sum(axis=1)).ravel()
        maximum = matrix.max(axis=1).toarray().ravel()
        dominant = np.asarray(matrix.argmax(axis=1)).ravel()
        purity = np.divide(maximum, total, out=np.zeros_like(maximum, dtype=float), where=total > 0)
        valid = (total >= min_umi) & (maximum >= min_umi) & (purity >= .8)
        return {'names': names, 'label': names[dominant], 'valid': valid, 'xy': xy,
                'total_umi': total, 'dominant_umi': maximum, 'purity': purity}


def extract_expression(path, rows, gene_names):
    """Read only requested rows and genes from a CSR AnnData H5, retaining all-cell totals."""
    rows = np.asarray(rows, dtype=int)
    with h5py.File(path, 'r') as handle:
        var_names = strings(handle, 'var/_index')
        gene_index = {gene: int(np.where(var_names == gene)[0][0]) for gene in gene_names if np.any(var_names == gene)}
        indptr = handle['X/indptr'][:]
        data = handle['X/data']
        indices = handle['X/indices']
        values = np.zeros((len(rows), len(gene_names)), dtype=np.float64)
        totals = np.zeros(len(rows), dtype=np.float64)
        for output_row, source_row in enumerate(rows):
            start, end = int(indptr[source_row]), int(indptr[source_row+1])
            if end <= start:
                continue
            row_data = np.asarray(data[start:end], dtype=np.float64)
            row_indices = indices[start:end]
            totals[output_row] = row_data.sum()
            if totals[output_row] <= 0:
                continue
            normalized = np.log1p(1e4 * row_data / totals[output_row])
            for output_gene, (gene, source_gene) in enumerate(gene_index.items()):
                hits = np.flatnonzero(row_indices == source_gene)
                if hits.size:
                    values[output_row, output_gene] = normalized[hits].sum()
        return values, totals, gene_index


def subset_display(xy, expression, cap=CAP):
    n = len(xy)
    if n <= cap:
        selected = np.arange(n)
    else:
        selected = np.sort(RNG.choice(n, cap, replace=False))
    return selected


def rounded(values, digits=4):
    return np.round(np.asarray(values, dtype=float), digits).tolist()


def build_comparison(key, expr_name, guide_name, sample, platform, target, control, min_umi, combine_replicates, spatial_columns, limitation):
    expr_path, guide_path = RAW / expr_name, RAW / guide_name
    print(f'BUILD {key}: {sample}', flush=True)
    guide = guide_labels(guide_path, combine_replicates, min_umi)
    with h5py.File(guide_path, 'r') as guide_handle:
        guide['xy'] = guide_handle['obsm/spatial'][:, spatial_columns]
    with h5py.File(expr_path, 'r') as handle:
        expression_xy_full = handle['obsm/spatial'][:]
        expression_xy = expression_xy_full[:, spatial_columns]
    coordinate_lookup = {tuple(point): i for i, point in enumerate(expression_xy)}
    matched_rows = np.array([coordinate_lookup.get(tuple(point), -1) for point in guide['xy']])
    groups = {}
    for group_key, label in [('control', control), ('perturbed', target)]:
        mask = guide['valid'] & (guide['label'] == label) & (matched_rows >= 0)
        rows = matched_rows[mask]
        # A coordinate must map one-to-one; duplicated guide coordinates are excluded.
        unique_rows, counts = np.unique(rows, return_counts=True)
        if np.any(counts > 1):
            keep = np.isin(rows, unique_rows[counts == 1])
            rows = rows[keep]
        xy = expression_xy[rows]
        expression, totals, present_genes = extract_expression(expr_path, rows, GENES)
        keep = totals > 0
        rows, xy, expression, totals = rows[keep], xy[keep], expression[keep], totals[keep]
        if not len(rows):
            raise RuntimeError(f'{key}/{group_key}: no valid spatial positions after QC')
        groups[group_key] = {'rows': rows, 'xy': xy, 'expression': expression, 'totals': totals}
        print(f'  {group_key}: n={len(rows)}', flush=True)
    control_group, perturbed_group = groups['control'], groups['perturbed']
    k_control = min(K, len(control_group['xy']))
    k_perturbed = min(K, len(perturbed_group['xy']))
    control_neighbors = cKDTree(control_group['xy']).query(perturbed_group['xy'], k=k_control)[1]
    perturbed_neighbors = cKDTree(perturbed_group['xy']).query(perturbed_group['xy'], k=k_perturbed)[1]
    if k_control == 1: control_neighbors = control_neighbors[:, None]
    if k_perturbed == 1: perturbed_neighbors = perturbed_neighbors[:, None]
    local_delta = np.zeros((len(perturbed_group['xy']), len(GENES)), dtype=float)
    for gene_index in range(len(GENES)):
        local_delta[:, gene_index] = (perturbed_group['expression'][perturbed_neighbors, gene_index].mean(axis=1)
                                      - control_group['expression'][control_neighbors, gene_index].mean(axis=1))
    display = {key: subset_display(group['xy'], group['expression']) for key, group in groups.items()}
    output_groups = {}
    statistics = {}
    for gene_index, gene in enumerate(GENES):
        control_values = control_group['expression'][:, gene_index]
        perturbed_values = perturbed_group['expression'][:, gene_index]
        combined = np.concatenate([control_values, perturbed_values])
        scale = float(np.percentile(combined, 98))
        if scale <= 0: scale = float(combined.max())
        if scale <= 0: scale = 1.0
        delta_scale = float(np.percentile(np.abs(local_delta[:, gene_index]), 98))
        if delta_scale <= 0: delta_scale = float(np.abs(local_delta[:, gene_index]).max())
        if delta_scale <= 0: delta_scale = 1.0
        control_mean = float(control_values.mean())
        perturbed_mean = float(perturbed_values.mean())
        statistics[gene] = {'control_mean': control_mean, 'perturbed_mean': perturbed_mean,
                            'delta': perturbed_mean-control_mean, 'expression_scale': scale, 'delta_scale': delta_scale}
    for group_key, group in groups.items():
        selected = display[group_key]
        output_groups[group_key] = {
            'n_total': int(len(group['xy'])), 'n_display': int(len(selected)),
            'xy': group['xy'][selected].astype(int).tolist(),
            'expression': {gene: rounded(group['expression'][selected, i]) for i, gene in enumerate(GENES)},
        }
    delta_selected = display['perturbed']
    return {
        'sample': sample, 'platform': platform, 'control_label': 'sgNon-targeting',
        'perturbed_label': target.replace('sg', 'sg', 1), 'genes': GENES, 'display_cap': CAP,
        'normalization': 'log1p(10000 * gene UMI / total RNA UMI)',
        'guide_qc': {'min_total_and_dominant_umi': min_umi, 'min_dominant_purity': .8,
                     'combine_replicates_and_non_targeting_channels': combine_replicates,
                     'coordinate_alignment': 'exact native XY intersection; RNA total > 0'},
        'groups': output_groups,
        'delta': {'method': f'per perturbed position: mean of nearest {k_perturbed} perturbed minus nearest {k_control} control positions',
                  'xy': perturbed_group['xy'][delta_selected].astype(int).tolist(),
                  'values': {gene: rounded(local_delta[delta_selected, i]) for i, gene in enumerate(GENES)}},
        'statistics': statistics,
        'source_files': [expr_name, guide_name],
        'limitation': limitation + ' 对照与扰动是不同空间位置的独立组，不是同一细胞前后追踪；仅作描述性展示，不计算显著性或因果效应。显示点最多 4,000 个／组，统计使用全部合格位置。',
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cd44-sample', required=True)
    parser.add_argument('--cd44-expr', required=True)
    parser.add_argument('--cd44-guide', required=True)
    args = parser.parse_args()
    comparisons = {}
    comparisons['icam1'] = build_comparison(
        'icam1', 'M001_expr__filtered_gene_bc_matrix.h5', 'M001_pert__filtered_guide_bc_matrix.h5',
        'Lung_Metastasis_M001', 'Visium HD · 小鼠肺转移', 'sgIcam1', 'sgnon-targeting', 2, True, [1,2],
        '原文 MC38 肺转移 Visium HD 数据，与 MDA_lung2 不是同标本。合并两条 sgIcam1 及全部非靶向通道后，要求主导 sgRNA ≥2 UMI 且纯度 ≥80%。')
    comparisons['cd44'] = build_comparison(
        'cd44', args.cd44_expr, args.cd44_guide, args.cd44_sample,
        'BGI Stereo-seq · 小鼠皮下瘤', 'sgCd44', 'sgnon-targeting', 1, False, [0,1],
        f'原文 {args.cd44_sample} Stereo-seq 数据，与 MDA_lung2 不是同标本。要求主导 sgRNA ≥1 UMI 且纯度 ≥80%；低捕获数据需谨慎解释。')
    provenance = []
    for name in ['download_manifest.json', 'guide_survey_manifest.json', 'cd44_expression_manifest.json']:
        path = RUN / name
        if path.exists(): provenance.extend(json.loads(path.read_text()))
    output = {
        'schema_version': 1, 'paper': 'Zhang et al., Cell 2026', 'doi': '10.1016/j.cell.2026.04.049',
        'official_download': 'https://spac.pku-genomics.org/#/download',
        'authors_preprocessing_code': 'https://github.com/zenglab-pku/SPAC-seq/blob/main/fig_3_perturbation_preprocessing.py',
        'gene_panel': '16 prespecified mechanism-related genes; not a genome-wide DE ranking',
        'comparisons': comparisons,
        'source_provenance': [record for record in provenance if record.get('file') and any(record['file'].endswith(name) for comparison in comparisons.values() for name in comparison['source_files'])],
    }
    target = OUT / 'spatial_expression.json'
    target.write_text(json.dumps(output, ensure_ascii=False, separators=(',', ':')) + '\n')
    summary = {
        'output': str(target), 'bytes': target.stat().st_size,
        'comparisons': {key: {'sample': value['sample'], 'control_n': value['groups']['control']['n_total'],
                              'perturbed_n': value['groups']['perturbed']['n_total'],
                              'genes': len(value['genes'])} for key, value in comparisons.items()},
    }
    (RUN / 'expression_build_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)

if __name__ == '__main__':
    main()
