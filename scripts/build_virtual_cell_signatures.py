# -*- coding: utf-8 -*-
"""Build auditable virtual-cell signatures from downloaded SigCom LINCS records.
Run only on the authorized server. No STATE/CellularAI inference is performed.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/mnt/storage/bzhang/morphgen')
RAW = ROOT / 'data/virtual_cell/raw'
OUTS = [
    ROOT / 'runs/drug_demo_preview/data/hybrid/dynamics/virtual_cell_signatures.json',
    ROOT / 'runs/hybrid_web/dynamics/virtual_cell_signatures.json',
]
DRUGS = {
    'doxorubicin': ('阿霉素 Doxorubicin', True),
    'paclitaxel': ('紫杉醇 Paclitaxel', True),
    'gemcitabine': ('吉西他滨 Gemcitabine', False),
}
MODULES = {
    'proliferation': ('增殖', ['MKI67', 'TOP2A', 'CCNB1', 'CDK1', 'AURKA', 'BIRC5', 'CDC20', 'PCNA', 'MCM2', 'MCM4', 'TYMS']),
    'apoptosis': ('凋亡', ['CASP3', 'CASP7', 'CASP8', 'BAX', 'BBC3', 'PMAIP1', 'FAS', 'BID', 'APAF1', 'BAK1']),
    'stress': ('应激', ['DDIT3', 'ATF4', 'ATF3', 'HSPA5', 'HSPB1', 'HMOX1', 'GADD45A', 'GADD45B', 'SESN2', 'TP53', 'CDKN1A', 'JUN', 'FOS']),
}
selected = json.loads((RAW / 'selected_signature_metadata.json').read_text())
series = {}
for drug in DRUGS:
    path = RAW / f'{drug}_MDAMB231_24h_0.74uM.tsv'
    frame = pd.read_csv(path, sep='\t')
    assert list(frame.columns) == ['symbol', 'CD-coefficient']
    assert len(frame) == 12327 and frame.symbol.is_unique
    series[drug] = frame.set_index('symbol')['CD-coefficient'].astype(float)
    assert np.isfinite(series[drug]).all()

# Fixed across drugs: median of each full signature's 95th percentile absolute coefficient.
scale = float(np.median([float(s.abs().quantile(.95)) for s in series.values()]))
signatures = []
for drug, (label, linked) in DRUGS.items():
    record = selected[drug]
    meta = record['meta']
    values = series[drug]
    genes = []
    module_scores = {}
    for module, (module_label, symbols) in MODULES.items():
        present = [g for g in symbols if g in values.index]
        assert len(present) >= 8, (drug, module, present)
        directional = []
        for symbol in present:
            coefficient = float(values[symbol])
            normalized = float(np.clip(coefficient / scale, -1, 1))
            directional.append(-normalized if module == 'proliferation' else normalized)
            genes.append({
                'gene': symbol, 'module': module, 'module_label': module_label,
                'effect_type': 'CD-coefficient', 'baseline': 0.0,
                'treated': coefficient, 'delta': coefficient,
                'coefficient': coefficient, 'normalized_effect': normalized,
                'rank_abs': int(values.abs().rank(ascending=False, method='min')[symbol]),
                'log2FoldChange': None, 'baseMean': None, 'padj': None,
                'n_cells_trt': None, 'n_cells_ctrl': None,
            })
        module_scores[module] = float(np.mean(np.maximum(0, directional)))
    response_score = float(.5 * module_scores['proliferation'] + .25 * module_scores['apoptosis'] + .25 * module_scores['stress'])
    emax_multiplier = float(np.clip(.75 + .5 * response_score, .75, 1.25))
    raw_path = RAW / f'{drug}_MDAMB231_24h_0.74uM.tsv'
    downloaded_sha = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    dose, unit = meta['pert_dose'].split()
    signatures.append({
        'id': record['id'], 'drug_key': drug, 'drug_name': label,
        'cell_line': 'MDA-MB-231', 'cellosaurus': 'CVCL_0062',
        'context': '人乳腺癌细胞系体外 L1000 扰动；不是本 MDA_lung2 小鼠标本的给药实验',
        'treatment_hours': float(meta['pert_time'].split()[0]),
        'concentration': float(dose), 'concentration_unit': unit,
        'plate': meta['cmap_id'].split(':')[0],
        'control': 'Level 5 共识差异签名；对照样本 ID 与重复数未随此记录提供，需回查原始 L1000 实验',
        'n_cells_trt': None, 'n_cells_ctrl': None,
        'pkpd_linked': linked,
        'expression': {
            'unit': 'CD-coefficient（无单位差异表达系数；参考零点 0 是显示约定）',
            'baseline_definition': '参考零点仅表示无差异，不是测得的 DMSO 绝对表达量',
            'post_definition': '源文件 CD-coefficient 原值，不转换成 log2FC 或 UMI',
        },
        'response': {
            'proliferation_score': module_scores['proliferation'],
            'apoptosis_score': module_scores['apoptosis'],
            'stress_score': module_scores['stress'],
            'response_score': response_score, 'emax_multiplier': emax_multiplier,
            'normalization_effect': scale,
            'n_module_genes': {m: len([g for g in genes if g['module'] == m]) for m in MODULES},
        },
        'source': {
            'dataset': 'SigCom LINCS · L1000 Level 5 chemical perturbation signature',
            'license': 'LINCS Data Release Policy（不是 CC0 声明）',
            'record_url': meta['persistent_id'],
            'dataset_url': 'https://maayanlab.cloud/sigcom-lincs/',
            'release_policy_url': 'https://lincsproject.org/LINCS/data/release-policy',
            'n_source_rows': int(len(values)), 'signature_id': record['id'],
            'cmap_id': meta['cmap_id'], 'data_level': meta['data_level'],
            'reported_sha256': meta['sha256'], 'downloaded_sha256': downloaded_sha,
            'reported_sha256_matches_download': downloaded_sha == meta['sha256'],
            'integrity_note': '保留源记录与实下载两种 SHA-256；当前文件大小与记录一致但摘要不一致，未宣称哈希验证通过。',
        },
        'genes': genes,
    })

model = {
    'schema_version': 'virtual-cell-signatures-1.0',
    'meta': {
        'title': '真实 LINCS 扰动签名驱动的虚拟细胞响应',
        'method': 'signature-driven heuristic; NOT STATE or Illumina CellularAI inference',
        'model_reference': '扰动→表达状态→表型响应的思想参考 STATE；未下载、训练或运行 STATE/CellularAI 权重',
        'normalization': f'每个系数除以三种完整签名 95% 绝对系数的中位数 {scale:.9f}，截断至 [-1,1]',
        'response_formula': '增殖下降=mean(max(0,−clip(CD/scale)))；凋亡/应激=mean(max(0,clip(CD/scale)))；response=0.5×增殖下降+0.25×凋亡+0.25×应激；Emax 系数=clip(0.75+0.5×response,0.75,1.25)。',
        'display_effect_limit': scale,
        'caution': '体外细胞系差异签名到小鼠肺转移组织及患者的迁移未验证；分数只调节探索性 Emax，不是训练出的疗效预测。缺少 PK/PD 的药物禁止联动体积。',
        'host_note': 'MDA_lung2 为 NSG 小鼠内的人源 MDA-MB-231 乳腺癌肺转移模型，不是人原发 LUAD。NSG 免疫外推默认关闭。',
    },
    'signatures': signatures,
}
for out in OUTS:
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(model, ensure_ascii=False, indent=2), encoding='utf-8')
    print('wrote', out, out.stat().st_size)
qc = {
    'scale': scale, 'drugs': {s['drug_key']: s['response'] for s in signatures},
    'hash_checks': {s['drug_key']: s['source']['reported_sha256_matches_download'] for s in signatures},
    'gene_counts': {s['drug_key']: len(s['genes']) for s in signatures},
}
(ROOT / 'logs/virtual_cell_build_qc.json').write_text(json.dumps(qc, indent=2), encoding='utf-8')
print(json.dumps(qc, indent=2))
