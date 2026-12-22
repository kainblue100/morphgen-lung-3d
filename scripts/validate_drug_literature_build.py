# -*- coding: utf-8 -*-
"""Server-side integrity checks for literature-method numerical artifacts."""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
OUT = ROOT / 'docs/viewer/data/hybrid/dynamics/drug_literature'
RUN = ROOT / 'runs/drug_model_literature'
manifest = json.loads((OUT / 'manifest.json').read_text())
errors = []
report = {'schema': manifest['schema'], 'checks': [], 'variants': {}}

def check(condition, message):
    report['checks'].append({'pass': bool(condition), 'message': message})
    if not condition:
        errors.append(message)

check(len(manifest['modes']) == 6, 'manifest contains six literature categories')
check(len(manifest['variants']) == 13, 'exactly thirteen variants are declared')
check(len({v['id'] for v in manifest['variants']}) == 13, 'variant identifiers are unique')

signatures = {}
for v in manifest['variants']:
    vid = v['id']
    F, V = v['n_frames'], v['n_vertices']
    item = {'frames': F, 'vertices': V, 'files': {}}
    field_path = OUT.parent / v['field_file']
    expected = 2 * F * V
    raw = field_path.read_bytes()
    check(len(raw) == expected, f'{vid}: field byte count matches 2*F*V')
    a = np.frombuffer(raw, dtype=np.uint8).astype(np.float32) / 255.0
    check(a.size == expected and np.isfinite(a).all(), f'{vid}: all field values finite')
    ex, vi = a[:F*V].reshape(F, V), a[F*V:].reshape(F, V)
    item['exposure_range'] = [float(ex.min()), float(ex.max())]
    item['viability_range'] = [float(vi.min()), float(vi.max())]
    item['viability_change'] = float(vi[-1].mean() - vi[0].mean())
    item['field_sha256'] = hashlib.sha256(raw).hexdigest()
    signatures[vid] = item['field_sha256']
    check(vi.min() >= 0 and vi.max() <= 1, f'{vid}: viability remains normalized')
    for series_name, values in v['series'].items():
        check(len(values) == F, f'{vid}: series {series_name} has F samples')
        check(np.isfinite(np.asarray(values, dtype=float)).all(), f'{vid}: series {series_name} finite')
    if v['n_particles']:
        p = np.fromfile(OUT.parent / v['particle_file'], dtype='<f4')
        s = np.fromfile(OUT.parent / v['particle_state_file'], dtype=np.uint8)
        check(p.size == F * v['n_particles'] * 3, f'{vid}: particle position shape')
        check(s.size == F * v['n_particles'], f'{vid}: particle state shape')
        check(np.isfinite(p).all(), f'{vid}: particle positions finite')
        check(set(np.unique(s)).issubset({0, 1, 2, 3}), f'{vid}: particle states valid')
        item['files']['particles'] = p.nbytes + s.nbytes
    if v['n_agents']:
        p = np.fromfile(OUT.parent / v['agent_file'], dtype='<f4')
        s = np.fromfile(OUT.parent / v['agent_state_file'], dtype=np.uint8)
        check(p.size == F * v['n_agents'] * 3, f'{vid}: agent position shape')
        check(s.size == F * v['n_agents'], f'{vid}: agent state shape')
        check(np.isfinite(p).all(), f'{vid}: agent positions finite')
        check(set(np.unique(s)).issubset({0, 1, 2, 3}), f'{vid}: agent states valid')
        item['files']['agents'] = p.nbytes + s.nbytes
    if v['mode'] == 'spac':
        check(v['n_particles'] == 0 and float(ex.max()) == 0, f'{vid}: SPAC has no drug particles or exposure')
        check('不是药物递送' in v['note'], f'{vid}: SPAC limitation is explicit')
    if v['mode'] == 'mri_twin':
        mode = next(m for m in manifest['modes'] if m['id'] == 'mri_twin')
        check('不输出 pCR' in v['note'] and '未标定' in mode['limits'], f'{vid}: MRI uncalibrated warning present')
    if v['mode'] == 'qsp':
        check(v['n_agents'] == 240 and len(v.get('agent_group_labels', [])) == 6,
              f'{vid}: six QSP agent types are declared')
        check('NSG' in v['note'] and '不是本标本免疫实测' in v['note'] and '不是完整 QSP-IO' in v['note'],
              f'{vid}: cross-model and reduced-order warnings are explicit')
        check(len(v['series']) == 8, f'{vid}: tumour, immune, exposure and PD-L1 series exist')
        if vid == 'qsp_control':
            check(v['n_particles'] == 0 and float(ex.max()) == 0,
                  'QSP untreated control has no tracer or exposure')
            check(v['series']['肿瘤相对细胞数（模型）'][-1] > 1,
                  'QSP untreated reference preserves positive tumour growth')
        else:
            check(v['n_particles'] > 0 and float(ex.max()) > 0,
                  f'{vid}: treated QSP scenario has deterministic tracer and exposure')
    item['series_final'] = {k: values[-1] for k, values in v['series'].items()}
    report['variants'][vid] = item

check(len(set(signatures.values())) == 13, 'all thirteen field products are numerically distinct')
qsp_final = {v['id']: v['series']['肿瘤相对细胞数（模型）'][-1]
             for v in manifest['variants'] if v['mode'] == 'qsp'}
check(qsp_final['qsp_immune_high'] < qsp_final['qsp_immune_low'],
      'QSP immune baselines produce distinct tumour trajectories')
check(len(list(OUT.glob('*.bin'))) > 0, 'binary products exist')
report['passed'] = not errors
report['error_count'] = len(errors)
(RUN / 'build_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps({'passed': report['passed'], 'errors': errors, 'n_variants': len(report['variants']),
                  'n_checks': len(report['checks'])}, ensure_ascii=False, indent=2))
if errors:
    raise SystemExit(1)
