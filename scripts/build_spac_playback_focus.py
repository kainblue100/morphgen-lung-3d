# -*- coding: utf-8 -*-
"""Precompute deterministic centre-tumour camera ROI for SPAC display playback.

No measured SPAC coordinates or longitudinal tracks are created here. The only
inputs are the existing synthetic SPAC agent binaries. Browser playback merely
interpolates those source frames and draws their recent positions.
"""
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
BASE = ROOT/'docs/viewer/data/hybrid/dynamics'
OUT = BASE/'spac_perturbation/playback_focus.json'
RUN = ROOT/'runs/spac_playback'
RUN.mkdir(parents=True, exist_ok=True)
manifest = json.loads((BASE/'drug_literature/manifest.json').read_text())
result = {
    'schema_version': 1,
    'evidence': 'non-measured display agents; not SPAC cell tracking',
    'selection': '72 fixed tumour agents closest to their display centroid; all moving immune agents retain source trails',
    'camera_margin_display_um': 18,
    'limitation': 'The centre ROI changes only the camera. All 240 agent positions and all 41 frames remain unchanged; peripheral trails can be inspected by zooming out. Measured SPAC XY and independent-group expression remain in spatial_expression.json and are not registered to this mesh.',
    'variants': {},
}
for variant in manifest['variants']:
    if variant['mode'] != 'spac':
        continue
    path = BASE/variant['agent_file']
    raw = path.read_bytes()
    agents = np.frombuffer(raw, dtype='<f4').reshape(variant['n_frames'], variant['n_agents'], 3)
    groups = np.asarray(variant['agent_groups'], dtype=int)
    tumour = np.flatnonzero(groups == 0)
    centre = agents[0, tumour].mean(axis=0)
    order = np.argsort(np.linalg.norm(agents[0, tumour]-centre, axis=1), kind='stable')
    focus = tumour[order[:72]]
    moving = []
    for agent in range(variant['n_agents']):
        if groups[agent] not in (3, 4):
            continue
        displacement = float(np.linalg.norm(agents[-1, agent]-agents[0, agent]))
        if displacement > .01:
            moving.append(agent)
    points = agents[:, focus, :]
    lower = points.min(axis=(0, 1))-18
    upper = points.max(axis=(0, 1))+18
    result['variants'][variant['id']] = {
        'focus_agent_ids': focus.astype(int).tolist(),
        'trail_agent_ids': moving,
        'box_min': lower.astype(float).tolist(),
        'box_max': upper.astype(float).tolist(),
        'n_frames': variant['n_frames'],
        'n_agents': variant['n_agents'],
        'source_file': variant['agent_file'],
        'source_sha256': hashlib.sha256(raw).hexdigest(),
        'final_max_displacement_display_um': max(float(np.linalg.norm(agents[-1, agent]-agents[0, agent])) for agent in moving),
    }
    print(variant['id'], 'focus', len(focus), 'trails', len(moving), 'box', (upper-lower).round(3).tolist(), flush=True)
OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
(RUN/'build_summary.json').write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
print('WROTE', OUT, flush=True)
