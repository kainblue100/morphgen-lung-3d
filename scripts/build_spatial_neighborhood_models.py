# -*- coding: utf-8 -*-
"""Couple all six literature-method demos to the measured Xenium neighbourhood.

Server-only, deterministic reduced-order exploratory coupling. Measured inputs are
LUAD_No3 cell types, XY-derived 12-NN features and existing method fields. No value
is a measured tissue dose, treatment effect, cell fate or patient prediction.
"""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
DYN = ROOT / 'docs/viewer/data/hybrid/dynamics'
CELL = ROOT / 'docs/viewer/data/hybrid/spatial_cell_response'
OUT = CELL / 'neighborhood_models'
RUN = ROOT / 'runs/drug_model_literature'
OUT.mkdir(parents=True, exist_ok=True)
RUN.mkdir(parents=True, exist_ok=True)

models = json.loads((DYN/'drug_literature/manifest.json').read_text())
cell = json.loads((CELL/'manifest.json').read_text())
demo = json.loads((DYN/'mda_demo.json').read_text())
n = cell['n_cells']
type_index = np.asarray(cell['type_index'], dtype=int)
tumour = type_index == 0
immune = np.isin(type_index, [1, 2, 3, 4, 9])
neigh = cell['neighbourhood']
access = np.asarray(neigh['vascular_access'], dtype=float)
barrier = np.asarray(neigh['stromal_barrier'], dtype=float)
proliferation = np.asarray(neigh['proliferation'], dtype=float)
support = np.asarray(neigh['immune_support'], dtype=float)
positions = np.asarray(cell['positions_um'], dtype=np.float32)
site = np.asarray(demo['site'], dtype=np.float32)

# Display-hypothesis weights. They are deliberately explicit and are not fitted.
FORMULAS = {
    'reanimate': {
        'transport': 'clip(0.15 + 0.75*vascular_access + 0.25*(1-stromal_barrier), 0, 1)',
        'response': 'global_response * tumour * transport * clip(0.55 + 0.45*(1-stromal_barrier), 0, 1)',
        'weights': [0.15, 0.75, 0.25],
    },
    'physispatial': {
        'transport': 'clip(0.20 + 0.55*vascular_access + 0.25*(1-stromal_barrier), 0, 1)',
        'response': 'global_response * tumour * transport * clip(0.35 + 0.65*proliferation, 0, 1)',
        'weights': [0.20, 0.55, 0.25],
    },
    'dhcd': {
        'transport': 'clip(0.20 + 0.65*vascular_access + 0.20*(1-stromal_barrier) + 0.10*proliferation, 0, 1)',
        'response': 'global_response * tumour * clip(0.50*transport + 0.50*proliferation, 0, 1)',
        'weights': [0.20, 0.65, 0.20, 0.10],
    },
    'mri_twin': {
        'transport': 'clip(0.20 + 0.60*vascular_access + 0.20*(1-stromal_barrier), 0, 1)',
        'response': 'global_response * tumour * transport * clip(0.25 + 0.75*proliferation, 0, 1)',
        'weights': [0.20, 0.60, 0.20],
    },
    'spac': {
        'transport': '0 — spatial CRISPR has no drug-delivery field',
        'response': 'max(0, 1-qualitative_tumour_index) * tumour * clip(0.30 + 0.70*immune_support, 0, 1)',
        'weights': [0.30, 0.70],
    },
    'qsp': {
        'transport': 'clip(0.25 + 0.50*vascular_access + 0.25*(1-stromal_barrier), 0, 1)',
        'response': 'global_response * tumour * transport * clip(0.25 + 0.75*immune_support, 0, 1)',
        'weights': [0.25, 0.50, 0.25],
    },
}


def transport_for(mode):
    if mode == 'reanimate':
        return np.clip(.15 + .75*access + .25*(1-barrier), 0, 1)
    if mode == 'physispatial':
        return np.clip(.20 + .55*access + .25*(1-barrier), 0, 1)
    if mode == 'dhcd':
        return np.clip(.20 + .65*access + .20*(1-barrier) + .10*proliferation, 0, 1)
    if mode == 'mri_twin':
        return np.clip(.20 + .60*access + .20*(1-barrier), 0, 1)
    if mode == 'qsp':
        return np.clip(.25 + .50*access + .25*(1-barrier), 0, 1)
    return np.zeros(n, dtype=float)


def response_gain(mode, transport):
    if mode == 'reanimate':
        return transport*np.clip(.55 + .45*(1-barrier), 0, 1)
    if mode == 'physispatial':
        return transport*np.clip(.35 + .65*proliferation, 0, 1)
    if mode == 'dhcd':
        return np.clip(.50*transport + .50*proliferation, 0, 1)
    if mode == 'mri_twin':
        return transport*np.clip(.25 + .75*proliferation, 0, 1)
    if mode == 'spac':
        return np.clip(.30 + .70*support, 0, 1)
    if mode == 'qsp':
        return transport*np.clip(.25 + .75*support, 0, 1)
    raise ValueError(mode)


def global_activity(variant, viability):
    series = variant['series']
    for key in ['模型内相对细胞数', '模型内相对细胞密度', '相对活性（显示代理）', '肿瘤趋势（定性归一化）', '肿瘤相对细胞数（模型）']:
        if key in series:
            return np.asarray(series[key], dtype=float), key
    return viability.mean(axis=1), 'mean viability field (fallback)'


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


tumour_indices = np.flatnonzero(tumour)
if not len(tumour_indices):
    raise RuntimeError('No tumour cells in the measured ROI')
path_targets = np.asarray(demo.get('diffusion_path_targets', []), dtype=int)
path_segments = demo.get('diffusion_path_segments', [])
if len(path_targets) != 240 or len(path_segments) != len(path_targets):
    raise RuntimeError('Expected 240 versioned c3-to-cell delivery paths')
if not np.all(np.isin(path_targets, tumour_indices)):
    raise RuntimeError('A delivery path target is not an existing measured tumour cell')
# Use a deterministic subset of the exact original method particles. The local
# close-up therefore cannot take a different route or jump directly to a cell.
tracer_particle_indices = np.linspace(0, len(path_targets)-1, min(48, len(path_targets)), dtype=int)
tracer_targets = path_targets[tracer_particle_indices]
variant_records = []
for variant in models['variants']:
    mode = variant['mode']
    F, V = variant['n_frames'], variant['n_vertices']
    # field_file is relative to the dynamics directory.
    raw = np.fromfile(DYN/variant['field_file'], dtype=np.uint8)
    field = raw.astype(np.float32)/255.0
    exposure_mesh = field[:F*V].reshape(F, V)
    viability = field[F*V:].reshape(F, V)
    global_exposure = exposure_mesh.mean(axis=1)
    activity, activity_key = global_activity(variant, viability)
    global_response = np.clip(1-activity, 0, 1)
    transport = transport_for(mode)
    gain = response_gain(mode, transport)
    has_drug = bool(variant['n_particles'] and mode != 'spac')
    local_exposure = global_exposure[:, None]*transport[None, :] if has_drug else np.zeros((F, n), dtype=float)
    local_response = global_response[:, None]*gain[None, :]*tumour[None, :]
    local_response = np.clip(local_response, 0, 1)
    immune_activation = np.zeros((F, n), dtype=float)
    if mode == 'qsp':
        immune_activation = global_exposure[:, None]*np.clip(.20+.80*support, 0, 1)[None, :]*immune[None, :]
    elif mode == 'spac':
        progress = np.linspace(0, 1, F)[:, None]
        immune_activation = progress*np.clip(.15+.85*support, 0, 1)[None, :]*immune[None, :]
    states = np.clip(np.stack([local_exposure, local_response, immune_activation], axis=2), 0, 1)
    state_path = OUT/f'{variant["id"]}_cell_states.u8'
    np.asarray(np.rint(states*255), dtype=np.uint8).tofile(state_path)

    tracer_positions = np.zeros((F, len(tracer_targets), 3), dtype=np.float32)
    tracer_states = np.full((F, len(tracer_targets)), 3, dtype=np.uint8)
    if has_drug:
        particle_positions = np.fromfile(DYN/variant['particle_file'], dtype='<f4').reshape(F, len(path_targets), 3)
        particle_states = np.fromfile(DYN/variant['particle_state_file'], dtype=np.uint8).reshape(F, len(path_targets))
        for j, particle_index in enumerate(tracer_particle_indices):
            states_for_particle = particle_states[:, particle_index]
            active = (states_for_particle == 1) | (states_for_particle == 2)
            # Whole-column np.where avoids a NumPy 2.3.5 mixed boolean/scalar
            # advanced-assignment defect observed on the authorized server.
            tracer_positions[:, j, :] = np.where(active[:, None], particle_positions[:, particle_index, :], 0.0)
            tracer_states[:, j] = np.where(active, states_for_particle, 3)
        arrived = tracer_states == 2
        if arrived.any():
            expected = np.broadcast_to(positions[tracer_targets][None, :, :], tracer_positions.shape)
            error = np.linalg.norm(tracer_positions[arrived]-expected[arrived], axis=1)
            if float(error.max()) > .002:
                raise RuntimeError(f'{variant["id"]}: arrival state does not coincide with target cell; max {error.max()}')
    tracer_path = OUT/f'{variant["id"]}_local_tracers.f32'
    tracer_state_path = OUT/f'{variant["id"]}_local_tracer_states.u8'
    tracer_positions.tofile(tracer_path)
    tracer_states.tofile(tracer_state_path)
    variant_records.append({
        'id': variant['id'], 'mode': mode, 'n_frames': F, 'n_cells': n,
        'cell_state_file': f'neighborhood_models/{state_path.name}', 'cell_state_layout': 'uint8 [exposure,response,immune_activation], frame-major then cell',
        'local_tracer_file': f'neighborhood_models/{tracer_path.name}', 'local_tracer_state_file': f'neighborhood_models/{tracer_state_path.name}',
        'n_tracers': len(tracer_targets), 'tracer_target_cell_indices': tracer_targets.tolist(),
        'tracer_source_particle_indices': tracer_particle_indices.tolist(),
        'tracer_geometry': 'Exact subset of the original method particle arrays; state 1 follows the c3-plus-lesion path, state 2 is at the mapped target cell, state 3 is hidden',
        'arrived_tracer_frames': int(np.sum(tracer_states == 2)),
        'has_drug_tracers': has_drug, 'activity_source': activity_key,
        'global_exposure_range': [float(global_exposure.min()), float(global_exposure.max())],
        'local_exposure_range': [float(local_exposure.min()), float(local_exposure.max())],
        'local_response_range': [float(local_response.min()), float(local_response.max())],
        'sha256': {'cell_states': sha256(state_path), 'local_tracers': sha256(tracer_path), 'local_tracer_states': sha256(tracer_state_path)},
    })

manifest = {
    'schema': 'morphgen.spatial-neighborhood-models.v2',
    'status': 'UNCALIBRATED_EXPLORATORY_COUPLING_NOT_MEASURED_DRUG_RESPONSE',
    'source': {
        'spatial_manifest': 'spatial_cell_response/manifest.json', 'spatial_manifest_sha256': sha256(CELL/'manifest.json'),
        'method_manifest': 'dynamics/drug_literature/manifest.json', 'method_manifest_sha256': sha256(DYN/'drug_literature/manifest.json'),
        'demo_manifest': 'dynamics/mda_demo.json', 'demo_manifest_sha256': sha256(DYN/'mda_demo.json'),
        'cell_count': n, 'neighbourhood': neigh['method'],
        'feature_provenance': 'Measured source-XY-derived 12-NN composition and log1p expression features; existing cell-type annotations are composite display annotations.',
    },
    'formulas': FORMULAS,
    'common_rules': {
        'local_exposure': 'method global mean exposure * neighbourhood transport; zero for SPAC and variants without drug particles',
        'local_response': 'method global relative activity change * neighbourhood response gain; tumour cells only, clipped to [0,1]',
        'immune_activation': 'QSP exposure or SPAC playback progress * immune support; display state only',
        'local_tracers': '48 exact particle subsets from the six-method arrays; each follows the same c3 vascular-mask segment and lesion-mask tissue segment as the original particle, then reaches its declared measured tumour-cell ID',
        'local_tracer_warning': 'The c3 segment does not establish perfusion or flow direction; the tissue segment is not a capillary. Cross-specimen cell mapping and response weights remain uncalibrated display hypotheses, not tissue concentration or dose.',
    },
    'limitations': [
        'Human LUAD_No3 Xenium is forcibly mapped inside the MDA_lung2 lesion for display; the specimens and disease models differ.',
        'Weights are explicit uncalibrated hypotheses, not fitted or externally validated response parameters.',
        'Endothelial-cell distance is not a measured perfused vessel lumen; c3-mask paths do not prove anatomical supply and lesion-mask tissue paths are not capillaries.',
        'SPAC-seq is spatial CRISPR, not drug delivery; QSP is a reduced literature mechanism, not a complete QSP-IO execution.',
    ],
    'variants': variant_records,
    'server_python': '/home/bzhang/anaconda3/bin/python',
}
text = json.dumps(manifest, ensure_ascii=False, indent=2)
(CELL/'neighborhood_models.json').write_text(text)
summary = {
    'status': 'PASS', 'n_methods': len(models['modes']), 'n_variants': len(variant_records), 'n_cells': n,
    'n_tracers_per_drug_variant': len(tracer_targets), 'output': str(CELL/'neighborhood_models.json'),
    'manifest_sha256': hashlib.sha256(text.encode()).hexdigest(),
    'variants': {row['id']: {'response_max': row['local_response_range'][1], 'drug_tracers': row['has_drug_tracers']} for row in variant_records},
}
(RUN/'spatial_neighborhood_models_build.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2))
print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
