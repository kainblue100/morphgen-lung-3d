# -*- coding: utf-8 -*-
"""Independent server-side geometry and delivery validation for all six methods."""
from pathlib import Path
import gzip
import json
import numpy as np

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
MDA = Path('/mnt/storage/bzhang/morphgen')
HYB = ROOT/'docs/viewer/data/hybrid'
DYN = HYB/'dynamics'
CELL = HYB/'spatial_cell_response'
TVOL = CELL/'transcript_volume'
RUN = ROOT/'runs/drug_model_literature'
ROI = MDA/'runs/roi01_web'
SP = np.array([2.92, 32.93, 32.93], dtype=float)
ORIGIN = np.array([25, 218, 160], dtype=float)
SHAPE = (180, 85, 96)


def read_gz(path, dtype):
    with gzip.open(path, 'rb') as handle:
        return np.frombuffer(handle.read(), dtype=dtype)


def voxel(points):
    return np.rint(np.asarray(points, dtype=float)[..., ::-1]/SP-ORIGIN).astype(np.int32)


def inside(mask, points):
    v = voxel(points)
    valid = np.all((v >= 0) & (v < np.asarray(mask.shape)), axis=-1)
    result = np.zeros(v.shape[:-1], dtype=bool)
    result[valid] = mask[tuple(v[valid].T)]
    return result


cell = json.loads((CELL/'manifest.json').read_text())
mapping = json.loads((CELL/'intratumoral_mapping.json').read_text())
demo = json.loads((DYN/'mda_demo.json').read_text())
methods = json.loads((DYN/'drug_literature/manifest.json').read_text())
models = json.loads((CELL/'neighborhood_models.json').read_text())
qsp_motion = json.loads((CELL/'qsp_cell_motion.json').read_text())
transcripts = np.fromfile(TVOL/'transcript_xyz_um.f32', dtype='<f4').reshape(-1, 3).astype(float)
target = read_gz(ROI/'labels_tumor.bin.gz', np.uint16).reshape(*SHAPE, 2)[..., 1] == 4
vessel = read_gz(ROI/'mask_vessel.bin.gz', np.uint8).reshape(SHAPE) > 0
overlap_labels, _ = __import__('scipy.ndimage', fromlist=['label']).label(vessel & target)
site_vox = tuple(demo['site_voxel_zyx'])
c3_target = (vessel & target) & (overlap_labels == overlap_labels[site_vox])
positions = np.asarray(cell['positions_um'], dtype=float)
normal = np.asarray(mapping['target_normal'], dtype=float)
u = np.asarray(mapping['target_axis_u'], dtype=float)
v = np.asarray(mapping['target_axis_v'], dtype=float)
center = np.asarray(mapping['target_center_um'], dtype=float)
source_center = np.asarray(mapping['source_center_um'], dtype=float)
scale = float(mapping['uniform_target_um_per_source_um'])
z_reference = float(mapping['source_z_reference_um'])
checks = []


def check(name, condition, detail):
    checks.append({'name': name, 'pass': bool(condition), 'detail': detail})


def map_xy(xy):
    delta = (np.asarray(xy, dtype=float)-source_center)*scale
    return center+delta[..., 0, None]*u+delta[..., 1, None]*v


check('measured_roi_counts', cell['n_cells'] == 654 and len(transcripts) == 100163, {'cells': cell['n_cells'], 'transcripts': len(transcripts)})
expected_positions = map_xy(cell['source_centers_um'])
position_error = float(np.linalg.norm(expected_positions-positions, axis=1).max())
check('versioned_cell_transform_exact', position_error <= .00011, {'max_error_um': position_error, 'scale': scale, 'target_center_um': center.tolist()})
check('cross_specimen_warning', 'NOT_REGISTRATION' in mapping['status'] and 'not same-specimen registration' in mapping['warning'], mapping['status'])

stretch_details = {}
for stretch in range(1, 9):
    delta = (transcripts[:, 2]-z_reference)*scale*stretch
    mapped = map_xy(transcripts[:, :2])+delta[:, None]*normal
    mask = inside(target, mapped)
    stretch_details[str(stretch)] = {'inside': int(mask.sum()), 'total': len(mask), 'outside': int((~mask).sum())}
check('all_transcripts_inside_all_z_stretches', all(row['outside'] == 0 for row in stretch_details.values()), stretch_details)

vertex_sets = {}
for kind, key, height_key in [('cell', 'cell_outlines_um', 'cell_display_height_um'), ('nucleus', 'nucleus_outlines_um', 'nucleus_display_height_um')]:
    lengths = np.asarray([len(x) for x in cell[key]], dtype=int)
    base = np.concatenate([np.asarray(x, dtype=float) for x in cell[key]])
    cells = np.repeat(np.arange(cell['n_cells']), lengths)
    height = float(mapping[height_key])
    extrema = np.concatenate([base+normal*(height/2), base-normal*(height/2)])
    mask = inside(target, extrema)
    check(f'all_{kind}_display_extrema_inside', mask.all(), {'vertices_with_extrema': len(mask), 'outside': int((~mask).sum()), 'source_polygons': len(base)})
    vertex_sets[kind] = (base, cells, height)

for record in qsp_motion['variants'].values():
    motion = np.fromfile(CELL/record['file'], dtype='<f4').reshape(record['shape']).astype(float)
    all_inside = True
    outside = 0
    tested = 0
    for fi in range(len(motion)):
        for base, cells, height in vertex_sets.values():
            moved_base = base+motion[fi, cells]
            extrema = np.concatenate([moved_base+normal*(height/2), moved_base-normal*(height/2)])
            mask = inside(target, extrema)
            outside += int((~mask).sum()); tested += len(mask)
            all_inside &= bool(mask.all())
    check(record['file']+'_motion_inside', all_inside, {'frames': len(motion), 'tested_vertices': tested, 'outside': outside, 'max_displacement_um': record['max_displacement_um']})

path_targets = np.asarray(demo['diffusion_path_targets'], dtype=int)
segments = demo['diffusion_path_segments']
check('240_unique_real_tumour_targets', len(path_targets) == 240 and len(set(path_targets.tolist())) == 240 and np.all(np.asarray(cell['type_index'])[path_targets] == 0), {'paths': len(path_targets), 'unique': len(set(path_targets.tolist()))})
path_failures = []
path_lengths = []
for index, (points, cell_index, segment) in enumerate(zip(demo['diffusion_paths'], path_targets, segments)):
    points = np.asarray(points, dtype=float)
    vox = voxel(points)
    target_ok = inside(target, points).all()
    nv = int(segment['vascular_path_points'])
    vessel_ok = c3_target[tuple(vox[:nv].T)].all()
    delta = np.abs(np.diff(vox, axis=0)).sum(axis=1)
    connected = np.all(delta <= 1)
    endpoint_error = float(np.linalg.norm(points[-1]-positions[cell_index]))
    id_ok = segment['target_cell_id'] == cell['cell_ids'][cell_index] and segment['target_cell_index'] == int(cell_index)
    if not (target_ok and vessel_ok and connected and endpoint_error <= .00011 and id_ok):
        path_failures.append({'path': index, 'target_ok': bool(target_ok), 'vessel_ok': bool(vessel_ok), 'connected': bool(connected), 'endpoint_error_um': endpoint_error, 'id_ok': bool(id_ok)})
    path_lengths.append(float(np.linalg.norm(np.diff(points, axis=0), axis=1).sum()))
check('all_delivery_paths_connected_and_masked', not path_failures, {'paths': len(path_targets), 'failures': path_failures[:10], 'length_um': {'min': min(path_lengths), 'median': float(np.median(path_lengths)), 'max': max(path_lengths)}})
check('intratumoral_vessel_mesh_declared', demo['intratumoral_vessel']['n_mask_voxels'] == int(c3_target.sum()) and demo['intratumoral_vessel']['n_mesh_vertices'] > 0, demo['intratumoral_vessel'])

variant_rows = {}
for variant in methods['variants']:
    if not variant['n_particles'] or variant['mode'] == 'spac':
        continue
    F, P = variant['n_frames'], variant['n_particles']
    pos = np.fromfile(DYN/variant['particle_file'], dtype='<f4').reshape(F, P, 3)
    state = np.fromfile(DYN/variant['particle_state_file'], dtype=np.uint8).reshape(F, P)
    route_mask = state == 0
    tissue_mask = (state == 1) | (state == 2)
    route_ok = inside(vessel, pos[route_mask]).all()
    tissue_ok = inside(target, pos[tissue_mask]).all()
    arrival_errors = []
    arrival_counts = np.zeros(P, dtype=int)
    for particle in range(P):
        arrived = state[:, particle] == 2
        arrival_counts[particle] = int(arrived.sum())
        if arrived.any():
            arrival_errors.append(float(np.linalg.norm(pos[arrived, particle]-positions[path_targets[particle]], axis=1).max()))
    # float32 path/cell files round independently; 0.0005 µm is sub-nanometre.
    arrival_ok = arrival_errors and max(arrival_errors) <= .0005
    every_target_arrives = bool(np.all(arrival_counts > 0))
    check(variant['id']+'_particles_masked_and_arrive', route_ok and tissue_ok and arrival_ok and every_target_arrives, {
        'route_points': int(route_mask.sum()), 'tissue_points': int(tissue_mask.sum()),
        'route_outside_c3': int((~inside(vessel, pos[route_mask])).sum()),
        'tissue_outside_lesion': int((~inside(target, pos[tissue_mask])).sum()),
        'arrival_max_error_um': max(arrival_errors) if arrival_errors else None,
        'particles_with_arrival': int((arrival_counts > 0).sum()), 'particles': P,
        'arrival_states': int((state == 2).sum()),
    })
    variant_rows[variant['id']] = {'route_points': int(route_mask.sum()), 'tissue_points': int(tissue_mask.sum()), 'arrival_states': int((state == 2).sum())}

for variant in methods['variants']:
    if variant['mode'] != 'spac' and variant['id'] != 'qsp_control':
        continue
    record = next(row for row in models['variants'] if row['id'] == variant['id'])
    local_pos = np.fromfile(CELL/record['local_tracer_file'], dtype='<f4')
    local_state = np.fromfile(CELL/record['local_tracer_state_file'], dtype=np.uint8)
    check(variant['id']+'_no_drug_signal', np.all(local_pos == 0) and np.all(local_state == 3) and not record['has_drug_tracers'], {'hidden_states': int((local_state == 3).sum()), 'states': len(local_state)})

report = {
    'status': 'PASS' if all(row['pass'] for row in checks) else 'FAIL',
    'schema': 'morphgen.intratumoral-delivery-validation.v1',
    'server': str(ROOT), 'n_checks': len(checks), 'n_passed': sum(row['pass'] for row in checks),
    'checks': checks, 'method_particle_summary': variant_rows,
    'interpretation': 'Geometry and deterministic playback consistency only. Cross-specimen mapping is not registration; c3-mask and lesion-mask paths do not validate perfusion, flow direction, tissue dose, efficacy, or clinical utility.',
}
(RUN/'intratumoral_delivery_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps({'status': report['status'], 'n_checks': len(checks), 'n_passed': report['n_passed'], 'failures': [row for row in checks if not row['pass']], 'report': str(RUN/'intratumoral_delivery_validation.json')}, ensure_ascii=False, indent=2))
if report['status'] != 'PASS':
    raise SystemExit(1)
