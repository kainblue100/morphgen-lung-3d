# -*- coding: utf-8 -*-
"""Independent server-side validation of the spatial neighbourhood coupling."""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
DYN = ROOT/'docs/viewer/data/hybrid/dynamics'
CELL = ROOT/'docs/viewer/data/hybrid/spatial_cell_response'
RUN = ROOT/'runs/drug_model_literature'
methods = json.loads((DYN/'drug_literature/manifest.json').read_text())
cell = json.loads((CELL/'manifest.json').read_text())
model = json.loads((CELL/'neighborhood_models.json').read_text())
checks = []
def check(name, condition, detail):
    checks.append({'name': name, 'pass': bool(condition), 'detail': detail})

n = cell['n_cells']
tumour = np.asarray(cell['type_index']) == 0
immune = np.isin(np.asarray(cell['type_index']), [1,2,3,4,9])
ng = cell['neighbourhood']
access = np.asarray(ng['vascular_access'], dtype=float)
barrier = np.asarray(ng['stromal_barrier'], dtype=float)
prolif = np.asarray(ng['proliferation'], dtype=float)
support = np.asarray(ng['immune_support'], dtype=float)
positions = np.asarray(cell['positions_um'], dtype=np.float32)
site = np.asarray(json.loads((DYN/'mda_demo.json').read_text())['site'], dtype=np.float32)
source_variants = {v['id']:v for v in methods['variants']}
rows = {v['id']:v for v in model['variants']}
check('six_methods_thirteen_variants', len(methods['modes']) == 6 and len(rows) == 13 and set(rows) == set(source_variants), {'methods':len(methods['modes']), 'variants':len(rows)})
check('roi_cell_count', n == 654 and model['source']['cell_count'] == n, n)
check('evidence_warning', model['status'] == 'UNCALIBRATED_EXPLORATORY_COUPLING_NOT_MEASURED_DRUG_RESPONSE' and len(model['limitations']) >= 4, model['status'])
check('neighbourhood_source', ng['method'].startswith('12 nearest') and len(access) == n, ng['method'])

def transport(mode):
    if mode == 'reanimate': return np.clip(.15+.75*access+.25*(1-barrier),0,1)
    if mode == 'physispatial': return np.clip(.20+.55*access+.25*(1-barrier),0,1)
    if mode == 'dhcd': return np.clip(.20+.65*access+.20*(1-barrier)+.10*prolif,0,1)
    if mode == 'mri_twin': return np.clip(.20+.60*access+.20*(1-barrier),0,1)
    if mode == 'qsp': return np.clip(.25+.50*access+.25*(1-barrier),0,1)
    return np.zeros(n)

def gain(mode, trans):
    if mode == 'reanimate': return trans*np.clip(.55+.45*(1-barrier),0,1)
    if mode == 'physispatial': return trans*np.clip(.35+.65*prolif,0,1)
    if mode == 'dhcd': return np.clip(.50*trans+.50*prolif,0,1)
    if mode == 'mri_twin': return trans*np.clip(.25+.75*prolif,0,1)
    if mode == 'spac': return np.clip(.30+.70*support,0,1)
    if mode == 'qsp': return trans*np.clip(.25+.75*support,0,1)
    raise ValueError(mode)

def activity(v, viability):
    for key in ['模型内相对细胞数','模型内相对细胞密度','相对活性（显示代理）','肿瘤趋势（定性归一化）','肿瘤相对细胞数（模型）']:
        if key in v['series']: return np.asarray(v['series'][key],dtype=float),key
    return viability.mean(axis=1),'mean viability field (fallback)'

samples = []
for vid, row in rows.items():
    v = source_variants[vid]
    mode = v['mode']; F=v['n_frames']; V=v['n_vertices']; T=row['n_tracers']
    states = np.fromfile(CELL/row['cell_state_file'],dtype=np.uint8)
    tracers = np.fromfile(CELL/row['local_tracer_file'],dtype=np.float32)
    tracer_states = np.fromfile(CELL/row['local_tracer_state_file'],dtype=np.uint8)
    check(vid+'_binary_lengths', len(states)==F*n*3 and len(tracers)==F*T*3 and len(tracer_states)==F*T, {'states':len(states),'expected_states':F*n*3,'tracers':len(tracers),'expected_tracers':F*T*3,'tracer_states':len(tracer_states)})
    check(vid+'_sha256', all(hashlib.sha256((CELL/row[key]).read_bytes()).hexdigest()==digest for key,digest in [('cell_state_file',row['sha256']['cell_states']),('local_tracer_file',row['sha256']['local_tracers']),('local_tracer_state_file',row['sha256']['local_tracer_states'])]), 'three assets match manifest')
    raw = np.fromfile(DYN/v['field_file'],dtype=np.uint8).astype(np.float32)/255
    exposure = raw[:F*V].reshape(F,V)
    viability = raw[F*V:].reshape(F,V)
    global_exposure = exposure.mean(axis=1)
    act, activity_key = activity(v,viability)
    response = np.clip(1-act,0,1)
    trans = transport(mode); g = gain(mode,trans)
    has_drug = bool(v['n_particles'] and mode!='spac')
    expected_exposure = global_exposure[:,None]*trans[None,:] if has_drug else np.zeros((F,n))
    expected_response = np.clip(response[:,None]*g[None,:]*tumour[None,:],0,1)
    expected_immune = np.zeros((F,n))
    if mode=='qsp': expected_immune=global_exposure[:,None]*np.clip(.20+.80*support,0,1)[None,:]*immune[None,:]
    elif mode=='spac': expected_immune=np.linspace(0,1,F)[:,None]*np.clip(.15+.85*support,0,1)[None,:]*immune[None,:]
    expected = np.rint(np.clip(np.stack([expected_exposure,expected_response,expected_immune],axis=2),0,1)*255).astype(np.uint8)
    check(vid+'_formula_recompute', np.array_equal(states.reshape(F,n,3),expected), {'max_byte_error':int(np.abs(states.reshape(F,n,3).astype(int)-expected.astype(int)).max()),'activity_source':activity_key})
    decoded = states.reshape(F,n,3).astype(np.float32)/255
    check(vid+'_ranges', np.isfinite(decoded).all() and decoded.min()>=0 and decoded.max()<=1 and np.isfinite(tracers).all(), {'min':float(decoded.min()),'max':float(decoded.max())})
    check(vid+'_tumour_only_response', np.all(decoded[:,:,1][:,~tumour]==0), 'non-tumour response channel is zero')
    if not has_drug:
        check(vid+'_no_drug_no_delivery', not row['has_drug_tracers'] and np.all(decoded[:,:,0]==0) and np.all(tracer_states==3) and np.all(tracers==0), 'zero exposure, zero tracer positions, hidden tracer state')
    else:
        check(vid+'_drug_tracer_declaration', row['has_drug_tracers'] and T==48 and np.any(tracer_states<3) and np.any(tracer_states==2), {'tracers':T,'active_states':int(np.sum(tracer_states<3)),'arrived_states':int(np.sum(tracer_states==2))})
        particle_indices = np.asarray(row['tracer_source_particle_indices'],dtype=int)
        source_pos = np.fromfile(DYN/v['particle_file'],dtype='<f4').reshape(F,v['n_particles'],3)
        source_state = np.fromfile(DYN/v['particle_state_file'],dtype=np.uint8).reshape(F,v['n_particles'])
        expected_pos = np.zeros((F,T,3),dtype=np.float32); expected_state = np.full((F,T),3,dtype=np.uint8)
        for j,particle_index in enumerate(particle_indices):
            active = (source_state[:,particle_index]==1)|(source_state[:,particle_index]==2)
            expected_pos[:,j,:] = np.where(active[:,None],source_pos[:,particle_index,:],0.0)
            expected_state[:,j] = np.where(active,source_state[:,particle_index],3)
        reshaped = tracers.reshape(F,T,3)
        reshaped_states = tracer_states.reshape(F,T)
        position_equal = np.array_equal(reshaped,expected_pos)
        state_equal = np.array_equal(reshaped_states,expected_state)
        difference_indices = np.argwhere(reshaped_states!=expected_state)
        difference_examples = [{'frame_tracer':index.tolist(),'actual':int(reshaped_states[tuple(index)]),'expected':int(expected_state[tuple(index)]),'particle':int(particle_indices[index[1]])} for index in difference_indices[:6]]
        check(vid+'_exact_original_path_subset', position_equal and state_equal, {'position_equal':bool(position_equal),'state_equal':bool(state_equal),'max_position_error':float(np.abs(reshaped-expected_pos).max()),'state_differences':int(np.sum(reshaped_states!=expected_state)),'examples':difference_examples,'note':'local tracers exactly reuse original method particle coordinates and c3-to-cell states; no straight-line interpolation'})
        arrived = reshaped_states==2
        target = np.broadcast_to(positions[np.asarray(row['tracer_target_cell_indices'],dtype=int)][None,:,:],(F,T,3))
        arrival_error = float(np.linalg.norm(reshaped[arrived]-target[arrived],axis=1).max()) if arrived.any() else None
        check(vid+'_arrival_at_declared_cell', arrived.any() and arrival_error<=.002, {'max_error_um':arrival_error,'target_cell_indices':row['tracer_target_cell_indices']})
    if mode=='spac': check(vid+'_spac_not_drug', v['n_particles']==0 and np.all(decoded[:,:,0]==0), 'spatial CRISPR has no drug delivery')
    if vid=='qsp_control': check(vid+'_control_no_response_or_activation', np.all(decoded==0), 'control has no exposure, response, or immune activation')
    if vid=='qsp_immune_low': check(vid+'_no_invented_tumour_kill', float(decoded[:,:,1].max())==0 and act[-1]>1, {'activity_last':float(act[-1]),'response_max':float(decoded[:,:,1].max())})
    indices = row['tracer_target_cell_indices']
    ci = indices[0]; fi = F-1
    samples.append({'variant':vid,'cell_index':ci,'cell_id':cell['cell_ids'][ci],'source_type':cell['type_labels'][cell['type_index'][ci]],'source_xy_um':cell['source_centers_um'][ci],'features':{k:float(ng[k][ci]) for k in ['vascular_access','stromal_barrier','proliferation','immune_support']},'last_frame_exposure_response_immune':decoded[fi,ci].tolist(),'activity_source':activity_key})

check('neighbourhood_features_vary', all(len(np.unique(np.round(x,6)))>10 for x in [access,barrier,prolif,support]), {k:{'min':float(v.min()),'max':float(v.max()),'unique':int(len(np.unique(np.round(v,6))))} for k,v in [('access',access),('barrier',barrier),('proliferation',prolif),('support',support)]})
report = {'status':'PASS' if all(c['pass'] for c in checks) else 'FAIL','server':ROOT.as_posix(),'n_checks':len(checks),'n_passed':sum(c['pass'] for c in checks),'checks':checks,'representative_cells':samples,'interpretation':'Numerical consistency only. This does not validate anatomical registration, perfusion, tissue dose, treatment efficacy, or clinical utility.'}
(RUN/'spatial_neighborhood_models_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
print(json.dumps({'status':report['status'],'n_checks':len(checks),'n_passed':report['n_passed'],'failures':[c for c in checks if not c['pass']],'report':str(RUN/'spatial_neighborhood_models_validation.json')},ensure_ascii=False,indent=2))
if report['status']!='PASS': raise SystemExit(1)
