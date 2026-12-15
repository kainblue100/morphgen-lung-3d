# -*- coding: utf-8 -*-
"""Configuration-driven multimodal organ integration for the MorphGen viewer.

All numerical work is intended to run on the authorized analysis server.
The builder keeps source coordinates, patient coordinates and display transforms
separate. Cross-specimen placements are explicitly marked as invented transforms;
they are never reported as registrations or independent geometric validation.

Mesh binary: uint32 nv,nf + float32 xyz (um) + uint32 triangle indices.
Cell binary: float32 x,y,z,r_nucleus,r_cell,type_id.
Spot binary: float32 x,y,z,r,slice_id,type_id.
"""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil

import anndata as ad
import fast_simplification
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont('/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf')
plt.rcParams['font.family'] = ['Droid Sans Fallback', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
import numpy as np
import pydicom
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
import trimesh


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def source_record(path, role, specimen_id, evidence):
    p = Path(path)
    return {'path': str(p), 'role': role, 'specimen_id': specimen_id,
            'evidence': evidence, 'bytes': p.stat().st_size, 'sha256': sha256(p)}


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding='utf-8')


def write_json_gz(path, value):
    with gzip.open(path, 'wt', encoding='utf-8') as fh:
        json.dump(value, fh, ensure_ascii=False, separators=(',', ':'))


def save_mesh(path, verts, faces):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    v = np.ascontiguousarray(verts, dtype=np.float32)
    f = np.ascontiguousarray(faces, dtype=np.uint32)
    if not np.isfinite(v).all() or len(f) == 0 or f.max() >= len(v):
        raise ValueError(f'Invalid mesh for {path}: {v.shape}, {f.shape}')
    with gzip.open(path, 'wb', compresslevel=6) as fh:
        fh.write(np.array([len(v), len(f)], np.uint32).tobytes())
        fh.write(v.tobytes())
        fh.write(f.tobytes())
    return {'file': path.name, 'verts': int(len(v)), 'faces': int(len(f)),
            'bytes': path.stat().st_size, 'sha256': sha256(path)}


def load_mesh(path):
    with gzip.open(path, 'rb') as fh:
        buf = fh.read()
    nv, nf = np.frombuffer(buf, np.uint32, 2)
    v = np.frombuffer(buf, np.float32, nv * 3, 8).reshape(-1, 3).copy()
    f = np.frombuffer(buf, np.uint32, nf * 3, 8 + nv * 12).reshape(-1, 3).copy()
    return v, f


def matrix_record(matrix, transform_type, note):
    m = np.asarray(matrix, dtype=np.float64)
    return {'type': transform_type, 'units': 'um', 'convention': 'row-vector p_out = p_in @ M[:3,:3].T + M[:3,3]',
            'matrix_row_major': m.tolist(), 'inverse_row_major': np.linalg.inv(m).tolist(),
            'independent_landmark_tre_um': None, 'geometric_validation': '未验证；跨标本放置没有独立共视地标',
            'note': note}


def make_matrix(linear, translation):
    m = np.eye(4, dtype=np.float64)
    m[:3, :3] = linear
    m[:3, 3] = translation
    return m


def pca_frame(points):
    p = np.asarray(points, np.float64)
    mu = p.mean(axis=0)
    cov = np.cov((p - mu).T)
    values, vectors = np.linalg.eigh(cov)
    order = np.argsort(values)[::-1]
    values, vectors = values[order], vectors[:, order]
    if np.linalg.det(vectors) < 0:
        vectors[:, -1] *= -1
    sd = np.sqrt(np.maximum(values, 1e-9))
    projected = (p - mu) @ vectors
    return {'centroid': mu, 'basis': vectors, 'sd': sd,
            'extent': projected.max(axis=0) - projected.min(axis=0)}


def label_key(label):
    text = label.lower()
    if 'fibroglandular' in text:
        return 'fgt'
    if 'mass' in text or 'tumor' in text or 'tumour' in text:
        return 'tumor'
    if text.strip() == 'breast':
        return 'breast'
    raise ValueError(f'Unmapped SEG label: {label}')


def decimate_and_smooth(verts, faces, face_budget, iterations):
    v, f = np.asarray(verts, np.float64), np.asarray(faces, np.uint32)
    # A single quadric pass can stop far above the requested budget on thin,
    # multi-component SEG surfaces. Recompute the remaining ratio each pass.
    for pass_index in range(6):
        if len(f) <= face_budget * 1.05:
            break
        reduction = 1.0 - face_budget / len(f)
        v, f = fast_simplification.simplify(v, f, target_reduction=reduction)
        f = f.astype(np.uint32)
        print('  decimation pass', pass_index + 1, 'faces', len(f), 'budget', face_budget, flush=True)
    if len(f) > face_budget * 1.20:
        raise ValueError(f'Unable to meet display face budget: {len(f)} > {face_budget * 1.20}')
    mesh = trimesh.Trimesh(v, f, process=False)
    if iterations:
        trimesh.smoothing.filter_taubin(mesh, lamb=0.5, nu=-0.53, iterations=iterations)
    return np.asarray(mesh.vertices), np.asarray(mesh.faces, np.uint32)


def mesh_error(reference, display):
    rng = np.random.default_rng(20261215)
    sample = display[rng.choice(len(display), min(20000, len(display)), replace=False)]
    distances = cKDTree(np.asarray(reference, np.float64)).query(sample)[0]
    return {'sample_size': int(len(sample)), 'mean_um': float(distances.mean()),
            'median_um': float(np.median(distances)), 'p95_um': float(np.percentile(distances, 95)),
            'max_um': float(distances.max()), 'note': '显示顶点到原始 marching-cubes 顶点的最近距离，不是独立配准误差'}


def build_mri(cfg, out, web, sources):
    seg_path = Path(cfg['seg_path'])
    sources.append(source_record(seg_path, 'DICOM SEG 全乳、纤维腺体与肿块分割', cfg['specimen_id'], 'segmented'))
    ds = pydicom.dcmread(seg_path)
    pixels = ds.pixel_array
    shared = ds.SharedFunctionalGroupsSequence[0]
    shared_iop = np.asarray(shared.PlaneOrientationSequence[0].ImageOrientationPatient, float)
    spacing = np.asarray(shared.PixelMeasuresSequence[0].PixelSpacing, float)
    groups = defaultdict(list)
    for index, fg in enumerate(ds.PerFrameFunctionalGroupsSequence):
        segment = int(fg.SegmentIdentificationSequence[0].ReferencedSegmentNumber)
        ipp = np.asarray(fg.PlanePositionSequence[0].ImagePositionPatient, float)
        iop = np.asarray(fg.PlaneOrientationSequence[0].ImageOrientationPatient, float) if 'PlaneOrientationSequence' in fg else shared_iop
        groups[segment].append({'frame': index, 'ipp': ipp, 'iop': iop})
    labels = {int(s.SegmentNumber): str(s.SegmentLabel) for s in ds.SegmentSequence}
    meshes, raw_meshes, montage = {}, {}, []
    for segment, frames in groups.items():
        key = label_key(labels[segment])
        normal = np.cross(frames[0]['iop'][:3], frames[0]['iop'][3:])
        normal /= np.linalg.norm(normal)
        distances = np.array([(f['ipp'] - frames[0]['ipp']) @ normal for f in frames])
        order = np.argsort(distances)
        frames = [frames[i] for i in order]
        distances = distances[order]
        steps = np.diff(distances)
        if len(frames) < 2 or np.min(steps) <= 0:
            raise ValueError(f'{key}: invalid physical frame ordering')
        mask = pixels[[f['frame'] for f in frames]] > 0
        ipps = np.array([f['ipp'] for f in frames])
        def patient_mesh(source_mask, bin_factor=1):
            work = source_mask
            if bin_factor > 1:
                b = bin_factor
                shape = tuple(x // b * b for x in work.shape)
                work = work[:shape[0], :shape[1], :shape[2]]
                work = work.reshape(shape[0]//b, b, shape[1]//b, b, shape[2]//b, b).max(axis=(1, 3, 5))
            vv, ff, _, _ = marching_cubes(work.astype(np.float32), level=0.5)
            # Use bin centers and interpolate each original frame's IPP so
            # display downsampling does not change the DICOM coordinate ledger.
            offset = (bin_factor - 1) / 2
            frame_coord = np.clip(vv[:, 0] * bin_factor + offset, 0, len(frames) - 1)
            i0 = np.floor(frame_coord).astype(int)
            i1 = np.minimum(i0 + 1, len(frames) - 1)
            fraction = (frame_coord - i0)[:, None]
            ipp = ipps[i0] * (1 - fraction) + ipps[i1] * fraction
            row_cosine, col_cosine = frames[0]['iop'][3:], frames[0]['iop'][:3]
            row_mm = (vv[:, 1] * bin_factor + offset) * spacing[0]
            col_mm = (vv[:, 2] * bin_factor + offset) * spacing[1]
            patient_mm = ipp + row_mm[:, None] * row_cosine + col_mm[:, None] * col_cosine
            return patient_mm * 1000.0, ff
        patient_um, faces = patient_mesh(mask)
        raw_info = save_mesh(Path(out) / 'raw' / f'mri_{key}_raw.bin.gz', patient_um, faces)
        start_bin = int(cfg.get('display_bin', {}).get(key, 1))
        budget = cfg['face_budgets'][key]
        for display_bin in range(start_bin, 9):
            coarse_v, coarse_f = patient_mesh(mask, display_bin)
            print('  display candidate', key, 'bin', display_bin, 'faces', len(coarse_f), flush=True)
            if len(coarse_f) > budget * 1.20:
                continue
            display_v, display_f = decimate_and_smooth(coarse_v, coarse_f, budget, cfg['taubin_iterations'][key])
            break
        else:
            raise ValueError(f'{key}: no display voxel level meets the {budget}-face budget')
        display_info = save_mesh(Path(web) / f'mri_{key}.bin.gz', display_v, display_f)
        meshes[key] = {**display_info, 'coordinate_space': 'dicom_patient_um', 'evidence': 'segmented',
                       'segment_label': labels[segment], 'source_frame_count': len(frames),
                       'source_rows': int(ds.Rows), 'source_columns': int(ds.Columns),
                       'pixel_spacing_mm_row_column': spacing.tolist(),
                       'slice_thickness_mm': float(shared.PixelMeasuresSequence[0].SliceThickness),
                       'frame_normal': normal.tolist(), 'frame_distances_mm': distances.tolist(),
                       'frame_ipp_mm': ipps.tolist(), 'frame_iop': frames[0]['iop'].tolist(),
                       'raw_mesh': raw_info, 'display_bin_voxels': display_bin,
                       'display_simplification': mesh_error(patient_um, display_v)}
        raw_meshes[key] = (patient_um, faces)
        peak = int(np.argmax(mask.sum(axis=(1, 2))))
        montage.append((key, labels[segment], mask[peak], int(frames[peak]['frame']), float(distances[peak])))
        print('MRI', key, 'frames', len(frames), 'raw_faces', len(faces), 'display_faces', len(display_f), flush=True)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), facecolor='#101922')
    for ax, (key, label, mask, frame, z) in zip(axes, montage):
        ax.imshow(mask, cmap={'breast': 'Greys', 'fgt': 'Greens', 'tumor': 'Reds'}[key], origin='upper')
        ax.set_title(f'{label}\nDICOM frame {frame} · {z:.1f} mm', color='white', fontsize=10)
        ax.set_xlabel('column', color='#a8bac5'); ax.set_ylabel('row', color='#a8bac5')
        ax.tick_params(colors='#a8bac5')
    fig.suptitle('Duke Breast_MRI_001 · 原始 SEG 峰值面积帧（不是新生成的病理图）', color='white')
    fig.tight_layout()
    fig.savefig(Path(web) / 'duke001_seg_frames.png', dpi=160, facecolor=fig.get_facecolor())
    plt.close(fig)
    return meshes, raw_meshes, {'sop_instance_uid': str(ds.SOPInstanceUID), 'series_instance_uid': str(ds.SeriesInstanceUID),
                                'rows': int(ds.Rows), 'columns': int(ds.Columns), 'number_of_frames': int(ds.NumberOfFrames),
                                'label_frame_counts': {label_key(labels[k]): len(v) for k, v in groups.items()},
                                'note': '按 ReferencedSegmentNumber 分组；不同标签的帧数和 IPP 不同，不按总帧数等分。'}


def extract_matrix(adata, genes):
    indices = [adata.var_names.get_loc(g) for g in genes]
    matrix = adata.X[:, indices]
    if hasattr(matrix, 'toarray'):
        matrix = matrix.toarray()
    return np.asarray(matrix)


def gene_stats(matrix, genes, value_name):
    result = {}
    for i, gene in enumerate(genes):
        values = matrix[:, i]
        result[gene] = {'nonzero': int(np.count_nonzero(values)), 'mean': float(values.mean()),
                        'max': float(values.max()), 'p98_log1p_value': float(np.percentile(np.log1p(values), 98)),
                        'unit': value_name}
    return result


def build_roi(cfg, out, web, tumor_verts, sources):
    asset_dir = Path(cfg['existing_asset_dir'])
    old_meta = json.loads((asset_dir / 'cells3d.json').read_text())
    sources.append(source_record(cfg['deepspatial_h5ad'], 'DeepSpatial 单细胞重建坐标、类型与预测表达', cfg['specimen_id'], 'inferred'))
    recon = ad.read_h5ad(cfg['deepspatial_h5ad'], backed='r')
    xyz = np.column_stack([recon.obsm['spatial'], np.asarray(recon.obs['z'], float)]).astype(np.float32)
    with gzip.open(asset_dir / 'cells3d.bin.gz', 'rb') as fh:
        cell_array = np.frombuffer(fh.read(), np.float32).reshape(-1, 6)
    if cell_array.shape != (len(recon), 6) or not np.allclose(cell_array[:, :3], xyz, atol=1e-4, rtol=0):
        raise ValueError('DeepSpatial rows no longer match the existing cell geometry')
    genes = [g for g in cfg['genes'] if g in recon.var_names]
    predicted = extract_matrix(recon, genes).astype(np.float32)
    if not np.isfinite(predicted).all() or predicted.min() < 0:
        raise ValueError('Invalid reconstructed expression values')
    with gzip.open(Path(web) / 'ht206_predicted_expression_float32.bin.gz', 'wb', compresslevel=6) as fh:
        fh.write(np.ascontiguousarray(predicted).tobytes())
    write_json_gz(Path(web) / 'ht206_cell_ids.json.gz', recon.obs_names.astype(str).tolist())
    shutil.copyfile(asset_dir / 'cells3d.bin.gz', Path(web) / 'ht206_cells.bin.gz')
    roi_meshes = {}
    for key, info in old_meta['meshes'].items():
        shutil.copyfile(asset_dir / info['file'], Path(web) / info['file'])
        roi_meshes[key] = {**info, 'coordinate_space': 'ht206_registered_um', 'evidence': 'segmented'}
    for slice_info in old_meta['slices']:
        shutil.copyfile(asset_dir / slice_info['tex'], Path(web) / slice_info['tex'])
    bbox_min, bbox_max = xyz.min(axis=0), xyz.max(axis=0)
    center = (bbox_min + bbox_max) / 2
    source_frame = pca_frame(xyz[::max(1, len(xyz) // 50000)])
    source_basis = np.eye(3)
    source_basis[:2, :2] = source_frame['basis'][:2, :2]
    source_basis[:, 2] = np.cross(source_basis[:, 0], source_basis[:, 1])
    target_frame = pca_frame(tumor_verts)
    rotation = target_frame['basis'] @ source_basis.T
    scale = min(1.0, cfg['placement_xy_fraction'] * float(np.min(target_frame['extent'][:2]))
                / max(float(np.max(source_frame['extent'][:2])), 1e-9))
    translation = target_frame['centroid'] - scale * rotation @ center
    placement = make_matrix(scale * rotation, translation)
    transform = matrix_record(placement, 'uniform_scale_rotation_translation',
                              '发明的跨标本局部 ROI 放置；不把 30 µm 厚病理块拉伸成整个 MRI 肿块。')
    transform.update({'uniform_scale': float(scale), 'source_centroid_um': center.tolist(),
                      'target_mass_centroid_um': target_frame['centroid'].tolist(),
                      'target_mass_principal_extent_um': target_frame['extent'].tolist()})
    expression = {'genes': genes, 'n_cells': int(len(recon)), 'n_genes': len(genes),
                  'data_file': 'ht206_predicted_expression_float32.bin.gz', 'dtype': 'float32',
                  'cell_index_file': 'ht206_cell_ids.json.gz', 'kind': 'deepspatial_reconstructed_prediction',
                  'unit': '重建预测值，不是原始 UMI', 'gene_stats': gene_stats(predicted, genes, '重建预测值')}
    visium_files = []
    spot_arrays, spot_matrices, spot_sources = [], [], []
    visium_types = set()
    for slice_id, path in enumerate(cfg['visium_h5ad']):
        sources.append(source_record(path, f'HT206B1 第 {slice_id} 层 Visium 原始 spots 与 UMI', cfg['specimen_id'], 'measured'))
        a = ad.read_h5ad(path, backed='r')
        missing = [g for g in genes if g not in a.var_names]
        if missing:
            raise ValueError(f'{path}: missing selected genes {missing}')
        matrix = extract_matrix(a, genes)
        if not np.isfinite(matrix).all() or matrix.min() < 0 or not np.allclose(matrix, np.rint(matrix)) or matrix.max() > 65535:
            raise ValueError(f'{path}: selected expression is not uint16-compatible raw counts')
        matrix = np.rint(matrix).astype(np.uint16)
        spatial = np.asarray(a.obsm['spatial'], np.float32)
        z = np.asarray(a.obs['z'], np.float32)
        classes = a.obs['cell_class'].astype(str)
        visium_types.update(classes.unique().tolist())
        spot_arrays.append((spatial, z, classes))
        spot_matrices.append(matrix)
        for row, name in enumerate(a.obs_names.astype(str)):
            spot_sources.append({'spot_id': name, 'slice_id': slice_id, 'source_row': row})
        visium_files.append({'path': str(path), 'slice_id': slice_id, 'n_spots': int(len(a)),
                             'z_um': np.unique(z).tolist()})
    visium_types = sorted(visium_types)
    rows = []
    for slice_id, (spatial, z, classes) in enumerate(spot_arrays):
        type_ids = np.array([visium_types.index(x) for x in classes], np.float32)
        rows.append(np.column_stack([spatial, z, np.full(len(spatial), 27.5, np.float32),
                                     np.full(len(spatial), slice_id, np.float32), type_ids]).astype(np.float32))
    spots = np.concatenate(rows)
    umi = np.concatenate(spot_matrices).astype(np.uint16)
    with gzip.open(Path(web) / 'ht206_visium_spots.bin.gz', 'wb', compresslevel=6) as fh:
        fh.write(spots.tobytes())
    with gzip.open(Path(web) / 'ht206_visium_umi_uint16.bin.gz', 'wb', compresslevel=6) as fh:
        fh.write(umi.tobytes())
    write_json_gz(Path(web) / 'ht206_visium_spot_index.json.gz', spot_sources)
    visium = {'n_spots': int(len(spots)), 'types': visium_types, 'genes': genes,
              'spot_file': 'ht206_visium_spots.bin.gz', 'data_file': 'ht206_visium_umi_uint16.bin.gz',
              'spot_index_file': 'ht206_visium_spot_index.json.gz', 'dtype': 'uint16',
              'kind': 'raw_visium_umi', 'unit': '原始 UMI', 'spot_diameter_um': 55.0,
              'gene_stats': gene_stats(umi, genes, '原始 UMI'), 'slices': visium_files}
    print('ROI cells', len(recon), 'spots', len(spots), 'genes', len(genes), 'scale', scale, flush=True)
    return {'specimen_id': cfg['specimen_id'], 'n_cells': int(len(recon)), 'types': old_meta['types'],
            'bbox': {'min': bbox_min.tolist(), 'max': bbox_max.tolist()}, 'slide_um': old_meta['slide_um'],
            'slices': old_meta['slices'], 'slice_z_status': '0/10/20/30 µm 为现有清单记录，层距未独立核验',
            'cell_file': 'ht206_cells.bin.gz', 'meshes': roi_meshes, 'expression': expression,
            'visium': visium, 'coordinate_match_max_abs_um': np.abs(cell_array[:, :3] - xyz).max(axis=0).tolist(),
            'to_patient': transform}


def build_light_sheet(cfg, out, web, fgt_verts, sources):
    sources.append(source_record(cfg['mesh_path'], '光片血管铸型三维架构', cfg['specimen_id'], 'measured-source_cross-specimen-synthetic-placement'))
    verts, faces = load_mesh(cfg['mesh_path'])
    shutil.copyfile(cfg['mesh_path'], Path(web) / 'mda_vessel_architecture.bin.gz')
    source, target = pca_frame(verts), pca_frame(fgt_verts)
    scales = target['sd'] / source['sd']
    linear = target['basis'] @ np.diag(scales) @ source['basis'].T
    translation = target['centroid'] - linear @ source['centroid']
    transform = matrix_record(make_matrix(linear, translation), 'moment_matched_affine',
                              '发明的跨标本、跨器官变形；仅复用实测光片血管架构，不代表真实乳腺血管或肿瘤供血。')
    transformed = verts @ linear.T + translation
    displacement = np.linalg.norm(transformed - (verts - source['centroid']), axis=1)
    transform.update({'source_centroid_um': source['centroid'].tolist(), 'target_fgt_centroid_um': target['centroid'].tolist(),
                      'axis_scale': scales.tolist(), 'transformed_bbox': {'min': transformed.min(axis=0).tolist(), 'max': transformed.max(axis=0).tolist()},
                      'displacement_from_centered_source_um': {'median': float(np.median(displacement)), 'p95': float(np.percentile(displacement, 95))}})
    return {'file': 'mda_vessel_architecture.bin.gz', 'verts': int(len(verts)), 'faces': int(len(faces)),
            'coordinate_space': 'mda_source_um', 'evidence': 'measured-architecture_synthetic-cross-specimen-placement',
            'source_note': cfg['source_note'], 'to_patient': transform}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('config')
    args = parser.parse_args()
    cfg = json.loads(Path(args.config).read_text(encoding='utf-8'))
    out, web = Path(cfg['output_dir']), Path(cfg['web_dir'])
    out.mkdir(parents=True, exist_ok=True); web.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(args.config, out / 'build_config.json')
    sources = []
    mri_meshes, raw_mri, seg_info = build_mri(cfg['mri'], out, web, sources)
    roi = build_roi(cfg['roi'], out, web, raw_mri['tumor'][0], sources)
    light = build_light_sheet(cfg['light_sheet'], out, web, raw_mri['fgt'][0], sources)
    breast_v = raw_mri['breast'][0]
    manifest = {
        'schema_version': 'morphgen-organ-integration-v1', 'integration_id': cfg['integration_id'],
        'title': cfg['title'], 'generated_utc': datetime.now(timezone.utc).isoformat(), 'units': 'um',
        'default_view': 'organ', 'coordinate_spaces': {'patient': 'DICOM LPS patient coordinates, µm',
            'roi': 'HT206B1 registered spatial coordinates, µm', 'light_sheet': 'MDA_lung2 mesh source coordinates, µm'},
        'warning': '这是明确标注的跨标本整合：MRI 全乳、HT206B1 局部病理和 MDA_lung2 光片血管不来自同一供体。放置矩阵是发明变换，不是配准，不支持真实供血、剂量或疗效结论。',
        'mri': {'specimen_id': cfg['mri']['specimen_id'], 'segmentation': seg_info, 'meshes': mri_meshes,
                'bbox': {'min': breast_v.min(axis=0).tolist(), 'max': breast_v.max(axis=0).tolist()}},
        'roi': roi, 'light_sheet': light, 'sources': sources,
        'limitations': ['Duke MRI、HT206B1 和 MDA_lung2 不是同一标本；没有独立地标 TRE。',
                        'HT206B1 的 0/10/20/30 µm 层距是现有清单记录，未独立核验。',
                        'DeepSpatial 表达是重建预测值；只有 Visium spots 矩阵是原始 UMI。',
                        'H&E 组织、血管和腺体网格包含分割与 SDF 插值；不是完整器官的实测管道。',
                        '光片血管来自乳腺癌肺转移小鼠模型，仅提供架构；变形后的网格不是真实乳腺血管。',
                        '细胞核与胞质是显示符号，不是膜边界测量。'],
        'outputs': {}}
    for p in sorted(web.iterdir()):
        if p.is_file() and p.name != 'manifest.json':
            manifest['outputs'][p.name] = {'bytes': p.stat().st_size, 'sha256': sha256(p)}
    write_json(web / 'manifest.json', manifest)
    write_json(out / 'manifest.json', manifest)
    print('INTEGRATION_DONE', web, 'files', len(manifest['outputs']), flush=True)


if __name__ == '__main__':
    main()
