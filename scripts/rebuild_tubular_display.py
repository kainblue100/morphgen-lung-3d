# -*- coding: utf-8 -*-
"""Organic display surfaces from measured MDA_lung2 c3, without inventing route anatomy."""
from pathlib import Path
import gzip
import json
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import marching_cubes
from skimage.morphology import remove_small_objects
import trimesh
import fast_simplification

BASE = Path('/mnt/storage/bzhang/morphgen')
OUT = BASE / 'runs/hybrid_web'
SP = np.array([2.92, 32.93, 32.93])

def save_mesh(name, xyz, faces):
    xyz = np.ascontiguousarray(xyz, dtype=np.float32)
    faces = np.ascontiguousarray(faces, dtype=np.uint32)
    mesh = trimesh.Trimesh(xyz, faces, process=False)
    if mesh.is_watertight and mesh.volume < 0:
        faces = np.ascontiguousarray(faces[:, ::-1])
    with gzip.open(OUT / name, 'wb', compresslevel=6) as f:
        f.write(np.array([len(xyz), len(faces)], np.uint32).tobytes())
        f.write(xyz.tobytes()); f.write(faces.tobytes())
    return {'file': name, 'vertices': len(xyz), 'faces': len(faces), 'watertight': bool(mesh.is_watertight)}

def route_tube():
    demo = json.loads((OUT / 'dynamics/mda_demo.json').read_text(encoding='utf-8'))
    centers = np.asarray(demo['path'], dtype=float)
    arc = np.asarray(demo['arc'], dtype=float)
    with gzip.open(BASE / 'runs/roi01_web/mask_vessel.bin.gz', 'rb') as f:
        mask = np.frombuffer(f.read(), np.uint8).reshape(180, 85, 96) > 0
    distance = ndi.distance_transform_edt(mask, sampling=SP)
    route_vox = np.asarray(demo['path_voxel_zyx'] if 'path_voxel_zyx' in demo else np.rint((centers[:, ::-1] / SP) - [25, 218, 160]), dtype=int)
    measured_distance = distance[tuple(route_vox.T)]
    sample_arc = np.linspace(0, arc[-1], max(80, int(np.ceil(arc[-1] / 5.0)) + 1))
    sampled = np.column_stack([np.interp(sample_arc, arc, centers[:, k]) for k in range(3)])
    sampled_distance = np.interp(sample_arc, arc, measured_distance)
    sampled_distance = ndi.gaussian_filter1d(sampled_distance, sigma=1.2)
    radii = np.clip(sampled_distance * 0.72, 9.0, 30.0)
    tangents = np.gradient(sampled, axis=0)
    tangents /= np.linalg.norm(tangents, axis=1, keepdims=True)
    normals, binormals = [], []
    previous = None
    for tangent in tangents:
        if previous is None:
            ref = np.array([0.0, 0.0, 1.0]) if abs(tangent[2]) < 0.85 else np.array([0.0, 1.0, 0.0])
            normal = np.cross(tangent, ref)
        else:
            normal = previous - tangent * np.dot(previous, tangent)
        normal /= np.linalg.norm(normal)
        binormal = np.cross(tangent, normal)
        binormal /= np.linalg.norm(binormal)
        normals.append(normal); binormals.append(binormal); previous = normal
    normals, binormals = np.asarray(normals), np.asarray(binormals)
    sides = 16
    angles = np.arange(sides) * 2 * np.pi / sides
    vertices = []
    for i, center in enumerate(sampled):
        for angle in angles:
            irregular = 1 + 0.028 * np.sin(sample_arc[i] * 0.041 + angle * 3) + 0.015 * np.sin(sample_arc[i] * 0.017 - angle * 5)
            radial = np.cos(angle) * normals[i] + np.sin(angle) * binormals[i]
            vertices.append(center + radii[i] * irregular * radial)
    faces = []
    for i in range(len(sampled) - 1):
        for j in range(sides):
            a = i * sides + j; b = i * sides + (j + 1) % sides
            c = (i + 1) * sides + (j + 1) % sides; d = (i + 1) * sides + j
            faces.extend([(a, b, c), (a, c, d)])
    start = len(vertices); vertices.append(sampled[0])
    end = len(vertices); vertices.append(sampled[-1])
    for j in range(sides):
        faces.append((start, (j + 1) % sides, j))
        a = (len(sampled) - 1) * sides + j; b = (len(sampled) - 1) * sides + (j + 1) % sides
        faces.append((end, a, b))
    result = save_mesh('mda_demo_route_tube.bin.gz', np.asarray(vertices), np.asarray(faces))
    result.update({
        'source_path_id': demo['path_id'],
        'radius_rule': '0.72 * EDT distance inside declared ROI vessel mask, clipped 9..30 um; deterministic 4.3% maximum radial display modulation',
        'radius_median_um': float(np.median(radii)),
        'radius_p05_um': float(np.percentile(radii, 5)),
        'radius_p95_um': float(np.percentile(radii, 95)),
        'mask_distance_median_um': float(np.median(measured_distance)),
        'note': 'Schematic display tube around the verified route. It is not a measured endothelial wall, lumen, perfusion territory, or flow direction.',
    })
    return result

def full_tubular_tree():
    c3 = np.load(BASE / 'data/lego/mda_lung2_L3_c3.npy')
    c3[c3 == 65535] = 0
    vol = c3.astype(np.float32)
    del c3
    sm = ndi.gaussian_filter(vol, sigma=(0.35, 0.60, 0.60))
    bg = ndi.gaussian_filter(sm, sigma=(2.0, 5.0, 5.0))
    hp = sm - bg
    del vol, sm, bg
    c0 = np.load(BASE / 'data/lego/mda_lung2_L3_c0.npy')
    c0[c0 == 65535] = 0
    tissue_threshold = float(np.percentile(c0[c0 > 0], 42))
    lung = c0 > tissue_threshold
    del c0
    lung = ndi.binary_closing(lung, structure=np.ones((5, 5, 5)))
    lung = ndi.binary_fill_holes(lung)
    labels, _ = ndi.label(lung)
    sizes = np.bincount(labels.ravel()); sizes[0] = 0
    lung = labels == int(np.argmax(sizes))
    hp[~lung] = 0
    positive = hp[hp > 0]
    threshold = float(np.percentile(positive, 99.2))
    mask = hp > threshold
    del hp, positive, lung
    mask = remove_small_objects(mask, min_size=6, connectivity=1)
    if not mask.any():
        raise RuntimeError('lung-restricted high-pass vessel mask is empty; display build blocked')
    v, f, _, _ = marching_cubes(np.pad(mask.astype(np.float32), 2), level=0.5)
    v -= 2.0
    xyz = np.ascontiguousarray(v[:, ::-1] * SP[::-1], dtype=np.float32)
    f = np.ascontiguousarray(f, dtype=np.uint32)
    mc_faces = len(f)
    if len(f) > 500000:
        pts, tri = fast_simplification.simplify(xyz.astype(np.float64), f, target_reduction=1 - 500000 / len(f))
        xyz = np.ascontiguousarray(pts, dtype=np.float32); f = np.ascontiguousarray(tri, dtype=np.uint32)
    result = save_mesh('mda_vessel_cast_tubular.bin.gz', xyz, f)
    result.update({
        'source': 'MDA_lung2 L3 c3 / 638nm; saturation tiles removed',
        'highpass_sigma_zyx': [0.35, 0.60, 0.60],
        'background_sigma_zyx': [2.0, 5.0, 5.0],
        'threshold_positive_percentile': 99.2,
        'threshold_intensity': threshold,
        'mask_voxels': int(mask.sum()),
        'marching_cubes_faces': mc_faces,
        'note': 'High-pass tubular display segmentation from measured c3. It suppresses broad tissue background; it is not a new manual vessel annotation.',
    })
    return result

report = {'specimen': 'MDA_lung2', 'units': 'um xyz', 'route_tube': route_tube()}
print(json.dumps(report['route_tube']), flush=True)
report['full_tubular_tree'] = full_tubular_tree()
print(json.dumps(report['full_tubular_tree']), flush=True)
(OUT / 'tubular_display_refinement.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
print('DONE', flush=True)
