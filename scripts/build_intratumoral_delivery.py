# -*- coding: utf-8 -*-
"""Map the measured LUAD_No3 ROI inside the segmented MDA_lung2 lesion.

Server-only geometry build. Source XYZ/IDs/QV/expression are never changed. The
new transform is explicitly a cross-specimen display mapping. Delivery geometry
uses a same-specimen c3 vascular-mask segment followed by a lesion-mask tissue
segment ending at each mapped target cell. Neither segment proves perfusion,
flow direction, tissue dose, or treatment effect.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import time
import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes

T0 = time.time()
def log(message):
    print(f'[{time.time()-T0:7.2f}s] {message}', flush=True)

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
MDA = Path('/mnt/storage/bzhang/morphgen')
ROI = MDA/'runs/roi01_web'
HYB = ROOT/'docs/viewer/data/hybrid'
DYN = HYB/'dynamics'
CELL = HYB/'spatial_cell_response'
TVOL = CELL/'transcript_volume'
RUN = ROOT/'runs/drug_model_literature'
RUN.mkdir(parents=True, exist_ok=True)
Z, Y, X = 180, 85, 96
ORIGIN = np.array([25, 218, 160], dtype=float)
SP = np.array([2.92, 32.93, 32.93], dtype=float)  # z,y,x µm
SCALES = [0.30, 0.27, 0.24, 0.22, 0.20, 0.18, 0.16, 0.14, 0.12, 0.10]
REQUIRED_CELL_CLEARANCE_UM = 14.0
REQUIRED_TRANSCRIPT_CLEARANCE_UM = 3.0
TAUBIN_ITERATIONS = 12


def taubin_smooth_display(vertices, faces):
    """Display-only Taubin smoothing; source voxels and delivery paths are untouched."""
    vertices = np.asarray(vertices, dtype=float)
    faces = np.asarray(faces, dtype=np.int32)
    edges = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    rows = np.r_[edges[:, 0], edges[:, 1]]
    cols = np.r_[edges[:, 1], edges[:, 0]]
    n = len(vertices)
    adjacency = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    if np.any(degree == 0):
        raise RuntimeError('Isolated microvessel display vertex')
    normalized = adjacency.multiply((1.0/degree)[:, None])
    diagonal = csr_matrix((np.ones(n), (np.arange(n), np.arange(n))), shape=(n, n))
    laplacian = normalized-diagonal
    result = vertices.copy()
    for _ in range(TAUBIN_ITERATIONS):
        result = result+0.50*(laplacian@result)
        result = result-0.53*(laplacian@result)
    if not np.isfinite(result).all():
        raise RuntimeError('Non-finite smoothed display mesh')
    return np.ascontiguousarray(result, dtype=np.float32)


def read_gz(path, dtype):
    with gzip.open(path, 'rb') as handle:
        return np.frombuffer(handle.read(), dtype=dtype)


def full_xyz(vox_zyx):
    return ((np.asarray(vox_zyx, dtype=float)+ORIGIN)*SP)[..., ::-1]


def voxel_zyx(xyz):
    return np.rint(np.asarray(xyz, dtype=float)[..., ::-1]/SP-ORIGIN).astype(np.int32)


def mask_graph(mask):
    coords = np.argwhere(mask)
    lookup = np.full(mask.shape, -1, dtype=np.int32)
    lookup[tuple(coords.T)] = np.arange(len(coords), dtype=np.int32)
    rows, cols, weights = [], [], []
    for axis in range(3):
        nxt = coords.copy(); nxt[:, axis] += 1
        valid = nxt[:, axis] < mask.shape[axis]
        src, dst = coords[valid], nxt[valid]
        inside = mask[tuple(dst.T)]
        src, dst = src[inside], dst[inside]
        rows.append(lookup[tuple(src.T)]); cols.append(lookup[tuple(dst.T)])
        weights.append(np.full(len(src), SP[axis]))
    r = np.concatenate(rows); c = np.concatenate(cols); w = np.concatenate(weights)
    graph = csr_matrix((w, (r, c)), shape=(len(coords), len(coords)))
    return coords, lookup, graph+graph.T


def backtrack(predecessors, source, destination):
    result = [int(destination)]
    current = int(destination)
    while current != int(source):
        current = int(predecessors[current])
        if current < 0:
            raise RuntimeError('Broken predecessor chain')
        result.append(current)
        if len(result) > len(predecessors):
            raise RuntimeError('Predecessor cycle')
    return result[::-1]


def arc(points):
    p = np.asarray(points, dtype=float)
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]


def containment(points, target, edt):
    vox = voxel_zyx(points)
    valid = np.all((vox >= 0) & (vox < np.array(target.shape)), axis=1)
    inside = np.zeros(len(vox), dtype=bool)
    inside[valid] = target[tuple(vox[valid].T)]
    clearance = np.zeros(len(vox), dtype=float)
    clearance[valid] = edt[tuple(vox[valid].T)]
    return {
        'n': int(len(points)), 'inside': int(inside.sum()),
        'fraction': float(inside.mean()) if len(points) else 1.0,
        'all_inside': bool(inside.all()),
        'min_clearance_um': float(clearance.min()) if len(points) else None,
        'p01_clearance_um': float(np.percentile(clearance, 1)) if len(points) else None,
        'median_clearance_um': float(np.median(clearance)) if len(points) else None,
    }


def offsets(xy, z, source_center, z_median, scale, z_stretch, u, v, normal):
    xy = np.asarray(xy, dtype=float)
    z = np.asarray(z, dtype=float)
    dx = (xy[:, 0]-source_center[0])*scale
    dy = (xy[:, 1]-source_center[1])*scale
    dz = (z-z_median)*scale*z_stretch
    return dx[:, None]*u+dy[:, None]*v+dz[:, None]*normal


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--apply', action='store_true', help='write versioned display mapping and delivery products')
    args = parser.parse_args()
    cell = json.loads((CELL/'manifest.json').read_text())
    transcript_manifest = json.loads((TVOL/'manifest.json').read_text())
    demo = json.loads((DYN/'mda_demo.json').read_text())
    transcripts = np.fromfile(TVOL/'transcript_xyz_um.f32', dtype='<f4').reshape(-1, 3).astype(float)
    outline_xy = np.fromfile(TVOL/'cell_outline_xy_um.f32', dtype='<f4').reshape(-1, 2).astype(float)
    source_center = np.asarray(cell['mapping']['source_center_um'], dtype=float)
    u = np.asarray(cell['mapping']['target_axis_u'], dtype=float)
    v = np.asarray(cell['mapping']['target_axis_v'], dtype=float)
    normal = np.asarray(cell['mapping']['target_normal'], dtype=float)
    normal /= np.linalg.norm(normal)
    z_median = float(transcript_manifest['z']['median_um'])

    vessel = read_gz(ROI/'mask_vessel.bin.gz', np.uint8).reshape(Z, Y, X) > 0
    labels = read_gz(ROI/'labels_tumor.bin.gz', np.uint16).reshape(Z, Y, X, 2)
    target = labels[..., 1] == 4
    assert int(target.sum()) == 7748
    edt = ndi.distance_transform_edt(target, sampling=SP)
    site_vox = np.asarray(demo['site_voxel_zyx'], dtype=int)
    overlap = vessel & target
    overlap_labels, _ = ndi.label(overlap)
    overlap_component = int(overlap_labels[tuple(site_vox)])
    assert overlap_component > 0
    c3_target = overlap & (overlap_labels == overlap_component)
    assert c3_target[tuple(site_vox)]
    log(f'target={target.sum()} voxels; site-connected c3 inside target={c3_target.sum()} voxels')

    target_coords = np.argwhere(target)
    target_xyz = full_xyz(target_coords)
    target_edt = edt[tuple(target_coords.T)]
    c3_coords = np.argwhere(c3_target)
    c3_xyz = full_xyz(c3_coords)
    c3_distance = cKDTree(c3_xyz).query(target_xyz)[0]
    # Candidate centers combine deep lesion locations and vessel-accessible locations.
    candidate_ids = set(np.argsort(-target_edt)[:120].tolist())
    candidate_ids.update(np.argsort(target_edt-.08*c3_distance)[:240].tolist())
    candidate_ids.update(np.argsort(c3_distance)[:40].tolist())
    desired = [np.asarray(cell['mapping']['target_center_um']), np.asarray(demo['site']), target_xyz.mean(axis=0), c3_xyz.mean(axis=0)]
    for point in desired:
        candidate_ids.add(int(cKDTree(target_xyz).query(point)[1]))
    candidate_xyz = target_xyz[sorted(candidate_ids)]
    log(f'searching {len(candidate_xyz)} deterministic lesion centers across {len(SCALES)} scales')

    search_rows = []
    accepted = []
    # Evaluate the thickest supported display and the default display. Final apply
    # verifies every integer Z-stretch value and every source point without sampling.
    for scale in SCALES:
        scale_rows = []
        for center in candidate_xyz:
            candidate_row = {'scale': scale, 'center': center.tolist()}
            valid = True
            for stretch, required in [(4.0, False), (8.0, True)]:
                tr = center+offsets(transcripts[:, :2], transcripts[:, 2], source_center, z_median, scale, stretch, u, v, normal)
                tr_check = containment(tr, target, edt)
                base = center+offsets(outline_xy, np.zeros(len(outline_xy)), source_center, 0.0, scale, 0.0, u, v, normal)
                outlines = np.concatenate([base+normal*3.25, base-normal*3.25])
                out_check = containment(outlines, target, edt)
                if stretch == 8.0:
                    candidate_row.update(transcripts=tr_check, cell_outlines=out_check)
                if not tr_check['all_inside'] or not out_check['all_inside']:
                    valid = False
                    break
                if required and (tr_check['min_clearance_um'] < REQUIRED_TRANSCRIPT_CLEARANCE_UM or out_check['min_clearance_um'] < REQUIRED_CELL_CLEARANCE_UM):
                    valid = False
                    break
            if valid:
                centers = center+offsets(np.asarray(cell['source_centers_um']), np.zeros(cell['n_cells']), source_center, 0.0, scale, 0.0, u, v, normal)
                vessel_distance = cKDTree(c3_xyz).query(centers)[0]
                candidate_row['median_cell_to_c3_um'] = float(np.median(vessel_distance))
                candidate_row['max_cell_to_c3_um'] = float(vessel_distance.max())
                accepted.append(candidate_row)
            scale_rows.append(candidate_row)
        if scale_rows:
            best = max(scale_rows, key=lambda row: (row.get('transcripts', {}).get('fraction', 0)+row.get('cell_outlines', {}).get('fraction', 0), row.get('cell_outlines', {}).get('min_clearance_um', 0)))
            best = {k: best[k] for k in ['scale', 'center', 'transcripts', 'cell_outlines'] if k in best}
            search_rows.append(best)
            log('scale summary '+json.dumps(best, ensure_ascii=False))
        if accepted:
            # Largest usable scale first; then maximize the limiting interior margin.
            break

    search_report = {
        'schema': 'morphgen.intratumoral-mapping-search.v1',
        'server': str(ROOT), 'source_transcripts': len(transcripts), 'source_outline_vertices': len(outline_xy),
        'required_cell_clearance_um': REQUIRED_CELL_CLEARANCE_UM,
        'required_transcript_clearance_um': REQUIRED_TRANSCRIPT_CLEARANCE_UM,
        'accepted_count_before_full_stretch_validation': len(accepted),
        'scale_summaries': search_rows,
    }
    (RUN/'intratumoral_mapping_search.json').write_text(json.dumps(search_report, ensure_ascii=False, indent=2))
    if not accepted:
        raise RuntimeError('No candidate placed all transcripts and cell outlines inside the lesion with required clearance; see intratumoral_mapping_search.json')
    best = max(accepted, key=lambda row: (row['scale'], min(row['cell_outlines']['min_clearance_um'], REQUIRED_CELL_CLEARANCE_UM*2), -row['median_cell_to_c3_um']))
    scale = float(best['scale'])
    center = np.asarray(best['center'], dtype=float)
    log(f'selected scale={scale}, center={center.tolist()}, validating all Z-stretch settings')

    stretch_checks = {}
    for stretch in range(1, 9):
        mapped = center+offsets(transcripts[:, :2], transcripts[:, 2], source_center, z_median, scale, stretch, u, v, normal)
        check = containment(mapped, target, edt)
        stretch_checks[str(stretch)] = check
        if not check['all_inside'] or check['min_clearance_um'] < REQUIRED_TRANSCRIPT_CLEARANCE_UM:
            raise RuntimeError(f'Full transcript validation failed at Z stretch {stretch}: {check}')
    positions = center+offsets(np.asarray(cell['source_centers_um']), np.zeros(cell['n_cells']), source_center, 0.0, scale, 0.0, u, v, normal)
    outline_base = center+offsets(outline_xy, np.zeros(len(outline_xy)), source_center, 0.0, scale, 0.0, u, v, normal)
    outline_check = containment(np.concatenate([outline_base+normal*3.25, outline_base-normal*3.25]), target, edt)
    assert outline_check['all_inside'] and outline_check['min_clearance_um'] >= REQUIRED_CELL_CLEARANCE_UM
    mapping = {
        'schema': 'morphgen.intratumoral-display-mapping.v1',
        'status': 'FORCED_CROSS_SPECIMEN_INTRATUMORAL_DISPLAY_MAPPING_NOT_REGISTRATION',
        'source_specimen': 'Human LUAD_No3 Xenium',
        'target_specimen': 'MDA_lung2 NSG mouse / MDA-MB-231 lung metastasis',
        'target_roi_id': demo['target']['id'],
        'uniform_target_um_per_source_um': scale,
        'source_center_um': source_center.tolist(),
        'source_z_reference_um': z_median,
        'target_center_um': center.tolist(),
        'target_axis_u': u.tolist(), 'target_axis_v': v.tolist(), 'target_normal': normal.tolist(),
        'cell_display_height_um': cell['mapping']['cell_display_height_um'],
        'nucleus_display_height_um': cell['mapping']['nucleus_display_height_um'],
        'supported_transcript_z_stretch': [1, 8],
        'default_transcript_z_stretch': 4,
        'source_data_policy': 'All 100,163 source XYZ coordinates, IDs, QV, 654 cell IDs, outlines and expression values remain unchanged; only display coordinates are transformed.',
        'containment': {
            'definition': 'Every mapped point is assigned to its containing physical ROI voxel; voxel centers and spacing follow mda_demo.json. All source points are tested without sampling.',
            'transcripts_by_z_stretch': stretch_checks,
            'cell_and_nucleus_display_extrema': outline_check,
            'motion_policy': 'QSP display offsets are rebuilt after mapping and every moved cell/nucleus vertex is checked against the same lesion mask.',
        },
        'warning': 'This is a forced cross-specimen display mapping, not same-specimen registration, measured cell location, true perfusion, or anatomical supply.',
    }
    mapping_text = json.dumps(mapping, ensure_ascii=False, indent=2)
    log(json.dumps({'scale': scale, 'center': center.tolist(), 'outline': outline_check, 'z4': stretch_checks['4'], 'z8': stretch_checks['8']}, ensure_ascii=False, indent=2))
    if not args.apply:
        (RUN/'intratumoral_mapping_preview.json').write_text(mapping_text)
        log('analysis only; no product file changed')
        return

    # Vessel and tissue graphs share the exact ROI physical coordinate system.
    vcoords, vlookup, vgraph = mask_graph(c3_target)
    tcoords, tlookup, tgraph = mask_graph(target)
    vsite = int(vlookup[tuple(site_vox)])
    _, vpred = dijkstra(vgraph, directed=False, indices=vsite, return_predecessors=True)
    # A negligible-cost super-source finds the shortest lesion-mask tissue path
    # from any c3 voxel in the site-connected component to each target-cell voxel.
    # The epsilon is used only for graph search, not reported physical distance.
    n_target = len(tcoords)
    c3_target_nodes = np.asarray([tlookup[tuple(v)] for v in vcoords], dtype=np.int32)
    assert np.all(c3_target_nodes >= 0)
    rows = np.full(len(c3_target_nodes), n_target, dtype=np.int32)
    coo = tgraph.tocoo()
    ar = np.r_[coo.row, rows, c3_target_nodes]
    ac = np.r_[coo.col, c3_target_nodes, rows]
    aw = np.r_[coo.data, np.full(len(rows)*2, 1e-6)]
    augmented = csr_matrix((aw, (ar, ac)), shape=(n_target+1, n_target+1))
    _, tpred = dijkstra(augmented, directed=False, indices=n_target, return_predecessors=True)

    tumour = np.flatnonzero(np.asarray(cell['type_index']) == 0)
    selected = tumour[np.linspace(0, len(tumour)-1, min(240, len(tumour)), dtype=int)]
    assert len(np.unique(selected)) == len(selected)
    diffusion_paths, path_records = [], []
    for particle_index, cell_index in enumerate(selected):
        cell_xyz = positions[cell_index]
        tv = voxel_zyx(cell_xyz)
        tnode = int(tlookup[tuple(tv)])
        assert tnode >= 0 and target[tuple(tv)]
        tissue_nodes = [tnode]
        current = tnode
        while int(tpred[current]) != n_target:
            current = int(tpred[current])
            if current < 0 or current == n_target:
                raise RuntimeError('No c3-to-cell tissue path')
            tissue_nodes.append(current)
            if len(tissue_nodes) > n_target+1:
                raise RuntimeError('Tissue predecessor cycle')
        tissue_nodes = tissue_nodes[::-1]
        vascular_target_vox = tcoords[tissue_nodes[0]]
        vnode = int(vlookup[tuple(vascular_target_vox)])
        assert vnode >= 0
        vessel_nodes = backtrack(vpred, vsite, vnode)
        vessel_vox = vcoords[vessel_nodes]
        tissue_vox = tcoords[tissue_nodes]
        assert np.all(c3_target[tuple(vessel_vox.T)])
        assert np.all(target[tuple(tissue_vox.T)])
        vessel_points = full_xyz(vessel_vox)
        tissue_points = full_xyz(tissue_vox)
        if len(tissue_points) and np.linalg.norm(vessel_points[-1]-tissue_points[0]) < 1e-6:
            tissue_points = tissue_points[1:]
        combined = np.concatenate([vessel_points, tissue_points])
        if np.linalg.norm(combined[-1]-cell_xyz) > 1e-6:
            combined = np.vstack([combined, cell_xyz])
        # Every graph edge is face-connected; only the final sub-voxel segment
        # joins a voxel center to the measured-cell display centroid in that voxel.
        steps = np.abs(np.diff(np.vstack([vessel_vox, tissue_vox[1:]]), axis=0)).sum(axis=1) if len(tissue_vox) else np.array([1])
        assert np.all(steps == 1)
        vessel_length = float(arc(vessel_points)[-1])
        tissue_length = float(arc(np.vstack([vessel_points[-1], tissue_points, cell_xyz]))[-1])
        diffusion_paths.append(np.round(combined, 4).tolist())
        path_records.append({
            'particle_index': int(particle_index), 'target_cell_index': int(cell_index),
            'target_cell_id': cell['cell_ids'][cell_index],
            'target_voxel_zyx': tv.tolist(), 'vascular_component': overlap_component,
            'vascular_path_points': int(len(vessel_points)), 'vascular_length_um': vessel_length,
            'tissue_path_points': int(len(tissue_points)+1), 'tissue_length_um': tissue_length,
            'total_length_um': float(arc(combined)[-1]),
            'vascular_status': 'Same-specimen c3 mask inside the segmented lesion; centerline display path, not validated perfusion or flow direction.',
            'tissue_status': 'Face-connected lesion-mask path ending at the mapped target-cell centroid; tissue diffusion display, not a capillary or measured dose path.',
        })

    # Export the actual c3 mask component inside the lesion, not invented tubes.
    mv, mf, _, _ = marching_cubes(np.pad(c3_target.astype(np.float32), 1), level=.5)
    mv -= 1.0
    micro_xyz = taubin_smooth_display(full_xyz(mv), mf)
    micro_faces = np.ascontiguousarray(mf, dtype=np.uint32)
    micro_path = HYB/'mda_intratumoral_vessel_cast.bin.gz'
    with gzip.open(micro_path, 'wb') as handle:
        handle.write(np.array([len(micro_xyz), len(micro_faces)], np.uint32).tobytes())
        handle.write(micro_xyz.tobytes()); handle.write(micro_faces.tobytes())

    (CELL/'intratumoral_mapping.json').write_text(mapping_text)
    demo['schema'] = 'kimi-drug-demo-roi-v2-intratumoral-cell-targets'
    demo['intratumoral_display_mapping'] = {
        'file': 'spatial_cell_response/intratumoral_mapping.json',
        'sha256': hashlib.sha256(mapping_text.encode()).hexdigest(),
        'scale': scale, 'target_center_um': center.tolist(),
        'warning': mapping['warning'],
    }
    demo['intratumoral_vessel'] = {
        'display_mesh': 'mda_intratumoral_vessel_cast.bin.gz',
        'channel': 'c3 / 638 nm vascular cast',
        'mask': 'Site-connected c3 component intersected with segmented lesion label 4',
        'component_id': overlap_component, 'n_mask_voxels': int(c3_target.sum()),
        'n_mesh_vertices': int(len(micro_xyz)), 'n_mesh_faces': int(len(micro_faces)),
        'display_smoothing': {'method': 'Taubin', 'iterations': TAUBIN_ITERATIONS, 'lambda': 0.50, 'mu': -0.53, 'scope': 'display vertices only; source mask and delivery paths unchanged'},
        'status': 'Measured-channel-derived segmentation with display-only Taubin smoothing; not a new measured lumen. Perfusion and flow direction are not independently validated.',
    }
    demo['diffusion_paths'] = diffusion_paths
    demo['diffusion_path_targets'] = [int(x) for x in selected]
    demo['diffusion_path_segments'] = path_records
    demo['local_mask'].update({
        'diffusion_path_count': len(diffusion_paths),
        'max_geodesic_um': round(max(row['total_length_um'] for row in path_records), 3),
        'path_model': 'c3 vascular-mask segment then lesion-mask tissue segment to the mapped cell centroid',
        'target_cells': len(selected), 'target_cell_identity': 'Existing LUAD_No3 tumour-cell IDs; cross-specimen display mapping',
        'no_random_rerouting': True,
    })
    demo['verification'].update({
        'intratumoral_mapping_all_transcripts_inside': True,
        'intratumoral_mapping_all_cell_display_extrema_inside': True,
        'intratumoral_mapping_transcript_count': len(transcripts),
        'intratumoral_mapping_cell_outline_vertices': len(outline_xy),
        'intratumoral_delivery_paths': len(diffusion_paths),
        'intratumoral_vascular_segments_inside_c3': True,
        'intratumoral_tissue_segments_inside_lesion': True,
        'intratumoral_targets_match_cell_centroids': True,
        'independent_perfusion_validation': 'unverified',
        'flow_direction_validation': 'unverified',
    })
    demo['provenance']['intratumoral_script'] = str(ROOT/'scripts/build_intratumoral_delivery.py')
    demo['provenance']['intratumoral_outputs'] = [str(CELL/'intratumoral_mapping.json'), str(micro_path), str(DYN/'mda_demo.json')]
    (DYN/'mda_demo.json').write_text(json.dumps(demo, ensure_ascii=False, indent=1))
    report = {
        'status': 'PASS', 'schema': 'morphgen.intratumoral-delivery-build.v1',
        'server': str(ROOT), 'n_transcripts': len(transcripts), 'n_cells': cell['n_cells'],
        'scale': scale, 'target_center_um': center.tolist(),
        'transcript_containment': stretch_checks, 'cell_display_containment': outline_check,
        'c3_component_voxels': int(c3_target.sum()), 'microvessel_mesh_vertices': len(micro_xyz), 'microvessel_mesh_faces': len(micro_faces),
        'paths': len(path_records), 'unique_target_cells': len(set(selected.tolist())),
        'vascular_length_um': {'min': min(x['vascular_length_um'] for x in path_records), 'median': float(np.median([x['vascular_length_um'] for x in path_records])), 'max': max(x['vascular_length_um'] for x in path_records)},
        'tissue_length_um': {'min': min(x['tissue_length_um'] for x in path_records), 'median': float(np.median([x['tissue_length_um'] for x in path_records])), 'max': max(x['tissue_length_um'] for x in path_records)},
        'limitations': [mapping['warning'], path_records[0]['vascular_status'], path_records[0]['tissue_status']],
        'outputs': [str(CELL/'intratumoral_mapping.json'), str(micro_path), str(DYN/'mda_demo.json')],
    }
    (RUN/'intratumoral_delivery_build.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
    log(json.dumps({k: report[k] for k in ['status', 'n_transcripts', 'n_cells', 'scale', 'paths', 'unique_target_cells', 'vascular_length_um', 'tissue_length_um']}, ensure_ascii=False, indent=2))
    log('DONE')


if __name__ == '__main__':
    main()
