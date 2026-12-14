# -*- coding: utf-8 -*-
"""Build a server-verified CODA lung tumour 3D connectivity exhibit.

The measured input is the classifier label volume on 150 real serial sections.
Connectivity is computed only in the original CODA coordinate system. No MDA
transform, missing-section infill, disease-stage label or anatomical claim is added.
"""
import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio
from scipy import ndimage as ndi
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from skimage.measure import approximate_polygon, find_contours, marching_cubes

SOURCE = Path('/home/bzhang/Kludt/coda3d_run/lung_data/volume.mat')
OUT = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/data/coda/connectivity')
OUT.mkdir(parents=True, exist_ok=True)
VOXEL_YXZ_UM = np.array([4.0, 4.0, 10.0])
STRUCTURE_3D = np.ones((3, 3, 3), dtype=np.uint8)  # 26-neighbour connectivity
STRUCTURE_2D = np.ones((3, 3), dtype=np.uint8)    # 8-neighbour within a section


def log(message):
    print(message, flush=True)


def max_pool_xy4(mask):
    h, w, d = mask.shape
    trimmed = mask[:h // 4 * 4, :w // 4 * 4, :]
    return trimmed.reshape(h // 4, 4, w // 4, 4, d).max(axis=(1, 3))


def contours_for_island(island, origin_yx_vox):
    contours = []
    for contour in find_contours(np.pad(island.astype(float), 1), 0.5):
        polygon = approximate_polygon(contour, tolerance=0.8)
        if len(polygon) < 3:
            continue
        yx = polygon - 1.0 + np.asarray(origin_yx_vox, dtype=float)
        points_xy_um = np.stack([(yx[:, 1] + ORIGIN[1]) * 4.0,
                                 (yx[:, 0] + ORIGIN[0]) * 4.0], axis=1)
        contours.append(np.round(points_xy_um, 2).tolist())
    return contours


log(f'load measured CODA label volume: {SOURCE}')
vol = sio.loadmat(SOURCE, squeeze_me=True)['vol']
coords = np.nonzero(vol == 4)  # y, x, z
if not len(coords[0]):
    raise RuntimeError('No CODA cancer class voxels found')
ORIGIN = np.array([int(c.min()) for c in coords], dtype=int)
stop = np.array([int(c.max()) + 1 for c in coords], dtype=int)
crop = vol[tuple(slice(int(a), int(b)) for a, b in zip(ORIGIN, stop))]
del vol
mask = crop == 4
source_voxels = int(mask.sum())
labels, n_components = ndi.label(mask, structure=STRUCTURE_3D)
sizes = np.bincount(labels.ravel())
object_slices = ndi.find_objects(labels)
log(f'cancer voxels={source_voxels}; 26-connected components={n_components}; crop_yxz={mask.shape}')

# Describe each measured 3D component within its own bounding box. Scanning the
# whole lung once per component is needlessly expensive for thousands of specks.
components = {}
for component_id in range(1, n_components + 1):
    size = int(sizes[component_id])
    if size < 4:
        continue
    bounds = object_slices[component_id - 1]
    component = labels[bounds] == component_id
    zz = np.nonzero(np.any(component, axis=(0, 1)))[0]
    multi_slices = 0
    max_islands = 0
    for z in zz:
        _, n_islands = ndi.label(component[:, :, z], structure=STRUCTURE_2D)
        max_islands = max(max_islands, int(n_islands))
        multi_slices += int(n_islands >= 2)
    components[component_id] = {
        'id': int(component_id), 'voxels': size,
        'volume_mm3': size * float(np.prod(VOXEL_YXZ_UM)) / 1e9,
        'z_first_zero_based': int(zz[0] + ORIGIN[2] + bounds[2].start),
        'z_last_zero_based': int(zz[-1] + ORIGIN[2] + bounds[2].start),
        'z_span_um': int((zz[-1] - zz[0]) * 10),
        'multi_island_slices': int(multi_slices),
        'max_islands_in_one_slice': int(max_islands),
    }

eligible = [c for c in components.values()
            if c['voxels'] >= 20 and c['multi_island_slices'] >= 1 and c['z_span_um'] >= 20]
if not eligible:
    raise RuntimeError('No measured component demonstrates separated 2D islands joined in 3D')
# Deterministic: prioritize the number of multi-island sections, then Z span and size.
selected = sorted(eligible, key=lambda c: (c['multi_island_slices'], c['z_span_um'], c['voxels'], -c['id']), reverse=True)[0]
SELECTED_ID = selected['id']
log(f"selected component={SELECTED_ID}: {selected}")
selected_bounds = object_slices[SELECTED_ID - 1]
ORIGIN = ORIGIN + np.array([int(s.start) for s in selected_bounds], dtype=int)
selected_mask = labels[selected_bounds] == SELECTED_ID
del labels, crop, mask, object_slices

# Build a cross-section island graph. An edge exists only when the two measured
# islands touch across adjacent Z sections with 26-neighbour connectivity.
nodes, edges, slices = [], [], []
node_lookup = {}
z_values = np.nonzero(np.any(selected_mask, axis=(0, 1)))[0]
previous = None
for z in z_values:
    island_map, n_islands = ndi.label(selected_mask[:, :, z], structure=STRUCTURE_2D)
    current = {}
    slice_entry = {
        'z_zero_based': int(z + ORIGIN[2]), 'z_um': int((z + ORIGIN[2]) * 10),
        'node_ids': [], 'islands': [],
    }
    for island_id in range(1, n_islands + 1):
        island = island_map == island_id
        yy, xx = np.nonzero(island)
        if not len(yy):
            continue
        node_id = len(nodes)
        centroid_yxz_um = [
            round(float(yy.mean() + ORIGIN[0]) * 4.0, 3),
            round(float(xx.mean() + ORIGIN[1]) * 4.0, 3),
            round(float(z + ORIGIN[2]) * 10.0, 3),
        ]
        node = {
            'id': node_id, 'z_zero_based': int(z + ORIGIN[2]), 'island_id': int(island_id),
            'voxels': int(island.sum()), 'centroid_yxz_um': centroid_yxz_um,
        }
        nodes.append(node)
        current[island_id] = node_id
        node_lookup[(int(z), int(island_id))] = node_id
        origin_yx = (int(yy.min()), int(xx.min()))
        island_crop = island[origin_yx[0]:int(yy.max()) + 1, origin_yx[1]:int(xx.max()) + 1]
        slice_entry['node_ids'].append(node_id)
        slice_entry['islands'].append({
            'node_id': node_id, 'island_id': int(island_id), 'voxels': int(island.sum()),
            'centroid_yxz_um': centroid_yxz_um,
            'contours_xy_um': contours_for_island(island_crop, origin_yx),
        })
    if previous is not None and previous['z'] == z - 1:
        prev_map = previous['map']
        touching_pairs = set()
        for prev_island in range(1, previous['n'] + 1):
            # The 3x3 dilation of each previous island checks diagonal XY contact too.
            prev_touch = ndi.binary_dilation(prev_map == prev_island, structure=STRUCTURE_2D)
            for curr_island, curr_node in current.items():
                if np.any(prev_touch & (island_map == curr_island)):
                    pair = (previous['nodes'][prev_island], curr_node)
                    if pair not in touching_pairs:
                        edges.append(list(pair))
                        touching_pairs.add(pair)
    centroids = np.array([[i['centroid_yxz_um'][1], i['centroid_yxz_um'][0]] for i in slice_entry['islands']])
    if len(centroids) >= 2:
        distances = np.sqrt(((centroids[:, None, :] - centroids[None, :, :]) ** 2).sum(axis=2))
        slice_entry['max_centroid_separation_um'] = round(float(distances.max()), 3)
    else:
        slice_entry['max_centroid_separation_um'] = 0.0
    slices.append(slice_entry)
    previous = {'z': int(z), 'map': island_map, 'n': int(n_islands), 'nodes': current}

if nodes:
    graph = csr_matrix((np.ones(len(edges)), (np.array(edges)[:, 0], np.array(edges)[:, 1])), shape=(len(nodes), len(nodes))) if edges else csr_matrix((len(nodes), len(nodes)))
    graph_components, _ = connected_components(graph, directed=False)
else:
    graph_components = 0

# Display-only mesh: max-pool XY 4x to 16 µm, preserve the real 10 µm Z spacing.
# Connectivity and all numerical metrics above remain at original 4x4x10 µm.
padded = np.pad(selected_mask, ((2, 2), (2, 2), (1, 1)))
display_mask = max_pool_xy4(padded)
verts_yxz, faces, _, _ = marching_cubes(display_mask.astype(np.float32), level=0.5)
if len(faces) > 80000:
    import fast_simplification
    verts_yxz, faces = fast_simplification.simplify(verts_yxz, faces.astype(np.uint32), target_reduction=1 - 80000 / len(faces))
# marching_cubes returns Y, X, Z. Export explicitly as X, Y, Z in micrometres;
# keep the original 10 µm section coordinate on the third (Z) column.
verts_xyz_um = np.stack([
    (verts_yxz[:, 1] * 4 - 2 + ORIGIN[1]) * 4.0,
    (verts_yxz[:, 0] * 4 - 2 + ORIGIN[0]) * 4.0,
    (verts_yxz[:, 2] - 1 + ORIGIN[2]) * 10.0,
], axis=1).astype(np.float32)
faces = np.ascontiguousarray(faces.astype(np.uint32))
mesh_name = 'coda_tumor_connectivity_mesh.bin.gz'
mesh_payload = b''.join([
    np.array([len(verts_xyz_um), len(faces)], dtype=np.uint32).tobytes(),
    np.ascontiguousarray(verts_xyz_um).tobytes(),
    faces.tobytes(),
])
# A fixed gzip timestamp makes repeated server builds byte-for-byte reproducible.
(OUT / mesh_name).write_bytes(gzip.compress(mesh_payload, mtime=0))

# Full component audit table, including components below the display threshold.
with (OUT / 'tumor_connectivity_components.csv').open('w', newline='', encoding='utf-8-sig') as handle:
    fields = ['id', 'voxels', 'volume_mm3', 'z_first_zero_based', 'z_last_zero_based',
              'z_span_um', 'multi_island_slices', 'max_islands_in_one_slice']
    # Stable LF output keeps the server artifact byte-identical to Git and Pages.
    writer = csv.DictWriter(handle, fieldnames=fields, lineterminator='\n')
    writer.writeheader()
    for item in sorted(components.values(), key=lambda c: (-c['voxels'], c['id'])):
        writer.writerow(item)

# Static poster and WebGL-failure fallback, generated only on the server.
# Source labels are Y, X, Z; poster and manifest bounds use X, Y, Z as well.
selected_coords = np.nonzero(selected_mask)
points_xyz = np.stack([(selected_coords[1] + ORIGIN[1]) * 4.0,
                       (selected_coords[0] + ORIGIN[0]) * 4.0,
                       (selected_coords[2] + ORIGIN[2]) * 10.0], axis=1)
rng = np.random.default_rng(26)
sample = rng.choice(len(points_xyz), min(6000, len(points_xyz)), replace=False)
poster_slice = max(slices, key=lambda s: (len(s['islands']), s['max_centroid_separation_um'], s['z_zero_based']))
fig = plt.figure(figsize=(13.5, 6.2), facecolor='#151b22')
ax = fig.add_subplot(121, projection='3d', facecolor='#151b22')
sc = ax.scatter(points_xyz[sample, 0], points_xyz[sample, 1], points_xyz[sample, 2],
                c=points_xyz[sample, 2], cmap='viridis', s=3, alpha=0.7)
ax.set_title(f'CODA cancer component {SELECTED_ID} · 26-neighbour 3D label', color='#e5edf3', fontsize=11)
ax.set_xlabel('X (µm)', color='#b8c7d1'); ax.set_ylabel('Y (µm)', color='#b8c7d1'); ax.set_zlabel('Z (µm)', color='#b8c7d1')
ax.tick_params(colors='#94a8b5', labelsize=7)
ax.view_init(elev=24, azim=-52)
ax2 = fig.add_subplot(122, facecolor='#151b22')
colors = ['#ef8354', '#4cc9c0', '#f2c14e', '#b497e7', '#70a1d7']
for index, island in enumerate(poster_slice['islands']):
    for polygon in island['contours_xy_um']:
        p = np.asarray(polygon)
        ax2.fill(p[:, 0], p[:, 1], color=colors[index % len(colors)], alpha=0.72)
        ax2.plot(p[:, 0], p[:, 1], color=colors[index % len(colors)], linewidth=1.2)
centres = np.array([[i['centroid_yxz_um'][1], i['centroid_yxz_um'][0]] for i in poster_slice['islands']])
if len(centres) >= 2:
    ax2.plot(centres[:, 0], centres[:, 1], '--', color='#f1f5f7', linewidth=1.1)
ax2.scatter(centres[:, 0], centres[:, 1], c='#f1f5f7', s=14)
ax2.set_aspect('equal'); ax2.invert_yaxis()
ax2.set_title(f"Section z={poster_slice['z_zero_based']} · {len(centres)} separate 2D islands\n"
              f"same measured 3D component; centroid distance {poster_slice['max_centroid_separation_um']:.1f} µm",
              color='#e5edf3', fontsize=11)
ax2.set_xlabel('X (µm)', color='#b8c7d1'); ax2.set_ylabel('Y (µm)', color='#b8c7d1')
ax2.tick_params(colors='#94a8b5', labelsize=8)
fig.text(0.01, 0.012, 'Measured CODA classifier labels; derived contours / centroid graph. No MDA transform, no missing-section infill.',
         color='#b8c7d1', fontsize=9)
fig.tight_layout(rect=[0, 0.04, 1, 1])
fig.savefig(OUT / 'tumor_connectivity_poster.png', dpi=150, facecolor=fig.get_facecolor())
plt.close(fig)

manifest = {
    'schema': 'morphgen-coda-tumour-connectivity-v1',
    'title': '肿瘤三维空间连接性：同一层分离，跨层相连',
    'evidence_tier': 'measured_classifier_labels_with_derived_connectivity',
    'source': {
        'dataset': 'CODA mouse lung tutorial dataset',
        'specimen': 'mouse lung; not human lung adenocarcinoma',
        'source_file': str(SOURCE), 'class_id': 4, 'class_name': 'cancer',
        'sections': 150, 'section_spacing_um': 10,
        'voxel_yxz_um': VOXEL_YXZ_UM.tolist(),
        'paper': 'Kiemen et al., Nature Methods 2022, DOI 10.1038/s41592-022-01650-9',
        'paper_url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10500590/',
        'project_url': 'https://github.com/kainblue100/coda-mouse-lung-volume',
    },
    'reference': {
        'figure': 'Storrs et al., Cancer Discovery 2026, Figure 3B',
        'doi': '10.1158/2159-8290.CD-26-0012',
        'url': 'https://doi.org/10.1158/2159-8290.CD-26-0012',
        'concept': 'Regions separated in 2D can belong to one interconnected 3D epithelial region.',
        'reuse': 'Concept and method only; no breast/prostate geometry or article figure pixels are reused.',
    },
    'method': {
        'registration': 'Existing CODA registered label volume; no new registration in this exhibit.',
        'connectivity_3d': '26-neighbour connected components on original class-4 voxels',
        'connectivity_2d': '8-neighbour islands independently within each measured section',
        'cross_section_edge': 'Two islands are linked only when their measured voxels touch across adjacent Z with 26-neighbour connectivity.',
        'display_mesh': 'Marching cubes after 4x4 max-pooling in XY only; 16x16x10 µm display grid',
        'graph_display': 'Lines join within-slice island centroids; derived schematic, not cell tracks or ducts.',
        'missing_sections': 'None interpolated or fabricated',
        'transform': 'Original CODA physical coordinates only; no MDA warp or cross-specimen alignment',
        'selection_rule': 'Among components >=20 voxels with >=20 µm Z span and >=1 multi-island section: maximize multi-island section count, then Z span, then voxel count; component ID breaks ties ascending.',
    },
    'summary': {
        'source_cancer_voxels': source_voxels,
        'components_26_connected': int(n_components),
        'components_with_at_least_4_voxels': len(components),
        'eligible_demonstration_components': len(eligible),
        'selected_component': selected,
        'selected_nodes': len(nodes), 'selected_edges': len(edges),
        'selected_graph_connected_components': int(graph_components),
        'mesh_vertices': int(len(verts_xyz_um)), 'mesh_faces': int(len(faces)),
        'mesh_file': mesh_name,
        'poster_file': 'tumor_connectivity_poster.png',
        'components_csv': 'tumor_connectivity_components.csv',
    },
    'bounds_xyz_um': {
        'min': points_xyz.min(axis=0).round(3).tolist(),
        'max': points_xyz.max(axis=0).round(3).tolist(),
    },
    'nodes': nodes, 'edges': edges, 'slices': slices,
    'components_top_by_size': sorted(components.values(), key=lambda c: (-c['voxels'], c['id']))[:30],
    'limitations': [
        'CODA class 4 is a classifier label, not pathologist-confirmed human lung adenocarcinoma or a DCIS/MI/IDC progression axis.',
        'A 26-neighbour component depends on registration, segmentation, voxel size and the declared neighbourhood rule; it is not proof of a biological lumen or clonal origin.',
        'The centroid graph and display mesh are derived visual aids. Only the source section labels and declared connectivity computation determine the result.',
        'This exhibit stays in CODA coordinates and is not registered to the MDA_lung2 hybrid organ.',
    ],
}
manifest['verification'] = {
    'source_voxel_count_matches_project_report': source_voxels == 141801,
    'selected_has_multiple_2d_islands': any(len(s['islands']) >= 2 for s in slices),
    'selected_graph_is_one_component': graph_components == 1,
    'edges_only_between_adjacent_measured_z': all(abs(nodes[a]['z_zero_based'] - nodes[b]['z_zero_based']) == 1 for a, b in edges),
    'no_cross_specimen_transform': True,
    'no_missing_section_infill': True,
}
if not all(manifest['verification'].values()):
    raise RuntimeError(f"Connectivity verification failed: {manifest['verification']}")
with (OUT / 'tumor_connectivity.json').open('w', encoding='utf-8') as handle:
    json.dump(manifest, handle, ensure_ascii=False, indent=2)
with (OUT / 'build_report.json').open('w', encoding='utf-8') as handle:
    json.dump({'source': str(SOURCE), 'outputs': str(OUT), 'summary': manifest['summary'],
               'verification': manifest['verification']}, handle, ensure_ascii=False, indent=2)
log(json.dumps({'summary': manifest['summary'], 'verification': manifest['verification']}, ensure_ascii=False, indent=2))
