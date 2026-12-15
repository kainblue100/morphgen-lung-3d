"""Build auditable same-specimen, same-slice HT206B1 geometric adjacency.

Run on the authorized server. Nodes are references to the integrated cell rows;
no coordinates, expression values, slice positions, or cell types are invented.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', type=Path, default=Path('/mnt/storage/bzhang/morphgen/runs/breast_integration/preview/data/breast/integrated'))
    parser.add_argument('--inspect', action='store_true', help='Only report source geometry and nearest-neighbour diagnostics.')
    parser.add_argument('--seed', type=int, default=20261215)
    parser.add_argument('--roi-radius-um', type=float, default=450.0)
    parser.add_argument('--edge-radius-um', type=float, default=35.0)
    parser.add_argument('--max-display-nodes', type=int, default=1800)
    parser.add_argument('--slice-z-tolerance-um', type=float, default=1.0)
    return parser.parse_args()


def unique_edges(tree, count, k, radius):
    distances, neighbours = tree.query(tree.data, k=min(k + 1, count), distance_upper_bound=radius)
    edges = set()
    lengths = []
    for source in range(count):
        for distance, target in zip(distances[source, 1:], neighbours[source, 1:]):
            if target >= count or not np.isfinite(distance):
                continue
            a, b = sorted((source, int(target)))
            if a != b:
                edges.add((a, b))
                lengths.append(float(distance))
    return sorted(edges), np.asarray(lengths, dtype=np.float64)


def main():
    args = parse_args()
    data = args.data.resolve()
    manifest = json.loads((data / 'manifest.json').read_text())
    with gzip.open(data / manifest['roi']['cell_file'], 'rb') as handle:
        raw = handle.read()
    cells = np.frombuffer(raw, dtype=np.float32).reshape(-1, 6)
    n_cells = manifest['roi']['n_cells']
    if cells.shape != (n_cells, 6) or not np.isfinite(cells).all():
        raise ValueError(f'Invalid integrated cell buffer: {cells.shape}')
    types = manifest['roi']['types']
    z_levels = np.asarray([record['z_um'] for record in manifest['roi']['slices']], dtype=np.float64)
    slice_ids = np.abs(cells[:, 2, None] - z_levels[None, :]).argmin(axis=1)
    assignment_error = np.abs(cells[:, 2] - z_levels[slice_ids])
    tumour_id = types.index('Tumor_luminal')
    immune_ids = [i for i, name in enumerate(types) if name in {'T_cell', 'B_cell', 'Myeloid', 'Mast', 'Plasma'}]
    tree = cKDTree(cells[:, :2])
    nearest_distance, _ = tree.query(cells[:, :2], k=2)
    diagnostics = {
        'cells': n_cells,
        'types': types,
        'slice_counts': {str(i): int((slice_ids == i).sum()) for i in range(len(z_levels))},
        'slice_assignment_max_abs_um': float(assignment_error.max()),
        'slice_assignment_p99_abs_um': float(np.quantile(assignment_error, .99)),
        'nearest_xy_um': {q: float(np.quantile(nearest_distance[:, 1], float(q))) for q in ('0.5', '0.9', '0.99')},
    }
    print(json.dumps(diagnostics, ensure_ascii=False, indent=2))
    if args.inspect:
        return

    rng = np.random.default_rng(args.seed)
    output = {
        'schema_version': 'breast-ht206-slice-adjacency-1.0',
        'status': 'inferred_geometric_adjacency_not_measured_junctions',
        'specimen_id': manifest['roi']['specimen_id'],
        'coordinate_space': 'ht206_registered_um',
        'source_file': manifest['roi']['cell_file'],
        'source_sha256': hashlib.sha256(raw).hexdigest(),
        'source_rows': n_cells,
        'slice_assignment': f'Nearest manifest slice Z, restricted to ±{args.slice_z_tolerance_um:g} µm; source rows and reconstructed Z remain unchanged.',
        'slice_assignment_max_abs_um': float(assignment_error.max()),
        'slice_z_tolerance_um': args.slice_z_tolerance_um,
        'slice_z_status': manifest['roi']['slice_z_status'],
        'roi_selection': f'Preferred Tumor_luminal centroid (Proliferating fallback only when no tumour cell exists in the Z neighbourhood) with the most all-type cells within {args.roi_radius_um:g} µm; anchor type is recorded per slice.',
        'roi_radius_um': args.roi_radius_um,
        'k_nearest': 6,
        'edge_radius_um': args.edge_radius_um,
        'display_sampling': f'Deterministic seed {args.seed}; at most {args.max_display_nodes} ROI cells per slice; display edges recomputed only within the selected same-slice nodes.',
        'limitations': [
            'Edges are same-slice-neighbourhood kNN geometric hypotheses, not measured membrane junctions, vessels, ducts, clones, or signalling.',
            'No edge crosses a declared Z neighbourhood or specimen; graph coordinates are read from the integrated HT206B1 cell rows.',
            'Full-ROI statistics and display-graph statistics are reported separately; neither is a measured biological connectivity rate.',
            'DeepSpatial cell types and reconstructed positions are inferred evidence, not direct cell-segmentation ground truth.',
            'Slices without Tumor_luminal cells use a Proliferating anchor and must not be described as tumour-enriched ROIs.',
        ],
        'slices': [],
    }
    proliferating_id = types.index('Proliferating')
    for slice_id, z_um in enumerate(z_levels):
        slice_indices = np.flatnonzero((slice_ids == slice_id) & (assignment_error <= args.slice_z_tolerance_um))
        xy = cells[slice_indices, :2]
        slice_tree = cKDTree(xy)
        local_tumour = np.flatnonzero(cells[slice_indices, 5].astype(np.int32) == tumour_id)
        anchor_type = 'Tumor_luminal'
        if not len(local_tumour):
            local_tumour = np.flatnonzero(cells[slice_indices, 5].astype(np.int32) == proliferating_id)
            anchor_type = 'Proliferating'
        if not len(local_tumour):
            raise ValueError(f'Slice {slice_id} has neither Tumor_luminal nor Proliferating cells within the Z tolerance')
        counts = slice_tree.query_ball_point(xy[local_tumour], r=args.roi_radius_um, return_length=True)
        centre_local = int(local_tumour[int(np.argmax(counts))])
        roi_local = np.asarray(slice_tree.query_ball_point(xy[centre_local], r=args.roi_radius_um), dtype=np.int64)
        roi_global = slice_indices[roi_local]
        roi_xy = cells[roi_global, :2]
        roi_tree = cKDTree(roi_xy)
        full_edges, full_lengths = unique_edges(roi_tree, len(roi_global), 6, args.edge_radius_um)
        degrees = np.zeros(len(roi_global), dtype=np.int32)
        for a, b in full_edges:
            degrees[a] += 1
            degrees[b] += 1
        if len(roi_global) > args.max_display_nodes:
            chosen = np.sort(rng.choice(len(roi_global), size=args.max_display_nodes, replace=False))
        else:
            chosen = np.arange(len(roi_global))
        display_global = roi_global[chosen]
        display_tree = cKDTree(cells[display_global, :2])
        display_edges, display_lengths = unique_edges(display_tree, len(display_global), 6, args.edge_radius_um)
        type_ids = cells[roi_global, 5].astype(np.int32)
        tumour_mask = type_ids == tumour_id
        immune_mask = np.isin(type_ids, immune_ids)
        tumour_immune_edges = 0
        for a, b in full_edges:
            if (tumour_mask[a] and immune_mask[b]) or (immune_mask[a] and tumour_mask[b]):
                tumour_immune_edges += 1
        record = {
            'slice_id': slice_id,
            'z_um': float(z_um),
            'anchor_type': anchor_type,
            'centre_source_index': int(slice_indices[centre_local]),
            'n_cells_slice': int(len(slice_indices)),
            'n_cells_roi': int(len(roi_global)),
            'n_tumour_cells_roi': int(tumour_mask.sum()),
            'n_immune_cells_roi': int(immune_mask.sum()),
            'n_full_edges': len(full_edges),
            'n_tumour_immune_full_edges': tumour_immune_edges,
            'mean_degree_full_roi': float(degrees.mean()),
            'median_degree_full_roi': float(np.median(degrees)),
            'full_edge_length_um_median': float(np.median(full_lengths)) if len(full_lengths) else None,
            'n_display_nodes': int(len(display_global)),
            'n_display_edges': len(display_edges),
            'display_edge_length_um_median': float(np.median(display_lengths)) if len(display_lengths) else None,
            'nodes': [int(i) for i in display_global],
            'edges': [[int(a), int(b)] for a, b in display_edges],
        }
        if max(record['nodes'], default=-1) >= n_cells or min(record['nodes'], default=0) < 0:
            raise AssertionError('Display node source index out of range')
        if any(a >= len(display_global) or b >= len(display_global) for a, b in display_edges):
            raise AssertionError('Display edge local index out of range')
        output['slices'].append(record)
        print(json.dumps({k: v for k, v in record.items() if k not in {'nodes', 'edges'}}, ensure_ascii=False))
    destination = data / 'ht206_connectivity.json'
    destination.write_text(json.dumps(output, ensure_ascii=False, separators=(',', ':')))
    print(json.dumps({'output': str(destination), 'bytes': destination.stat().st_size, 'slices': len(output['slices'])}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
