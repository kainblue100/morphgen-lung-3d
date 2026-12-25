from __future__ import annotations

import hashlib
import json
import math
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import requests

ROOT = Path('/mnt/storage/bzhang/morphgen-brain')
SOURCE = ROOT / 'source_data/malecns_v1'
OUT = ROOT / 'docs/viewer/data/connectome/malecns'
SWC_DIR = SOURCE / 'skeletons'
OUT.mkdir(parents=True, exist_ok=True)
SWC_DIR.mkdir(parents=True, exist_ok=True)
SOURCE_TYPE = 'R1-R6'
TARGET_TYPE = 'DNg13'
THRESHOLDS = [20, 50, 100]
MAX_HOPS = 5
ROUTES_PER_QUERY = 6
EXAMPLES_PER_EDGE = 3
SWC_STRIDE = 10
SWC_BASE = 'https://storage.googleapis.com/flyem-male-cns/v1.0/segmentation/skeletons-malecns/skeletons-swc/'
ANNOTATION_FILE = 'body-annotations-male-cns-v1.0-minconf-0.5.feather'
NT_FILE = 'body-neurotransmitters-male-cns-v1.0.feather'
CONNECTION_FILE = 'connectome-weights-male-cns-v1.0-minconf-0.5-significant-only.feather'


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def finite_number(value):
    try:
        number = float(value)
        return number if math.isfinite(number) else None
    except (TypeError, ValueError):
        return None


def source_xyz(value):
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    try:
        if isinstance(value, str):
            value = json.loads(value)
        array = np.asarray(value, dtype=float).reshape(-1)
        if len(array) >= 3 and np.isfinite(array[:3]).all():
            return [float(x) for x in array[:3]]
    except (TypeError, ValueError, json.JSONDecodeError):
        pass
    return None


def parse_swc(path: Path):
    rows = np.loadtxt(path)
    if rows.ndim != 2 or rows.shape[1] < 7:
        raise ValueError(f'Invalid SWC: {path}')
    ids = rows[:, 0].astype(np.int64)
    parents = rows[:, 6].astype(np.int64)
    coords = {int(node): rows[index, 2:5].astype(float) for index, node in enumerate(ids)}
    adjacency = {int(node): set() for node in ids}
    roots = []
    for node, parent in zip(ids, parents):
        node, parent = int(node), int(parent)
        if parent > 0 and parent in adjacency:
            adjacency[node].add(parent)
            adjacency[parent].add(node)
        else:
            roots.append(node)
    important = {node for node, neighbors in adjacency.items() if len(neighbors) != 2}
    important.update(roots)
    visited = set()
    segments = []
    for start in sorted(important):
        for neighbor in sorted(adjacency[start]):
            edge = tuple(sorted((start, neighbor)))
            if edge in visited:
                continue
            chain = [start]
            previous, current = start, neighbor
            while True:
                chain.append(current)
                visited.add(tuple(sorted((previous, current))))
                if current in important:
                    break
                following = [node for node in adjacency[current] if node != previous]
                if not following:
                    break
                previous, current = current, following[0]
            sampled = chain[::SWC_STRIDE]
            if sampled[-1] != chain[-1]:
                sampled.append(chain[-1])
            for a, b in zip(sampled, sampled[1:]):
                segments.extend([*coords[a], *coords[b]])
    if not segments:
        raise ValueError(f'SWC has no segment pairs: {path}')
    array = np.asarray(segments, dtype='<f4')
    if not np.isfinite(array).all() or len(array) % 6:
        raise ValueError(f'Invalid segment coordinates: {path}')
    return array, coords, {
        'source_nodes': int(len(ids)),
        'source_roots': [int(x) for x in roots],
        'retained_segment_pairs': int(len(array) // 6),
        'simplification_stride': SWC_STRIDE,
        'roots_branches_leaves_preserved': True,
    }


def download_representative(node_type: str, candidate_bodies: list[int]):
    errors = []
    for rank, body in enumerate(candidate_bodies[:30], start=1):
        path = SWC_DIR / f'{body}.swc'
        if not path.exists():
            for attempt in range(1, 6):
                try:
                    response = requests.get(SWC_BASE + f'{body}.swc', timeout=(30, 120))
                    if response.status_code == 404:
                        errors.append(f'{body}: HTTP 404')
                        break
                    response.raise_for_status()
                    path.write_bytes(response.content)
                    break
                except Exception as exc:
                    if attempt == 5:
                        errors.append(f'{body}: {exc}')
                    else:
                        time.sleep(attempt * 3)
        if path.exists():
            raw = path.read_bytes()
            array, coords, swc_meta = parse_swc(path)
            return {
                'type': node_type, 'body_id': int(body), 'selection_rank': rank,
                'path': path, 'sha256': sha256_bytes(raw), 'bytes': len(raw),
                'array': array, 'coords': coords, 'swc_meta': swc_meta,
            }
    raise RuntimeError(f'No official SWC for {node_type}: {errors}')


started = time.time()
print('READ official annotations, neurotransmitters and connection table', flush=True)
annotations = pd.read_feather(SOURCE / ANNOTATION_FILE)
nt = pd.read_feather(SOURCE / NT_FILE)
connections = pd.read_feather(SOURCE / CONNECTION_FILE)
expected_columns = {'body_pre', 'body_post', 'weight', 'type_pre', 'type_post'}
if not expected_columns.issubset(connections.columns):
    raise RuntimeError(f'Unexpected connection schema: {list(connections.columns)}')
traced = annotations[(annotations['status'] == 'Traced') & annotations['type'].notna()].copy()
traced['bodyId'] = traced['bodyId'].astype(np.int64)
traced_ids = set(traced['bodyId'])
source_rows = len(connections)
connections = connections[connections['body_pre'].isin(traced_ids) & connections['body_post'].isin(traced_ids)
                          & connections['type_pre'].notna() & connections['type_post'].notna()].copy()
connections['weight'] = connections['weight'].astype(np.int64)
print(f'FILTER Traced typed connections: {len(connections)}/{source_rows}', flush=True)
type_edges = connections.groupby(['type_pre', 'type_post'], sort=True, observed=True)['weight'].sum().reset_index()
print(f'TYPE_EDGES {len(type_edges)}', flush=True)

query_records = []
query_edges = {}
selected_pairs = set()
route_membership = defaultdict(list)
for threshold in THRESHOLDS:
    filtered = type_edges[type_edges['weight'] >= threshold].copy()
    target_totals = filtered.groupby('type_post')['weight'].sum()
    filtered['relative_input'] = filtered.apply(
        lambda row: row['weight'] / target_totals.loc[row['type_post']], axis=1)
    graph = nx.DiGraph()
    for row in filtered.itertuples(index=False):
        relative = float(row.relative_input)
        graph.add_edge(row.type_pre, row.type_post, synapses=int(row.weight),
                       relative_input=relative, cost=-math.log(relative))
    def bounded_simple_paths():
        import heapq
        heap = [(0.0, 0, [SOURCE_TYPE])]
        serial = 0
        while heap:
            cost, _, path = heapq.heappop(heap)
            node = path[-1]
            if node == TARGET_TYPE and len(path) > 1:
                yield path
                continue
            if len(path) - 1 >= MAX_HOPS:
                continue
            neighbors = sorted(graph[node].items(), key=lambda item: (item[1]['cost'], item[0]))
            for neighbor, data in neighbors:
                if neighbor in path:
                    continue
                serial += 1
                heapq.heappush(heap, (cost + float(data['cost']), serial, path + [neighbor]))
    paths = list(islice(bounded_simple_paths(), ROUTES_PER_QUERY))
    if not paths:
        raise RuntimeError(f'No R1-R6 to DNg13 path at threshold {threshold}; refusing to fabricate one')
    query_id = f'min_synapses_{threshold}'
    routes = []
    for rank, nodes in enumerate(paths, start=1):
        if len(nodes) - 1 > MAX_HOPS:
            raise RuntimeError('NetworkX returned a route above max_hops')
        edge_ids, relatives, synapses = [], [], []
        for index, (pre, post) in enumerate(zip(nodes, nodes[1:])):
            data = graph[pre][post]
            edge_id = f'{query_id}:{pre}->{post}'
            edge_ids.append(edge_id)
            relatives.append(float(data['relative_input']))
            synapses.append(int(data['synapses']))
            selected_pairs.add((pre, post))
            query_edges[edge_id] = {
                'id': edge_id, 'source': pre, 'target': post,
                'synapses': int(data['synapses']), 'relative_input': float(data['relative_input']),
                'query_id': query_id, 'examples': [],
            }
        score = math.prod(relatives)
        route = {
            'id': f'q{threshold}_r{rank}', 'nodes': nodes, 'edges': edge_ids,
            'hops': len(edge_ids), 'total_synapses': int(sum(synapses)),
            'min_relative_input': float(min(relatives)), 'score': float(score),
        }
        routes.append(route)
        for position, node in enumerate(nodes):
            route_membership[node].append(position)
    query_records.append({'id': query_id, 'min_type_synapses': threshold, 'max_hops': MAX_HOPS, 'routes': routes})
    print(f'QUERY {query_id} routes={len(routes)} hops={[r["hops"] for r in routes]}', flush=True)

selected_types = sorted(route_membership)
print(f'SELECTED types={len(selected_types)} pairs={len(selected_pairs)}', flush=True)
pair_index = pd.MultiIndex.from_frame(connections[['type_pre', 'type_post']])
selected_body = connections[pair_index.isin(selected_pairs)]
body_edges = selected_body.groupby(['type_pre', 'type_post', 'body_pre', 'body_post'], sort=False, observed=True)['weight'].sum().reset_index()
body_lookup = {}
body_scores = defaultdict(float)
examples_by_pair = defaultdict(list)
for row in body_edges.itertuples(index=False):
    pair = (row.type_pre, row.type_post)
    weight = int(row.weight)
    pre, post = int(row.body_pre), int(row.body_post)
    body_lookup[(pair[0], pair[1], pre, post)] = weight
    examples_by_pair[pair].append({'pre_body_id': pre, 'post_body_id': post, 'synapses': weight})
    body_scores[pre] += weight
    body_scores[post] += weight
for pair, examples in examples_by_pair.items():
    examples.sort(key=lambda item: (-item['synapses'], item['pre_body_id'], item['post_body_id']))
    examples_by_pair[pair] = examples[:EXAMPLES_PER_EDGE]
for edge in query_edges.values():
    edge['examples'] = examples_by_pair[(edge['source'], edge['target'])]

traced_by_type = {node_type: sorted(map(int, group['bodyId'])) for node_type, group in traced.groupby('type')}
candidates = {}
for node_type in selected_types:
    bodies = traced_by_type.get(node_type, [])
    if not bodies:
        raise RuntimeError(f'No Traced bodies for selected type {node_type}')
    candidates[node_type] = sorted(bodies, key=lambda body: (-body_scores[body], body))
print('DOWNLOAD representative official SWC skeletons', flush=True)
with ThreadPoolExecutor(max_workers=8) as pool:
    skeleton_results = list(pool.map(lambda item: download_representative(*item), candidates.items()))
skeleton_by_type = {result['type']: result for result in skeleton_results}

nt_by_type = {node_type: group for node_type, group in nt.groupby('cell_type')}
annotation_by_body = traced.set_index('bodyId')
binary = bytearray()
nodes = []
for node_type in sorted(selected_types, key=lambda value: (min(route_membership[value]), value)):
    result = skeleton_by_type[node_type]
    body = result['body_id']
    annotation = annotation_by_body.loc[body]
    if isinstance(annotation, pd.DataFrame):
        annotation = annotation.iloc[0]
    array = result['array']
    offset = len(binary) // 4
    binary.extend(array.tobytes())
    group = nt_by_type.get(node_type)
    predicted = confidence = ground_truth = None
    ground_truth_values = []
    if group is not None and len(group):
        predicted = group['celltype_predicted_nt'].dropna().iloc[0] if group['celltype_predicted_nt'].notna().any() else None
        confidence = finite_number(group['celltype_predicted_nt_confidence'].dropna().iloc[0]) if group['celltype_predicted_nt_confidence'].notna().any() else None
        ground_truth_values = sorted(map(str, group['ground_truth'].dropna().unique()))
        if len(ground_truth_values) == 1:
            ground_truth = ground_truth_values[0]
    xyz = source_xyz(annotation.get('somaLocation'))
    if xyz is None:
        root = result['swc_meta']['source_roots'][0]
        xyz = [float(x) for x in result['coords'][root]]
    nodes.append({
        'id': node_type, 'label': node_type, 'stage': int(min(route_membership[node_type])),
        'superclass': str(annotation['superclass']) if pd.notna(annotation.get('superclass')) else None,
        'cell_count': int(len(traced_by_type[node_type])),
        'representative_body_id': int(body),
        'soma_source_xyz': xyz,
        'neurotransmitter': {
            'predicted': predicted, 'confidence': confidence, 'ground_truth': ground_truth,
            'ground_truth_values': ground_truth_values,
            'field': 'celltype_predicted_nt / celltype_predicted_nt_confidence',
        },
        'representative_selection': {
            'rule': 'maximum summed body-level weight on all selected route pairs; bodyId breaks ties',
            'connection_weight': float(body_scores[body]),
            'rank_among_traced_type_bodies': result['selection_rank'],
        },
        'skeletons': [{
            'body_id': int(body), 'offset_floats': int(offset), 'float_count': int(len(array)),
            'source_sha256': result['sha256'], 'source_bytes': result['bytes'],
            'source_url': SWC_BASE + f'{body}.swc', **result['swc_meta'],
        }],
    })

asset = {
    'file': 'visual_motor_skeletons.bin', 'bytes': len(binary),
    'sha256': sha256_bytes(bytes(binary)), 'dtype': '<f4', 'layout': 'segment_pairs_xyz',
}
payload = {
    'schema': 'morphgen.connectome-graph.v1',
    'dataset': {
        'id': 'male-cns:v1.0', 'species': 'Drosophila melanogaster', 'specimen': 'adult male',
        'coordinate_space': '官方 MaleCNS SWC 源坐标',
        'source': 'MaleCNS v1.0 official public flat-connectome and SWC',
        'license': 'CC-BY', 'paper_doi': '10.1016/j.cell.2026.08.015',
        'independent_specimen': True, 'human_coregistration': False,
    },
    'nodes': nodes, 'edges': list(query_edges.values()), 'queries': query_records,
    'assets': {'skeletons': asset},
    'semantics': {
        'edge': 'EM-derived directed type aggregate; query-specific target-input denominator',
        'route': 'computed structural candidate; not propagation probability or behavior prediction',
        'playback': 'deterministic graph traversal; not neural firing',
        'neurotransmitter': 'source-table type-level prediction; ground truth separately labeled',
    },
}

# Recompute every serialized edge against source aggregates and every route against its own query.
edge_examples_match = True
edge_aggregates_match = True
route_scores_match = True
for query in query_records:
    threshold = query['min_type_synapses']
    filtered = type_edges[type_edges['weight'] >= threshold]
    totals = filtered.groupby('type_post')['weight'].sum()
    for route in query['routes']:
        relatives = []
        for edge_id in route['edges']:
            edge = query_edges[edge_id]
            match = type_edges[(type_edges['type_pre'] == edge['source']) & (type_edges['type_post'] == edge['target'])]
            expected_weight = int(match['weight'].iloc[0])
            expected_relative = expected_weight / float(totals.loc[edge['target']])
            edge_aggregates_match &= edge['synapses'] == expected_weight and math.isclose(edge['relative_input'], expected_relative, rel_tol=1e-12)
            for example in edge['examples']:
                key = (edge['source'], edge['target'], example['pre_body_id'], example['post_body_id'])
                edge_examples_match &= body_lookup.get(key) == example['synapses']
            relatives.append(edge['relative_input'])
        route_scores_match &= math.isclose(route['score'], math.prod(relatives), rel_tol=1e-12)
        route_scores_match &= math.isclose(route['min_relative_input'], min(relatives), rel_tol=1e-12)
skeleton_hashes_match = all(
    sha256_bytes((SWC_DIR / f"{node['representative_body_id']}.swc").read_bytes()) == node['skeletons'][0]['source_sha256']
    for node in nodes)
if not (edge_examples_match and edge_aggregates_match and route_scores_match and skeleton_hashes_match):
    raise RuntimeError('Source-to-output validation failed')

(OUT / asset['file']).write_bytes(bytes(binary))
(OUT / 'visual_motor_graph.json').write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding='utf-8')
download_manifest = json.loads((SOURCE / 'download_manifest.json').read_text(encoding='utf-8'))
source_manifest = {
    'schema': 'morphgen.connectome-source.v1',
    'created_at_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
    'official_project': 'https://male-cns.janelia.org/',
    'official_download': 'https://male-cns.janelia.org/download/',
    'paper': {
        'citation': 'Berg et al., Cell (2026)',
        'title': 'Sexual dimorphism in the complete Drosophila male central nervous system connectome',
        'doi': '10.1016/j.cell.2026.08.015',
    },
    'source_download': download_manifest,
    'source_shapes': {
        'annotations': list(pd.read_feather(SOURCE / ANNOTATION_FILE).shape),
        'neurotransmitters': list(nt.shape), 'connections': [source_rows, 5],
    },
    'processing': {
        'body_filter': 'annotations status == Traced; both body_pre and body_post must be Traced; type_pre/type_post non-null',
        'traced_typed_body_edges': int(len(connections)),
        'type_aggregation': 'sum weight by (type_pre,type_post) before thresholding',
        'thresholds': THRESHOLDS,
        'relative_input': 'edge weight / all threshold-filtered input weight to target type in the same query',
        'route_cost': '-log(relative_input)',
        'route_search': 'deterministic best-first simple directed path enumeration on a NetworkX DiGraph; cutoff five hops; first six',
        'max_hops': MAX_HOPS, 'routes_per_query': ROUTES_PER_QUERY,
        'score': 'product of relative_input; structural ranking only, not probability',
        'representative_body': 'largest summed body-level weight across all selected route pairs; bodyId tie break',
        'body_examples_per_edge': EXAMPLES_PER_EDGE,
        'swc_simplification': 'preserve roots/branches/leaves; retain every tenth chain node and final node; segment pairs',
        'physical_units': 'not independently calibrated; source SWC coordinates retained',
        'random_edges_or_activity': False,
    },
    'outputs': {
        'graph': 'visual_motor_graph.json', 'skeleton_binary': asset,
        'types': len(nodes), 'query_edge_instances': len(query_edges),
        'unique_type_pairs': len(selected_pairs),
        'routes': sum(len(query['routes']) for query in query_records),
        'route_summary': {query['id']: [{'id': route['id'], 'nodes': route['nodes'], 'hops': route['hops'],
                                        'score': route['score']} for route in query['routes']] for query in query_records},
    },
    'validation': {
        'edge_examples_match_source': bool(edge_examples_match),
        'type_aggregates_and_relative_inputs_match_source': bool(edge_aggregates_match),
        'route_scores_recomputed': bool(route_scores_match),
        'skeleton_hashes_match': bool(skeleton_hashes_match),
        'all_route_endpoints': f'{SOURCE_TYPE} to {TARGET_TYPE}',
    },
    'limitations': [
        'Independent adult male Drosophila specimen; not human brain and not cross-species registration.',
        'Edges derive from EM reconstruction and synapse detection, not functional connectivity.',
        'Neurotransmitter values are source-table predictions unless ground_truth is explicitly listed.',
        'Representative SWC morphologies are selected traced bodies; aggregate edges use type-level connections.',
        'Three-dimensional dashed lines indicate graph relations, not axons or synapse locations.',
        'Path playback is not electrophysiology, neural firing, behavior, necessity or sufficiency.',
        'SWC physical scale was not independently calibrated in this project.',
    ],
}
(OUT / 'source_manifest.json').write_text(json.dumps(source_manifest, ensure_ascii=False, indent=2), encoding='utf-8')
credits = '''# MaleCNS visual–motor connectome validation\n\n## Data attribution\n\nMaleCNS v1.0, adult male *Drosophila melanogaster*. Source data: FlyEM / HHMI Janelia, University of Cambridge, MRC Laboratory of Molecular Biology, Google Research, and the MaleCNS contributors. The official download page labels the dataset **CC-BY**.\n\n- Project: https://male-cns.janelia.org/\n- Official downloads: https://male-cns.janelia.org/download/\n- Paper: Berg et al., *Cell* (2026), “Sexual dimorphism in the complete Drosophila male central nervous system connectome.” https://doi.org/10.1016/j.cell.2026.08.015\n- Official SWC files: FlyEM / NeuTu skeleton export, MaleCNS v1.0.\n\nThis directory contains a small derived type-level R1–R6 → DNg13 graph and representative SWC segment pairs, not the full MaleCNS release. Original file URLs, byte counts, SHA-256 values, processing parameters and representative body IDs are in `source_manifest.json` and `visual_motor_graph.json`.\n\n## Interpretation\n\nConnections are derived from EM reconstruction and synapse detection. Paths are deterministic structural queries, not functional or causal routes. Predicted neurotransmitters and confidence values are retained as source-table predictions. This independent fly specimen is not registered to a human brain. Playback is not neural firing or behavior prediction.\n\n## Implementation\n\nGraph construction was recomputed from the three official public Feather tables with pandas and NetworkX. No third-party derived edge JSON or random edges were substituted. The reusable browser reader implements `morphgen.connectome-graph.v1`.\n'''
(OUT / 'CREDITS.md').write_text(credits, encoding='utf-8')
summary = {
    'status': 'COMPLETE', 'elapsed_seconds': round(time.time() - started, 2),
    'types': len(nodes), 'query_edge_instances': len(query_edges), 'unique_type_pairs': len(selected_pairs),
    'queries': len(query_records), 'routes': sum(len(q['routes']) for q in query_records),
    'skeleton_bytes': len(binary), 'skeleton_sha256': asset['sha256'],
    'output': str(OUT), 'validation': source_manifest['validation'],
}
print('BUILD_SUMMARY ' + json.dumps(summary, ensure_ascii=False), flush=True)
