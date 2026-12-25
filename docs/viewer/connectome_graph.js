export const CONNECTOME_SCHEMA = 'morphgen.connectome-graph.v1';

const finite = value => Number.isFinite(value);

async function sha256(buffer) {
  const digest = await crypto.subtle.digest('SHA-256', buffer);
  return Array.from(new Uint8Array(digest), value => value.toString(16).padStart(2, '0')).join('');
}

export class ConnectomeGraph {
  constructor(payload, skeletonBuffer = null) {
    if (payload.schema !== CONNECTOME_SCHEMA) throw new Error(`不支持的图数据 schema：${payload.schema}`);
    for (const key of ['dataset', 'nodes', 'edges', 'queries', 'assets']) {
      if (!(key in payload)) throw new Error(`图数据缺少字段：${key}`);
    }
    this.payload = payload;
    this.dataset = payload.dataset;
    this.nodes = payload.nodes;
    this.edges = payload.edges;
    this.queries = payload.queries;
    this.nodeMap = new Map(this.nodes.map(node => [node.id, node]));
    this.edgeMap = new Map(this.edges.map(edge => [edge.id, edge]));
    if (this.nodeMap.size !== this.nodes.length || this.edgeMap.size !== this.edges.length) throw new Error('节点或边 ID 重复');
    for (const edge of this.edges) {
      if (!this.nodeMap.has(edge.source) || !this.nodeMap.has(edge.target)) throw new Error(`边 ${edge.id} 的端点不存在`);
      if (!finite(edge.synapses) || edge.synapses < 0 || !finite(edge.relative_input) || edge.relative_input < 0) {
        throw new Error(`边 ${edge.id} 的权重无效`);
      }
    }
    for (const query of this.queries) {
      if (!Array.isArray(query.routes) || !query.routes.length) throw new Error(`查询 ${query.id} 没有路径`);
      for (const route of query.routes) {
        if (!Array.isArray(route.nodes) || route.nodes.length < 2 || route.nodes.length - 1 > query.max_hops
          || !Array.isArray(route.edges) || route.edges.length !== route.nodes.length - 1) {
          throw new Error(`路径 ${route.id} 的跳数或边数无效`);
        }
        for (const nodeId of route.nodes) if (!this.nodeMap.has(nodeId)) throw new Error(`路径 ${route.id} 含未知节点 ${nodeId}`);
        for (let index = 0; index < route.edges.length; index++) {
          const edgeId = route.edges[index], edge = this.edgeMap.get(edgeId);
          if (!edge) throw new Error(`路径 ${route.id} 含未知边 ${edgeId}`);
          if (edge.source !== route.nodes[index] || edge.target !== route.nodes[index + 1]) {
            throw new Error(`路径 ${route.id} 的边 ${edgeId} 与节点方向不连续`);
          }
        }
      }
    }
    this.skeletonBuffer = skeletonBuffer;
    this.skeletonSegments = skeletonBuffer ? new Float32Array(skeletonBuffer) : null;
    if (skeletonBuffer) this.validateSkeletonLayout();
  }

  validateSkeletonLayout() {
    const asset = this.payload.assets.skeletons;
    if (!this.skeletonBuffer || !asset) return;
    if (this.skeletonBuffer.byteLength !== asset.bytes) throw new Error('骨架二进制长度与清单不一致');
    const floats = this.skeletonSegments.length;
    for (const node of this.nodes) {
      for (const skeleton of node.skeletons || []) {
        if (!Number.isInteger(skeleton.offset_floats) || !Number.isInteger(skeleton.float_count)
          || skeleton.offset_floats < 0 || skeleton.float_count <= 0
          || skeleton.offset_floats + skeleton.float_count > floats
          || skeleton.float_count % 6 !== 0) {
          throw new Error(`节点 ${node.id} 的骨架范围无效`);
        }
      }
    }
  }

  query(id) {
    const result = this.queries.find(item => item.id === id);
    if (!result) throw new Error(`未知查询：${id}`);
    return result;
  }

  route(queryId, routeId) {
    const result = this.query(queryId).routes.find(item => item.id === routeId);
    if (!result) throw new Error(`未知路径：${routeId}`);
    return result;
  }

  routeEdges(route) {
    return route.edges.map(id => this.edgeMap.get(id));
  }

  node(id) {
    const result = this.nodeMap.get(id);
    if (!result) throw new Error(`未知节点：${id}`);
    return result;
  }

  skeleton(nodeId) {
    const node = this.node(nodeId);
    const layout = node.skeletons?.[0];
    if (!layout || !this.skeletonSegments) return null;
    return {
      layout,
      coordinates: this.skeletonSegments.subarray(layout.offset_floats, layout.offset_floats + layout.float_count),
    };
  }

  report() {
    return {
      schema: this.payload.schema,
      dataset: this.dataset.id,
      species: this.dataset.species,
      specimen: this.dataset.specimen,
      nodes: this.nodes.length,
      edges: this.edges.length,
      queries: this.queries.length,
      routes: this.queries.reduce((sum, query) => sum + query.routes.length, 0),
      skeletonBytes: this.skeletonBuffer?.byteLength || 0,
      coordinateSpace: this.dataset.coordinate_space,
    };
  }
}

export async function loadConnectomeGraph(manifestUrl) {
  const resolvedManifestUrl = new URL(manifestUrl, window.location.href);
  const response = await fetch(resolvedManifestUrl);
  if (!response.ok) throw new Error(`图清单 HTTP ${response.status}`);
  const payload = await response.json();
  let skeletonBuffer = null;
  if (payload.assets?.skeletons) {
    const asset = payload.assets.skeletons;
    const binaryUrl = new URL(asset.file, response.url || resolvedManifestUrl);
    const binaryResponse = await fetch(binaryUrl);
    if (!binaryResponse.ok) throw new Error(`骨架资产 HTTP ${binaryResponse.status}`);
    skeletonBuffer = await binaryResponse.arrayBuffer();
    if (skeletonBuffer.byteLength !== asset.bytes) throw new Error('骨架资产下载不完整');
    const actual = await sha256(skeletonBuffer);
    if (actual !== asset.sha256) throw new Error('骨架资产 SHA-256 与清单不一致');
  }
  return new ConnectomeGraph(payload, skeletonBuffer);
}
