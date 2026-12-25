import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { loadConnectomeGraph } from './connectome_graph.js';

const $ = id => document.getElementById(id);
const DATA_URL = './data/connectome/malecns/visual_motor_graph.json';
const STAGE_COLORS = ['#e6c47e', '#69c6bb', '#76a9cf', '#b8a5c9', '#d98f79', '#e0b872', '#8db5c5'];
const PLAY_STEP_MS = 850;
const state = {
  queryId: null, routeId: null, selectedNode: null, edgeMetric: 'synapses',
  activeStep: -1, playing: false, playStarted: 0, showCandidates: true,
  showConnections: true, cameraMode: 'route',
};
let graph, scene, camera, renderer, controls, raycaster;
let center = [0, 0, 0], displayScale = 1;
let pointerDown = null, toastTimer, lastFrame = performance.now(), fps = 0;
const nodeViews = new Map(), nodeMeshes = [], connectionGroup = new THREE.Group();
const scratch = new THREE.Object3D();
const up = new THREE.Vector3(0, 1, 0);

function toast(text) {
  $('toast').textContent = text;
  $('toast').classList.add('show');
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => $('toast').classList.remove('show'), 2200);
}

function currentQuery() { return graph.query(state.queryId); }
function currentRoute() { return graph.route(state.queryId, state.routeId); }
function currentNodeSet() { return new Set(currentRoute().nodes); }

function setupRenderer() {
  scene = new THREE.Scene();
  scene.fog = new THREE.FogExp2(0x0a141c, 0.0017);
  camera = new THREE.PerspectiveCamera(38, 1, 0.1, 5000);
  renderer = new THREE.WebGLRenderer({ canvas: $('c3d'), antialias: true, alpha: true, powerPreference: 'high-performance' });
  renderer.setPixelRatio(Math.min(devicePixelRatio, 1.75));
  renderer.setClearColor(0x081019, 0);
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 1.12;
  controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.07;
  controls.minDistance = 12;
  controls.maxDistance = 1600;
  controls.autoRotateSpeed = 0.55;
  raycaster = new THREE.Raycaster();
  scene.add(new THREE.HemisphereLight(0xc9e5e5, 0x17242d, 1.55));
  const key = new THREE.DirectionalLight(0xffe1ac, 2.4);
  key.position.set(120, 180, 180);
  scene.add(key);
  const rim = new THREE.DirectionalLight(0x69bac8, 1.6);
  rim.position.set(-170, 40, -120);
  scene.add(rim);
  scene.add(connectionGroup);
  const grid = new THREE.GridHelper(420, 21, 0x29444e, 0x1d323d);
  grid.position.y = -125;
  grid.material.transparent = true;
  grid.material.opacity = 0.18;
  scene.add(grid);
  renderer.domElement.addEventListener('pointerdown', event => { pointerDown = { x: event.clientX, y: event.clientY }; });
  renderer.domElement.addEventListener('pointerup', event => {
    if (!pointerDown || Math.hypot(event.clientX - pointerDown.x, event.clientY - pointerDown.y) > 5) return;
    const rect = renderer.domElement.getBoundingClientRect();
    const pointer = new THREE.Vector2((event.clientX - rect.left) / rect.width * 2 - 1, -(event.clientY - rect.top) / rect.height * 2 + 1);
    raycaster.setFromCamera(pointer, camera);
    const hits = raycaster.intersectObjects(nodeMeshes.filter(mesh => mesh.parent.visible), false);
    if (hits.length) selectNode(hits[0].object.userData.nodeId, true);
  });
  renderer.domElement.addEventListener('webglcontextlost', event => {
    event.preventDefault();
    $('fatal').hidden = false;
    $('fatalText').textContent = 'WebGL 上下文已丢失，请重新载入；图数据未被替换。';
  });
  new ResizeObserver(resize).observe($('stage'));
  resize();
}

function resize() {
  if (!renderer) return;
  const width = $('stage').clientWidth, height = $('stage').clientHeight;
  renderer.setSize(width, height, false);
  camera.aspect = width / Math.max(height, 1);
  camera.updateProjectionMatrix();
}

function rawBounds() {
  const min = [Infinity, Infinity, Infinity], max = [-Infinity, -Infinity, -Infinity];
  for (const node of graph.nodes) {
    const item = graph.skeleton(node.id);
    if (!item) continue;
    const values = item.coordinates;
    for (let i = 0; i < values.length; i += 3) {
      for (let axis = 0; axis < 3; axis++) {
        min[axis] = Math.min(min[axis], values[i + axis]);
        max[axis] = Math.max(max[axis], values[i + axis]);
      }
    }
  }
  if (!Number.isFinite(min[0])) throw new Error('官方骨架资产没有可用坐标');
  return { min, max };
}

function displayPoint(x, y, z) {
  return new THREE.Vector3((x - center[0]) * displayScale, (z - center[2]) * displayScale, -(y - center[1]) * displayScale);
}

function makeMorphology(node) {
  const item = graph.skeleton(node.id);
  if (!item) return null;
  const raw = item.coordinates;
  const positions = new Float32Array(raw.length);
  const bounds = new THREE.Box3();
  for (let i = 0; i < raw.length; i += 3) {
    const point = displayPoint(raw[i], raw[i + 1], raw[i + 2]);
    positions[i] = point.x; positions[i + 1] = point.y; positions[i + 2] = point.z;
    bounds.expandByPoint(point);
  }
  const color = new THREE.Color(STAGE_COLORS[node.stage % STAGE_COLORS.length]);
  const group = new THREE.Group();
  group.name = `MaleCNS-${node.id}`;
  group.userData.nodeId = node.id;
  const material = new THREE.MeshStandardMaterial({
    color, roughness: 0.58, metalness: 0.02, transparent: true, opacity: 0.94,
    depthWrite: false, side: THREE.DoubleSide,
  });
  const segmentCount = positions.length / 6;
  const mesh = new THREE.InstancedMesh(new THREE.CylinderGeometry(1, 1, 1, 5, 1, true), material, segmentCount);
  const a = new THREE.Vector3(), b = new THREE.Vector3(), direction = new THREE.Vector3(), midpoint = new THREE.Vector3();
  const quaternion = new THREE.Quaternion();
  for (let index = 0; index < segmentCount; index++) {
    const offset = index * 6;
    a.set(positions[offset], positions[offset + 1], positions[offset + 2]);
    b.set(positions[offset + 3], positions[offset + 4], positions[offset + 5]);
    direction.subVectors(b, a);
    const length = direction.length();
    midpoint.addVectors(a, b).multiplyScalar(0.5);
    quaternion.setFromUnitVectors(up, length > 1e-8 ? direction.normalize() : up);
    const radius = Math.max(0.16, Math.min(0.38, length * 0.045));
    scratch.position.copy(midpoint);
    scratch.quaternion.copy(quaternion);
    scratch.scale.set(radius, Math.max(length, 1e-5), radius);
    scratch.updateMatrix();
    mesh.setMatrixAt(index, scratch.matrix);
  }
  mesh.instanceMatrix.needsUpdate = true;
  mesh.computeBoundingBox();
  mesh.computeBoundingSphere();
  mesh.userData.nodeId = node.id;
  group.add(mesh);
  nodeMeshes.push(mesh);
  const lineGeometry = new THREE.BufferGeometry();
  lineGeometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  const lineMaterial = new THREE.LineBasicMaterial({ color: color.clone().lerp(new THREE.Color('#e5f4ef'), 0.25), transparent: true, opacity: 0.32, depthWrite: false });
  group.add(new THREE.LineSegments(lineGeometry, lineMaterial));
  const root = node.soma_source_xyz ? displayPoint(...node.soma_source_xyz) : bounds.getCenter(new THREE.Vector3());
  const markerMaterial = new THREE.MeshBasicMaterial({ color, transparent: true, opacity: 0.95, depthWrite: false });
  const marker = new THREE.Mesh(new THREE.SphereGeometry(0.55, 12, 8), markerMaterial);
  marker.position.copy(root);
  group.add(marker);
  scene.add(group);
  const view = { group, mesh, lineMaterial, markerMaterial, material, bounds, root, color, baseRadius: 1 };
  nodeViews.set(node.id, view);
  return view;
}

function buildMorphologies() {
  const bounds = rawBounds();
  center = bounds.min.map((value, axis) => (value + bounds.max[axis]) / 2);
  const span = Math.max(...bounds.max.map((value, axis) => value - bounds.min[axis]));
  displayScale = 230 / Math.max(span, 1e-9);
  for (const node of graph.nodes) makeMorphology(node);
}

function clearConnections() {
  for (const child of [...connectionGroup.children]) {
    child.geometry?.dispose();
    if (Array.isArray(child.material)) child.material.forEach(material => material.dispose());
    else child.material?.dispose();
    connectionGroup.remove(child);
  }
}

function rebuildConnections() {
  clearConnections();
  if (!state.showConnections) return;
  for (const edge of graph.routeEdges(currentRoute())) {
    const source = nodeViews.get(edge.source), target = nodeViews.get(edge.target);
    if (!source || !target) continue;
    const start = source.root, end = target.root;
    const geometry = new THREE.BufferGeometry().setFromPoints([start, end]);
    const material = new THREE.LineDashedMaterial({ color: 0xdac182, dashSize: 2.4, gapSize: 1.8, transparent: true, opacity: 0.68, depthWrite: false });
    const line = new THREE.Line(geometry, material);
    line.computeLineDistances();
    line.userData.edgeId = edge.id;
    connectionGroup.add(line);
    const direction = end.clone().sub(start);
    if (direction.length() > 4) {
      const cone = new THREE.Mesh(new THREE.ConeGeometry(1.6, 4.2, 8), new THREE.MeshBasicMaterial({ color: 0xe3c981, transparent: true, opacity: 0.85, depthWrite: false }));
      cone.position.copy(end).addScaledVector(direction.normalize(), -3.2);
      cone.quaternion.setFromUnitVectors(up, direction);
      cone.userData.edgeId = edge.id;
      connectionGroup.add(cone);
    }
  }
}

function updateMorphologyVisibility() {
  const routeNodes = currentNodeSet();
  for (const [nodeId, view] of nodeViews) {
    const inRoute = routeNodes.has(nodeId);
    view.group.visible = inRoute || state.showCandidates;
    const selected = state.selectedNode === nodeId;
    const active = state.activeStep >= 0 && currentRoute().nodes[state.activeStep] === nodeId;
    view.material.opacity = inRoute ? (active || selected ? 1 : 0.88) : 0.075;
    view.lineMaterial.opacity = inRoute ? (active || selected ? 0.65 : 0.27) : 0.035;
    view.markerMaterial.opacity = inRoute ? 0.95 : 0.08;
    view.material.emissive.set(active ? 0x7a5620 : selected ? 0x174e50 : 0x000000);
    view.material.emissiveIntensity = active || selected ? 0.75 : 0;
    view.group.renderOrder = inRoute ? 2 : 1;
  }
  for (let index = 0; index < connectionGroup.children.length; index++) {
    const child = connectionGroup.children[index];
    if ('opacity' in child.material) child.material.opacity = state.activeStep < 0 ? 0.68 : (child.userData.edgeId === currentRoute().edges[state.activeStep - 1] ? 1 : 0.17);
  }
}

function boundsForNodes(nodeIds) {
  const box = new THREE.Box3();
  for (const id of nodeIds) {
    const view = nodeViews.get(id);
    if (view) box.union(view.bounds);
  }
  return box;
}

function fitNodes(nodeIds, cameraMode = 'route') {
  const box = boundsForNodes(nodeIds);
  if (box.isEmpty()) return;
  const centerPoint = box.getCenter(new THREE.Vector3());
  const size = box.getSize(new THREE.Vector3());
  const extent = Math.max(size.x, size.y, size.z, 20);
  const framing = cameraMode === 'route' ? 1.34 : cameraMode === 'all' ? 1.2 : 1.12;
  const distance = extent / (2 * Math.tan(THREE.MathUtils.degToRad(camera.fov / 2))) * framing;
  const direction = new THREE.Vector3(0.72, 0.48, 1).normalize();
  if (cameraMode === 'route') centerPoint.y -= size.y * 0.055;
  controls.target.copy(centerPoint);
  camera.position.copy(centerPoint).addScaledVector(direction, distance);
  camera.near = Math.max(0.1, distance / 1000);
  camera.far = Math.max(3000, distance * 8);
  camera.updateProjectionMatrix();
  controls.update();
  state.cameraMode = cameraMode;
}

function formatScore(value) {
  if (value === 0) return '0';
  if (value >= 0.001) return value.toFixed(4);
  return value.toExponential(2);
}

function populateQueries() {
  $('thresholdSelect').replaceChildren(...graph.queries.map(query => new Option(`≥ ${query.min_type_synapses} 个突触 · 至多 ${query.max_hops} 跳`, query.id)));
  state.queryId = graph.queries[0].id;
  state.routeId = graph.queries[0].routes[0].id;
  populateRoutes();
}

function populateRoutes() {
  const query = currentQuery();
  $('routeSelect').replaceChildren(...query.routes.map((route, index) => new Option(`${index + 1} · ${route.hops} 跳 · ${route.nodes.join(' → ')} · 分数 ${formatScore(route.score)}`, route.id)));
  if (!query.routes.some(route => route.id === state.routeId)) state.routeId = query.routes[0].id;
  $('routeSelect').value = state.routeId;
}

function updateRouteUI() {
  const route = currentRoute();
  $('routeSelect').value = route.id;
  $('routeDockTitle').textContent = `${route.nodes[0]} → ${route.nodes.at(-1)} · ${route.hops} 跳`;
  $('routeStats').innerHTML = `<div><b>${route.hops}</b><small>有向连接</small></div><div><b>${route.total_synapses.toLocaleString()}</b><small>沿路径突触合计</small></div><div><b>${formatScore(route.score)}</b><small>相对权重连乘</small></div>`;
  $('routeFormula').textContent = ` weakest edge = ${(route.min_relative_input * 100).toFixed(3)}% 的目标输入。分数是各条目标输入占比的乘积，只用于本查询内排序，不是信号传播概率。`;
  const fragments = [];
  route.nodes.forEach((nodeId, index) => {
    const node = graph.node(nodeId);
    const button = document.createElement('button');
    button.className = 'route-node';
    button.dataset.node = nodeId;
    button.dataset.active = String(index === state.activeStep);
    button.dataset.selected = String(state.selectedNode === nodeId);
    button.setAttribute('role', 'listitem');
    button.setAttribute('aria-label', `${node.label}，${node.cell_count} 个 Traced 细胞，查看证据`);
    button.innerHTML = `<b>${node.label}</b><small>${node.superclass || '未标注 superclass'} · ${node.cell_count} cells</small>`;
    button.addEventListener('click', () => selectNode(nodeId, true));
    fragments.push(button);
    if (index < route.edges.length) {
      const edge = graph.edgeMap.get(route.edges[index]);
      const holder = document.createElement('div');
      holder.className = 'route-edge';
      holder.dataset.active = String(state.activeStep > index);
      holder.innerHTML = `<span>${state.edgeMetric === 'synapses' ? edge.synapses.toLocaleString() + ' syn.' : (edge.relative_input * 100).toFixed(2) + '% input'}</span><i aria-hidden="true"></i>`;
      fragments.push(holder);
    }
  });
  $('routeTrack').replaceChildren(...fragments);
  updateMorphologyVisibility();
}

function setRoute(queryId, routeId, refit = true) {
  stopPlayback();
  state.queryId = queryId;
  state.routeId = routeId;
  state.selectedNode = null;
  $('nodeDrawer').hidden = true;
  $('openSelected').disabled = true;
  populateRoutes();
  updateRouteUI();
  rebuildConnections();
  if (refit) fitNodes(currentRoute().nodes);
}

function edgeEvidenceHTML(nodeId) {
  const route = currentRoute();
  const index = route.nodes.indexOf(nodeId);
  const edgeIds = [route.edges[index - 1], route.edges[index]].filter(Boolean);
  if (!edgeIds.length) return '';
  return `<h3>当前路径的逐边证据</h3>${edgeIds.map(id => {
    const edge = graph.edgeMap.get(id);
    const rows = edge.examples.map(example => `<tr><td>${example.pre_body_id} → ${example.post_body_id}</td><td>${example.synapses}</td></tr>`).join('');
    return `<div class="edge-direction">${edge.source} → ${edge.target} · ${edge.synapses.toLocaleString()} synapses · ${(edge.relative_input * 100).toFixed(3)}% target input</div><table><thead><tr><th>官方身体级连接示例</th><th>突触数</th></tr></thead><tbody>${rows}</tbody></table>`;
  }).join('')}`;
}

function selectNode(nodeId, open = true) {
  const node = graph.node(nodeId);
  state.selectedNode = nodeId;
  $('openSelected').disabled = false;
  if (open) {
    $('nodeDrawer').hidden = false;
    $('drawerTitle').textContent = node.label;
    const nt = node.neurotransmitter;
    $('drawerMeta').innerHTML = `<div><small>细胞类型</small><b>${node.id}</b></div><div><small>Traced 细胞数</small><b>${node.cell_count.toLocaleString()}</b></div><div><small>Superclass</small><b>${node.superclass || '未标注'}</b></div><div><small>代表 body ID</small><b>${node.representative_body_id ?? '无可用骨架'}</b></div><div><small>预测神经递质</small><b>${nt.predicted || '无数据'}</b></div><div><small>预测置信度</small><b>${nt.confidence == null ? '无数据' : Number(nt.confidence).toFixed(3)}</b></div>`;
    $('drawerEvidence').innerHTML = `<b>形态与连接：EM 重建数据派生</b><br>代表骨架：官方 SWC body ${node.representative_body_id}；源文件 SHA-256 已记录。<br>递质：${nt.ground_truth ? `原表 ground truth = ${nt.ground_truth}；` : ''}预测字段不当作实测递质。<br>路径角色：计算推断，不声称该类型在行为中必需或充分。`;
    $('edgeEvidence').innerHTML = edgeEvidenceHTML(nodeId);
    $('sourceLinks').innerHTML = node.representative_body_id == null ? '' : `<a href="https://storage.googleapis.com/flyem-male-cns/v1.0/segmentation/skeletons-malecns/skeletons-swc/${node.representative_body_id}.swc" target="_blank" rel="noopener">官方 SWC · ${node.representative_body_id} ↗</a><a href="https://neuprint.janelia.org/" target="_blank" rel="noopener">neuPrint 查询入口 ↗</a>`;
    $('drawerNote').textContent = '代表细胞按当前候选路径中的身体级连接量选择，只用于形态显示；聚合边使用全部符合阈值的 Traced 类型连接。三维虚线是节点间图关系，不是轴突或突触接触位置。';
  }
  updateRouteUI();
}

function stopPlayback() {
  state.playing = false;
  state.activeStep = -1;
  if ($('playRoute')) {
    $('playRoute').textContent = '播放路径回游';
    $('playRoute').setAttribute('aria-pressed', 'false');
  }
}

function pausePlayback() {
  state.playing = false;
  $('playRoute').textContent = '继续回游';
  $('playRoute').setAttribute('aria-pressed', 'false');
  updateRouteUI();
}

function startPlayback() {
  state.playing = true;
  state.activeStep = state.activeStep >= 0 ? state.activeStep : 0;
  state.playStarted = performance.now() - state.activeStep * PLAY_STEP_MS;
  $('playRoute').textContent = '暂停回游';
  $('playRoute').setAttribute('aria-pressed', 'true');
  updateRouteUI();
}

function tick(now) {
  const delta = now - lastFrame;
  lastFrame = now;
  fps = fps * 0.94 + (1000 / Math.max(delta, 1)) * 0.06;
  if (state.playing) {
    const elapsedStep = Math.floor((now - state.playStarted) / PLAY_STEP_MS);
    const route = currentRoute();
    if (elapsedStep >= route.nodes.length) {
      stopPlayback();
      updateRouteUI();
    } else if (elapsedStep !== state.activeStep) {
      state.activeStep = elapsedStep;
      updateRouteUI();
    }
  }
  controls.update();
  renderer.render(scene, camera);
  requestAnimationFrame(tick);
}

function setupUI() {
  document.querySelectorAll('[data-collapse]').forEach(button => button.addEventListener('click', () => {
    const body = $(button.dataset.collapse), collapsed = body.classList.toggle('collapsed');
    button.setAttribute('aria-expanded', String(!collapsed));
    button.lastElementChild.textContent = collapsed ? '+' : '−';
  }));
  $('thresholdSelect').addEventListener('change', event => {
    const query = graph.query(event.target.value);
    setRoute(query.id, query.routes[0].id);
  });
  $('routeSelect').addEventListener('change', event => setRoute(state.queryId, event.target.value, false));
  $('playRoute').addEventListener('click', () => state.playing ? pausePlayback() : startPlayback());
  $('resetRoute').addEventListener('click', () => { stopPlayback(); updateRouteUI(); toast('已停止回游并恢复路径颜色'); });
  document.querySelectorAll('[data-edge-metric]').forEach(button => button.addEventListener('click', () => {
    state.edgeMetric = button.dataset.edgeMetric;
    document.querySelectorAll('[data-edge-metric]').forEach(item => item.setAttribute('aria-pressed', String(item === button)));
    $('edgeMetricNote').textContent = state.edgeMetric === 'synapses'
      ? '边标签显示该来源类型到目标类型的聚合突触计数，不等同于功能强度。'
      : '边标签显示在阈值过滤后，该来源占目标类型总输入的比例；不是传播概率。';
    updateRouteUI();
  }));
  $('showCandidates').addEventListener('change', event => { state.showCandidates = event.target.checked; updateMorphologyVisibility(); });
  $('showConnections').addEventListener('change', event => { state.showConnections = event.target.checked; rebuildConnections(); });
  $('fitRoute').addEventListener('click', () => fitNodes(currentRoute().nodes));
  $('resetCamera').addEventListener('click', () => { fitNodes(graph.nodes.map(node => node.id), 'all'); toast('已恢复同一源坐标系中的候选回路全景'); });
  $('rotateView').addEventListener('click', event => {
    controls.autoRotate = !controls.autoRotate;
    event.currentTarget.setAttribute('aria-pressed', String(controls.autoRotate));
  });
  $('panelToggle').addEventListener('click', () => {
    const hidden = document.body.classList.toggle('panel-hidden');
    $('panelToggle').setAttribute('aria-pressed', String(!hidden));
    resize();
  });
  $('openSelected').disabled = true;
  $('openSelected').addEventListener('click', () => { if (state.selectedNode) selectNode(state.selectedNode, true); });
  $('closeDrawer').addEventListener('click', () => { $('nodeDrawer').hidden = true; });
  $('clearSelection').addEventListener('click', () => { state.selectedNode = null; $('nodeDrawer').hidden = true; $('openSelected').disabled = true; updateRouteUI(); });
  $('focusNode').addEventListener('click', () => { if (state.selectedNode) fitNodes([state.selectedNode], 'node'); });
  $('reloadBtn').addEventListener('click', () => location.reload());
  addEventListener('keydown', event => { if (event.key === 'Escape') $('nodeDrawer').hidden = true; });
}

async function init() {
  try {
    setupRenderer();
    setupUI();
    graph = await loadConnectomeGraph(DATA_URL);
    $('loadingText').textContent = '图数据与 SHA-256 已核验，正在构建真实三维骨架…';
    buildMorphologies();
    populateQueries();
    $('localNodeCount').textContent = graph.nodes.length.toLocaleString();
    $('localEdgeCount').textContent = graph.edges.length.toLocaleString();
    $('coordinateNote').textContent = `${graph.dataset.coordinate_space} · 统一显示缩放 ${displayScale.toExponential(3)} · 三维虚线非轴突`;
    updateRouteUI();
    rebuildConnections();
    fitNodes(currentRoute().nodes);
    $('loading').hidden = true;
    document.body.classList.add('connectome-ready');
    window.__connectomeReady = true;
    window.__connectomeApp = {
      graph, state, scene, camera, controls, renderer,
      setRoute, selectNode, fitNodes,
      report: () => ({
        ready: !!window.__connectomeReady,
        ...graph.report(), queryId: state.queryId, routeId: state.routeId,
        selectedNode: state.selectedNode, activeStep: state.activeStep, playing: state.playing,
        edgeMetric: state.edgeMetric, showCandidates: state.showCandidates, showConnections: state.showConnections,
        renderedTypes: [...nodeViews.values()].filter(view => view.group.visible).length,
        skeletonTypes: nodeViews.size,
        segmentInstances: nodeMeshes.reduce((sum, mesh) => sum + mesh.count, 0),
        drawCalls: renderer.info.render.calls, triangles: renderer.info.render.triangles,
        fps: Math.round(fps * 10) / 10, displayScale, displayCenter: center,
        cameraMode: state.cameraMode, errors: window.__errs,
      }),
    };
    requestAnimationFrame(tick);
  } catch (error) {
    console.error(error);
    $('loading').hidden = true;
    $('fatal').hidden = false;
    $('fatalText').textContent = String(error.message || error);
    window.__connectomeReady = false;
    window.__connectomeError = String(error.stack || error);
  }
}

init();
