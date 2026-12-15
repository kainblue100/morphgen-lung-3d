import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { RoomEnvironment } from 'three/addons/environments/RoomEnvironment.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { RenderPass } from 'three/addons/postprocessing/RenderPass.js';
import { UnrealBloomPass } from 'three/addons/postprocessing/UnrealBloomPass.js';
import { OutputPass } from 'three/addons/postprocessing/OutputPass.js';

const $ = id => document.getElementById(id);
const params = new URLSearchParams(location.search);
const CASE = ['xenium', 'ht397', 'ht206', 'p29'].includes(params.get('case')) ? params.get('case') : 'xenium';
const STRIDE = [1, 2, 4, 8].includes(Number(params.get('stride'))) ? Number(params.get('stride')) : 1;
const INCLUDE_SYNTH = CASE === 'ht397' && params.get('synthetic') === '1';
const D = './data/breast/';
const V = 'breast-atlas-4';
const CFG = {
  xenium: { dir: '', meta: 'cells3d', z: 120, size: 3.5, title: 'Xenium 乳腺癌单细胞图谱', description: 'rep1 / rep2 共 286,532 个实测细胞。VALIS 对齐的两张相邻重复切片；原始细胞坐标、监督分型和 541 基因面板中的 30 个实测转录本。', badges: [['实测细胞', 'measured'], ['30 基因 UMI', 'measured'], ['Z 显示推断', 'inferred']] },
  ht397: { dir: 'ht397/', meta: 'cells3d_codex', z: 55, size: 4.5, title: 'HT397B1 连续切片工作台', description: '同标本 CODEX、H&E 与 Visium 连续切片。默认仅显示四个 CODEX 实测平面；H&E 为 U1 / U21 / U41 / U61，Z=0 / 100 / 200 / 300 µm。独立地标 TRE 尚未验证。', badges: [['CODEX 实测', 'measured'], ['H&E 分割', 'segmented'], ['微血管推断', 'inferred']] },
  ht206: { dir: 'ht206/', meta: 'cells3d', z: 95, size: 4.5, title: 'HT206B1 连续体积重建', description: 'DeepSpatial 重建对象、H&E 组织分割、血管与腺体网格。Z=0 / 10 / 20 / 30 µm 为现有清单记录，间距尚未独立核验。器官模式仅调整显示，不产生新的实测结构。', badges: [['DeepSpatial 重建', 'inferred'], ['H&E 分割', 'segmented'], ['Z 待独立核验', 'neutral']] },
  p29: { dir: 'p29/', meta: 'spots3d', z: 120, size: 3.5, title: 'P29 Visium 空间解卷积', description: '两个重复共 28,311 个实测 Visium spots，颜色表示主导解卷积细胞类型，不是单细胞分割。两层间距 10 µm 为假定值。', badges: [['实测 spots', 'measured'], ['解卷积标签', 'inferred'], ['假定层距', 'neutral']] },
}[CASE];
const IS_VOL = CASE === 'ht397' || CASE === 'ht206';
const IS_SPOT = CASE === 'p29';
const DATA = D + CFG.dir;

document.querySelectorAll('.case-tabs a').forEach(a => {
  const active = a.dataset.case === CASE;
  a.classList.toggle('active', active);
  if (active) a.setAttribute('aria-current', 'page');
});
$('strideSelect').value = String(STRIDE);
$('zStretch').value = CFG.z;
$('zValue').textContent = CFG.z;
$('cellSize').value = CFG.size;
$('cellSizeValue').textContent = CFG.size;
$('datasetTitle').textContent = CFG.title;
$('datasetDescription').textContent = CFG.description;
$('sceneTitle').textContent = CFG.title;
$('sceneBadges').innerHTML = CFG.badges.map(([t, c]) => `<span class="badge ${c}">${t}</span>`).join('');
if (CASE === 'ht397') {
  $('syntheticRow').hidden = false;
  $('syntheticToggle').checked = INCLUDE_SYNTH;
  if (INCLUDE_SYNTH) $('sceneBadges').insertAdjacentHTML('beforeend', '<span class="badge synthetic">含合成补全</span>');
}
if (IS_VOL) {
  $('renderModeControls').hidden = false;
  $('sceneBadges').insertAdjacentHTML('beforeend', '<span id="renderModeBadge" class="badge neutral">器官渲染预设</span>');
}

const renderer = new THREE.WebGLRenderer({ canvas: $('c3d'), antialias: true, preserveDrawingBuffer: true, powerPreference: 'high-performance' });
renderer.localClippingEnabled = true;
renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 1.75));
renderer.setSize(innerWidth, innerHeight - 68);
renderer.outputColorSpace = THREE.SRGBColorSpace;
renderer.toneMapping = THREE.ACESFilmicToneMapping;
renderer.toneMappingExposure = 1.08;
const scene = new THREE.Scene();
scene.background = new THREE.Color(0x080d14);
const pmrem = new THREE.PMREMGenerator(renderer);
scene.environment = pmrem.fromScene(new RoomEnvironment(), 0.04).texture;
const camera = new THREE.PerspectiveCamera(42, innerWidth / Math.max(1, innerHeight - 68), 0.001, 30);
camera.position.set(0.72, 0.48, 0.88);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
controls.dampingFactor = 0.065;
controls.target.set(0, 0, 0);
scene.add(new THREE.HemisphereLight(0xd9eff5, 0x1d1624, 1.25));
const keyLight = new THREE.DirectionalLight(0xffe8e0, 2.0);
keyLight.position.set(2.5, 3.5, 4);
scene.add(keyLight);
const fillLight = new THREE.DirectionalLight(0x8fc6e8, 0.85);
fillLight.position.set(-3, -0.5, 2);
scene.add(fillLight);
const rimLight = new THREE.DirectionalLight(0xe38bab, 0.9);
rimLight.position.set(-1, 2.5, -3);
scene.add(rimLight);
const root = new THREE.Group();
scene.add(root);
const cellGroup = new THREE.Group();
root.add(cellGroup);
const planeGroup = new THREE.Group();
root.add(planeGroup);
const composer = new EffectComposer(renderer);
composer.addPass(new RenderPass(scene, camera));
const bloom = new UnrealBloomPass(new THREE.Vector2(innerWidth, innerHeight - 68), 0.45, 0.28, 0.62);
composer.addPass(bloom);
composer.addPass(new OutputPass());
composer.setSize(innerWidth, innerHeight - 68);
composer.setPixelRatio(renderer.getPixelRatio());

async function fetchJSON(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`HTTP ${response.status}: ${url}`);
  return response.json();
}
async function gunz(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`HTTP ${response.status}: ${url}`);
  return (response.headers.get('Content-Encoding') || '').includes('gzip')
    ? response.arrayBuffer()
    : new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
}
function toast(message) {
  $('toast').textContent = message;
  $('toast').classList.add('show');
  clearTimeout(toast.timer);
  toast.timer = setTimeout(() => $('toast').classList.remove('show'), 2800);
}
function format(n) { return Number(n).toLocaleString('zh-CN'); }
function hashRand(n) { const x = Math.sin(n * 127.1 + 311.7) * 43758.5453; return x - Math.floor(x); }
function organicGeometry(detail, amplitude, seed) {
  const geometry = new THREE.SphereGeometry(1, detail, Math.max(5, detail - 2));
  const position = geometry.attributes.position;
  for (let i = 0; i < position.count; i++) {
    const x = position.getX(i), y = position.getY(i), z = position.getZ(i);
    const noise = Math.sin(x * 2.7 + seed) * Math.cos(y * 3.1 + seed * 1.7)
      + 0.6 * Math.sin(y * 4.3 + z * 2.9 + seed * 2.3)
      + 0.4 * Math.sin(z * 5.1 + x * 3.7 + seed * 0.9);
    const scale = 1 + amplitude * noise / 2;
    position.setXYZ(i, x * scale, y * scale, z * scale);
  }
  geometry.computeVertexNormals();
  return geometry;
}

let meta, cbuf, N, W, H, ZMAX, Z0, CX, CY, zStretch = CFG.z, cellScale = CFG.size;
let typeRecs = [], meshRecs = [], planeMats = [], nDisplayed = 0, nEligible = N;
let expressionMeta = null, expressionCounts = null, sourceIndex = null, activeGene = '';
let connectivity = null, networkGroup = null, networkVisible = false;
let selected = null, signatures = null, drugPlaying = false, fluorescence = false, renderingPaused = false;
let renderMode = CASE === 'ht206' ? 'organ' : 'evidence', appliedRenderMode = null;
let cutawayEnabled = false, cellLayerVisible = true;
const modeCellSizes = { evidence: CFG.size, organ: 1.8 };
const clipPlane = new THREE.Plane(new THREE.Vector3(-1, 0, 0), 0.08);
const sourceToInstance = new Map();
const nucGeo = organicGeometry(7, 0.07, 1.3);
const cytGeo = organicGeometry(8, 0.14, 4.1);
const dummy = new THREE.Object3D();
const euler = new THREE.Euler();
const matrix = new THREE.Matrix4();
const halo = new THREE.Mesh(new THREE.SphereGeometry(1, 12, 8), new THREE.MeshBasicMaterial({ color: 0xffda83, wireframe: true, transparent: true, opacity: 0.9, depthTest: false }));
halo.visible = false;
halo.renderOrder = 40;
root.add(halo);

function colorOf(name, ti) { return (meta.colors && meta.colors[name]) || ['#60a5fa', '#d880a4', '#7dc4b2', '#d0a66d', '#a38bd4'][ti % 5]; }
function zOf(z) {
  return IS_VOL ? (z / ZMAX) * zStretch / 100
    : (CASE === 'ht397' ? (z / ZMAX) * zStretch / 100 : (z / W) * zStretch);
}
function scenePosition(x, y, z, target = new THREE.Vector3()) {
  return target.set(x / W - 0.5 - CX, y / W - (H / W) / 2 - CY, zOf(z - Z0) - zOf(ZMAX) / 2);
}
function realCodex(z) {
  return (meta?.codex_planes || []).some(plane => Math.abs(z - plane.z_um) <= plane.display_tolerance_um);
}
function aspectFor(name) {
  if (/Stromal|Fibroblast/.test(name)) return [0.6, 0.65, 2.1];
  if (/Endothelial|Perivascular|Pericyte/.test(name)) return [0.65, 0.7, 1.8];
  if (/Myoepi|Basal/.test(name)) return [0.85, 0.85, 1.25];
  if (/Adipocyte/.test(name)) return [1, 1, 0.92];
  return [1, 1, 1.08];
}

function applyTypeColors() {
  activeGene = '';
  $('geneSelect').value = '';
  $('geneLegend').hidden = true;
  for (const rec of typeRecs) {
    const base = new THREE.Color(colorOf(rec.name, rec.ti));
    for (let k = 0; k < rec.sourceIndices.length; k++) {
      const synthetic = CASE === 'ht397' && !realCodex(cbuf[rec.sourceIndices[k] * 6 + 2]);
      const nucColor = base.clone().multiplyScalar(0.58);
      const cytColor = base.clone().lerp(new THREE.Color(0xffffff), 0.13);
      if (synthetic) { nucColor.lerp(new THREE.Color(0x53606a), 0.58); cytColor.lerp(new THREE.Color(0x53606a), 0.58); }
      rec.nuc.setColorAt(k, nucColor);
      rec.cyt.setColorAt(k, cytColor);
    }
    rec.nuc.instanceColor.needsUpdate = rec.cyt.instanceColor.needsUpdate = true;
  }
}
function expressionColor(value, stat) {
  const t = Math.max(0, Math.min(1, Math.log1p(value) / Math.max(1e-9, stat.p98_log1p_umi)));
  const stops = [[0.07, 0.12, 0.17], [0.12, 0.49, 0.55], [0.86, 0.76, 0.39], [0.91, 0.42, 0.39]];
  const q = t * 3, i = Math.min(2, Math.floor(q)), f = q - i;
  return new THREE.Color().setRGB(...stops[i].map((v, k) => v + (stops[i + 1][k] - v) * f));
}
function setGene(gene) {
  if (!expressionMeta || !expressionCounts) return;
  if (!gene || !expressionMeta.genes.includes(gene)) { applyTypeColors(); return; }
  activeGene = gene;
  $('geneSelect').value = gene;
  const gi = expressionMeta.genes.indexOf(gene), G = expressionMeta.n_genes;
  const stat = expressionMeta.gene_stats[gene];
  for (const rec of typeRecs) {
    for (let k = 0; k < rec.sourceIndices.length; k++) {
      const value = expressionCounts[rec.sourceIndices[k] * G + gi];
      const color = expressionColor(value, stat);
      rec.nuc.setColorAt(k, color.clone().multiplyScalar(0.82));
      rec.cyt.setColorAt(k, color);
    }
    rec.nuc.instanceColor.needsUpdate = rec.cyt.instanceColor.needsUpdate = true;
  }
  $('legendGene').textContent = gene;
  $('legendMax').textContent = stat.p98_log1p_umi.toFixed(2);
  $('geneLegend').hidden = false;
}
function layoutCells() {
  const zMid = zOf(ZMAX) / 2;
  for (const rec of typeRecs) {
    const aspect = rec.aspect;
    for (let k = 0; k < rec.sourceIndices.length; k++) {
      dummy.position.set(rec.pos[k * 3], rec.pos[k * 3 + 1], zOf(rec.pos[k * 3 + 2]) - zMid);
      euler.set(hashRand(k * 3 + rec.ti * 131) * 6.283, hashRand(k * 3 + 1 + rec.ti * 131) * 6.283, hashRand(k * 3 + 2 + rec.ti * 131) * 6.283);
      dummy.quaternion.setFromEuler(euler);
      dummy.scale.set(rec.r[k] * cellScale * aspect[0], rec.r[k] * cellScale * aspect[1], rec.r[k] * cellScale * aspect[2]);
      dummy.updateMatrix();
      rec.nuc.setMatrixAt(k, dummy.matrix);
      dummy.scale.set(rec.R[k] * cellScale * aspect[0], rec.R[k] * cellScale * aspect[1], rec.R[k] * cellScale * aspect[2]);
      dummy.updateMatrix();
      rec.cyt.setMatrixAt(k, dummy.matrix);
    }
    rec.nuc.instanceMatrix.needsUpdate = rec.cyt.instanceMatrix.needsUpdate = true;
    rec.nuc.computeBoundingSphere();
    rec.cyt.computeBoundingSphere();
  }
  updateHalo();
  layoutConnectivity();
}
function updateHalo() {
  if (!selected) { halo.visible = false; return; }
  selected.rec.nuc.getMatrixAt(selected.instanceId, matrix);
  matrix.decompose(halo.position, halo.quaternion, halo.scale);
  halo.scale.multiplyScalar(1.5);
  halo.visible = true;
}

const MESH_STYLE = {
  tissue: { label: '组织实体', detail: 'H&E 分割', color: '#b58496', opacity: 0.13, rough: 0.62 },
  vessels: { label: '血管 / 管腔', detail: 'H&E 分割', color: '#b84f60', opacity: 0.86, rough: 0.5 },
  microvessels: { label: '微血管网', detail: 'CD31-kNN 推断', color: '#d85a69', opacity: 0.48, rough: 0.5 },
  glands: { label: '腺体 / 导管', detail: 'H&E 分割', color: '#549e8e', opacity: 0.55, rough: 0.55 },
};
const ORGAN_MESH_STYLE = {
  tissue: { color: '#9f7d86', opacity: 0.10, rough: 0.84, emissive: 0.025, depthWrite: false },
  vessels: { color: '#a95760', opacity: 0.97, rough: 0.57, emissive: 0.055, depthWrite: true },
  microvessels: { color: '#b8636b', opacity: 0.78, rough: 0.6, emissive: 0.05, depthWrite: true },
  glands: { color: '#6d9b86', opacity: 0.90, rough: 0.68, emissive: 0.035, depthWrite: true },
};
function displayMaterials() {
  return [
    ...meshRecs.map(rec => rec.mesh.material),
    ...typeRecs.flatMap(rec => [rec.nuc.material, rec.cyt.material]),
    ...planeMats,
  ];
}
function applyClipping() {
  const planes = cutawayEnabled && IS_VOL ? [clipPlane] : null;
  for (const material of displayMaterials()) {
    material.clippingPlanes = planes;
    material.clipShadows = false;
    material.needsUpdate = true;
  }
}
function applyCellVisibility() {
  cellGroup.visible = !networkVisible && cellLayerVisible;
}
function applyDisplayState() {
  const organ = IS_VOL && renderMode === 'organ';
  scene.background.set(fluorescence ? 0x02050a : organ ? 0x0b1118 : 0x080d14);
  renderer.toneMappingExposure = fluorescence ? 1.02 : organ ? 1.16 : 1.08;
  keyLight.intensity = organ ? 1.75 : 2.0;
  fillLight.intensity = organ ? 1.05 : 0.85;
  rimLight.intensity = organ ? 0.58 : 0.9;
  bloom.strength = fluorescence ? 0.8 : organ ? 0.12 : 0.45;
  bloom.threshold = organ && !fluorescence ? 0.88 : 0.62;
  bloom.radius = organ ? 0.18 : 0.28;
  for (const rec of meshRecs) {
    const m = rec.mesh.material, base = rec.style, preset = ORGAN_MESH_STYLE[rec.key] || base;
    m.color.set(organ ? preset.color : base.color);
    m.opacity = fluorescence && rec.key === 'tissue' ? 0.07 : organ ? preset.opacity : base.opacity;
    m.roughness = organ ? preset.rough : base.rough;
    m.metalness = organ ? 0.01 : 0.03;
    m.envMapIntensity = organ ? 0.65 : 1;
    m.transparent = true;
    m.depthWrite = organ ? preset.depthWrite : base.opacity > 0.6;
    if (fluorescence) {
      m.emissive.set(rec.key === 'tissue' ? 0x1e465a : base.color);
      m.emissiveIntensity = rec.key === 'tissue' ? 0.6 : 0.75;
    } else if (organ) {
      m.emissive.set(preset.color);
      m.emissiveIntensity = preset.emissive;
    } else {
      m.emissive.set(rec.key === 'tissue' ? 0x000000 : base.color);
      m.emissiveIntensity = rec.key === 'tissue' ? 0 : 0.12;
    }
    m.needsUpdate = true;
  }
  for (const rec of typeRecs) {
    const nuc = rec.nuc.material, cyt = rec.cyt.material;
    nuc.transparent = organ || fluorescence;
    nuc.opacity = organ ? 0.10 : 1;
    nuc.depthWrite = !(organ || fluorescence);
    nuc.roughness = organ ? 0.6 : 0.46;
    nuc.emissive.set(fluorescence ? 0x102e3a : 0x000000);
    nuc.emissiveIntensity = fluorescence ? 0.55 : 0;
    cyt.opacity = fluorescence ? 0.07 : organ ? 0.018 : Number($('cytoOpacity').value);
    cyt.roughness = organ ? 0.52 : 0.28;
    cyt.depthWrite = false;
    nuc.needsUpdate = cyt.needsUpdate = true;
  }
  planeMats.forEach(m => {
    m.opacity = fluorescence || organ ? 0 : Number($('heOpacity').value);
    m.needsUpdate = true;
  });
  applyCellVisibility();
  applyClipping();
}
function setRenderMode(mode, moveCamera = true) {
  if (!IS_VOL || !['evidence', 'organ'].includes(mode)) return false;
  if (appliedRenderMode !== mode) {
    if (appliedRenderMode) modeCellSizes[appliedRenderMode] = cellScale;
    cellScale = modeCellSizes[mode];
    $('cellSize').value = cellScale;
    $('cellSizeValue').textContent = cellScale;
    if (meta && typeRecs.length) layoutCells();
    appliedRenderMode = mode;
  }
  renderMode = mode;
  if (mode === 'organ' && fluorescence) {
    fluorescence = false;
    $('fluorescence').checked = false;
  }
  const organ = mode === 'organ';
  document.body.classList.toggle('organ-mode', organ);
  $('evidenceMode').setAttribute('aria-pressed', String(!organ));
  $('organMode').setAttribute('aria-pressed', String(organ));
  $('renderModeNote').textContent = organ
    ? '哑光组织、实体管道与低透明细胞；只改变材质、灯光和剖切，不新增实测结构。'
    : '逐层核对原始切片、细胞符号和证据标签；恢复独立透明度控制。';
  $('renderModeBadge').textContent = organ ? '器官渲染 · 非新测量' : '证据材质';
  $('heOpacity').disabled = organ;
  $('cytoOpacity').disabled = organ;
  applyDisplayState();
  if (moveCamera) resetView();
  return renderMode;
}
function setCutaway(value) {
  cutawayEnabled = IS_VOL && Boolean(value);
  $('cutawayToggle').checked = cutawayEnabled;
  applyClipping();
  return cutawayEnabled;
}
function setCellLayerVisible(value) {
  cellLayerVisible = Boolean(value);
  $('cellLayerToggle').checked = cellLayerVisible;
  applyCellVisibility();
  return cellLayerVisible;
}
async function loadMesh(key, info) {
  const style = MESH_STYLE[key] || { label: key, detail: '重建', color: '#888888', opacity: 0.5 };
  const buffer = await gunz(`${DATA}${info.file}?v=${V}`);
  const header = new Uint32Array(buffer, 0, 2), nv = header[0], nf = header[1];
  const vertices = new Float32Array(buffer, 8, nv * 3);
  const faces = new Uint32Array(buffer, 8 + nv * 12, nf * 3);
  const geometry = new THREE.BufferGeometry();
  const position = new THREE.BufferAttribute(new Float32Array(nv * 3), 3);
  geometry.setAttribute('position', position);
  geometry.setIndex(new THREE.BufferAttribute(faces, 1));
  const material = new THREE.MeshStandardMaterial({ color: style.color, transparent: true, opacity: style.opacity, roughness: style.rough, metalness: 0.03, side: THREE.DoubleSide, depthWrite: style.opacity > 0.6 });
  if (key !== 'tissue') { material.emissive = new THREE.Color(style.color); material.emissiveIntensity = 0.12; }
  const mesh = new THREE.Mesh(geometry, material);
  if (key === 'tissue') mesh.renderOrder = -1;
  root.add(mesh);
  meshRecs.push({ mesh, vertices, position, key, style });
}
function layoutMeshes() {
  for (const rec of meshRecs) {
    const v = rec.vertices, p = rec.position.array;
    for (let i = 0; i < v.length; i += 3) {
      p[i] = v[i] / W - 0.5 - CX;
      p[i + 1] = v[i + 1] / W - (H / W) / 2 - CY;
      p[i + 2] = zOf(v[i + 2] - Z0) - zOf(ZMAX) / 2;
    }
    rec.position.needsUpdate = true;
    rec.mesh.geometry.computeVertexNormals();
    rec.mesh.geometry.computeBoundingSphere();
  }
}
function layoutConnectivity() {
  if (!networkGroup) return;
  const points = networkGroup.userData.points;
  const lines = networkGroup.userData.lines;
  const nodes = networkGroup.userData.nodes;
  const p = points.geometry.attributes.position;
  const l = lines.geometry.attributes.position;
  const v = new THREE.Vector3();
  nodes.forEach((node, i) => {
    scenePosition(node.x, node.y, node.z, v);
    p.setXYZ(i, v.x, v.y, v.z);
  });
  networkGroup.userData.edges.forEach((edge, i) => {
    for (let end = 0; end < 2; end++) {
      const node = nodes[edge[end]];
      scenePosition(node.x, node.y, node.z, v);
      l.setXYZ(i * 2 + end, v.x, v.y, v.z);
    }
  });
  p.needsUpdate = l.needsUpdate = true;
  points.geometry.computeBoundingSphere();
  lines.geometry.computeBoundingSphere();
}
async function buildConnectivity() {
  connectivity = await fetchJSON(`${D}xenium_connectivity.json?v=${V}`);
  networkGroup = new THREE.Group();
  const nodes = connectivity.rois.flatMap(roi => roi.nodes);
  const edges = [];
  let offset = 0;
  for (const roi of connectivity.rois) {
    roi.edges.forEach(([a, b]) => edges.push([a + offset, b + offset]));
    offset += roi.nodes.length;
  }
  const pointGeometry = new THREE.BufferGeometry();
  pointGeometry.setAttribute('position', new THREE.Float32BufferAttribute(new Float32Array(nodes.length * 3), 3));
  const pointColors = new Float32Array(nodes.length * 3);
  nodes.forEach((node, i) => {
    const color = new THREE.Color(colorOf(meta.types[node.type_id], node.type_id));
    color.toArray(pointColors, i * 3);
  });
  pointGeometry.setAttribute('color', new THREE.BufferAttribute(pointColors, 3));
  const points = new THREE.Points(pointGeometry, new THREE.PointsMaterial({ size: 4.3, sizeAttenuation: false, vertexColors: true, transparent: true, opacity: 0.96, depthWrite: false }));
  points.renderOrder = 20;
  const lineGeometry = new THREE.BufferGeometry();
  lineGeometry.setAttribute('position', new THREE.Float32BufferAttribute(new Float32Array(edges.length * 6), 3));
  const lineColors = new Float32Array(edges.length * 6);
  edges.forEach(([a, b], i) => {
    const ta = nodes[a].type_id, tb = nodes[b].type_id;
    const tumor = id => /Tumor|DCIS/.test(meta.types[id]);
    const immune = id => /T_Cell|T_Cells|Macrophage|B_Cells|DCs|Mast/.test(meta.types[id]);
    const color = (tumor(ta) && immune(tb)) || (tumor(tb) && immune(ta)) ? new THREE.Color(0x65d8d2)
      : tumor(ta) && tumor(tb) ? new THREE.Color(0xb173a6) : new THREE.Color(0x4e6371);
    color.toArray(lineColors, i * 6);
    color.toArray(lineColors, i * 6 + 3);
  });
  lineGeometry.setAttribute('color', new THREE.BufferAttribute(lineColors, 3));
  const lines = new THREE.LineSegments(lineGeometry, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.48, depthWrite: false }));
  lines.renderOrder = 19;
  networkGroup.add(lines, points);
  networkGroup.userData = { points, lines, nodes, edges };
  networkGroup.visible = false;
  root.add(networkGroup);
  layoutConnectivity();
  $('networkToggle').disabled = false;
  $('networkStats').innerHTML = connectivity.rois.map(r => `<b>${r.replicate}</b>：ROI ${format(r.n_cells_roi)} 细胞；肿瘤 ${format(r.n_tumour_cells_roi)}；免疫 ${format(r.n_immune_cells_roi)}；显示 ${format(r.n_display_nodes)} 点 / ${format(r.n_display_edges)} 边`).join('<br>');
}
function toggleNetwork(force) {
  if (!networkGroup) return false;
  networkVisible = typeof force === 'boolean' ? force : !networkVisible;
  networkGroup.visible = networkVisible;
  $('networkToggle').classList.toggle('active', networkVisible);
  $('networkToggle').textContent = networkVisible ? '隐藏 ROI 邻接图' : '显示肿瘤富集 ROI 邻接图';
  applyCellVisibility();
  return networkVisible;
}

function geneBarRows(genes, values, valueFor, stats, compact = false) {
  const maxAbs = Math.max(1e-9, ...values.map(v => Math.abs(Number(v) || 0)));
  return genes.map((gene, i) => {
    const raw = Number(values[i]) || 0;
    const width = compact ? Math.abs(raw) / maxAbs * 100
      : Math.min(100, Math.log1p(Math.max(0, raw)) / Math.max(1e-9, stats[gene].p98_log1p_umi) * 100);
    const display = compact ? `${raw >= 0 ? '+' : ''}${raw.toFixed(4)}` : String(raw);
    const color = compact ? (raw < 0 ? '#6d9fc8' : '#c77e9d') : '';
    return `<div class="gene-row" title="${gene}: ${display}"><span class="gene-name">${gene}</span><span class="gene-track"><span class="gene-fill" style="width:${width.toFixed(2)}%;${color ? `background:${color}` : ''}"></span></span><span class="gene-value">${display}</span></div>`;
  }).join('');
}
function selectSourceIndex(globalIndex, knownRec = null, knownInstance = null) {
  if (CASE !== 'xenium' || !expressionCounts || !sourceIndex) return false;
  const found = knownRec ? { rec: knownRec, k: knownInstance } : sourceToInstance.get(globalIndex);
  if (!found || globalIndex < 0 || globalIndex >= expressionMeta.n_cells) return false;
  selected = { rec: found.rec, instanceId: found.k, globalIndex };
  updateHalo();
  const source = sourceIndex[globalIndex], typeId = cbuf[globalIndex * 6 + 5] | 0;
  const geneValues = expressionMeta.genes.map((_, gi) => expressionCounts[globalIndex * expressionMeta.n_genes + gi]);
  $('cellMeta').innerHTML = `
    <div><small>细胞类型</small><b>${meta.types[typeId].replaceAll('_', ' ')}</b></div>
    <div><small>重复 / 原始行</small><b>${source.replicate} / ${source.source_row}</b></div>
    <div><small>原始 cell_id</small><b>${source.cell_id}</b></div>
    <div><small>三维资产全局行</small><b>${globalIndex}</b></div>
    <div><small>注册坐标 X / Y</small><b>${cbuf[globalIndex * 6].toFixed(2)} / ${cbuf[globalIndex * 6 + 1].toFixed(2)} px</b></div>
    <div><small>显示基因</small><b>${activeGene ? `${activeGene} = ${geneValues[expressionMeta.genes.indexOf(activeGene)]} UMI` : '30 基因原始计数'}</b></div>`;
  $('cellGeneBars').innerHTML = geneBarRows(expressionMeta.genes, geneValues, null, expressionMeta.gene_stats, false);
  $('cellDrawer').hidden = false;
  return true;
}
function focusSelectedCell() {
  if (!selected) return;
  root.updateMatrixWorld(true);
  const target = root.localToWorld(halo.position.clone());
  const direction = new THREE.Vector3(0.65, 0.42, 1).normalize();
  controls.target.copy(target);
  camera.position.copy(target).addScaledVector(direction, 0.055);
  controls.update();
}
function renderDrug() {
  if (!signatures) return;
  const signature = signatures.signatures.find(s => s.drug_key === $('drugSelect').value) || signatures.signatures[0];
  const time = Number($('drugTime').value), fraction = time / 24;
  $('drugTimeLabel').textContent = `${time.toFixed(time % 1 ? 2 : 0)} h`;
  const response = signature.response || {};
  $('drugMetrics').innerHTML = `
    <div><b>${((response.response_score || 0) * fraction).toFixed(3)}</b><small>线性显示响应</small></div>
    <div><b>${response.emax_multiplier == null ? '无数据' : response.emax_multiplier.toFixed(3)}</b><small>签名 Emax 系数</small></div>
    <div><b>${signature.genes.length}</b><small>签名基因</small></div>`;
  const genes = signature.genes.map(g => g.gene);
  const values = signature.genes.map(g => (g.coefficient ?? g.delta ?? 0) * fraction);
  $('drugGeneBars').innerHTML = geneBarRows(genes, values, null, null, true);
  $('drugGeneBars').title = `${signature.cell_line} · ${signature.treatment_hours} h · ${signature.concentration} ${signature.concentration_unit}；0 到终点的线性显示插值`;
}
function stopDrug() { drugPlaying = false; $('drugPlay').textContent = '播放 0–24 h'; }
function playDrug() {
  if (drugPlaying) { stopDrug(); return; }
  drugPlaying = true;
  $('drugPlay').textContent = '暂停';
  let last = performance.now();
  function tick(now) {
    if (!drugPlaying) return;
    const dt = Math.min(0.25, (now - last) / 1000);
    last = now;
    let value = Number($('drugTime').value) + dt * 3;
    if (value >= 24) { value = 24; stopDrug(); }
    $('drugTime').value = value;
    renderDrug();
    if (drugPlaying) requestAnimationFrame(tick);
  }
  requestAnimationFrame(tick);
}
function resetView() {
  root.rotation.set(0, 0, 0);
  controls.target.set(0, 0, 0);
  if (IS_VOL && renderMode === 'organ') camera.position.set(0.72, 0.62, 1.28);
  else camera.position.set(0.72, 0.48, 0.88);
  controls.update();
}
function setFluorescence(on) {
  fluorescence = Boolean(on);
  $('fluorescence').checked = fluorescence;
  if (fluorescence && IS_VOL && renderMode === 'organ') setRenderMode('evidence', false);
  applyDisplayState();
}

async function init() {
  $('loadingText').textContent = '读取版本化坐标清单…';
  meta = await fetchJSON(`${DATA}${CFG.meta}.json?v=${V}`);
  N = meta.n_cells || meta.n_spots;
  W = IS_VOL ? meta.bbox.max[0] - meta.bbox.min[0] : meta.slide_w;
  H = IS_VOL ? meta.bbox.max[1] - meta.bbox.min[1] : meta.slide_h;
  ZMAX = IS_VOL ? meta.bbox.max[2] - meta.bbox.min[2] : meta.z_step_px || 1;
  Z0 = IS_VOL ? meta.bbox.min[2] : 0;
  $('loadingText').textContent = `读取 ${format(N)} 个空间对象…`;
  cbuf = new Float32Array(await gunz(`${DATA}${CFG.meta}.bin.gz?v=${V}`));
  if (cbuf.length !== N * 6) throw new Error(`二进制长度不符：${cbuf.length} != ${N * 6}`);
  let eligible = Array.from({ length: N }, (_, i) => i);
  if (CASE === 'ht397' && !INCLUDE_SYNTH) {
    eligible = eligible.filter(i => realCodex(cbuf[i * 6 + 2]));
    if (eligible.length !== meta.n_real) throw new Error(`CODEX 实测层筛选计数 ${eligible.length} 与清单 ${meta.n_real} 不符`);
  }
  nEligible = eligible.length;
  CX = 0; CY = 0;
  for (const i of eligible) { CX += cbuf[i * 6]; CY += cbuf[i * 6 + 1]; }
  CX = CX / eligible.length / W - 0.5;
  CY = CY / eligible.length / W - (H / W) / 2;
  const byType = meta.types.map(() => []);
  for (const i of eligible) byType[cbuf[i * 6 + 5] | 0].push(i);
  $('loadingText').textContent = '构建细胞核与胞质实例…';
  typeRecs = [];
  meta.types.forEach((name, ti) => {
    let indices = byType[ti];
    if (STRIDE > 1) indices = indices.filter((_, k) => k % STRIDE === 0);
    if (!indices.length) return;
    const count = indices.length;
    const nuc = new THREE.InstancedMesh(nucGeo, new THREE.MeshStandardMaterial({ color: 0xffffff, roughness: 0.46, metalness: 0.02 }), count);
    const cyt = new THREE.InstancedMesh(cytGeo, new THREE.MeshStandardMaterial({ color: 0xffffff, transparent: true, opacity: Number($('cytoOpacity').value), roughness: 0.28, metalness: 0.02, depthWrite: false }), count);
    nuc.userData.pickable = true;
    const rec = { nuc, cyt, ti, name, aspect: aspectFor(name), sourceIndices: Uint32Array.from(indices), pos: new Float32Array(count * 3), r: new Float32Array(count), R: new Float32Array(count) };
    nuc.userData.typeRec = rec;
    indices.forEach((source, k) => {
      rec.pos[k * 3] = cbuf[source * 6] / W - 0.5 - CX;
      rec.pos[k * 3 + 1] = cbuf[source * 6 + 1] / W - (H / W) / 2 - CY;
      rec.pos[k * 3 + 2] = cbuf[source * 6 + 2] - Z0;
      rec.r[k] = Math.max(0.00035, cbuf[source * 6 + 3] / W * 0.95);
      rec.R[k] = Math.max(0.0005, cbuf[source * 6 + 4] / W * 0.95);
      sourceToInstance.set(source, { rec, k });
    });
    cellGroup.add(cyt, nuc);
    typeRecs.push(rec);
    nDisplayed += count;
  });
  applyTypeColors();
  layoutCells();
  $('datasetStats').innerHTML = `
    <div><b>${format(nDisplayed)}</b><small>当前显示对象</small></div>
    <div><b>${meta.types.length}</b><small>类型 / 标签</small></div>
    <div><b>${CASE === 'xenium' ? '30' : IS_SPOT ? '55 µm' : '3D'}</b><small>${CASE === 'xenium' ? '实测基因' : IS_SPOT ? 'spot 直径' : '空间视图'}</small></div>`;
  $('typeList').innerHTML = typeRecs.map(rec => `<label class="type-item"><input type="checkbox" data-type="${rec.ti}" checked><span class="swatch" style="background:${colorOf(rec.name, rec.ti)}"></span><span>${rec.name.replaceAll('_', ' ')}</span><span class="count">${format(rec.sourceIndices.length)}</span></label>`).join('');
  document.querySelectorAll('[data-type]').forEach(input => {
    input.addEventListener('change', () => {
      const rec = typeRecs.find(r => r.ti === Number(input.dataset.type));
      rec.nuc.visible = rec.cyt.visible = input.checked;
      if (selected?.rec === rec && !input.checked) { selected = null; halo.visible = false; $('cellDrawer').hidden = true; }
    });
  });

  const slices = IS_VOL ? (meta.slices || []) : (meta.slices || [
    { tex: CASE === 'xenium' ? 'he_rep1.jpg' : 'p29_rep1.jpg', zpx: 0 },
    { tex: CASE === 'xenium' ? 'he_rep2.jpg' : 'p29_rep2.jpg', zpx: meta.z_step_px },
  ]);
  const loader = new THREE.TextureLoader();
  for (const slice of slices) {
    if (!slice.tex) continue;
    const texture = loader.load(`${DATA}${slice.tex}?v=${V}`);
    texture.colorSpace = THREE.SRGBColorSpace;
    const material = new THREE.MeshBasicMaterial({ map: texture, transparent: true, opacity: 0, side: THREE.DoubleSide, depthWrite: false });
    const pw = IS_VOL && meta.slide_um ? meta.slide_um[0] / W : 1;
    const ph = IS_VOL && meta.slide_um ? meta.slide_um[1] / W : H / W;
    const plane = new THREE.Mesh(new THREE.PlaneGeometry(pw, ph), material);
    plane.userData.zpos = IS_VOL ? slice.z_um : slice.zpx;
    plane.position.x = IS_VOL && meta.slide_um ? meta.slide_um[0] / 2 / W - 0.5 - CX : -CX;
    plane.position.y = IS_VOL && meta.slide_um ? meta.slide_um[1] / 2 / W - (H / W) / 2 - CY : -CY;
    plane.position.z = zOf(plane.userData.zpos || 0) - zOf(ZMAX) / 2;
    planeGroup.add(plane);
    planeMats.push(material);
  }
  if (IS_VOL && meta.meshes) {
    for (const [key, info] of Object.entries(meta.meshes)) {
      $('loadingText').textContent = `载入${MESH_STYLE[key]?.label || key}…`;
      try { await loadMesh(key, info); } catch (error) { __errs.push(`mesh ${key}: ${error}`); }
    }
    layoutMeshes();
    $('meshList').innerHTML = meshRecs.map((rec, i) => `<label class="mesh-item"><input type="checkbox" data-mesh="${i}" checked><span class="swatch" style="background:${rec.style.color}"></span><span>${rec.style.label}</span><small>${rec.style.detail}</small></label>`).join('');
    document.querySelectorAll('[data-mesh]').forEach(input => input.addEventListener('change', () => { meshRecs[Number(input.dataset.mesh)].mesh.visible = input.checked; }));
  }

  if (CASE === 'xenium') {
    $('loadingText').textContent = '校验并载入 30 基因真实 UMI 矩阵…';
    expressionMeta = await fetchJSON(`${D}xenium_expression.json?v=${V}`);
    expressionCounts = new Uint16Array(await gunz(`${D}${expressionMeta.data_file}?v=${V}`));
    if (expressionCounts.length !== expressionMeta.n_cells * expressionMeta.n_genes || expressionMeta.n_cells !== N) throw new Error('Xenium 表达矩阵与几何细胞数不一致');
    const sourceBuffer = await gunz(`${D}${expressionMeta.source_index_file}?v=${V}`);
    sourceIndex = JSON.parse(new TextDecoder().decode(sourceBuffer));
    if (sourceIndex.length !== N) throw new Error('细胞来源索引长度不一致');
    $('geneSelect').innerHTML += expressionMeta.genes.map(g => `<option value="${g}">${g}</option>`).join('');
    await buildConnectivity();
  } else {
    $('expressionControls').hidden = true;
    $('expressionUnavailable').hidden = false;
  }
  signatures = await fetchJSON(`${D}virtual_cell_signatures.json?v=${V}`);
  renderDrug();
  if (IS_VOL) setRenderMode(renderMode);
  else applyDisplayState();
  $('loading').hidden = true;
  window.__app.ready = true;
}

$('geneSelect').addEventListener('change', event => setGene(event.target.value));
$('clearGene').addEventListener('click', () => setGene(''));
$('pickHint').addEventListener('click', () => toast('在三维视图中点击一个细胞核，右侧将显示该原始细胞的 30 基因 UMI。'));
$('networkToggle').addEventListener('click', () => toggleNetwork());
document.querySelectorAll('[data-render-mode]').forEach(button => button.addEventListener('click', () => setRenderMode(button.dataset.renderMode)));
$('cutawayToggle').addEventListener('change', event => setCutaway(event.target.checked));
$('cellLayerToggle').addEventListener('change', event => setCellLayerVisible(event.target.checked));
$('zStretch').addEventListener('input', event => {
  zStretch = Number(event.target.value);
  $('zValue').textContent = event.target.value;
  layoutCells(); layoutMeshes();
  planeGroup.children.forEach(plane => { plane.position.z = zOf(plane.userData.zpos || 0) - zOf(ZMAX) / 2; });
});
$('heOpacity').addEventListener('input', event => { $('heValue').textContent = Number(event.target.value).toFixed(2); applyDisplayState(); });
$('cytoOpacity').addEventListener('input', event => { $('cytoValue').textContent = Number(event.target.value).toFixed(2); applyDisplayState(); });
$('cellSize').addEventListener('input', event => { cellScale = Number(event.target.value); $('cellSizeValue').textContent = event.target.value; layoutCells(); });
$('resetView').addEventListener('click', resetView);
$('rotateView').addEventListener('click', event => { const on = event.target.getAttribute('aria-pressed') !== 'true'; event.target.setAttribute('aria-pressed', String(on)); });
$('fluorescence').addEventListener('change', event => setFluorescence(event.target.checked));
$('syntheticToggle').addEventListener('change', event => { const p = new URLSearchParams(location.search); p.set('case', 'ht397'); if (event.target.checked) p.set('synthetic', '1'); else p.delete('synthetic'); location.search = p; });
$('strideSelect').addEventListener('change', event => { const p = new URLSearchParams(location.search); p.set('case', CASE); p.set('stride', event.target.value); location.search = p; });
$('allTypes').addEventListener('click', () => document.querySelectorAll('[data-type]').forEach(input => { if (!input.checked) { input.checked = true; input.dispatchEvent(new Event('change')); } }));
$('noTypes').addEventListener('click', () => document.querySelectorAll('[data-type]').forEach(input => { if (input.checked) { input.checked = false; input.dispatchEvent(new Event('change')); } }));
$('closeDrawer').addEventListener('click', () => { $('cellDrawer').hidden = true; selected = null; halo.visible = false; });
$('focusCell').addEventListener('click', focusSelectedCell);
$('drugSelect').addEventListener('change', () => { stopDrug(); $('drugTime').value = 0; renderDrug(); });
$('drugTime').addEventListener('input', () => { stopDrug(); renderDrug(); });
$('drugPlay').addEventListener('click', playDrug);
$('drugReset').addEventListener('click', () => { stopDrug(); $('drugTime').value = 0; renderDrug(); });
$('panelToggle').addEventListener('click', () => { const hidden = document.body.classList.toggle('panel-hidden'); $('panelToggle').setAttribute('aria-pressed', String(!hidden)); });
document.querySelectorAll('[data-collapse]').forEach(button => button.addEventListener('click', () => {
  const body = $(button.dataset.collapse), collapsed = body.classList.toggle('collapsed');
  button.setAttribute('aria-expanded', String(!collapsed));
  button.lastElementChild.textContent = collapsed ? '+' : '−';
}));

const raycaster = new THREE.Raycaster();
const pointer = new THREE.Vector2();
let pointerDown = null;
renderer.domElement.addEventListener('pointerdown', event => { pointerDown = [event.clientX, event.clientY]; });
renderer.domElement.addEventListener('pointerup', event => {
  if (!pointerDown || Math.hypot(event.clientX - pointerDown[0], event.clientY - pointerDown[1]) > 5 || CASE !== 'xenium' || networkVisible) return;
  const rect = renderer.domElement.getBoundingClientRect();
  pointer.set((event.clientX - rect.left) / rect.width * 2 - 1, -(event.clientY - rect.top) / rect.height * 2 + 1);
  raycaster.setFromCamera(pointer, camera);
  const objects = typeRecs.filter(rec => rec.nuc.visible && cellGroup.visible).map(rec => rec.nuc);
  const hit = raycaster.intersectObjects(objects, false)[0];
  if (hit && Number.isInteger(hit.instanceId)) {
    const rec = hit.object.userData.typeRec;
    selectSourceIndex(rec.sourceIndices[hit.instanceId], rec, hit.instanceId);
  }
});
function resize() {
  const top = innerWidth <= 560 ? 60 : 68;
  renderer.setSize(innerWidth, innerHeight - top);
  composer.setSize(innerWidth, innerHeight - top);
  camera.aspect = innerWidth / Math.max(1, innerHeight - top);
  camera.updateProjectionMatrix();
}
addEventListener('resize', resize);
resize();
function renderOnce() {
  if (fluorescence || (IS_VOL && renderMode === 'organ')) composer.render();
  else renderer.render(scene, camera);
}
function animate() {
  requestAnimationFrame(animate);
  if (renderingPaused) return;
  if ($('rotateView').getAttribute('aria-pressed') === 'true') root.rotation.y += 0.0035;
  controls.update();
  renderOnce();
}
window.__app = {
  ready: false, renderer, scene, camera, controls, root, THREE,
  get typeRecs() { return typeRecs; }, get meshRecs() { return meshRecs; },
  get meta() { return meta; }, get caseId() { return CASE; }, get nCells() { return N; },
  get nEligible() { return nEligible; }, get nDisplayed() { return nDisplayed; },
  get expressionMeta() { return expressionMeta; }, get expressionCounts() { return expressionCounts; },
  get sourceIndex() { return sourceIndex; }, get connectivity() { return connectivity; },
  get selectedIndex() { return selected?.globalIndex ?? -1; }, get networkVisible() { return networkVisible; },
  get includeSynthetic() { return INCLUDE_SYNTH; }, get activeGene() { return activeGene; },
  get renderMode() { return renderMode; }, get cutawayEnabled() { return cutawayEnabled; },
  get cellLayerVisible() { return cellLayerVisible; }, get cellGroup() { return cellGroup; },
  get planeMats() { return planeMats; }, get clipPlane() { return clipPlane; },
  setGene, clearGene: () => setGene(''), selectSourceIndex, toggleNetwork, resetView, setFluorescence,
  setRenderMode, setCutaway, setCellLayerVisible,
  renderOnce, setRenderPaused: value => { renderingPaused = Boolean(value); },
  get drugTime() { return Number($('drugTime').value); },
  setDrugTime: value => { $('drugTime').value = value; renderDrug(); },
};
animate();
try { await init(); } catch (error) {
  console.error(error);
  $('loadingText').textContent = `载入失败：${error.message}`;
  $('loading').classList.add('error');
  __errs.push(String(error.stack || error));
}
