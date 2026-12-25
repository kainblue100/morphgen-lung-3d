import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const $ = id => document.getElementById(id);
const BASE = './data/brain/';
const state = { device: 'ieeg', view: 'anatomy', run: 0, window: 20, selectedChannel: 0, playing: false, parcellation: false, region: -1, lastFrame: 0 };
const DEVICE_INFO = {
  ieeg: { title: 'iEEG · 本次真实推理', body: 'Merk sub-000 的 6 触点 ECoG；官方处理器重采样至 500 Hz。本页分析窗为 1 秒，每触点产生 2 个真实 token。', cls: 'available' },
  eeg: { title: 'EEG · 输入规范已接入，数据未运行', body: '200 Hz；0.1–75 Hz 带通；50/60 Hz 陷波；8 秒预训练窗；每 0.5 秒、每通道一个 token；MNI305 三维位置。', cls: 'unavailable' },
  meg: { title: 'MEG · 输入规范已接入，数据未运行', body: '200 Hz；8 秒窗；每 0.5 秒、每传感器一个 token；位置、方向与磁力计／梯度计类型共同编码。', cls: 'unavailable' },
  fmri: { title: 'fMRI · 真实运动任务 BOLD 已接入', body: 'OpenNeuro ds000114 sub-01；test／retest 各 180 个分析容积；TR 2.5 秒。原生 EPI 体素动态与 GLM；本次未构建 UBM 所需 fs_LR grayordinate 输入，未运行 UBM。', cls: 'available' },
  fnirs: { title: 'fNIRS · 输入规范已接入，数据未运行', body: '5 Hz；16 秒窗；每 2 秒、每源–探测器对一个 token；HbO/HbR 相邻编码，距离小于 15 mm 的对被剔除。', cls: 'unavailable' },
};
let manifest, channels, surface, windows, signalRun0, norms, tokenGroups, embeddingPCA, rawExample, rawGrip;
let fmriController = null;
let renderer, scene, camera, controls, brainMesh, brainGeometry, brainMaterial, contactGroup, labelGroup, contactMeshes = [], clipPlane;
let raycaster, pointer, pointerDown = null, resizeObserver, animationId;
const run0Start = 20;

function toast(text) {
  $('toast').textContent = text;
  $('toast').classList.add('show');
  clearTimeout(toast.timer);
  toast.timer = setTimeout(() => $('toast').classList.remove('show'), 2600);
}

async function fetchJSON(name) {
  const response = await fetch(BASE + name);
  if (!response.ok) throw new Error(`${name}: HTTP ${response.status}`);
  return response.json();
}
async function fetchBuffer(name) {
  const response = await fetch(BASE + name);
  if (!response.ok) throw new Error(`${name}: HTTP ${response.status}`);
  return response.arrayBuffer();
}
function parseCSV(text) {
  const lines = text.trim().split(/\r?\n/);
  const headers = lines[0].split(',');
  return lines.slice(1).map(line => {
    const values = line.split(',');
    const row = {};
    headers.forEach((h, i) => row[h] = i < 2 || h.includes('run') || h.includes('window') ? Number(values[i]) : Number(values[i]));
    row.window_index = Number(values[0]);
    row.run = Number(values[1]);
    row.local_window = Number(values[2]);
    row.start_s = Number(values[3]);
    return row;
  });
}
function asMM(xyz) { return new THREE.Vector3(xyz[0], xyz[2], -xyz[1]); }
function formatScore(value) { return Number.isFinite(value) ? value.toFixed(2) : '—'; }
function setLoading(text) { $('loadingText').textContent = text; }

async function loadData() {
  setLoading('读取版本化 manifest 与实测坐标…');
  [manifest, channels] = await Promise.all([fetchJSON('manifest.json'), fetchJSON('channels.json')]);
  setLoading('读取三维脑表面、ECoG 与真实模型表征…');
  const [surfaceBuffer, signalBuffer, tokenBuffer, csvText, rawBuffer] = await Promise.all([
    fetchBuffer('brain_surface.bin'), fetchBuffer('ieeg_signals_run0.bin'), fetchBuffer('ieeg_tokens.bin'),
    fetch(BASE + 'ieeg_windows.csv').then(r => { if (!r.ok) throw new Error(`ieeg_windows.csv: HTTP ${r.status}`); return r.text(); }), fetchBuffer('ieeg_raw_example.bin'),
  ]);
  const layouts = Object.fromEntries(manifest.anatomy.surface_file_layout.map(x => [x.name, x]));
  const vertexCount = layouts.vertices_mm.shape[0], faceCount = layouts.faces.shape[0], regionCount = layouts.region_ids.shape[0];
  surface = {
    vertices: new Float32Array(surfaceBuffer, layouts.vertices_mm.offset_bytes, vertexCount * 3),
    faces: new Uint32Array(surfaceBuffer, layouts.faces.offset_bytes, faceCount * 3),
    regions: new Uint16Array(surfaceBuffer, layouts.region_ids.offset_bytes, regionCount),
    vertexCount, faceCount,
  };
  const signalShape = manifest.recording.run0_signal_layout.shape;
  signalRun0 = new Float32Array(signalBuffer);
  if (signalRun0.length !== signalShape.reduce((a, b) => a * b, 1)) throw new Error('Run 0 信号长度与 manifest 不一致');
  const tokenLayouts = Object.fromEntries(manifest.model.file_layout.map(x => [x.name, x]));
  norms = new Float32Array(tokenBuffer, tokenLayouts.token_l2_norms.offset_bytes, tokenLayouts.token_l2_norms.shape.reduce((a, b) => a * b, 1));
  tokenGroups = new Int8Array(tokenBuffer, tokenLayouts.token_group_means_int8.offset_bytes, tokenLayouts.token_group_means_int8.shape.reduce((a, b) => a * b, 1));
  embeddingPCA = new Float32Array(tokenBuffer, tokenLayouts.embedding_pca.offset_bytes, tokenLayouts.embedding_pca.shape.reduce((a, b) => a * b, 1));
  windows = await Promise.resolve(parseCSV(csvText));
  const n = manifest.recording.raw_example.sample_count, c = manifest.recording.raw_example.channel_count;
  rawExample = new Float32Array(rawBuffer, 0, c * n);
  rawGrip = new Float32Array(rawBuffer, c * n * 4, n);
  if (windows.length !== manifest.recording.window_count) throw new Error('分析窗数量与 manifest 不一致');
  $('windowCount').textContent = String(manifest.recording.window_count);
  $('ubmScore').textContent = formatScore(manifest.decoder.scores.ubm_tiny.mean);
  $('bandScore').textContent = formatScore(manifest.decoder.scores.band_power.mean);
  $('signalScore').textContent = formatScore(manifest.decoder.scores.signal.mean);
  $('modelProvenance').innerHTML = `<div><b>${manifest.model.id}</b><span>冻结 Tiny 编码器 · 实测参数 ${manifest.model.encoder_parameter_count_observed.toLocaleString()} · 192 维 token</span></div><div><b>固定权重 revision</b><code>${manifest.model.revision}</code></div><div><b>服务器推理</b><span>${manifest.server.hostname} · ${manifest.server.inference_device}${manifest.server.cuda_device ? ' · ' + manifest.server.cuda_device : ''} · ${manifest.server.torch}</span></div><div><b>论文与当前版本的区别</b><span>论文主榜为未发布 Large / 396,000 步；当前为公开 Tiny v0.1 / 90,000 步子集权重。</span></div>`;
}

function setupRenderer() {
  renderer = new THREE.WebGLRenderer({ canvas: $('c3d'), antialias: true, alpha: true, powerPreference: 'high-performance' });
  renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 1.1;
  renderer.localClippingEnabled = true;
  scene = new THREE.Scene();
  camera = new THREE.PerspectiveCamera(33, 1, 0.1, 1600);
  controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.065;
  controls.autoRotateSpeed = 0.55;
  controls.minDistance = 105;
  controls.maxDistance = 620;
  scene.add(new THREE.HemisphereLight(0xbfd7ee, 0x252033, 1.25));
  const key = new THREE.DirectionalLight(0xffe2d4, 3.2); key.position.set(130, 180, 140); scene.add(key);
  const fill = new THREE.DirectionalLight(0xa9a4ff, 1.75); fill.position.set(-150, 30, 80); scene.add(fill);
  const rim = new THREE.DirectionalLight(0x67d8ed, 2.15); rim.position.set(40, 70, -180); scene.add(rim);
  clipPlane = new THREE.Plane(new THREE.Vector3(-1, 0, 0), 0);
  raycaster = new THREE.Raycaster();
  pointer = new THREE.Vector2();
  resizeObserver = new ResizeObserver(resize);
  resizeObserver.observe($('stage'));
  resize();
  resetCamera();
  renderer.domElement.addEventListener('pointerdown', e => pointerDown = { x: e.clientX, y: e.clientY });
  renderer.domElement.addEventListener('pointerup', onSceneClick);
}

function buildBrain() {
  brainGeometry = new THREE.BufferGeometry();
  // Source vertices remain FreeSurfer surface RAS (x=right, y=anterior, z=superior).
  // Three.js is y-up, so apply exactly the same display transform as the BIDS contacts.
  const displayVertices = new Float32Array(surface.vertices.length);
  for (let i = 0; i < surface.vertexCount; i++) {
    displayVertices[i * 3] = surface.vertices[i * 3];
    displayVertices[i * 3 + 1] = surface.vertices[i * 3 + 2];
    displayVertices[i * 3 + 2] = -surface.vertices[i * 3 + 1];
  }
  brainGeometry.setAttribute('position', new THREE.BufferAttribute(displayVertices, 3));
  brainGeometry.setIndex(new THREE.BufferAttribute(surface.faces, 1));
  const colors = new Float32Array(surface.vertexCount * 3);
  const base = new THREE.Color(0xc3aaa9);
  for (let i = 0; i < surface.vertexCount; i++) {
    const variation = 0.91 + ((surface.regions[i] * 17) % 13) / 100;
    colors[i * 3] = base.r * variation; colors[i * 3 + 1] = base.g * variation; colors[i * 3 + 2] = base.b * variation;
  }
  brainGeometry.setAttribute('color', new THREE.BufferAttribute(colors, 3));
  brainGeometry.computeVertexNormals();
  brainGeometry.computeBoundingSphere();
  brainMaterial = new THREE.MeshPhysicalMaterial({ color: 0xffffff, vertexColors: true, roughness: 0.66, metalness: 0.01, clearcoat: 0.08, clearcoatRoughness: 0.75, transparent: true, opacity: 0.94, side: THREE.DoubleSide });
  brainMesh = new THREE.Mesh(brainGeometry, brainMaterial);
  brainMesh.name = 'fsaverage-pial';
  scene.add(brainMesh);
  contactGroup = new THREE.Group();
  labelGroup = new THREE.Group();
  scene.add(contactGroup, labelGroup);
  const sphere = new THREE.SphereGeometry(2.65, 24, 16);
  channels.channels.forEach((channel, i) => {
    const material = new THREE.MeshPhysicalMaterial({ color: 0x9adbe4, emissive: 0x173d4a, emissiveIntensity: 0.6, roughness: 0.28, metalness: 0.05, clearcoat: 0.5 });
    const mesh = new THREE.Mesh(sphere, material);
    mesh.position.copy(asMM(channel.mni_xyz_mm));
    mesh.userData.channel = i;
    contactMeshes.push(mesh);
    contactGroup.add(mesh);
    const ring = new THREE.Mesh(new THREE.RingGeometry(3.8, 4.1, 32), new THREE.MeshBasicMaterial({ color: 0xbbeaf0, transparent: true, opacity: 0.55, side: THREE.DoubleSide, depthWrite: false }));
    ring.position.copy(mesh.position);
    ring.userData.channelRing = i;
    contactGroup.add(ring);
    const label = makeLabel(`${i + 1}`);
    label.scale.set(8, 5.8, 1);
    const labelOffset = new THREE.Vector3(i % 2 ? 10 : -10, 9 + Math.floor(i / 2) * 4, 0);
    label.position.copy(mesh.position).add(labelOffset);
    const leader = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints([mesh.position.clone(), label.position.clone()]),
      new THREE.LineBasicMaterial({ color: 0x7898a8, transparent: true, opacity: 0.55, depthTest: false }),
    );
    leader.renderOrder = 9;
    labelGroup.add(leader, label);
  });
  const grid = new THREE.GridHelper(270, 18, 0x345064, 0x233445);
  grid.position.y = -92;
  grid.material.transparent = true;
  grid.material.opacity = 0.18;
  scene.add(grid);
}

function makeLabel(text) {
  const canvas = document.createElement('canvas'); canvas.width = 320; canvas.height = 58;
  const ctx = canvas.getContext('2d');
  ctx.fillStyle = 'rgba(8,16,27,.78)'; ctx.roundRect(1, 1, 318, 56, 10); ctx.fill();
  ctx.strokeStyle = 'rgba(137,205,219,.45)'; ctx.lineWidth = 1; ctx.stroke();
  ctx.fillStyle = '#d7edf1'; ctx.font = '500 22px system-ui'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(text, 160, 30);
  const texture = new THREE.CanvasTexture(canvas); texture.colorSpace = THREE.SRGBColorSpace;
  const sprite = new THREE.Sprite(new THREE.SpriteMaterial({ map: texture, transparent: true, depthTest: false, opacity: 0.84 }));
  sprite.scale.set(32, 5.8, 1); sprite.renderOrder = 10;
  return sprite;
}

function resize() {
  if (!renderer) return;
  const width = $('stage').clientWidth, height = $('stage').clientHeight;
  renderer.setSize(width, height, false);
  camera.aspect = width / Math.max(height, 1); camera.updateProjectionMatrix();
}
function resetCamera() {
  if (!camera) return;
  if (state.device === 'fmri' && fmriController?.ready) { fmriController.resetCamera(); return; }
  const mobile = innerWidth < 850;
  camera.position.set(mobile ? 275 : 210, mobile ? 160 : 112, mobile ? 365 : 255);
  controls.target.set(mobile ? 0 : -24, mobile ? 5 : 0, 0);
  camera.lookAt(controls.target); controls.update();
}
function animate(time = 0) {
  animationId = requestAnimationFrame(animate);
  if (state.device === 'fmri') fmriController?.tick(time);
  if (state.device === 'ieeg' && state.playing && time - state.lastFrame > 850) {
    state.lastFrame = time;
    const rows = windows.filter(w => w.run === state.run);
    const current = rows.findIndex(w => w.window_index === state.window);
    setWindow(rows[(current + 1) % rows.length].window_index, false);
  }
  controls.update();
  contactGroup?.children.forEach(obj => {
    if (obj.userData.channelRing !== undefined) obj.quaternion.copy(camera.quaternion);
  });
  renderer.render(scene, camera);
}

function updateRegionColors() {
  const attr = brainGeometry.getAttribute('color');
  const base = new THREE.Color(0xc3aaa9);
  const selected = new THREE.Color(0xe9c584);
  for (let i = 0; i < surface.vertexCount; i++) {
    const id = surface.regions[i];
    let color;
    if (state.region >= 0 && id === state.region) color = selected;
    else if (state.parcellation) {
      const hue = ((id * 47) % 360) / 360;
      color = new THREE.Color().setHSL(hue, 0.26, state.region >= 0 ? 0.30 : 0.50);
    } else {
      const variation = 0.91 + ((id * 17) % 13) / 100;
      color = base.clone().multiplyScalar(variation);
      if (state.region >= 0) color.multiplyScalar(0.55);
    }
    attr.setXYZ(i, color.r, color.g, color.b);
  }
  attr.needsUpdate = true;
}

function currentRow() { return windows.find(w => w.window_index === state.window) || windows[0]; }
function currentLocalIndex() { return currentRow().local_window; }
function setWindow(index, stop = true) {
  if (stop) pause();
  const row = windows.find(w => w.window_index === Number(index));
  if (!row) return;
  state.window = row.window_index;
  state.run = row.run;
  $('runSelect').value = String(row.run);
  updateRunLimits(false);
  $('windowSlider').value = String(row.local_window);
  const start = row.start_s;
  $('timeLabel').textContent = `${start.toFixed(1)} s`;
  $('traceCursor').textContent = state.run === 0
    ? `当前 1 秒窗：${start.toFixed(0)}–${(start + 1).toFixed(0)} s · 左手握力 z = ${row.grip_left_z.toFixed(2)}`
    : `Run ${state.run} 的模型输出与握力曲线可用；原始连续波形请切回 Run 0。`;
  updateContacts(); drawGrip(); drawTokens(); drawEmbedding(); drawWave();
  if (!$('brainDrawer').hidden && $('drawerKicker').textContent === 'MEASURED ECOG CONTACT') showChannel(state.selectedChannel, false);
}
function updateRunLimits(resetWindow = true) {
  const rows = windows.filter(w => w.run === state.run);
  $('windowSlider').min = rows[0].local_window;
  $('windowSlider').max = rows[rows.length - 1].local_window;
  $('windowSlider').value = resetWindow ? rows[0].local_window : currentLocalIndex();
  if (state.run !== 0) {
    $('traceTitle').textContent = `Run ${state.run} · 原始波形未随示例发布`;
    $('traceCursor').textContent = '模型输出与握力曲线可用；原始连续波形请切回 Run 0。';
  } else $('traceTitle').textContent = 'Run 0 · 20–28 s';
}
function signalValue(windowIndex, channelIndex) {
  if (state.run !== 0 || !signalRun0) return NaN;
  const c = channels.channels.length, offset = windowIndex * c * 500 + channelIndex * 500;
  let sum = 0;
  for (let i = 0; i < 500; i++) { const v = signalRun0[offset + i]; sum += v * v; }
  return Math.sqrt(sum / 500);
}
function updateContacts() {
  const rowIndex = state.window, c = channels.channels.length;
  let values = [];
  if (state.view === 'signal' && state.run === 0) values = channels.channels.map((_, i) => signalValue(state.window, i));
  if (state.view === 'tokens') values = channels.channels.map((_, i) => {
    const a = norms[rowIndex * c * 2 + i * 2], b = norms[rowIndex * c * 2 + i * 2 + 1]; return Math.sqrt(a * a + b * b);
  });
  const finite = values.filter(Number.isFinite), min = Math.min(...finite), max = Math.max(...finite);
  contactMeshes.forEach((mesh, i) => {
    let color = new THREE.Color(0x9adbe4), intensity = 0.6;
    if (values.length && Number.isFinite(values[i])) {
      const t = max > min ? (values[i] - min) / (max - min) : 0.5;
      color = new THREE.Color().setHSL(0.55 - t * 0.53, 0.72, 0.58);
      intensity = 0.5 + t * 1.4;
    }
    if (state.view === 'signal' && state.run !== 0) color = new THREE.Color(0x607482);
    mesh.material.color.copy(color); mesh.material.emissive.copy(color).multiplyScalar(0.35); mesh.material.emissiveIntensity = intensity;
    const selected = i === state.selectedChannel;
    mesh.scale.setScalar(selected ? 1.45 : 1);
  });
}
function colorbar(value, min, max) { return max > min ? (value - min) / (max - min) : 0.5; }

function onSceneClick(event) {
  if (state.device === 'fmri') { fmriController?.pick(event, pointerDown); return; }
  if (!pointerDown || Math.hypot(event.clientX - pointerDown.x, event.clientY - pointerDown.y) > 5 || state.device !== 'ieeg') return;
  const rect = renderer.domElement.getBoundingClientRect();
  pointer.set((event.clientX - rect.left) / rect.width * 2 - 1, -(event.clientY - rect.top) / rect.height * 2 + 1);
  raycaster.setFromCamera(pointer, camera);
  const contactHits = contactGroup.visible ? raycaster.intersectObjects(contactMeshes, false) : [];
  if (contactHits.length) { showChannel(contactHits[0].object.userData.channel); return; }
  const hits = raycaster.intersectObject(brainMesh, false);
  if (hits.length) {
    const face = hits[0].face;
    const region = surface.regions[face.a];
    showRegion(region, hits[0].point);
  }
}
function showChannel(index, open = true) {
  state.selectedChannel = index;
  state.focusPosition = contactMeshes[index].position.clone();
  const ch = channels.channels[index], row = currentRow();
  if (open) $('brainDrawer').hidden = false;
  $('drawerKicker').textContent = 'MEASURED ECOG CONTACT';
  $('drawerTitle').textContent = `${index + 1} · ${ch.name}`;
  $('drawerMeta').innerHTML = `<div><small>MNI 坐标（源文件换算为 mm）</small><b>${ch.mni_xyz_mm.map(v => v.toFixed(2)).join(', ')}</b></div><div><small>来源与类型</small><b>NEMAR nm000405 · ${ch.type}</b></div><div><small>当前分析窗</small><b>Run ${row.run} · ${row.start_s.toFixed(0)}–${(row.start_s + 1).toFixed(0)} s</b></div><div><small>原始分区字段</small><b>${ch.region}</b></div>`;
  const tokenA = norms[state.window * 12 + index * 2], tokenB = norms[state.window * 12 + index * 2 + 1];
  const signal = state.run === 0 ? signalValue(state.window, index) : NaN;
  $('drawerEvidence').innerHTML = `<b>当前真实值</b><br>预处理信号 RMS：${Number.isFinite(signal) ? signal.toFixed(4) : '本页未保存该 Run 的信号'}<br>UBM token L2：${tokenA.toFixed(3)} / ${tokenB.toFixed(3)}<br>左手握力 z：${row.grip_left_z.toFixed(3)} · UBM 留一预测：${row.prediction_ubm_tiny_z.toFixed(3)}`;
  $('drawerNote').textContent = '触点位置保留 BIDS 电极表数值，没有为贴合表面而移动。token 范数不是激活强度或临床指标。';
  $('channelSelect').value = String(index);
  updateContacts(); drawTokens(); drawEmbedding();
}
function showRegion(region, point = null) {
  state.region = region;
  state.focusPosition = point ? point.clone() : null;
  const name = manifest.anatomy.region_names[region] || 'unlabeled';
  $('brainDrawer').hidden = false;
  $('drawerKicker').textContent = 'FSAVERAGE CORTICAL PARCEL';
  $('drawerTitle').textContent = name.replaceAll('ctx-lh-', '左半球 · ').replaceAll('ctx-rh-', '右半球 · ').replaceAll('-', ' ');
  $('drawerMeta').innerHTML = `<div><small>解剖来源</small><b>fsaverage aparc / Desikan–Killiany</b></div><div><small>证据层级</small><b>群体模板分区，不是个体实测脑区</b></div><div><small>区域编号</small><b>${region}</b></div><div><small>坐标</small><b>FreeSurfer surface RAS · mm</b></div>`;
  $('drawerEvidence').innerHTML = '<b>显示边界</b><br>网格经过 78% 目标简化；分区标签来自最近原始顶点。点击高亮不改变触点、信号或模型输出。';
  $('drawerNote').textContent = '没有根据邻近 ECoG 触点向该脑区推断活动，也没有独立几何配准误差结论。';
  updateRegionColors();
}

function canvasContext(id) {
  const canvas = $(id), ctx = canvas.getContext('2d');
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  ctx.fillStyle = '#0b141d'; ctx.fillRect(0, 0, canvas.width, canvas.height);
  return { canvas, ctx, w: canvas.width, h: canvas.height };
}
function drawWave() {
  const { ctx, w, h } = canvasContext('waveCanvas');
  if (state.run !== 0) {
    ctx.fillStyle = '#7e96a5'; ctx.font = '20px system-ui'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    ctx.fillText(`Run ${state.run} 的原始连续波形未随本页保存`, w / 2, h / 2 - 15);
    ctx.fillStyle = '#607b8b'; ctx.font = '16px system-ui'; ctx.fillText('切回 Run 0 查看实测 ECoG；模型输出与握力曲线仍可使用', w / 2, h / 2 + 20);
    return;
  }
  const c = channels.channels.length, n = manifest.recording.raw_example.sample_count;
  const left = 50, right = w - 18, top = 8, rowH = (h - 24) / 7;
  ctx.font = '15px system-ui'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (let ch = 0; ch < c; ch++) {
    const y0 = top + rowH * (ch + 0.5);
    let maxAbs = 1e-12;
    for (let i = 0; i < n; i++) maxAbs = Math.max(maxAbs, Math.abs(rawExample[ch * n + i]));
    ctx.strokeStyle = 'rgba(102,139,158,.17)'; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(left, y0); ctx.lineTo(right, y0); ctx.stroke();
    ctx.strokeStyle = '#67c8dc'; ctx.lineWidth = 1.05; ctx.beginPath();
    for (let x = 0; x < right - left; x++) {
      const idx = Math.min(n - 1, Math.floor(x / (right - left) * n));
      const y = y0 - rawExample[ch * n + idx] / maxAbs * rowH * 0.38;
      x === 0 ? ctx.moveTo(left + x, y) : ctx.lineTo(left + x, y);
    }
    ctx.stroke(); ctx.fillStyle = '#6f8c9c'; ctx.fillText(channels.channels[ch].name, left - 8, y0);
  }
  const y0 = top + rowH * 6.5;
  let gripMin = Infinity, gripMax = -Infinity;
  for (const v of rawGrip) { gripMin = Math.min(gripMin, v); gripMax = Math.max(gripMax, v); }
  ctx.strokeStyle = '#e2be83'; ctx.lineWidth = 1.7; ctx.beginPath();
  for (let x = 0; x < right - left; x++) {
    const idx = Math.min(n - 1, Math.floor(x / (right - left) * n));
    const y = y0 - (rawGrip[idx] - gripMin) / Math.max(gripMax - gripMin, 1e-9) * rowH * 0.65 + rowH * 0.2;
    x === 0 ? ctx.moveTo(left + x, y) : ctx.lineTo(left + x, y);
  }
  ctx.stroke(); ctx.fillStyle = '#9c8b72'; ctx.fillText('左手握力', left - 8, y0);
  if (state.run === 0 && currentRow().start_s >= run0Start && currentRow().start_s < run0Start + 8) {
    const x = left + (currentRow().start_s - run0Start + 0.5) / 8 * (right - left);
    ctx.strokeStyle = 'rgba(238,237,255,.8)'; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(x, 3); ctx.lineTo(x, h - 4); ctx.stroke();
  }
}
function drawGrip() {
  const { ctx, w, h } = canvasContext('gripCanvas');
  const rows = windows.filter(x => x.run === state.run), left = 43, right = w - 12, top = 18, bottom = h - 28;
  const vals = rows.flatMap(r => [r.grip_left_z, r.prediction_ubm_tiny_z, r.prediction_band_power_z]);
  let min = Math.min(...vals), max = Math.max(...vals); const pad = Math.max((max - min) * 0.08, 0.1); min -= pad; max += pad;
  ctx.font = '15px system-ui'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (let i = 0; i <= 4; i++) {
    const y = top + (bottom - top) * i / 4;
    ctx.strokeStyle = 'rgba(93,128,148,.18)'; ctx.beginPath(); ctx.moveTo(left, y); ctx.lineTo(right, y); ctx.stroke();
    ctx.fillStyle = '#627e8e'; ctx.fillText((max - (max - min) * i / 4).toFixed(1), left - 7, y);
  }
  const series = [['grip_left_z', '#d9c5ad', 2.3], ['prediction_band_power_z', '#67c8dc', 1.35], ['prediction_ubm_tiny_z', '#a9a4e8', 1.9]];
  for (const [key, color, width] of series) {
    ctx.strokeStyle = color; ctx.lineWidth = width; ctx.beginPath();
    rows.forEach((r, i) => { const x = left + i / Math.max(rows.length - 1, 1) * (right - left), y = bottom - (r[key] - min) / (max - min) * (bottom - top); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }); ctx.stroke();
  }
  const current = rows.findIndex(r => r.window_index === state.window);
  if (current >= 0) { const x = left + current / Math.max(rows.length - 1, 1) * (right - left); ctx.strokeStyle = 'rgba(238,237,255,.72)'; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(x, top); ctx.lineTo(x, bottom); ctx.stroke(); }
  ctx.textAlign = 'center'; ctx.fillStyle = '#6c8796'; ctx.fillText(`Run ${state.run} · ${rows.length} 个连续 1 秒窗`, (left + right) / 2, h - 9);
}
function drawTokens() {
  const { ctx, w, h } = canvasContext('tokenCanvas');
  const ch = state.selectedChannel, left = 58, top = 28, cw = (w - left - 20) / 24, rh = 58;
  const maxAbs = manifest.model.file_layout.find(x => x.name === 'token_group_means_int8').quantization_max_abs;
  ctx.font = '16px system-ui'; ctx.textAlign = 'left'; ctx.fillStyle = '#879eac'; ctx.fillText(`${channels.channels[ch].name} · 2 × 24 组`, left, 17);
  for (let patch = 0; patch < 2; patch++) for (let group = 0; group < 24; group++) {
    const index = (state.window * 12 + ch * 2 + patch) * 24 + group;
    const value = tokenGroups[index] / 127 * maxAbs;
    const t = Math.min(1, Math.abs(value) / maxAbs);
    ctx.fillStyle = value >= 0 ? `rgba(224,157,125,${0.15 + 0.85 * t})` : `rgba(100,181,211,${0.15 + 0.85 * t})`;
    ctx.fillRect(left + group * cw, top + patch * (rh + 25), cw - 2, rh);
  }
  ctx.fillStyle = '#718b9b'; ctx.textAlign = 'right'; ctx.fillText('0–0.5 s', left - 8, top + rh / 2); ctx.fillText('0.5–1 s', left - 8, top + rh + 25 + rh / 2);
  const a = norms[state.window * 12 + ch * 2], b = norms[state.window * 12 + ch * 2 + 1];
  $('tokenReadout').innerHTML = `窗口 ${state.window} · ${channels.channels[ch].name}<br>token L2：${a.toFixed(4)} / ${b.toFixed(4)} · 组均值范围 ±${maxAbs.toFixed(4)}`;
}
function drawEmbedding() {
  const { ctx, w, h } = canvasContext('embeddingCanvas');
  const count = manifest.recording.window_count, left = 25, right = w - 15, top = 15, bottom = h - 24;
  let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
  for (let i = 0; i < count; i++) { const x = embeddingPCA[i * 8], y = embeddingPCA[i * 8 + 1]; minX = Math.min(minX, x); maxX = Math.max(maxX, x); minY = Math.min(minY, y); maxY = Math.max(maxY, y); }
  const xy = i => [left + (embeddingPCA[i * 8] - minX) / Math.max(maxX - minX, 1e-9) * (right - left), bottom - (embeddingPCA[i * 8 + 1] - minY) / Math.max(maxY - minY, 1e-9) * (bottom - top)];
  const runColors = ['#a9a4e8', '#67c8dc', '#e2be83', '#d58ea7'];
  for (let i = 0; i < count; i++) { const [x, y] = xy(i); ctx.fillStyle = runColors[windows[i].run]; ctx.globalAlpha = 0.42; ctx.beginPath(); ctx.arc(x, y, 2.2, 0, Math.PI * 2); ctx.fill(); }
  ctx.globalAlpha = 1; const [x, y] = xy(state.window); ctx.strokeStyle = '#ffffff'; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(x, y, 6, 0, Math.PI * 2); ctx.stroke();
  ctx.font = '15px system-ui'; ctx.fillStyle = '#6f8998'; ctx.textAlign = 'left'; ctx.fillText('UBM mean embedding · PCA 1 / 2', left, h - 6);
}

function setIEEGEnabled(enabled) {
  $('displaySection').querySelectorAll('button,input').forEach(x => x.disabled = !enabled);
  $('decoderSection').querySelectorAll('button,input,select').forEach(x => x.disabled = !enabled);
  $('tokenSection').querySelectorAll('button,input,select').forEach(x => x.disabled = !enabled);
  if (enabled) updateCutState();
}
async function selectDevice(device) {
  if (device === 'fmri') {
    pause();
    const request = (selectDevice.pendingRequest || 0) + 1;
    selectDevice.pendingRequest = request;
    document.querySelectorAll('[data-device]').forEach(button => { button.disabled = true; button.setAttribute('aria-pressed', String(button.dataset.device === 'fmri')); });
    $('deviceNote').innerHTML = '<b class="available">fMRI · 正在读取真实体素资产</b><br>首次切换需要下载延迟资产；ECoG 页面保持可用，完成后才切换场景。';
    try {
      if (!fmriController) {
        const { BrainFMRI } = await import('./brain_fmri.js');
        fmriController = new BrainFMRI({
          THREE, scene, camera, controls, renderer, brainMesh, contactGroup, labelGroup,
          toast, ecogWindowCount: manifest.recording.window_count,
        });
        await fmriController.load();
      }
      if (request !== selectDevice.pendingRequest) return;
      state.device = 'fmri';
      document.body.classList.remove('no-device-data');
      setIEEGEnabled(true);
      fmriController.activate();
      const info = DEVICE_INFO.fmri;
      $('deviceNote').innerHTML = `<b class="${info.cls}">${info.title}</b><br>${info.body}`;
      window.__fmriReady = true;
    } catch (error) {
      state.device = 'ieeg';
      if (fmriController && !fmriController.ready) { fmriController.group?.removeFromParent(); fmriController = null; }
      document.querySelectorAll('[data-device]').forEach(button => button.setAttribute('aria-pressed', String(button.dataset.device === 'ieeg')));
      $('deviceNote').innerHTML = `<b class="unavailable">fMRI 载入失败</b><br>${String(error.message || error)}。已保留原 ECoG 场景，请检查资产或网络后重试。`;
      toast('fMRI 未载入；没有生成替代或模拟数据');
      window.__fmriReady = false;
      window.__fmriError = String(error.stack || error);
    } finally {
      document.querySelectorAll('[data-device]').forEach(button => button.disabled = false);
    }
    return;
  }
  if (fmriController?.active) fmriController.deactivate();
  state.device = device; pause();
  document.querySelectorAll('[data-device]').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.device === device)));
  const info = DEVICE_INFO[device];
  $('deviceNote').innerHTML = `<b class="${info.cls}">${info.title}</b><br>${info.body}`;
  const active = device === 'ieeg';
  document.body.classList.toggle('no-device-data', !active);
  setIEEGEnabled(active);
  brainMesh.visible = true;
  contactGroup.visible = $('contactsToggle').checked;
  labelGroup.visible = $('contactsToggle').checked;
  updateRunLimits(false);
  if (!active) {
    document.querySelector('.brain-warning span').textContent = `${device.toUpperCase()} 尚未运行真实数据；当前仍显示 fsaverage 模板与已发布的 iEEG 触点，不生成该设备的模拟活动。`;
    document.querySelector('.brain-warning b').textContent = '无设备数据';
  } else {
    document.querySelector('.brain-warning span').textContent = 'fsaverage 不是该受试者的个体脑重建；触点与模板仅作标称 MNI 空间叠放，独立配准误差未验证。';
    document.querySelector('.brain-warning b').textContent = '研究视图';
    updateRegionColors(); setWindow(state.window, false);
  }
}
function updateCutState() { $('cutSlider').disabled = !$('cutawayToggle').checked || state.device !== 'ieeg'; }
function pause() { state.playing = false; $('playBtn').textContent = '播放分析窗'; $('playBtn').setAttribute('aria-pressed', 'false'); }
function setView(view) {
  state.view = view;
  document.querySelectorAll('[data-view]').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.view === view)));
  const notes = { anatomy: '显示脑表面与触点原始位置，不把触点活动插值成全脑激活。', signal: '触点颜色表示当前 1 秒、官方预处理后 ECoG 的 RMS；Run 1–3 未发布连续信号时保持灰色。', tokens: '触点颜色表示当前窗口两个真实 192 维 UBM token 的合成 L2 范数；不是神经激活强度。' };
  $('viewNote').textContent = notes[view]; updateContacts();
}

function setupUI() {
  for (const button of document.querySelectorAll('[data-collapse]')) button.addEventListener('click', () => {
    const body = $(button.dataset.collapse), collapsed = body.classList.toggle('collapsed');
    button.setAttribute('aria-expanded', String(!collapsed)); button.lastElementChild.textContent = collapsed ? '+' : '−';
  });
  document.querySelectorAll('[data-device]').forEach(b => b.addEventListener('click', () => selectDevice(b.dataset.device)));
  document.querySelectorAll('[data-view]').forEach(b => b.addEventListener('click', () => setView(b.dataset.view)));
  channels.channels.forEach((ch, i) => $('channelSelect').add(new Option(`${i + 1} · ${ch.name}`, String(i))));
  $('channelSelect').value = '0';
  $('channelSelect').onchange = e => showChannel(Number(e.target.value));
  $('runSelect').onchange = e => { pause(); state.run = Number(e.target.value); const first = windows.find(w => w.run === state.run); setWindow(first.window_index, false); updateRunLimits(); };
  $('windowSlider').oninput = e => { const local = Number(e.target.value); const row = windows.find(w => w.run === state.run && w.local_window === local); if (row) setWindow(row.window_index); };
  $('playBtn').onclick = () => { state.playing = !state.playing; $('playBtn').textContent = state.playing ? '暂停' : '播放分析窗'; $('playBtn').setAttribute('aria-pressed', String(state.playing)); };
  $('parcellationToggle').onchange = e => { state.parcellation = e.target.checked; state.region = -1; updateRegionColors(); };
  $('contactsToggle').onchange = e => { contactGroup.visible = e.target.checked; labelGroup.visible = e.target.checked; };
  $('cutawayToggle').onchange = e => { brainMaterial.clippingPlanes = e.target.checked ? [clipPlane] : []; brainMaterial.needsUpdate = true; updateCutState(); };
  $('cutSlider').oninput = e => { clipPlane.constant = Number(e.target.value); $('cutValue').textContent = `${e.target.value} mm`; };
  $('opacitySlider').oninput = e => { brainMaterial.opacity = Number(e.target.value); $('opacityValue').textContent = Number(e.target.value).toFixed(2); };
  $('resetView').onclick = () => { resetCamera(); toast('已恢复三维构图，数据选择保持不变'); };
  $('rotateView').onclick = e => { controls.autoRotate = !controls.autoRotate; e.currentTarget.setAttribute('aria-pressed', String(controls.autoRotate)); };
  $('panelToggle').onclick = () => { document.body.classList.toggle('panel-hidden'); $('panelToggle').setAttribute('aria-pressed', String(!document.body.classList.contains('panel-hidden'))); resize(); };
  $('closeDrawer').onclick = () => { $('brainDrawer').hidden = true; state.region = -1; updateRegionColors(); };
  $('clearSelection').onclick = () => {
    $('brainDrawer').hidden = true;
    if (state.device === 'fmri') { fmriController?.clearSelection(); return; }
    state.region = -1; state.selectedChannel = 0; updateRegionColors(); updateContacts();
  };
  $('focusSelection').onclick = () => {
    if (state.device === 'fmri') { fmriController?.focusSelection(); return; }
    const target = state.focusPosition || contactMeshes[state.selectedChannel].position;
    controls.target.copy(target); camera.position.copy(target).add(new THREE.Vector3(80, 45, 95)); controls.update();
  };
  $('reloadBtn').onclick = () => location.reload();
  selectDevice('ieeg'); updateRunLimits(false);
}

async function init() {
  try {
    setupRenderer(); buildDummyWhileLoading();
    await loadData();
    buildBrain();
    setupUI();
    const defaultRow = windows.find(w => w.run === 0 && w.start_s === 20) || windows[0];
    setWindow(defaultRow.window_index, false);
    drawWave(); drawGrip(); drawTokens(); drawEmbedding();
    document.body.classList.add('body-ready');
    $('fatal').hidden = true;
    animate();
    window.__brainReady = true;
    window.__brainApp = {
      state, manifest, scene, camera, controls, renderer,
      setWindow, selectDevice, setView, showChannel, showRegion,
      getFMRI: () => fmriController,
      report: () => ({
        ready: !!window.__brainReady, device: state.device, view: state.view,
        run: state.run, window: state.window, selectedChannel: state.selectedChannel,
        vertices: surface.vertexCount, faces: surface.faceCount,
        contacts: contactMeshes.length, windows: windows.length,
        drawCalls: renderer.info.render.calls, errors: window.__errs,
        fmri: fmriController?.report() || null,
      }),
    };
  } catch (error) {
    console.error(error);
    $('loading').hidden = true; $('fatal').hidden = false; $('fatalText').textContent = String(error.message || error);
    window.__brainReady = false; window.__brainError = String(error.stack || error);
  }
}
function buildDummyWhileLoading() { /* The canvas stays empty until every measured asset passes validation. */ }

init();
