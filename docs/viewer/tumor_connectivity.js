import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const TC_URL = './data/coda/connectivity/tumor_connectivity.json';
const TC_MESH = './data/coda/connectivity/coda_tumor_connectivity_mesh.bin.gz';
const TC_POSTER = './data/coda/connectivity/tumor_connectivity_poster.png';
const TC_CSV = './data/coda/connectivity/tumor_connectivity_components.csv';
const $ = id => document.getElementById(id);
const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt = value => Number(value || 0).toLocaleString('zh-CN');
const state = {
  data: null, error: null, loading: false, sceneReady: false, currentZ: null,
  renderer: null, scene: null, camera: null, controls: null, mesh: null,
  graph: null, nodes: null, plane: null, center: null, frame: 0,
  playing: false, timer: null, previousFocus: null, sliceCenters: [], xyBounds: null,
};

function stopPlay() {
  state.playing = false;
  if (state.timer) clearInterval(state.timer);
  state.timer = null;
  if ($('tcPlayBtn')) $('tcPlayBtn').textContent = '播放 Z 层';
}

function makePanel() {
  const dialog = document.createElement('section');
  dialog.id = 'tcDialog';
  dialog.className = 'tc-dialog';
  dialog.setAttribute('role', 'dialog');
  dialog.setAttribute('aria-modal', 'true');
  dialog.setAttribute('aria-labelledby', 'tcTitle');
  dialog.innerHTML = `
    <header class="tc-head">
      <div><h2 id="tcTitle">肿瘤三维空间连接性 <span class="tc-badge">CODA 实测连续切片</span></h2>
      <p>同一层分离，跨层相连 · 参考 Storrs et al. Figure 3B 的分析思想，不使用其乳腺癌几何</p></div>
      <button id="tcCloseBtn" aria-label="关闭肿瘤三维连接性面板">关闭 Esc</button>
    </header>
    <div class="tc-body">
      <div id="tcError" role="alert"></div>
      <div class="tc-controls">
        <label>实测断面（仅源数据已有层）<span class="tc-z-control"><input id="tcZ" type="range" step="1" value="0"><output id="tcZLabel" for="tcZ">—</output></span></label>
        <button id="tcPlayBtn">播放 Z 层</button>
        <button id="tcMultiBtn">定位最多分离岛</button>
        <label class="tc-check"><input id="tcGraph" type="checkbox" checked> 显示跨层质心连接</label>
      </div>
      <div class="tc-stats">
        <div class="tc-stat"><small>26 邻域三维分量</small><strong id="tcStatComponent">—</strong></div>
        <div class="tc-stat"><small>该分量实测 cancer 体素</small><strong id="tcStatVoxels">—</strong></div>
        <div class="tc-stat"><small>实测 Z 层 / 跨度</small><strong id="tcStatLayers">—</strong></div>
        <div class="tc-stat"><small>当前层独立二维岛</small><strong id="tcStatIslands">—</strong></div>
        <div class="tc-stat"><small>当前岛间最大质心距离</small><strong id="tcStatDistance">—</strong></div>
      </div>
      <div class="tc-grid">
        <figure class="tc-view">
          <div class="tc-view-head"><span>三维连通体 + 跨层岛图</span><span>拖动旋转 · 滚轮缩放 · 颜色仅表示 Z</span></div>
          <div class="tc-canvas-wrap"><canvas id="tc3d" aria-label="CODA 肿瘤三维连通体，可用鼠标或触控旋转"></canvas><img id="tcPoster" class="tc-poster" src="${TC_POSTER}" alt="CODA 实测肿瘤连通分量静态三维图"></div>
          <figcaption>绿色到橙色表示 Z 层，不表示肿瘤分期。细线连接相邻实测断面的二维岛质心，是派生连接示意，不是导管、血管或细胞迁移路径。</figcaption>
        </figure>
        <figure class="tc-view">
          <div class="tc-view-head"><span>当前实测断面的二维分离岛</span><span>点击岛可查看体素数与质心</span></div>
          <div class="tc-canvas-wrap"><canvas id="tcSlice" aria-label="当前 CODA 断面的肿瘤二维岛轮廓"></canvas></div>
          <figcaption>轮廓直接由当前层 cancer 分类体素提取；虚线只比较岛质心距离。所有岛在三维中属于同一分量。<span id="tcIslandInfo"></span></figcaption>
        </figure>
      </div>
      <div id="tcSource" class="tc-source"></div>
    </div>`;
  document.body.appendChild(dialog);
  $('tcCloseBtn').onclick = closePanel;
  $('tcPlayBtn').onclick = togglePlay;
  $('tcMultiBtn').onclick = focusMultiIsland;
  $('tcGraph').onchange = () => {
    if (state.graph) state.graph.visible = $('tcGraph').checked;
    if (state.nodes) state.nodes.visible = $('tcGraph').checked;
  };
  $('tcZ').oninput = () => setZ(+$('tcZ').value);
  $('tcSlice').addEventListener('click', inspectIsland);
  dialog.addEventListener('keydown', event => {
    if (event.key === 'Escape') { event.preventDefault(); closePanel(); }
    if (event.key === 'Tab') {
      const controls = [...dialog.querySelectorAll('button:not(:disabled), input:not(:disabled), select, a[href], summary')];
      if (!controls.length) return;
      const first = controls[0], last = controls[controls.length - 1];
      if (event.shiftKey && document.activeElement === first) { event.preventDefault(); last.focus(); }
      else if (!event.shiftKey && document.activeElement === last) { event.preventDefault(); first.focus(); }
    }
  });
}

async function loadManifest() {
  if (state.loading || state.data) return;
  state.loading = true;
  $('tcOpenBtn').disabled = true;
  $('tcSummary').textContent = '正在读取服务器计算的 CODA 三维连通域…';
  try {
    const response = await fetch(TC_URL, { cache: 'no-store' });
    if (!response.ok) throw new Error(`HTTP ${response.status}：无法读取肿瘤连接性数据`);
    const data = await response.json();
    if (data.schema !== 'morphgen-coda-tumour-connectivity-v1' || !data.slices?.length || !data.nodes?.length) throw new Error('连接性数据不完整');
    state.data = data;
    state.error = null;
    state.currentZ = data.slices[0].z_zero_based;
    const selected = data.summary.selected_component;
    $('tcSummary').innerHTML = `<b>分量 #${selected.id}</b>：${fmt(selected.voxels)} 个体素，${data.slices.length} 层，最多 ${selected.max_islands_in_one_slice} 个二维岛。<br>全肺 cancer 标签 ${fmt(data.summary.source_cancer_voxels)} 个体素，共 ${fmt(data.summary.components_26_connected)} 个三维分量。`;
    $('tcOpenBtn').disabled = false;
  } catch (error) {
    state.error = String(error.message || error);
    $('tcSummary').innerHTML = `<span style="color:#ffc8ba">无数据：${esc(state.error)}；不生成虚构连接。</span>`;
  } finally {
    state.loading = false;
  }
}

function openPanel() {
  if (!state.data || !$('tcOpenBtn') || $('tcOpenBtn').disabled) return;
  state.previousFocus = document.activeElement;
  if (!$('tcDialog')) makePanel();
  $('tcDialog').classList.add('open');
  $('tcCloseBtn').focus();
  renderSource();
  if (!state.sceneReady) loadScene().catch(showError);
  else {
    resizeScene();
    setZ(state.currentZ);
  }
}

function closePanel() {
  stopPlay();
  if ($('tcDialog')) $('tcDialog').classList.remove('open');
  if (state.previousFocus?.focus) state.previousFocus.focus();
  else $('tcOpenBtn')?.focus();
}

function showError(error) {
  const message = String(error.message || error);
  state.error = message;
  if ($('tcError')) $('tcError').innerHTML = `<div class="tc-error">三维视图载入失败：${esc(message)}。静态实测图和二维断面仍可使用；不以合成几何替代。</div>`;
  if ($('tcPoster')) $('tcPoster').style.display = 'block';
}

function renderSource() {
  const d = state.data;
  $('tcSource').innerHTML = `
    <b>数据与方法</b>：${esc(d.source.specimen)}，${d.source.sections} 层，层间距 ${d.source.section_spacing_um} µm，原始体素 ${d.source.voxel_yxz_um.join(' × ')} µm（Y × X × Z）。
    三维使用 <b>26 邻域</b>，单层岛使用 8 邻域；分量选择规则、网格与质心图均为服务器固定流程。<br>
    实测来源：<a href="${esc(d.source.paper_url)}" target="_blank" rel="noopener">Kiemen et al. CODA, Nature Methods 2022</a> ·
    <a href="${esc(d.source.project_url)}" target="_blank" rel="noopener">本项目 150 层肺体积与溯源</a> ·
    概念参考：<a href="${esc(d.reference.url)}" target="_blank" rel="noopener">Storrs et al., Cancer Discovery 2026, Fig. 3B</a> ·
    <a href="${TC_CSV}" download>下载全部三维分量统计 CSV</a>。
    <details><summary>查看选择规则与适用边界</summary><p>${esc(d.method.selection_rule)}</p><ul>${d.limitations.map(item => `<li>${esc(item)}</li>`).join('')}</ul></details>`;
}

async function gunzip(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`HTTP ${response.status}：${url}`);
  if ((response.headers.get('Content-Encoding') || '').includes('gzip')) return response.arrayBuffer();
  return new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
}

function xyzFromNode(node) {
  const c = node.centroid_yxz_um;
  return new THREE.Vector3(c[1], c[0], c[2]).sub(state.center);
}

async function loadScene() {
  $('tcError').innerHTML = '';
  const buffer = await gunzip(TC_MESH);
  const header = new Uint32Array(buffer, 0, 2);
  const nv = header[0], nf = header[1];
  if (!nv || !nf || buffer.byteLength !== 8 + nv * 12 + nf * 12) throw new Error('连接性网格尺寸校验失败');
  const vertices = new Float32Array(buffer, 8, nv * 3);
  const indices = new Uint32Array(buffer, 8 + nv * 12, nf * 3);
  const d = state.data;
  const min = new THREE.Vector3(...d.bounds_xyz_um.min), max = new THREE.Vector3(...d.bounds_xyz_um.max);
  state.center = min.clone().add(max).multiplyScalar(0.5);

  const canvas = $('tc3d');
  state.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, preserveDrawingBuffer: true });
  state.renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 1.5));
  state.renderer.outputColorSpace = THREE.SRGBColorSpace;
  state.renderer.toneMapping = THREE.ACESFilmicToneMapping;
  state.renderer.toneMappingExposure = 1.1;
  state.scene = new THREE.Scene();
  state.scene.background = new THREE.Color(0x10181f);
  state.camera = new THREE.PerspectiveCamera(38, 1, 0.1, 5000);
  state.controls = new OrbitControls(state.camera, canvas);
  state.controls.enableDamping = true;
  state.controls.dampingFactor = 0.08;
  state.scene.add(new THREE.HemisphereLight(0xe5f4f5, 0x25313c, 1.8));
  const key = new THREE.DirectionalLight(0xffe6cf, 2.4); key.position.set(160, 220, 180); state.scene.add(key);
  const rim = new THREE.DirectionalLight(0x88b9dd, 1.2); rim.position.set(-180, 30, -140); state.scene.add(rim);

  const geometry = new THREE.BufferGeometry();
  const positions = new Float32Array(vertices);
  const colors = new Float32Array(nv * 3);
  const low = new THREE.Color(0x42c6b5), high = new THREE.Color(0xeea05c);
  const zMin = d.slices[0].z_um, zMax = d.slices[d.slices.length - 1].z_um;
  for (let i = 0; i < nv; i++) {
    positions[i * 3] -= state.center.x;
    positions[i * 3 + 1] -= state.center.y;
    positions[i * 3 + 2] -= state.center.z;
    const t = THREE.MathUtils.clamp((vertices[i * 3 + 2] - zMin) / Math.max(1, zMax - zMin), 0, 1);
    const color = low.clone().lerp(high, t);
    color.toArray(colors, i * 3);
  }
  geometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  geometry.setAttribute('color', new THREE.BufferAttribute(colors, 3));
  geometry.setIndex(new THREE.BufferAttribute(indices, 1));
  geometry.computeVertexNormals();
  const material = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.55, metalness: 0.03, side: THREE.DoubleSide });
  state.mesh = new THREE.Mesh(geometry, material);
  state.scene.add(state.mesh);

  const edgePositions = [];
  for (const [a, b] of d.edges) {
    const va = xyzFromNode(d.nodes[a]), vb = xyzFromNode(d.nodes[b]);
    edgePositions.push(va.x, va.y, va.z, vb.x, vb.y, vb.z);
  }
  const edgeGeometry = new THREE.BufferGeometry();
  edgeGeometry.setAttribute('position', new THREE.Float32BufferAttribute(edgePositions, 3));
  state.graph = new THREE.LineSegments(edgeGeometry, new THREE.LineBasicMaterial({ color: 0xb8e4e4, transparent: true, opacity: 0.68, depthWrite: false }));
  state.scene.add(state.graph);

  state.nodes = new THREE.Group();
  const sphere = new THREE.SphereGeometry(1.7, 10, 8);
  for (const node of d.nodes) {
    const t = THREE.MathUtils.clamp((node.z_zero_based * 10 - zMin) / Math.max(1, zMax - zMin), 0, 1);
    const dot = new THREE.Mesh(sphere, new THREE.MeshBasicMaterial({ color: low.clone().lerp(high, t) }));
    dot.position.copy(xyzFromNode(node));
    dot.userData.nodeId = node.id;
    state.nodes.add(dot);
  }
  state.scene.add(state.nodes);

  const size = max.clone().sub(min);
  const planeGeometry = new THREE.PlaneGeometry(size.x * 1.18, size.y * 1.18);
  state.plane = new THREE.Mesh(planeGeometry, new THREE.MeshBasicMaterial({ color: 0xe5f2f2, transparent: true, opacity: 0.09, side: THREE.DoubleSide, depthWrite: false }));
  state.scene.add(state.plane);
  const box = new THREE.Box3(min, max);
  const helper = new THREE.Box3Helper(box.translate(state.center.clone().negate()), 0x4d6872);
  helper.material.transparent = true; helper.material.opacity = 0.32; state.scene.add(helper);

  const radius = Math.max(size.x, size.y, size.z);
  state.camera.position.set(radius * 1.25, -radius * 1.65, radius * 1.12);
  state.controls.target.set(0, 0, 0);
  state.controls.update();
  state.sceneReady = true;
  resizeScene();
  const slider = $('tcZ');
  slider.min = d.slices[0].z_zero_based;
  slider.max = d.slices[d.slices.length - 1].z_zero_based;
  slider.value = state.currentZ;
  $('tcStatComponent').textContent = `#${d.summary.selected_component.id}`;
  $('tcStatVoxels').textContent = fmt(d.summary.selected_component.voxels);
  $('tcStatLayers').textContent = `${d.slices.length} / ${d.summary.selected_component.z_span_um} µm`;
  setZ(state.currentZ);
  $('tcPoster').style.display = 'none';
  new ResizeObserver(resizeScene).observe(canvas.parentElement);
  animate();
}

function resizeScene() {
  if (!state.renderer || !$('tc3d')) return;
  const rect = $('tc3d').parentElement.getBoundingClientRect();
  const width = Math.max(280, Math.floor(rect.width)), height = Math.max(280, Math.floor(rect.height));
  state.renderer.setSize(width, height, false);
  state.camera.aspect = width / height;
  state.camera.updateProjectionMatrix();
  drawSlice();
}

function animate() {
  if (!state.sceneReady) return;
  state.frame = requestAnimationFrame(animate);
  if ($('tcDialog')?.classList.contains('open')) {
    state.controls.update();
    state.renderer.render(state.scene, state.camera);
  }
}

function setZ(z) {
  if (!state.data) return null;
  const slices = state.data.slices;
  const nearest = slices.reduce((best, item) => Math.abs(item.z_zero_based - z) < Math.abs(best.z_zero_based - z) ? item : best, slices[0]);
  state.currentZ = nearest.z_zero_based;
  if ($('tcZ')) {
    $('tcZ').value = nearest.z_zero_based;
    $('tcZLabel').textContent = `z=${nearest.z_zero_based} · ${nearest.z_um} µm`;
  }
  if ($('tcStatIslands')) $('tcStatIslands').textContent = `${nearest.islands.length} 个`;
  if ($('tcStatDistance')) $('tcStatDistance').textContent = `${nearest.max_centroid_separation_um.toFixed(1)} µm`;
  if (state.plane) state.plane.position.z = nearest.z_um - state.center.z;
  $('tcIslandInfo').textContent = '';
  drawSlice();
  return report();
}

function focusMultiIsland() {
  if (!state.data) return;
  stopPlay();
  const target = state.data.slices.reduce((best, item) =>
    (item.islands.length > best.islands.length ||
    (item.islands.length === best.islands.length && item.max_centroid_separation_um > best.max_centroid_separation_um)) ? item : best,
    state.data.slices[0]);
  setZ(target.z_zero_based);
}

function togglePlay() {
  if (state.playing) { stopPlay(); return; }
  if (!state.data) return;
  state.playing = true;
  $('tcPlayBtn').textContent = '暂停 Z 层';
  state.timer = setInterval(() => {
    const slices = state.data.slices;
    const index = slices.findIndex(item => item.z_zero_based === state.currentZ);
    setZ(slices[(index + 1) % slices.length].z_zero_based);
  }, 650);
}

function computeXYBounds() {
  const xs = [], ys = [];
  for (const slice of state.data.slices) for (const island of slice.islands) for (const polygon of island.contours_xy_um) for (const point of polygon) {
    xs.push(point[0]); ys.push(point[1]);
  }
  return { minX: Math.min(...xs), maxX: Math.max(...xs), minY: Math.min(...ys), maxY: Math.max(...ys) };
}

function drawSlice() {
  if (!state.data || !$('tcSlice')) return;
  const canvas = $('tcSlice');
  const rect = canvas.parentElement.getBoundingClientRect();
  const width = Math.max(280, Math.floor(rect.width)), height = Math.max(280, Math.floor(rect.height));
  const dpr = Math.min(devicePixelRatio || 1, 2);
  if (canvas.width !== Math.floor(width * dpr) || canvas.height !== Math.floor(height * dpr)) {
    canvas.width = Math.floor(width * dpr); canvas.height = Math.floor(height * dpr);
  }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.fillStyle = '#10181f'; ctx.fillRect(0, 0, width, height);
  const slice = state.data.slices.find(item => item.z_zero_based === state.currentZ) || state.data.slices[0];
  if (!state.xyBounds) state.xyBounds = computeXYBounds();
  const b = state.xyBounds;
  const margin = { left: 56, right: 28, top: 58, bottom: 42 };
  const sx = (width - margin.left - margin.right) / Math.max(1, b.maxX - b.minX);
  const sy = (height - margin.top - margin.bottom) / Math.max(1, b.maxY - b.minY);
  const scale = Math.min(sx, sy);
  const usedW = (b.maxX - b.minX) * scale, usedH = (b.maxY - b.minY) * scale;
  const left = margin.left + (width - margin.left - margin.right - usedW) / 2;
  const top = margin.top + (height - margin.top - margin.bottom - usedH) / 2;
  const project = point => [left + (point[0] - b.minX) * scale, top + (b.maxY - point[1]) * scale];
  const colors = ['#ef8354', '#4cc9c0', '#f2c14e', '#b497e7', '#70a1d7', '#d76c9f'];
  ctx.font = '12px system-ui, "Microsoft YaHei", sans-serif';
  ctx.fillStyle = '#dce8eb';
  ctx.fillText(`实测断面 z=${slice.z_zero_based} · ${slice.z_um} µm`, 16, 23);
  ctx.fillStyle = '#a9bdc5';
  ctx.fillText(`${slice.islands.length} 个二维岛 → 同一三维分量 #${state.data.summary.selected_component.id}`, 16, 43);
  ctx.strokeStyle = '#263943'; ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const x = left + usedW * i / 4, y = top + usedH * i / 4;
    ctx.beginPath(); ctx.moveTo(x, top); ctx.lineTo(x, top + usedH); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(left, y); ctx.lineTo(left + usedW, y); ctx.stroke();
  }
  state.sliceCenters = [];
  slice.islands.forEach((island, index) => {
    const color = colors[index % colors.length];
    for (const polygon of island.contours_xy_um) {
      if (polygon.length < 2) continue;
      ctx.beginPath();
      polygon.forEach((point, i) => {
        const p = project(point);
        if (i === 0) ctx.moveTo(p[0], p[1]); else ctx.lineTo(p[0], p[1]);
      });
      ctx.closePath();
      ctx.fillStyle = color + 'b8'; ctx.fill();
      ctx.strokeStyle = color; ctx.lineWidth = 1.6; ctx.stroke();
    }
    const c = island.centroid_yxz_um;
    const point = project([c[1], c[0]]);
    state.sliceCenters.push({ x: point[0], y: point[1], island, color });
  });
  if (state.sliceCenters.length >= 2) {
    ctx.save();
    ctx.setLineDash([5, 5]); ctx.lineWidth = 1.1; ctx.strokeStyle = '#d9e6e8';
    for (let i = 0; i < state.sliceCenters.length; i++) for (let j = i + 1; j < state.sliceCenters.length; j++) {
      const a = state.sliceCenters[i], c = state.sliceCenters[j];
      ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(c.x, c.y); ctx.stroke();
    }
    ctx.restore();
  }
  for (const item of state.sliceCenters) {
    ctx.beginPath(); ctx.arc(item.x, item.y, 4, 0, Math.PI * 2); ctx.fillStyle = '#f1f5f6'; ctx.fill();
    ctx.fillStyle = item.color; ctx.font = 'bold 12px system-ui'; ctx.fillText(`岛 ${item.island.island_id}`, item.x + 7, item.y - 7);
  }
  ctx.fillStyle = '#a9bdc5'; ctx.font = '11px system-ui';
  ctx.fillText(`X ${b.minX.toFixed(0)}–${b.maxX.toFixed(0)} µm · Y ${b.minY.toFixed(0)}–${b.maxY.toFixed(0)} µm`, 16, height - 14);
  if (slice.islands.length >= 2) {
    ctx.fillStyle = '#f0d993';
    ctx.fillText(`最大质心距离 ${slice.max_centroid_separation_um.toFixed(1)} µm（非最短表面距离）`, 16, height - 31);
  }
  canvas.setAttribute('aria-label', `断面 z=${slice.z_zero_based}，${slice.islands.length} 个二维岛，属于同一三维分量 ${state.data.summary.selected_component.id}`);
}

function inspectIsland(event) {
  if (!state.sliceCenters.length) return;
  const rect = $('tcSlice').getBoundingClientRect();
  const x = event.clientX - rect.left, y = event.clientY - rect.top;
  const nearest = state.sliceCenters.reduce((best, item) => Math.hypot(item.x - x, item.y - y) < Math.hypot(best.x - x, best.y - y) ? item : best, state.sliceCenters[0]);
  if (Math.hypot(nearest.x - x, nearest.y - y) > 32) { $('tcIslandInfo').textContent = ''; return; }
  const c = nearest.island.centroid_yxz_um;
  $('tcIslandInfo').textContent = ` 当前选中：岛 ${nearest.island.island_id}，${fmt(nearest.island.voxels)} 个实测体素；质心 X=${c[1].toFixed(1)}、Y=${c[0].toFixed(1)}、Z=${c[2].toFixed(1)} µm。`;
}

function report() {
  const slice = state.data?.slices.find(item => item.z_zero_based === state.currentZ) || null;
  return {
    loaded: !!state.data, error: state.error, panelOpen: !!$('tcDialog')?.classList.contains('open'),
    sceneReady: state.sceneReady, selectedComponent: state.data?.summary.selected_component.id || null,
    sourceVoxels: state.data?.summary.source_cancer_voxels || 0,
    components: state.data?.summary.components_26_connected || 0,
    nodes: state.data?.nodes.length || 0, edges: state.data?.edges.length || 0,
    graphConnectedComponents: state.data?.summary.selected_graph_connected_components || null,
    currentZ: state.currentZ, currentIslands: slice?.islands.length || 0,
    currentDistance: slice?.max_centroid_separation_um || 0,
    graphVisible: state.graph?.visible ?? false, meshVertices: state.data?.summary.mesh_vertices || 0,
    meshFaces: state.data?.summary.mesh_faces || 0, playing: state.playing,
    posterVisible: $('tcPoster')?.style.display !== 'none', errors: window.__errs || [],
  };
}

function validate() {
  const d = state.data;
  if (!d) return { pass: false, reason: state.error || 'no data' };
  const checks = {
    source_voxels_verified: d.summary.source_cancer_voxels === 141801,
    selected_is_single_3d_graph: d.summary.selected_graph_connected_components === 1,
    selected_has_multiple_2d_islands: d.slices.some(item => item.islands.length >= 2),
    all_edges_join_adjacent_measured_sections: d.edges.every(([a, b]) => Math.abs(d.nodes[a].z_zero_based - d.nodes[b].z_zero_based) === 1),
    all_verification_flags_pass: Object.values(d.verification).every(Boolean),
    mesh_loaded_at_declared_size: !!state.mesh && state.mesh.geometry.attributes.position.count === d.summary.mesh_vertices && state.mesh.geometry.index.count / 3 === d.summary.mesh_faces,
    scene_is_webgl_not_static_only: state.sceneReady && $('tcPoster').style.display === 'none',
    no_mda_transform: d.method.transform.includes('no MDA warp'),
  };
  return { pass: Object.values(checks).every(Boolean), checks };
}

$('tcOpenBtn').onclick = openPanel;
window.__connectivityCtl = { open: openPanel, close: closePanel, setZ, report, validate, focusMultiIsland, togglePlay, stopPlay };
loadManifest();
