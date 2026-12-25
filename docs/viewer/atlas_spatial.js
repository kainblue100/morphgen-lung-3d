import * as THREE from 'three';

const $ = (id) => document.getElementById(id);
const atlas = document.createElement('section');
atlas.id = 'atlas';
atlas.setAttribute('aria-label', 'MorphGen 人体器官导航');
atlas.innerHTML = `
  <header class="atlas-header">
    <div class="atlas-brand">MorphGen 数字人体图谱<small>MULTI-ORGAN MODELING WORKSPACE</small></div>
    <div style="display:flex;align-items:center;gap:12px;flex-wrap:wrap"><a id="atlasBrainMethodologyLink" href="./brain_methodology.html" style="color:#d3d0f4;border:1px solid #54567c;border-radius:5px;padding:7px 11px;text-decoration:none;font-size:12px">大脑方法 ↗</a><a id="atlasMethodologyLink" href="./methodology.html" style="color:#b7f2f5;border:1px solid #39627a;border-radius:5px;padding:7px 11px;text-decoration:none;font-size:12px">肺部方法 ↗</a><a id="atlasBreastMethodologyLink" href="./breast_methodology.html" style="color:#f0c4d5;border:1px solid #735165;border-radius:5px;padding:7px 11px;text-decoration:none;font-size:12px">乳腺方法 ↗</a><div class="atlas-header-status">大脑 / 肺部 / 乳腺已开放 · 2 个癌症模块规划中</div></div>
  </header>
  <div class="atlas-main">
    <aside class="atlas-nav" aria-label="器官列表">
      <p class="atlas-section-title">器官导航 / ORGANS</p>
      <div class="atlas-organ-list">
        <button class="atlas-organ" id="atlasBrainNav" data-organ="brain" aria-pressed="false"><span>◉</span><span>脑 / Brain</span><small>可进入</small></button>
        <button class="atlas-organ" disabled><span>◇</span><span>心脏 / Heart</span><small>待接入</small></button>
        <button class="atlas-organ active" id="atlasLungNav" data-organ="lung" aria-pressed="true"><span>◖◗</span><span>肺 / Lung</span><small>可进入</small></button>
        <button class="atlas-organ" id="atlasBreastNav" data-organ="breast" aria-pressed="false"><span>◉</span><span>乳腺 / Breast</span><small>可进入</small></button>
        <button class="atlas-organ" disabled><span>╱</span><span>食管 / Esophagus</span><small>数据建设中</small></button>
        <button class="atlas-organ" disabled><span>▱</span><span>肝脏 / Liver</span><small>数据建设中</small></button>
        <button class="atlas-organ" disabled><span>◌</span><span>肾脏 / Kidney</span><small>待接入</small></button>
      </div>
    </aside>
    <main class="atlas-stage">
      <svg id="humanSvg" viewBox="0 0 360 700" role="img" aria-label="人体器官导航示意图，肺部和乳腺可进入">
        <defs>
          <radialGradient id="bodyFill" cx="50%" cy="35%" r="70%"><stop offset="0" stop-color="#1a3b52"/><stop offset="1" stop-color="#0b1b2c"/></radialGradient>
          <linearGradient id="lungFill" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#f2b0bc"/><stop offset="1" stop-color="#b45e78"/></linearGradient>
        </defs>
        <g fill="url(#bodyFill)" stroke="#4f8ba5" stroke-width="2">
          <circle cx="180" cy="66" r="43"/>
          <path d="M158 106 L157 137 Q122 145 102 170 Q87 223 93 294 L111 371 L118 438 L242 438 L249 371 L267 294 Q273 223 258 170 Q238 145 203 137 L202 106 Z"/>
          <path d="M105 167 Q76 177 67 219 L39 369 Q37 388 51 393 Q66 395 72 375 L103 260 Z"/>
          <path d="M255 167 Q284 177 293 219 L321 369 Q323 388 309 393 Q294 395 288 375 L257 260 Z"/>
          <path d="M123 427 L112 603 L104 666 Q109 680 127 675 L151 609 L171 465 Z"/>
          <path d="M237 427 L248 603 L256 666 Q251 680 233 675 L209 609 L189 465 Z"/>
        </g>
        <g fill="none" stroke-linecap="round">
          <path d="M180 117 L180 410 M180 151 L132 229 M180 151 L228 229 M180 301 L151 411 M180 301 L209 411" stroke="#5c91ab" stroke-width="2" opacity=".65"/>
          <path d="M176 151 C160 233 166 329 153 412 L130 615 M184 151 C200 233 194 329 207 412 L230 615" stroke="#3a9db5" stroke-width="2" opacity=".7"/>
          <path d="M173 158 C157 238 158 312 151 381 M187 158 C203 238 202 312 209 381" stroke="#b66b7e" stroke-width="1.5" opacity=".65"/>
          <path d="M144 190 L180 173 L216 190 M135 224 L180 202 L225 224 M139 263 L180 236 L221 263" stroke="#325d75" opacity=".65"/>
        </g>
        <g opacity=".34" fill="#7a91a0" stroke="#9fb3bf">
          <path d="M157 121 Q180 107 203 121 L198 141 L180 151 L162 141 Z"/>
          <path d="M154 325 Q180 305 206 325 Q218 355 199 377 L161 377 Q142 355 154 325 Z"/>
          <path d="M139 385 Q158 374 172 393 L163 418 L139 413 Z M221 385 Q202 374 188 393 L197 418 L221 413 Z"/>
        </g>
        <g id="atlasLungs" role="button" tabindex="0" aria-label="进入肺部模型">
          <path d="M166 172 Q142 154 119 177 Q101 211 105 273 Q108 310 133 307 Q158 302 164 268 L169 205 Z" fill="url(#lungFill)" stroke="#ffd1d9" stroke-width="2"/>
          <path d="M194 172 Q218 154 241 177 Q259 211 255 273 Q252 310 227 307 Q202 302 196 268 L191 205 Z" fill="url(#lungFill)" stroke="#ffd1d9" stroke-width="2"/>
          <path d="M180 145 L180 205 M180 184 L151 215 M180 184 L209 215 M151 215 L135 252 M151 215 L151 266 M209 215 L225 252 M209 215 L209 266" fill="none" stroke="#733f55" stroke-width="3" stroke-linecap="round"/>
          <path d="M176 216 Q180 202 184 216 L190 246 Q180 261 170 246 Z" fill="#c86c78" stroke="#f4a5ad"/>
        </g>
        <g fill="none" stroke="#50849e" opacity=".55"><path d="M110 455 L250 455 M103 520 L257 520 M99 590 L261 590" stroke-dasharray="3 8"/></g>
      </svg>
      <div class="atlas-lung-label">肺部模型 · 点击进入</div>
    </main>
    <aside class="atlas-info" aria-label="器官模型工作区">
      <p class="atlas-section-title">器官工作区 / ORGAN WORKSPACE</p>
      <p class="atlas-interaction-hint" id="atlasActiveHint" aria-live="polite">当前展示：肺部。悬停人体部位可切换入口。</p>
      <div class="atlas-model-list">
        <section class="atlas-model" data-model="brain">
          <button type="button" class="atlas-model-select" id="atlasBrainPanelSelect" data-organ-select="brain" aria-expanded="false" aria-controls="atlasBrainDetail">
            <span><b>大脑神经基础模型</b><small>BRAIN · ECoG · MNI · UBM TINY</small></span><span class="atlas-model-state">已开放</span>
          </button>
          <div class="atlas-model-detail" id="atlasBrainDetail" hidden>
            <dl>
              <dt>三维解剖</dt><dd>fsaverage 皮层表面与 Desikan–Killiany 分区</dd>
              <dt>实测神经数据</dt><dd>Merk sub-000 · 6 个 ECoG 触点 · 4 个运行次</dd>
              <dt>模型与交互</dt><dd>UBM Tiny 真实 token、握力解码、波形与坐标回查</dd>
            </dl>
            <a id="enterBrainBtn" class="atlas-enter atlas-enter-brain" href="./brain_organ.html">进入大脑器官模型</a>
            <div class="atlas-warning">脑表面是群体模板，不是该受试者个体重建；仅供研究，不能用于诊断或医疗决策。</div>
          </div>
        </section>
        <section class="atlas-model active" data-model="lung">
          <button type="button" class="atlas-model-select" id="atlasLungPanelSelect" data-organ-select="lung" aria-expanded="true" aria-controls="atlasLungDetail">
            <span><b>肺部数字模型</b><small>LUNG · SPATIAL OMICS · VASCULATURE</small></span><span class="atlas-model-state">已开放</span>
          </button>
          <div class="atlas-model-detail" id="atlasLungDetail">
            <dl>
              <dt>解剖结构</dt><dd>肺轮廓、转移灶、血管铸型、CODA 气道</dd>
              <dt>空间组学</dt><dd>GSE300613 Visium S5 / S7，24 个基因</dd>
              <dt>交互功能</dt><dd>旋转剖切、基因叠加、单点表达、送药演示</dd>
            </dl>
            <button id="enterLungBtn" class="atlas-enter">进入肺部模型</button>
            <div class="atlas-warning">人体轮廓仅作导航。肺部内容为 NSG 小鼠实测数据与跨标本合成结构，不是人体实测解剖。</div>
          </div>
        </section>
        <section class="atlas-model" data-model="breast">
          <button type="button" class="atlas-model-select" id="atlasBreastPanelSelect" data-organ-select="breast" aria-expanded="false" aria-controls="atlasBreastDetail">
            <span><b>乳腺多模态器官</b><small>BREAST · MRI · PATHOLOGY · VISIUM</small></span><span class="atlas-model-state">已开放</span>
          </button>
          <div class="atlas-model-detail" id="atlasBreastDetail" hidden>
            <dl>
              <dt>器官框架</dt><dd>Duke MRI 全乳、纤维腺体与肿块分割</dd>
              <dt>病理与组学</dt><dd>HT206B1 连续切片、125,545 个重建细胞、16,666 个实测 spots</dd>
              <dt>交互功能</dt><dd>三级场景、基因叠加、细胞点选与同层 H&amp;E 回查</dd>
            </dl>
            <a id="enterBreastBtn" class="atlas-enter atlas-enter-breast" href="./breast_organ.html">进入乳腺器官模型</a>
            <div class="atlas-warning">Duke MRI、HT206B1 与 MDA_lung2 为跨标本整合；放置矩阵不是配准，独立地标 TRE 未验证。</div>
          </div>
        </section>
      </div>
    </aside>
  </div>
  <footer class="atlas-footer"><span>MorphGen / measured · segmented · inferred · synthetic</span><span>大脑 / 肺部 / 乳腺可进入 · 食管癌 / 肝癌模块数据建设中</span></footer>`;
atlas.querySelector('.atlas-stage').innerHTML = `
  <div class="human-figure">
    <img src="./assets/human_skeletal_scan.png" alt="原创青色全身骨骼扫描图，半透明洋红肌肉与清晰肋骨；大脑、肺部和乳腺可进入，食管癌和肝癌模块标注为数据建设中" draggable="false">
    <div class="brain-pulse" aria-hidden="true"></div>
    <div class="lung-pulse" aria-hidden="true"></div>
    <a id="atlasBrain" href="./brain_organ.html" class="brain-hotspot" data-organ="brain" aria-label="预览并进入大脑神经基础模型"><span class="sr-only">进入大脑模型</span></a>
    <button id="atlasLungs" class="lung-hotspot" data-organ="lung" aria-label="预览并进入肺部模型"><span class="sr-only">进入肺部模型</span></button>
    <a href="./brain_organ.html" class="atlas-marker atlas-marker-right atlas-marker-brain atlas-marker-available" data-module="brain" data-organ="brain" aria-label="预览并进入大脑神经基础模型">
      <span class="atlas-marker-dot"></span><span class="atlas-marker-line"></span>
      <span class="atlas-marker-copy"><b>大脑</b><small>神经基础模型 · 可进入</small></span>
    </a>
    <div class="atlas-marker atlas-marker-left atlas-marker-esophagus" data-module="esophagus" aria-hidden="true">
      <span class="atlas-marker-dot"></span><span class="atlas-marker-line"></span>
      <span class="atlas-marker-copy"><b>食管癌</b><small>数据建设中</small></span>
    </div>
    <a href="./breast_organ.html" class="atlas-marker atlas-marker-left atlas-marker-breast atlas-marker-available" data-module="breast" data-organ="breast" aria-label="预览并进入乳腺癌多模态器官整合模型">
      <span class="atlas-marker-dot"></span><span class="atlas-marker-line"></span>
      <span class="atlas-marker-copy"><b>乳腺癌</b><small>器官整合模型 · 可进入</small></span>
    </a>
    <div class="atlas-marker atlas-marker-left atlas-marker-liver" data-module="liver" aria-hidden="true">
      <span class="atlas-marker-dot"></span><span class="atlas-marker-line"></span>
      <span class="atlas-marker-copy"><b>肝癌</b><small>数据建设中</small></span>
    </div>
  </div>
  <div class="atlas-lung-label">肺部模型 · 点击进入</div>
  <div class="atlas-mobile-modules" aria-label="器官与癌症模块"><span><a href="./brain_organ.html">大脑 · 可进入</a></span><span><a href="./breast_organ.html">乳腺癌 · 可进入</a></span><span>食管癌 · 数据建设中</span><span>肝癌 · 数据建设中</span></div>`;
document.body.appendChild(atlas);

let activeOrgan = 'lung';
function setActiveOrgan(organ) {
  if (!['brain', 'lung', 'breast'].includes(organ)) return false;
  activeOrgan = organ;
  document.body.dataset.atlasOrgan = organ;
  for (const panel of document.querySelectorAll('[data-model]')) {
    const active = panel.dataset.model === organ;
    panel.classList.toggle('active', active);
    panel.querySelector('.atlas-model-detail').hidden = !active;
    panel.querySelector('.atlas-model-select').setAttribute('aria-expanded', String(active));
  }
  for (const nav of document.querySelectorAll('.atlas-organ[data-organ]')) {
    const active = nav.dataset.organ === organ;
    nav.classList.toggle('active', active);
    nav.setAttribute('aria-pressed', String(active));
  }
  const organNames = { brain: '大脑', lung: '肺部', breast: '乳腺' };
  $('atlasActiveHint').textContent = `当前展示：${organNames[organ]}。悬停人体部位可切换入口。`;
  document.querySelector('.atlas-lung-label').textContent = `${organNames[organ]}模型 · 点击进入`;
  return true;
}
function enterLung() {
  document.body.classList.add('lung-active');
  if (window.__app) { window.__app.layout(); window.__app.renderer.render(window.__app.scene, window.__app.camera); }
}
function returnAtlas() {
  if (window.__app?.demoActive) window.__app.resetDemo();
  setSpatial(false, true);
  document.body.classList.remove('lung-active');
  setActiveOrgan('lung');
}
for (const element of document.querySelectorAll('[data-organ]')) {
  element.addEventListener('pointerenter', () => setActiveOrgan(element.dataset.organ));
  element.addEventListener('focus', () => setActiveOrgan(element.dataset.organ));
}
for (const element of document.querySelectorAll('[data-organ-select]')) {
  element.addEventListener('pointerenter', () => setActiveOrgan(element.dataset.organSelect));
  element.addEventListener('focus', () => setActiveOrgan(element.dataset.organSelect));
  element.addEventListener('click', () => setActiveOrgan(element.dataset.organSelect));
}
setActiveOrgan('lung');
$('enterLungBtn').onclick = enterLung;
$('atlasBrainNav').onclick = () => { location.href = './brain_organ.html'; };
$('atlasLungNav').onclick = enterLung;
$('atlasBreastNav').onclick = () => { location.href = './breast_organ.html'; };
$('atlasLungs').addEventListener('click', enterLung);
$('atlasLungs').addEventListener('keydown', (event) => {
  if (event.key === 'Enter' || event.key === ' ') { event.preventDefault(); enterLung(); }
});
if (new URLSearchParams(location.search).get('view') === 'lung') enterLung();
window.__atlasCtl = {
  enter: enterLung, back: returnAtlas, preview: setActiveOrgan,
  visible: () => !document.body.classList.contains('lung-active'),
  report: () => ({ atlasVisible: !document.body.classList.contains('lung-active'), activeOrgan,
    brainEnabled: !!$('enterBrainBtn').href, lungEnabled: !$('enterLungBtn').disabled, breastEnabled: !!$('enterBreastBtn').href,
    brainDetailVisible: !$('atlasBrainDetail').hidden, lungDetailVisible: !$('atlasLungDetail').hidden, breastDetailVisible: !$('atlasBreastDetail').hidden,
    futureOrgansDisabled: [...document.querySelectorAll('.atlas-organ:disabled')].length,
    futureCancerModules: [...document.querySelectorAll('.atlas-marker-copy b')].map(el => el.textContent) })
};

let app, spatialIndex, spatialData, points;
let spatialActive = false, spatialGene = 'MKI67', spatialSlice = 'S5', selectedSpot = -1;
let savedCamera = null, savedTarget = null, loadToken = 0;
const sliceCache = {};
const cache = {};

async function waitForApp() {
  for (let i = 0; i < 300 && !window.__app; i++) await new Promise(resolve => setTimeout(resolve, 100));
  if (!window.__app) throw new Error('三维模型初始化超时');
  return window.__app;
}
async function fetchJSON(url) {
  if (cache[url]) return cache[url];
  const response = await fetch(url);
  if (!response.ok) throw new Error(`HTTP ${response.status}: ${url}`);
  cache[url] = await response.json();
  return cache[url];
}
function syncAirwayButton() {
  if (!app || !$('airwayBtn')) return;
  const visible = app.meshes.coda_bronchioles_warped.visible;
  $('airwayBtn').setAttribute('aria-pressed', String(visible));
  $('airwayBtn').textContent = visible ? '隐藏气道（CODA）' : '显示气道（CODA）';
}
function toggleAirway() {
  const mesh = app.meshes.coda_bronchioles_warped;
  mesh.visible = !mesh.visible;
  if (mesh.userData.layerInput) mesh.userData.layerInput.checked = mesh.visible;
  syncAirwayButton();
}
function colorFor(value, stat) {
  const lo = stat.p02, hi = stat.p98 > stat.p02 ? stat.p98 : stat.max > stat.min ? stat.max : stat.min + 1;
  const t = Math.max(0, Math.min(1, (value - lo) / (hi - lo)));
  const stops = [[0.145, 0.212, 0.294], [0.122, 0.604, 0.647], [0.941, 0.824, 0.392], [0.937, 0.49, 0.329]];
  const q = t * 3, i = Math.min(2, Math.floor(q)), f = q - i;
  return stops[i].map((v, k) => v + (stops[i + 1][k] - v) * f);
}
function updateColors() {
  if (!points || !spatialData) return;
  const values = spatialData.expression[spatialGene], stat = spatialData.gene_stats[spatialGene];
  const colors = points.geometry.attributes.color;
  for (let i = 0; i < values.length; i++) colors.setXYZ(i, ...colorFor(values[i], stat));
  colors.needsUpdate = true;
  $('scaleMin').textContent = stat.p02.toFixed(3);
  $('scaleMax').textContent = stat.p98.toFixed(3);
  $('spatialStatus').textContent = `${spatialSlice} · ${spatialGene} · ${spatialData.n_spots} spots · log 标准化表达（原 h5ad X）`;
}
function updateSpatialCamera() {
  if (!spatialData) return;
  const p = spatialData.positions_um, center = new THREE.Vector3();
  for (const xyz of p) center.add(new THREE.Vector3(...xyz));
  center.multiplyScalar(1 / p.length);
  let radius = 0;
  for (const xyz of p) radius = Math.max(radius, center.distanceTo(new THREE.Vector3(...xyz)));
  app.root.updateMatrixWorld(true);
  const worldCenter = app.root.localToWorld(center.clone());
  const worldRadius = radius * app.root.scale.x;
  const distance = Math.max(0.48, worldRadius * 4.2);
  cameraPose(worldCenter, distance);
}
function cameraPose(target, distance) {
  const direction = new THREE.Vector3(0.72, 0.48, 1).normalize();
  app.camera.position.copy(target).addScaledVector(direction, distance);
  app.controls.target.copy(target);
  app.camera.updateMatrixWorld(true);
  app.controls.update();
}
function buildPoints() {
  if (points) {
    app.root.remove(points); points.geometry.dispose(); points.material.dispose();
  }
  const flat = spatialData.positions_um.flat();
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.Float32BufferAttribute(flat, 3));
  geometry.setAttribute('color', new THREE.Float32BufferAttribute(new Float32Array(flat.length), 3));
  const material = new THREE.PointsMaterial({ size: 4.2, sizeAttenuation: false, vertexColors: true,
    transparent: true, opacity: 0.94, depthTest: false, depthWrite: false });
  points = new THREE.Points(geometry, material);
  points.renderOrder = 20;
  points.userData = { measuredExpression: true, mapping: spatialData.mapping.status, source: spatialData.source_file };
  app.root.add(points);
  updateColors();
}
async function showSlice(tag) {
  const token = ++loadToken;
  $('spatialStatus').textContent = `正在读取 ${tag} 的真实表达矩阵与映射参数…`;
  $('spatialBtn').disabled = true;
  try {
    if (!sliceCache[tag]) {
      const file = spatialIndex.slices[tag].file;
      sliceCache[tag] = await fetchJSON(app.DD + file);
    }
    if (token !== loadToken) return;
    spatialData = sliceCache[tag]; spatialSlice = tag;
    if (!spatialData.genes.includes(spatialGene)) spatialGene = spatialData.genes[0];
    $('spatialGene').value = spatialGene;
    buildPoints(); points.visible = spatialActive;
    updateSpatialCamera();
    selectedSpot = -1; $('spotInfo').style.display = 'none';
  } finally {
    $('spatialBtn').disabled = false;
  }
}
async function setSpatial(on, silent = false) {
  if (!app && on) app = await waitForApp();
  if (on && app.demoActive) app.resetDemo();
  spatialActive = !!on;
  $('spatialBtn').setAttribute('aria-pressed', String(spatialActive));
  $('spatialBtn').textContent = spatialActive ? '关闭空间基因表达' : '空间基因表达';
  $('spatialSlice').disabled = !spatialActive;
  $('spatialGene').disabled = !spatialActive;
  $('spatialScale').style.display = spatialActive ? 'block' : 'none';
  if (!spatialActive) {
    loadToken++;
    if (points) points.visible = false;
    selectedSpot = -1; $('spotInfo').style.display = 'none';
    if (savedCamera) {
      app.camera.position.copy(savedCamera); app.controls.target.copy(savedTarget); app.controls.update();
      savedCamera = null; savedTarget = null;
    }
    if (!silent) $('spatialStatus').textContent = '表达层已关闭；原始模型与送药功能保持不变。';
    return;
  }
  savedCamera = app.camera.position.clone(); savedTarget = app.controls.target.clone();
  try {
    if (!spatialIndex) spatialIndex = await fetchJSON(app.DD + 'spatial_overlay_index.json');
    await showSlice(spatialSlice);
    $('spotInfo').title = '数值为 h5ad 中保存的 log 标准化 X；条形按各基因 p98 缩放，仅用于相对比较。';
  } catch (error) {
    spatialActive = false; points && (points.visible = false);
    $('spatialBtn').setAttribute('aria-pressed', 'false'); $('spatialBtn').textContent = '空间基因表达';
    $('spatialStatus').textContent = `表达层加载失败：${error.message}`;
    window.__errs.push(`spatial: ${error.message}`);
  }
}
function selectSpot(index) {
  if (!spatialData || index < 0 || index >= spatialData.n_spots) return false;
  selectedSpot = index;
  const gene = spatialGene, value = spatialData.expression[gene][index];
  const ranked = spatialData.genes.map(g => ({ gene: g, value: spatialData.expression[g][index], stat: spatialData.gene_stats[g] }))
    .sort((a, b) => b.value - a.value).slice(0, 8);
  $('spotInfo').innerHTML = `<b>${spatialSlice} · ${spatialData.spot_ids[index]}</b> · array row ${spatialData.array_row[index]} / col ${spatialData.array_col[index]}<br>` +
    `<span style="color:#f0d264">${gene} = ${value.toFixed(5)}</span>（log 标准化 X，非原始 UMI）<div id="spotGeneBars"></div>` +
    `<div style="color:#9db4c3;margin-top:4px">前 8 个高值基因；条形按各基因 p98 缩放。</div>`;
  const bars = $('spotGeneBars');
  for (const item of ranked) {
    const row = document.createElement('div'); row.className = 'spot-gene-row';
    const width = Math.max(0, Math.min(100, item.value / Math.max(item.stat.p98, 1e-6) * 100));
    row.innerHTML = `<span>${item.gene}</span><span class="spot-gene-track"><span class="spot-gene-fill" style="display:block;width:${width.toFixed(1)}%"></span></span><span>${item.value.toFixed(3)}</span>`;
    bars.appendChild(row);
  }
  $('spotInfo').style.display = 'block';
  return true;
}
function pickSpot(event) {
  if (!spatialActive || !points || !spatialData) return;
  const rect = app.renderer.domElement.getBoundingClientRect();
  app.root.updateMatrixWorld(true); app.camera.updateMatrixWorld(true);
  let best = -1, bestDistance = 14;
  for (let i = 0; i < spatialData.positions_um.length; i++) {
    const v = new THREE.Vector3(...spatialData.positions_um[i]).applyMatrix4(app.root.matrixWorld).project(app.camera);
    if (v.z < -1 || v.z > 1) continue;
    const x = rect.left + (v.x + 1) * rect.width / 2, y = rect.top + (1 - v.y) * rect.height / 2;
    const distance = Math.hypot(event.clientX - x, event.clientY - y);
    if (distance < bestDistance) { best = i; bestDistance = distance; }
  }
  if (best >= 0) selectSpot(best);
}

async function init() {
  app = await waitForApp();
  app.scene.background.set(0x07111f);
  const panel = $('panel'), back = document.createElement('button');
  back.id = 'atlasBackBtn'; back.textContent = '← 人体总览'; back.onclick = returnAtlas;
  panel.insertBefore(back, panel.firstChild);
  const note = document.createElement('div'); note.id = 'lungNote';
  note.textContent = '中央灰块属于 MDA c0 肺轮廓掩膜，不是气道或三块独立肿瘤；源数据未提供逐肺叶命名。气道为另一只小鼠的 CODA 细支气管树。';
  $('layers').insertAdjacentElement('afterend', note);
  const dock = document.createElement('section'); dock.id = 'spatialDock';
  dock.innerHTML = `<h3>解剖与空间组学叠加</h3>
    <div class="spatial-row"><button id="airwayBtn" aria-pressed="false">显示气道（CODA）</button><button id="spatialBtn" aria-pressed="false">空间基因表达</button></div>
    <div class="spatial-row"><label for="spatialSlice">切片</label><select id="spatialSlice" disabled><option value="S5">S5 · 1170 spots</option><option value="S7">S7 · 1105 spots</option></select>
    <label for="spatialGene">基因</label><select id="spatialGene" disabled></select></div>
    <div id="spatialStatus">默认关闭。启用后显示真实 Visium spot；跨标本强制映射，不代表同供体空间对应。</div>
    <div id="spatialScale"><div class="scale-bar"></div><div class="scale-labels"><span id="scaleMin">低</span><span>log 标准化表达</span><span id="scaleMax">高</span></div></div>
    <div id="spotInfo"></div>`;
  const before = [...panel.querySelectorAll('h3')].find(h => h.textContent.includes('同标本单病灶'));
  panel.insertBefore(dock, before || $('honestBox'));
  $('airwayBtn').onclick = toggleAirway;
  $('spatialBtn').onclick = () => setSpatial(!spatialActive);
  $('spatialSlice').onchange = event => showSlice(event.target.value).catch(error => { $('spatialStatus').textContent = error.message; });
  $('spatialGene').onchange = event => { spatialGene = event.target.value; updateColors(); if (selectedSpot >= 0) selectSpot(selectedSpot); };
  const genes = ['EPCAM','KRT19','KRT8','KRT18','MKI67','TOP2A','PCNA','HIF1A','VEGFA','CA9','LDHA','SLC2A1','VIM','FN1','SNAI2','ZEB1','PECAM1','VWF','KDR','PTPRC','CD68','CSF1R','COL1A1','COL1A2'];
  $('spatialGene').innerHTML = genes.map(g => `<option value="${g}" ${g === spatialGene ? 'selected' : ''}>${g}</option>`).join('');
  const airwayInput = app.meshes.coda_bronchioles_warped.userData.layerInput;
  if (airwayInput) airwayInput.addEventListener('change', syncAirwayButton);
  $('codaCompare').addEventListener('change', syncAirwayButton);
  let pointerStart = null;
  app.renderer.domElement.addEventListener('pointerdown', event => { pointerStart = [event.clientX, event.clientY]; });
  app.renderer.domElement.addEventListener('click', event => {
    if (pointerStart && Math.hypot(event.clientX - pointerStart[0], event.clientY - pointerStart[1]) < 4) pickSpot(event);
  });
  $('demoBtn').addEventListener('click', () => { if (spatialActive) setSpatial(false, true); }, true);
  syncAirwayButton();
  window.__airwayCtl = { toggle: toggleAirway, report: () => ({ visible: app.meshes.coda_bronchioles_warped.visible,
    source: app.meshes.coda_bronchioles_warped.userData.src, compareEnabled: $('codaCompare').checked }) };
  window.__spatialCtl = {
    toggle: setSpatial, selectSpot,
    setGene(gene) { if (!spatialData?.genes.includes(gene)) return false; spatialGene = gene; $('spatialGene').value = gene; updateColors(); return true; },
    setSlice: showSlice,
    report: () => ({ active: spatialActive, ready: !!spatialData, slice: spatialSlice, gene: spatialGene,
      spotCount: spatialData?.n_spots || 0, selectedSpot, pointsVisible: !!points?.visible,
      expressionScale: spatialData?.expression_scale || null, mapping: spatialData?.mapping || null,
      value: selectedSpot >= 0 && spatialData ? spatialData.expression[spatialGene][selectedSpot] : null,
      finitePositions: spatialData ? spatialData.positions_um.every(p => p.length === 3 && p.every(Number.isFinite)) : false,
      errors: window.__errs.slice() })
  };
  window.__appReadyWithAtlas = true;
}
init().catch(error => { window.__errs.push(`atlas-init: ${error.message}`); console.error(error); });
