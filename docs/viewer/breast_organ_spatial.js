import * as THREE from 'three';

const $ = id => document.getElementById(id);
const DATA = './data/breast/integrated/ht206_connectivity.json?v=organ-spatial-1';
const format = n => Number(n).toLocaleString('zh-CN');
let app, ledger, active = false, sliceId = 3, lastView = '', ready = false;
const graphs = new Map();

async function waitForApp() {
  while (!window.__app?.ready) await new Promise(resolve => setTimeout(resolve, 60));
  return window.__app;
}
function tumour(type) { return /Tumor/.test(type); }
function immune(type) { return /T_cell|B_cell|Myeloid|Mast|Plasma/.test(type); }
function typeColour(type, index) {
  const palette = ['#d887a5','#6fc3b3','#e0b876','#72a9d2','#ac8bc9','#ca776c','#8abf77','#d497c1','#74b7c7','#b6a171','#9099d0','#c5837c'];
  let h = 0; for (const c of type) h = (h * 31 + c.charCodeAt(0)) >>> 0;
  return new THREE.Color(palette[(h + index) % palette.length]);
}
function currentSlice() { return ledger.slices.find(record => record.slice_id === sliceId); }
function sourceSlice(index) {
  const z = app.cellBuffer[index * 6 + 2], levels = app.manifest.roi.slices.map(record => record.z_um);
  let best = 0;
  for (let i = 1; i < levels.length; i++) if (Math.abs(z - levels[i]) < Math.abs(z - levels[best])) best = i;
  return { id: best, residual: Math.abs(z - levels[best]) };
}
function buildGraph(record) {
  if (graphs.has(record.slice_id)) return graphs.get(record.slice_id);
  const group = new THREE.Group();
  group.name = `HT206B1-slice-${record.slice_id}-inferred-adjacency`;
  const positions = new Float32Array(record.nodes.length * 3), colours = new Float32Array(record.nodes.length * 3);
  record.nodes.forEach((source, i) => {
    const offset = source * 6, typeId = app.cellBuffer[offset + 5] | 0;
    positions.set(app.cellBuffer.subarray(offset, offset + 3), i * 3);
    typeColour(app.manifest.roi.types[typeId], typeId).toArray(colours, i * 3);
  });
  const pointGeometry = new THREE.BufferGeometry();
  pointGeometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  pointGeometry.setAttribute('color', new THREE.BufferAttribute(colours, 3));
  pointGeometry.computeBoundingSphere();
  const points = new THREE.Points(pointGeometry, new THREE.PointsMaterial({ size: 5.2, sizeAttenuation: false, vertexColors: true, transparent: true, opacity: .98, depthTest: false, depthWrite: false }));
  points.renderOrder = 26;
  const linePositions = new Float32Array(record.edges.length * 6), lineColours = new Float32Array(record.edges.length * 6);
  record.edges.forEach(([a, b], i) => {
    linePositions.set(positions.subarray(a * 3, a * 3 + 3), i * 6);
    linePositions.set(positions.subarray(b * 3, b * 3 + 3), i * 6 + 3);
    const ta = app.cellBuffer[record.nodes[a] * 6 + 5] | 0, tb = app.cellBuffer[record.nodes[b] * 6 + 5] | 0;
    const typeA = app.manifest.roi.types[ta], typeB = app.manifest.roi.types[tb];
    const colour = (tumour(typeA) && immune(typeB)) || (tumour(typeB) && immune(typeA)) ? new THREE.Color('#65d8d2')
      : tumour(typeA) && tumour(typeB) ? new THREE.Color('#d69abb') : new THREE.Color('#718a99');
    colour.toArray(lineColours, i * 6); colour.toArray(lineColours, i * 6 + 3);
  });
  const lineGeometry = new THREE.BufferGeometry();
  lineGeometry.setAttribute('position', new THREE.BufferAttribute(linePositions, 3));
  lineGeometry.setAttribute('color', new THREE.BufferAttribute(lineColours, 3));
  lineGeometry.computeBoundingSphere();
  const lines = new THREE.LineSegments(lineGeometry, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: .74, depthTest: false, depthWrite: false }));
  lines.renderOrder = 25;
  group.add(lines, points); group.visible = false; app.roiGroup.add(group);
  const value = { group, points, lines, record }; graphs.set(record.slice_id, value); return value;
}
function syncMaterials() {
  if (!app) return;
  const dim = active && app.currentView === 'local';
  for (const rec of app.typeRecs) {
    rec.nuc.material.opacity = dim ? .24 : (app.currentView === 'organ' ? .12 : .96);
    rec.nuc.material.transparent = dim || app.currentView === 'organ';
    rec.nuc.material.depthWrite = !dim && app.currentView !== 'organ';
    rec.cyt.material.opacity = dim ? .045 : (app.currentView === 'organ' ? .018 : Number($('cytoOpacity').value));
    rec.nuc.material.needsUpdate = rec.cyt.material.needsUpdate = true;
  }
}
function syncHE() {
  if (!app) return;
  if (active && app.currentView === 'local' && $('networkHE').checked) {
    if (Number($('heOpacity').value) < .32) { $('heOpacity').value = '.32'; $('heValue').textContent = '0.32'; }
    for (const rec of app.planeRecs) { rec.mesh.visible = rec.sliceId === sliceId; rec.material.opacity = Number($('heOpacity').value); }
  } else {
    const opacity = Number($('heOpacity').value);
    for (const rec of app.planeRecs) { rec.mesh.visible = opacity > 0; rec.material.opacity = opacity; }
  }
}
function syncGraph() {
  for (const [id, graph] of graphs) graph.group.visible = active && app.currentView === 'local' && id === sliceId;
  syncMaterials(); syncHE();
}
function updateStats() {
  const record = currentSlice(); if (!record) return;
  const anchor = record.anchor_type === 'Tumor_luminal' ? 'Tumor_luminal 锚点' : 'Proliferating 锚点（本层无肿瘤细胞，非肿瘤富集 ROI）';
  $('networkStats').innerHTML = `<b>切片 ${record.slice_id} · ${anchor}</b><br>Z 邻域内 ${format(record.n_cells_slice)} 细胞；ROI ${format(record.n_cells_roi)}；肿瘤 ${format(record.n_tumour_cells_roi)}；免疫 ${format(record.n_immune_cells_roi)}<br>完整 ROI ${format(record.n_full_edges)} 边 / 平均度 ${record.mean_degree_full_roi.toFixed(2)}；显示 ${format(record.n_display_nodes)} 点 / ${format(record.n_display_edges)} 边`;
}
function focusROI() {
  const graph = graphs.get(sliceId); if (!graph) return false;
  graph.points.geometry.boundingSphere || graph.points.geometry.computeBoundingSphere();
  const centre = graph.points.geometry.boundingSphere.center.clone();
  app.roiGroup.updateWorldMatrix(true, true);
  const target = app.roiGroup.localToWorld(centre);
  const direction = new THREE.Vector3(.12, .16, 1).normalize();
  app.controls.target.copy(target); app.camera.position.copy(target).addScaledVector(direction, .19); app.controls.update();
  return true;
}
function showSlice(id, moveCamera = true) {
  const numeric = Number(id);
  if (!ledger.slices.some(record => record.slice_id === numeric)) return false;
  sliceId = numeric; $('networkSlice').value = String(sliceId); buildGraph(currentSlice()); updateStats(); syncGraph();
  $('networkSelection').textContent = '点选 ROI 中的细胞，可查看同层几何邻居与表达。';
  if (moveCamera) focusROI();
  return true;
}
function setNetwork(on) {
  if (!ready) return false;
  active = Boolean(on);
  if (active && app.currentView !== 'local') app.setView('local');
  if (active) showSlice(sliceId, false);
  $('networkToggle').textContent = active ? '隐藏同层邻接' : '显示同层邻接';
  $('networkToggle').classList.toggle('active', active); $('networkToggle').setAttribute('aria-pressed', String(active));
  $('networkSlice').disabled = $('networkHE').disabled = $('networkFocus').disabled = !active;
  syncGraph();
  if (!active) $('networkSelection').textContent = '邻接层已关闭；恢复全部细胞与原片显示。';
  return active;
}
function decorateSelection() {
  if (!active || app.currentView !== 'local' || app.selected?.kind !== 'cell') return;
  const record = currentSlice(), source = app.selected.globalIndex, node = record.nodes.indexOf(source);
  if (node < 0) { $('networkSelection').textContent = `细胞 ${app.cellIds[source]} 不在当前 ROI；可切换切片或聚焦 ROI。`; return; }
  const neighbours = [];
  for (const [a, b] of record.edges) if (a === node || b === node) neighbours.push(record.nodes[a === node ? b : a]);
  const counts = {};
  for (const index of neighbours) { const name = app.manifest.roi.types[app.cellBuffer[index * 6 + 5] | 0]; counts[name] = (counts[name] || 0) + 1; }
  $('networkSelection').innerHTML = `<b>${app.cellIds[source]}</b> · 当前显示图度 ${neighbours.length}<br>${Object.entries(counts).map(([name, count]) => `${name.replaceAll('_',' ')} ${count}`).join(' · ') || '无 35 µm 内显示边'}<br><span>几何度不是实测连接数；表达仍见右侧回查面板。</span>`;
}
function report() {
  const record = currentSlice();
  const crossSliceEdges = record ? record.edges.filter(([a,b]) => sourceSlice(record.nodes[a]).id !== record.slice_id || sourceSlice(record.nodes[b]).id !== record.slice_id).length : null;
  const maxResidual = record ? Math.max(...record.nodes.map(index => sourceSlice(index).residual)) : null;
  return { ready, active, view: app.currentView, slice: sliceId, graphVisible: !!graphs.get(sliceId)?.group.visible,
    nodes: record?.n_display_nodes || 0, edges: record?.n_display_edges || 0, crossSliceEdges, maxResidual,
    tolerance: ledger?.slice_z_tolerance_um, anchor: record?.anchor_type, heSlices: app.planeRecs.filter(rec => rec.mesh.visible).map(rec => rec.sliceId),
    selected: app.selected?.globalIndex ?? -1, selectionText: $('networkSelection').textContent };
}

app = await waitForApp();
try {
  const response = await fetch(DATA); if (!response.ok) throw new Error(`HTTP ${response.status}`);
  ledger = await response.json();
  if (ledger.schema_version !== 'breast-ht206-slice-adjacency-1.0' || ledger.specimen_id !== 'HT206B1') throw new Error('邻接清单来源不符');
  for (const record of ledger.slices) buildGraph(record);
  ready = true; $('networkToggle').disabled = false; updateStats(); syncGraph();
} catch (error) {
  $('networkStats').textContent = `邻接数据不可用：${error.message}`;
  $('networkToggle').disabled = true; console.error(error);
}
$('networkToggle').addEventListener('click', () => setNetwork(!active));
$('networkSlice').addEventListener('change', event => showSlice(event.target.value));
$('networkFocus').addEventListener('click', focusROI);
$('networkHE').addEventListener('change', syncHE);
$('heOpacity').addEventListener('input', syncHE);
$('cytoOpacity').addEventListener('input', syncMaterials);
let graphPointerDown = null;
const graphRaycaster = new THREE.Raycaster(), graphPointer = new THREE.Vector2(); graphRaycaster.params.Points.threshold = 8;
app.renderer.domElement.addEventListener('pointerdown', event => { graphPointerDown = [event.clientX,event.clientY]; });
app.renderer.domElement.addEventListener('pointerup', event => {
  if (active && app.currentView === 'local' && graphPointerDown && Math.hypot(event.clientX-graphPointerDown[0],event.clientY-graphPointerDown[1]) <= 5) {
    const graph=graphs.get(sliceId),rect=app.renderer.domElement.getBoundingClientRect();
    graphPointer.set((event.clientX-rect.left)/rect.width*2-1,-(event.clientY-rect.top)/rect.height*2+1); graphRaycaster.setFromCamera(graphPointer,app.camera);
    const hit=graphRaycaster.intersectObject(graph.points,false)[0];
    if (hit && Number.isInteger(hit.index)) app.selectCell(graph.record.nodes[hit.index]);
  }
  setTimeout(decorateSelection,40);
});
function frame() { requestAnimationFrame(frame); if (!app || lastView === app.currentView) return; lastView = app.currentView; if (ready) syncGraph(); }
requestAnimationFrame(frame);
window.__organSpatial = { setNetwork, showSlice, focusROI, selectCell(index) { const result = app.selectCell(index); setTimeout(decorateSelection, 0); return result; }, report };
