import * as THREE from 'three';

const DD = './data/hybrid/dynamics/';
const clamp = (x, a = 0, b = 1) => Math.max(a, Math.min(b, x));
const lerpAnchors = (anchors, hours) => {
  if (!anchors || !anchors.length) return 0;
  if (hours <= anchors[0].hours) return anchors[0].display_index;
  for (let i = 1; i < anchors.length; i++) {
    const b = anchors[i], a = anchors[i - 1];
    if (hours <= b.hours) {
      const u = (hours - a.hours) / ((b.hours - a.hours) || 1);
      return a.display_index + (b.display_index - a.display_index) * u;
    }
  }
  return anchors[anchors.length - 1].display_index;
};
const sampleArc = (path, fraction) => {
  const q = clamp(fraction) * path.arc[path.n - 1];
  let lo = 0, hi = path.n - 1;
  while (lo + 1 < hi) {
    const mid = (lo + hi) >> 1;
    if (path.arc[mid] <= q) lo = mid; else hi = mid;
  }
  const u = (q - path.arc[lo]) / ((path.arc[hi] - path.arc[lo]) || 1);
  const a = lo * 3, b = hi * 3;
  return [
    path.xyz[a] + (path.xyz[b] - path.xyz[a]) * u,
    path.xyz[a + 1] + (path.xyz[b + 1] - path.xyz[a + 1]) * u,
    path.xyz[a + 2] + (path.xyz[b + 2] - path.xyz[a + 2]) * u
  ];
};
const hashArray = a => {
  let h = 2166136261 >>> 0;
  for (let i = 0; i < a.length; i++) { h ^= Math.round(a[i] * 100000); h = Math.imul(h, 16777619) >>> 0; }
  return h.toString(16);
};
const escapeHtml = value => String(value).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));

const evidence = await (await fetch(DD + 'immune_response_evidence.json')).json();
const buffer = await (await fetch(DD + evidence.geometry.file)).arrayBuffer();
const magic = new TextDecoder().decode(new Uint8Array(buffer, 0, 8));
if (magic !== evidence.geometry.magic) throw new Error('免疫路径文件 magic 不匹配');
const header = new DataView(buffer, 8, 16);
const version = header.getUint32(0, true), count = header.getUint32(4, true);
const cap = header.getUint32(8, true), recordFloats = header.getUint32(12, true);
if (version !== evidence.geometry.version || cap !== evidence.geometry.path_cap) throw new Error('免疫路径版本不匹配');
if (buffer.byteLength !== 24 + count * recordFloats * 4) throw new Error('免疫路径文件长度不匹配');

const pathsByType = new Map();
for (const cell of evidence.drugs.doxorubicin.cell_types) pathsByType.set(cell.type_id, []);
for (let i = 0; i < count; i++) {
  const offset = 24 + i * recordFloats * 4;
  const record = new Float32Array(buffer, offset, recordFloats);
  const typeId = record[0], phase = record[1], n = record[2];
  if (!pathsByType.has(typeId) || n < 2 || n > cap) throw new Error('免疫路径记录无效');
  const xyz = record.slice(4, 4 + n * 3);
  const arc = record.slice(4 + cap * 3, 4 + cap * 3 + n);
  pathsByType.get(typeId).push({ phase, n, xyz, arc });
}

function symbolMaterial(color, size, halo = false) {
  return new THREE.ShaderMaterial({
    uniforms: {
      uColor: { value: new THREE.Color(color) }, uOpacity: { value: 0 },
      uSize: { value: size * Math.min(devicePixelRatio || 1, 2) },
      uHalo: { value: halo ? 1 : 0 }
    },
    vertexShader: `uniform float uSize;
      void main(){ vec4 mv = modelViewMatrix * vec4(position,1.0); gl_Position = projectionMatrix * mv; gl_PointSize = uSize; }`,
    fragmentShader: `uniform vec3 uColor; uniform float uOpacity; uniform float uHalo;
      void main(){
        vec2 p = gl_PointCoord - 0.5; float r = length(p) * 2.0;
        if(r > 1.0) discard;
        float alpha = (1.0 - smoothstep(0.76,1.0,r)) * uOpacity;
        float rim = smoothstep(0.48,0.86,r);
        float core = 1.0 - smoothstep(0.0,0.32,r);
        vec3 col = mix(uColor * 1.08, uColor * 0.58, rim * 0.64);
        col = mix(col, uColor * 0.40, core * 0.38);
        if(uHalo > 0.5){ col = uColor; alpha *= (1.0-r) * 0.58; }
        gl_FragColor = vec4(col,alpha);
      }`,
    transparent: true, depthWrite: false, depthTest: false,
    blending: halo ? THREE.AdditiveBlending : THREE.NormalBlending
  });
}

const appWaitStart = performance.now();
while (!window.__app || !window.__simCtl) {
  if (performance.now() - appWaitStart > 120000) throw new Error('主模型初始化超时，免疫层未接入');
  await new Promise(resolve => setTimeout(resolve, 50));
}
const root = window.__app.root;
const groups = new Map();
for (const cell of evidence.drugs.doxorubicin.cell_types) {
  const paths = pathsByType.get(cell.type_id);
  if (paths.length !== cell.count) throw new Error(`${cell.key} 粒子数量不匹配`);
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(paths.length * 3), 3));
  geometry.setDrawRange(0, 0);
  const material = symbolMaterial(cell.color, cell.size_px);
  const points = new THREE.Points(geometry, material);
  points.visible = false; points.frustumCulled = false; points.renderOrder = 6;
  root.add(points);
  let halo = null;
  if (cell.key !== 'mdsc') {
    const haloMaterial = symbolMaterial(cell.color, cell.size_px * 2.35, true);
    halo = new THREE.Points(geometry, haloMaterial);
    halo.visible = false; halo.frustumCulled = false; halo.renderOrder = 5;
    root.add(halo);
  }
  groups.set(cell.key, { cell, paths, geometry, material, points, halo });
}

// Move the existing control next to the primary delivery button; its original
// change handler remains intact for the independent exploratory layer.
const checkbox = document.getElementById('immOn');
const oldLabel = checkbox.closest('label');
const wrap = document.createElement('div');
wrap.id = 'immuneEvidenceWrap';
wrap.style.cssText = 'margin-top:7px;padding:8px 9px;border:1px solid #3f5960;border-radius:7px;background:#19262a;line-height:1.6';
const anchor = document.getElementById('demoMeta');
anchor.after(wrap);
if (oldLabel) {
  oldLabel.style.cssText = 'display:block;margin:0;color:#c5dedc;font-weight:600';
  const textNode = [...oldLabel.childNodes].find(n => n.nodeType === Node.TEXT_NODE);
  if (textNode) textNode.textContent = ' 显示免疫完整宿主文献外推（非 NSG 实测）';
  wrap.appendChild(oldLabel);
}
const summary = document.createElement('div');
summary.id = 'immuneSummary'; summary.style.cssText = 'font-size:11.5px;color:#aebec2;margin-top:4px';
wrap.appendChild(summary);
const details = document.createElement('details');
details.id = 'immuneEvidence';
details.innerHTML = `<summary style="margin:6px 0 4px;color:#91c5c7;font-size:12px">免疫证据、当前状态与跨模型边界</summary>
  <div style="font-size:11.5px;color:#d4b48c;padding:6px 7px;border-left:3px solid #a76c37;background:#2c241d">
    当前标本是 NSG 小鼠内的人源乳腺癌肺转移模型，无功能性 T／B／NK。以下符号不是该标本实测细胞；实测比例、动画插值和局部位置映射分别标注。
  </div>
  <div id="immuneLive" style="display:grid;gap:5px;margin:7px 0"></div>
  <a href="./methodology/immune_response_evidence.png" target="_blank" rel="noopener"><img src="./methodology/immune_response_evidence.png" alt="阿霉素三类免疫动态显示曲线与实测终点" style="display:block;width:100%;height:auto;background:white;border-radius:4px"></a>
  <div style="font-size:10.5px;color:#9eafb3;margin:4px 0 7px">曲线是显示插值，不是实测细胞计数。实测终点保留原论文分母和模型，详见下表。</div>
  <div id="immuneMeasurements" style="overflow-x:auto"></div>
  <div id="immuneSources" style="font-size:11px;line-height:1.65;margin-top:6px"></div>
  <div style="font-size:11px;color:#d4b48c;margin-top:6px">空间边界：符号只沿同标本已核验的血管／病灶掩膜路径移动；细胞比例和功能来自其他实验，不能据此声称该 ROI 发生真实免疫浸润或验证供血。</div>`;
wrap.appendChild(details);

const z = evidence.sources.zhao2024.measured_endpoints;
const pct = v => `${v[0]} ± ${v[1]}%`;
document.getElementById('immuneMeasurements').innerHTML = `<table style="font-size:10.5px;min-width:410px"><thead><tr><th>192 h 实测终点</th><th>对照</th><th>DOX</th><th>P</th></tr></thead><tbody>
  <tr><td>DC / CD45</td><td>${pct(z.dc_percent_of_cd45.control_mean_sd)}</td><td>${pct(z.dc_percent_of_cd45.dox_mean_sd)}</td><td>0.0001</td></tr>
  <tr><td>CD86+ DC</td><td>${pct(z.cd86_positive_dc_percent.control_mean_sd)}</td><td>${pct(z.cd86_positive_dc_percent.dox_mean_sd)}</td><td>0.0350</td></tr>
  <tr><td>CD8 / CD3</td><td>${pct(z.cd8_percent_of_cd3.control_mean_sd)}</td><td>${pct(z.cd8_percent_of_cd3.dox_mean_sd)}</td><td>0.0300</td></tr>
  <tr><td>CD8 IFNγ</td><td>${pct(z.cd8_ifng_percent.control_mean_sd)}</td><td>${pct(z.cd8_ifng_percent.dox_mean_sd)}</td><td>0.0141</td></tr>
  <tr><td>CD8 GZMB</td><td>${pct(z.cd8_gzmb_percent.control_mean_sd)}</td><td>${pct(z.cd8_gzmb_percent.dox_mean_sd)}</td><td>0.0142</td></tr>
  <tr><td>CD8 perforin</td><td>${pct(z.cd8_perforin_percent.control_mean_sd)}</td><td>${pct(z.cd8_perforin_percent.dox_mean_sd)}</td><td>0.0009</td></tr>
  </tbody></table><div style="font-size:10.5px;color:#b8a889;margin-top:4px">Zhao 2024：B16F1 黑色素瘤／C57BL/6，治疗开始后 192 h；不是乳腺癌肺病灶绝对计数。MDSC 的 48／120／264 h 方向来自 Alizadeh 2014 的 4T1 乳腺癌实验。</div>`;
document.getElementById('immuneSources').innerHTML = Object.entries(evidence.sources).map(([id, s]) =>
  `<div><a href="${escapeHtml(s.url)}" target="_blank" rel="noopener">${escapeHtml(s.citation)}</a> · ${escapeHtml(s.use || s.model || '')}</div>`).join('');

const enabled = () => !!document.getElementById('immOn')?.checked;
const drugKey = () => document.getElementById('drugSel').value;
const stateAt = (key, hours) => {
  const cell = evidence.drugs.doxorubicin.cell_types.find(c => c.key === key);
  return {
    displayIndex: lerpAnchors(cell.display_anchors, hours),
    activation: lerpAnchors(cell.activation_anchors, hours)
  };
};
const stageFor = (key, hours, state) => {
  if (key === 'mdsc') return hours < 48 ? '开始减少' : hours < 120 ? '低谷期（显示）' : hours < 264 ? '部分恢复' : '恢复后平台（显示）';
  if (state.displayIndex <= 0) return '尚未进入（显示时钟）';
  if (key === 'dc') return state.displayIndex < 1 ? '沿 ROI 路径进入' : (state.activation < 1 ? '进入后激活' : 'CD86 激活锚点');
  return state.displayIndex < 1 ? '较晚期进入／病灶边缘聚集' : 'IFNγ／GZMB／穿孔素功能锚点';
};

function renderState(hours, allowed) {
  const isDox = drugKey() === 'doxorubicin';
  const show = !!(allowed && enabled() && isDox);
  const report = {};
  for (const [key, g] of groups) {
    const state = stateAt(key, hours);
    const visibleCount = show ? Math.round(g.paths.length * clamp(state.displayIndex)) : 0;
    const positions = g.geometry.attributes.position.array;
    for (let i = 0; i < g.paths.length; i++) {
      const p = g.paths[i];
      let fraction;
      if (key === 'mdsc') fraction = 1 - .22 * (1 - state.displayIndex) * (.4 + .6 * p.phase);
      else fraction = clamp(state.displayIndex * 1.12 - p.phase * .12);
      if (state.activation > 0) fraction = clamp(fraction + .0035 * state.activation * Math.sin(hours * .08 + p.phase * Math.PI * 2));
      const xyz = sampleArc(p, fraction), j = i * 3;
      positions[j] = xyz[0]; positions[j + 1] = xyz[1]; positions[j + 2] = xyz[2];
    }
    g.geometry.attributes.position.needsUpdate = true;
    g.geometry.setDrawRange(0, visibleCount);
    g.points.visible = visibleCount > 0;
    g.material.uniforms.uOpacity.value = key === 'mdsc' ? .82 : .90;
    if (g.halo) {
      g.halo.visible = visibleCount > 0 && state.activation > .02;
      g.halo.material.uniforms.uOpacity.value = state.activation * .64;
    }
    report[key] = { visible: g.points.visible, visibleCount, displayIndex: state.displayIndex,
      activation: state.activation, stage: stageFor(key, hours, state), haloVisible: !!g.halo?.visible };
  }
  return report;
}

function updateUI(current = null) {
  const active = !!window.__app.demoActive, arrived = active && window.__simCtl.hasSim();
  const drug = drugKey(), on = enabled();
  if (!on) summary.textContent = '默认关闭：当前 NSG 标本不生成适应性免疫信号。开启后只显示外部文献外推。';
  else if (!active) summary.textContent = '已选择文献外推；启动单病灶送药并到达后才会显示。';
  else if (!arrived) summary.textContent = '示踪尚未到达：目标病灶无免疫信号。';
  else if (drug === 'paclitaxel') summary.textContent = evidence.drugs.paclitaxel.message;
  else summary.textContent = `阿霉素 · 到达后 ${(window.__simCtl.getT() / 24).toFixed(2)} 天 · 三类型文献外推（非实测）`;
  if (!on || !arrived || drug !== 'doxorubicin') {
    document.getElementById('immuneLive').innerHTML = drug === 'paclitaxel' && on
      ? `<div style="color:#e3ae84;font-size:11.5px">${escapeHtml(evidence.drugs.paclitaxel.message)} 已有 PTX＋疫苗或 PTX＋巨噬细胞干预证据属于联合方案，未冒充单药效应。</div>` : '';
    return;
  }
  document.getElementById('immuneLive').innerHTML = Object.entries(current || {}).map(([key, s]) => {
    const cell = groups.get(key).cell;
    return `<div style="padding:5px 7px;border:1px solid #35494d;border-radius:5px;background:#162125;font-size:11px">
      <span style="display:inline-block;width:9px;height:9px;border-radius:50%;background:${cell.color};margin-right:6px"></span><b>${cell.label_zh} ${cell.label}</b>
      <span style="float:right;color:#b7ccce">${s.stage}</span><br><span style="color:#90a7aa">显示索引 ${s.displayIndex.toFixed(2)} · 可见符号 ${s.visibleCount}/${cell.count}${key === 'mdsc' ? ' · 方向性显示，非残留比例' : ` · 激活索引 ${s.activation.toFixed(2)}`}</span></div>`;
  }).join('') + '<div style="font-size:10.5px;color:#9eafb3">索引用于连续显示，不是细胞计数或功能分子浓度；不同研究的实测终点没有拼成一条“实测曲线”。</div>';
}

let lastReport = {};
function renderCurrent() {
  const active = !!window.__app.demoActive;
  const arrived = active && window.__simCtl.hasSim();
  const hours = arrived ? window.__simCtl.getT() : 0;
  lastReport = renderState(hours, arrived);
  updateUI(lastReport);
  return lastReport;
}
function frame() { renderCurrent(); requestAnimationFrame(frame); }
document.getElementById('immOn').addEventListener('change', e => { if (e.target.checked) details.open = true; renderCurrent(); });
document.getElementById('drugSel').addEventListener('change', renderCurrent);
renderCurrent(); requestAnimationFrame(frame);

window.__immuneCtl = {
  evidence,
  stateAt,
  seek(hours) { window.__simCtl.setT(+hours); return renderCurrent(); },
  render: renderCurrent,
  report() {
    const active = !!window.__app.demoActive, arrived = active && window.__simCtl.hasSim();
    const types = {};
    for (const [key, g] of groups) {
      const a = g.geometry.attributes.position.array;
      const bounds = [[Infinity, Infinity, Infinity], [-Infinity, -Infinity, -Infinity]];
      for (let i = 0; i < a.length; i += 3) for (let k = 0; k < 3; k++) {
        bounds[0][k] = Math.min(bounds[0][k], a[i + k]); bounds[1][k] = Math.max(bounds[1][k], a[i + k]);
      }
      types[key] = { ...lastReport[key], positionHash: hashArray(a), bounds,
        pathVerticesFromDeclaredGeometry: true, pathCount: g.paths.length };
    }
    return { enabled: enabled(), drug: drugKey(), active, arrived, hours: arrived ? window.__simCtl.getT() : 0,
      generated: arrived && enabled() && drugKey() === 'doxorubicin', types,
      evidenceStatus: evidence.drugs[drugKey()].status, targetId: evidence.target_id, pathId: evidence.path_id,
      geometry: evidence.geometry, hostBoundary: evidence.host_boundary,
      interpolationBoundary: evidence.interpolation_boundary };
  },
  validateSeries() {
    const times = [0, 48, 72, 96, 120, 144, 168, 192, 264, 336];
    const series = Object.fromEntries(times.map(h => [h, Object.fromEntries([...groups.keys()].map(k => [k, stateAt(k, h)]))]));
    return { times, series,
      mdsc_decrease_then_partial_recovery: series[0].mdsc.displayIndex > series[48].mdsc.displayIndex && series[264].mdsc.displayIndex > series[120].mdsc.displayIndex,
      dc_delayed: series[72].dc.displayIndex === 0 && series[96].dc.displayIndex > 0,
      cd8_later_than_dc: series[96].cd8.displayIndex === 0 && series[96].dc.displayIndex > series[96].cd8.displayIndex && series[120].cd8.displayIndex > 0,
      ptx_no_curve: evidence.drugs.paclitaxel.cell_types.length === 0,
      measurements_separate_from_display: evidence.drugs.doxorubicin.cell_types.every(c => c.measured_quantitative_curve === false) };
  }
};
