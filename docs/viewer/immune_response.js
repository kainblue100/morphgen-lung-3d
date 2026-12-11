import * as THREE from 'three';

const DD = './data/hybrid/dynamics/';
const EVIDENCE_DRUG = 'mrtx1257';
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
  return [path.xyz[a] + (path.xyz[b] - path.xyz[a]) * u,
    path.xyz[a + 1] + (path.xyz[b + 1] - path.xyz[a + 1]) * u,
    path.xyz[a + 2] + (path.xyz[b + 2] - path.xyz[a + 2]) * u];
};
const hashArray = a => {
  let h = 2166136261 >>> 0;
  for (let i = 0; i < a.length; i++) { h ^= Math.round(a[i] * 100000); h = Math.imul(h, 16777619) >>> 0; }
  return h.toString(16);
};
const escapeHtml = value => String(value).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const pct = a => `${a[0].toFixed(3)} ± ${a[1].toFixed(3)}%`;

const evidence = await (await fetch(DD + 'immune_response_evidence.json')).json();
const measuredDrug = evidence.drugs[EVIDENCE_DRUG];
const buffer = await (await fetch(DD + evidence.geometry.file)).arrayBuffer();
const magic = new TextDecoder().decode(new Uint8Array(buffer, 0, 8));
if (magic !== evidence.geometry.magic) throw new Error('免疫路径文件 magic 不匹配');
const header = new DataView(buffer, 8, 16);
const version = header.getUint32(0, true), count = header.getUint32(4, true);
const cap = header.getUint32(8, true), recordFloats = header.getUint32(12, true);
if (version !== evidence.geometry.version || cap !== evidence.geometry.path_cap) throw new Error('免疫路径版本不匹配');
if (buffer.byteLength !== 24 + count * recordFloats * 4) throw new Error('免疫路径文件长度不匹配');

const pathsByType = new Map();
for (const cell of measuredDrug.cell_types) pathsByType.set(cell.type_id, []);
for (let i = 0; i < count; i++) {
  const record = new Float32Array(buffer, 24 + i * recordFloats * 4, recordFloats);
  const typeId = record[0], phase = record[1], n = record[2];
  if (!pathsByType.has(typeId) || n < 2 || n > cap) throw new Error('免疫路径记录无效');
  pathsByType.get(typeId).push({ phase, n,
    xyz: record.slice(4, 4 + n * 3), arc: record.slice(4 + cap * 3, 4 + cap * 3 + n) });
}

function symbolMaterial(color, size, halo = false) {
  return new THREE.ShaderMaterial({
    uniforms: { uColor: { value: new THREE.Color(color) }, uOpacity: { value: 0 },
      uSize: { value: size * Math.min(devicePixelRatio || 1, 2) }, uHalo: { value: halo ? 1 : 0 } },
    vertexShader: `uniform float uSize;
      void main(){ vec4 mv=modelViewMatrix*vec4(position,1.0); gl_Position=projectionMatrix*mv; gl_PointSize=uSize; }`,
    fragmentShader: `uniform vec3 uColor; uniform float uOpacity; uniform float uHalo;
      void main(){ vec2 p=gl_PointCoord-0.5; float r=length(p)*2.0; if(r>1.0) discard;
        float alpha=(1.0-smoothstep(0.76,1.0,r))*uOpacity;
        float rim=smoothstep(0.48,0.86,r), core=1.0-smoothstep(0.0,0.32,r);
        vec3 col=mix(uColor*1.08,uColor*0.58,rim*0.64); col=mix(col,uColor*0.40,core*0.38);
        if(uHalo>0.5){col=uColor;alpha*=(1.0-r)*0.58;} gl_FragColor=vec4(col,alpha); }`,
    transparent: true, depthWrite: false, depthTest: false,
    blending: halo ? THREE.AdditiveBlending : THREE.NormalBlending
  });
}

const appWaitStart = performance.now();
while (!window.__app || !window.__simCtl || !window.__demoCtl) {
  if (performance.now() - appWaitStart > 120000) throw new Error('主模型初始化超时，免疫层未接入');
  await new Promise(resolve => setTimeout(resolve, 50));
}
const root = window.__app.root;
const groups = new Map();
for (const cell of measuredDrug.cell_types) {
  const paths = pathsByType.get(cell.type_id);
  if (paths.length !== cell.count) throw new Error(`${cell.key} 粒子数量不匹配`);
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(paths.length * 3), 3));
  geometry.setDrawRange(0, 0);
  const material = symbolMaterial(cell.color, cell.size_px);
  const points = new THREE.Points(geometry, material);
  points.visible = false; points.frustumCulled = false; points.renderOrder = 6; root.add(points);
  let halo = null;
  if (cell.activation_kind) {
    const haloMaterial = symbolMaterial(cell.color, cell.size_px * 2.35, true);
    halo = new THREE.Points(geometry, haloMaterial);
    halo.visible = false; halo.frustumCulled = false; halo.renderOrder = 5; root.add(halo);
  }
  groups.set(cell.key, { cell, paths, geometry, material, points, halo });
}

const checkbox = document.getElementById('immOn');
const oldLabel = checkbox.closest('label');
const wrap = document.createElement('div');
wrap.id = 'immuneEvidenceWrap';
wrap.style.cssText = 'margin-top:7px;padding:8px 9px;border:1px solid #3f5960;border-radius:7px;background:#19262a;line-height:1.6';
document.getElementById('demoMeta').after(wrap);
if (oldLabel) {
  oldLabel.style.cssText = 'display:block;margin:0;color:#c5dedc;font-weight:600';
  const textNode = [...oldLabel.childNodes].find(n => n.nodeType === Node.TEXT_NODE);
  if (textNode) textNode.textContent = ' 显示肺癌 IMC 免疫证据映射（非当前 NSG 标本实测）';
  wrap.appendChild(oldLabel);
}
const summary = document.createElement('div');
summary.id = 'immuneSummary'; summary.style.cssText = 'font-size:11.5px;color:#aebec2;margin-top:4px'; wrap.appendChild(summary);
const details = document.createElement('details');
details.id = 'immuneEvidence';
details.innerHTML = `<summary style="margin:6px 0 4px;color:#91c5c7;font-size:12px">肺癌空间免疫证据、独立动物设计与跨标本边界</summary>
  <div style="font-size:11.5px;color:#d4b48c;padding:6px 7px;border-left:3px solid #a76c37;background:#2c241d">
    当前 MDA_lung2 是 NSG 小鼠内的人源乳腺癌肺转移模型，无功能性 T／B／NK。驱动数据改自免疫完整小鼠的 3LL ΔNRAS 原位肺癌 IMC；它不是人 LUAD，也不是当前标本的免疫实测。
  </div>
  <div style="font-size:11px;color:#b8c9cc;margin-top:6px">6 只小鼠／12 个 ROI；vehicle 与 MRTX1257 第 7 天是不同动物，不是同一只鼠给药前后。先将 ROI 在小鼠内汇总，再以每组 3 只小鼠计算均值与样本 SD。</div>
  <div id="immuneLive" style="display:grid;gap:5px;margin:7px 0"></div>
  <a href="./methodology/immune_response_evidence.png" target="_blank" rel="noopener"><img src="./methodology/immune_response_evidence.png" alt="3LL肺癌IMC八类免疫细胞的小鼠级肿瘤分区比例" style="display:block;width:100%;height:auto;background:white;border-radius:4px"></a>
  <div style="font-size:10.5px;color:#9eafb3;margin:4px 0 7px">每种类型的符号数独立归一，仅用于显示方向，不能跨类型比较多少；0–168 h 中间状态是显示插值。实测比例保留原分母，不计算缺乏面积依据的细胞密度。</div>
  <div id="immuneMeasurements" style="overflow-x:auto"></div>
  <div style="font-size:10.5px;margin:5px 0">服务器导出：<a href="${DD}lung_imc_mouse_proportions.csv" target="_blank" rel="noopener">小鼠级比例</a> · <a href="${DD}lung_imc_roi_counts.csv" target="_blank" rel="noopener">ROI 原始计数</a> · <a href="${DD}lung_imc_group_summary.csv" target="_blank" rel="noopener">分组统计</a></div>
  <div id="immuneSources" style="font-size:11px;line-height:1.65;margin-top:6px"></div>
  <div style="font-size:11px;color:#d4b48c;margin-top:6px">空间边界：实测 3LL 比例驱动符号状态；符号位置是映射到 MDA 同标本已核验路径的跨标本显示，不是 3LL 坐标，也不证明该 ROI 发生免疫浸润、供血或流向。</div>`;
wrap.appendChild(details);

document.getElementById('immuneMeasurements').innerHTML = `<table style="font-size:10.5px;min-width:520px"><thead><tr><th>肿瘤分区细胞类型</th><th>Vehicle（n=3 鼠）</th><th>MRTX1257 第7天（n=3 鼠）</th></tr></thead><tbody>${measuredDrug.cell_types.map(c =>
  `<tr><td>${escapeHtml(c.label_zh)} / ${escapeHtml(c.label)}</td><td>${pct(c.measured.vehicle_percent_mean_sd)}</td><td>${pct(c.measured.mrtx1257_day7_percent_mean_sd)}</td></tr>`).join('')}</tbody></table>
  <div style="font-size:10.5px;color:#b8a889;margin-top:4px">分母：每个肿瘤分区内已归入 13 类的细胞；原文全部 282,837 个分割细胞中，本表包含 266,530 个已分类细胞。值为描述统计，不新增显著性结论。</div>`;
document.getElementById('immuneSources').innerHTML = Object.values(evidence.sources).map(s =>
  `<div><a href="${escapeHtml(s.url)}" target="_blank" rel="noopener">${escapeHtml(s.citation)}</a> · ${escapeHtml(s.use || s.model || '')}</div>`).join('');

const enabled = () => !!document.getElementById('immOn')?.checked;
const drugKey = () => document.getElementById('drugSel').value;
const activeConfig = () => evidence.drugs[drugKey()] || { status: 'evidence_gap_no_matching_lung_imc', cell_types: [], message: '无匹配肺癌空间免疫数据。' };
const arrivedNow = () => !!window.__app.demoActive && !!window.__demoCtl.report().arrived;
const stateAt = (key, hours) => {
  const cell = measuredDrug.cell_types.find(c => c.key === key);
  if (!cell) return { displayIndex: 0, activation: 0 };
  return { displayIndex: lerpAnchors(cell.display_anchors, hours), activation: lerpAnchors(cell.activation_anchors, hours) };
};
const stageFor = (cell, hours, state) => {
  if (hours <= 0) return 'Vehicle 对照（独立动物）';
  if (hours >= 168) return state.activation > 0 ? '第7天终点 · 定性表型光晕' : '第7天实测终点';
  return state.activation > 0 ? '显示插值 · 非实测时间点' : '终点间显示插值';
};

function renderState(hours, allowed) {
  const show = !!(allowed && enabled() && drugKey() === EVIDENCE_DRUG);
  const report = {};
  for (const [key, g] of groups) {
    const state = stateAt(key, hours);
    const visibleCount = show ? Math.round(g.paths.length * clamp(state.displayIndex)) : 0;
    const positions = g.geometry.attributes.position.array;
    for (let i = 0; i < g.paths.length; i++) {
      const p = g.paths[i];
      let fraction = clamp(.10 + .90 * state.displayIndex * (.76 + .24 * p.phase));
      if (state.activation > 0) fraction = clamp(fraction + .003 * state.activation * Math.sin(hours * .08 + p.phase * Math.PI * 2));
      const xyz = sampleArc(p, fraction), j = i * 3;
      positions[j] = xyz[0]; positions[j + 1] = xyz[1]; positions[j + 2] = xyz[2];
    }
    g.geometry.attributes.position.needsUpdate = true;
    g.geometry.setDrawRange(0, visibleCount);
    g.points.visible = visibleCount > 0;
    g.material.uniforms.uOpacity.value = .88;
    if (g.halo) {
      g.halo.visible = visibleCount > 0 && state.activation > .02;
      g.halo.material.uniforms.uOpacity.value = state.activation * .58;
    }
    report[key] = { visible: g.points.visible, visibleCount, displayIndex: state.displayIndex,
      activation: state.activation, stage: stageFor(g.cell, hours, state), haloVisible: !!g.halo?.visible,
      measuredVehiclePercent: g.cell.measured.vehicle_percent_mean_sd[0], measuredMrtxPercent: g.cell.measured.mrtx1257_day7_percent_mean_sd[0] };
  }
  return report;
}

function updateUI(current = null) {
  const active = !!window.__app.demoActive, arrived = arrivedNow();
  const drug = drugKey(), on = enabled(), config = activeConfig();
  if (!on) summary.textContent = '默认关闭：当前 NSG 标本不生成免疫信号。开启后仅 MRTX1257 使用肺癌 IMC 实测统计驱动。';
  else if (!active) summary.textContent = '已选择肺癌 IMC 证据映射；启动单病灶送药并到达后才会显示。';
  else if (!arrived) summary.textContent = '示踪尚未到达：目标病灶无免疫信号。';
  else if (drug !== EVIDENCE_DRUG) summary.textContent = config.message;
  else summary.textContent = `MRTX1257 · 显示时钟 ${(window.__simCtl.getT() / 24).toFixed(2)} 天 · 3LL 肺癌 IMC 跨标本映射（非当前标本实测）`;
  if (!on || !arrived || drug !== EVIDENCE_DRUG) {
    document.getElementById('immuneLive').innerHTML = drug !== EVIDENCE_DRUG && on
      ? `<div style="color:#e3ae84;font-size:11.5px">${escapeHtml(config.message)} 旧乳腺癌与黑色素瘤曲线已停止参与驱动。</div>` : '';
    return;
  }
  document.getElementById('immuneLive').innerHTML = Object.entries(current || {}).map(([key, s]) => {
    const cell = groups.get(key).cell;
    return `<div style="padding:5px 7px;border:1px solid #35494d;border-radius:5px;background:#162125;font-size:11px">
      <span style="display:inline-block;width:9px;height:9px;border-radius:50%;background:${cell.color};margin-right:6px"></span><b>${cell.label_zh} ${cell.label}</b>
      <span style="float:right;color:#b7ccce">${s.stage}</span><br><span style="color:#90a7aa">显示索引 ${s.displayIndex.toFixed(2)} · 可见符号 ${s.visibleCount}/${cell.count} · 实测 ${s.measuredVehiclePercent.toFixed(3)}% → ${s.measuredMrtxPercent.toFixed(3)}%${cell.activation_kind ? ` · 定性表型索引 ${s.activation.toFixed(2)}` : ''}</span></div>`;
  }).join('') + '<div style="font-size:10.5px;color:#9eafb3">箭头两侧是独立动物组的实测均值，不是同一只鼠恢复曲线；符号数和光晕不是绝对细胞数或功能分子浓度。</div>';
}

let lastReport = {};
function renderCurrent() {
  const arrived = arrivedNow();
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
  evidence, stateAt,
  seek(hours) { window.__simCtl.setT(+hours); return renderCurrent(); },
  render: renderCurrent,
  report() {
    const active = !!window.__app.demoActive, arrived = arrivedNow();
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
      generated: arrived && enabled() && drugKey() === EVIDENCE_DRUG, types,
      evidenceStatus: activeConfig().status, targetId: evidence.target_id, pathId: evidence.path_id,
      geometry: evidence.geometry, hostBoundary: evidence.host_boundary,
      spatialBoundary: evidence.spatial_boundary, interpolationBoundary: evidence.interpolation_boundary,
      hasLinkedSim: window.__simCtl.hasSim() };
  },
  validateSeries() {
    const times = [0, 24, 72, 120, 168];
    const series = Object.fromEntries(times.map(h => [h, Object.fromEntries([...groups.keys()].map(k => [k, stateAt(k, h)]))]));
    return { times, series,
      cd8_increases_to_day7: series[168].cd8.displayIndex > series[0].cd8.displayIndex,
      macrophages_increase_to_day7: series[168].macrophages.displayIndex > series[0].macrophages.displayIndex,
      neutrophils_decrease_to_day7: series[168].neutrophils.displayIndex < series[0].neutrophils.displayIndex,
      no_anchor_beyond_day7: measuredDrug.cell_types.every(c => c.display_anchors.every(a => a.hours <= 168) && c.activation_anchors.every(a => a.hours <= 168)),
      dox_no_curve: evidence.drugs.doxorubicin.cell_types.length === 0,
      ptx_no_curve: evidence.drugs.paclitaxel.cell_types.length === 0,
      old_cross_cancer_sources_removed: !['alizadeh2014', 'zhao2024', 'mattarollo2011'].some(k => evidence.sources[k]),
      measurements_separate_from_display: measuredDrug.cell_types.every(c => c.measured_quantitative_curve === false && c.measured && c.measured.vehicle_percent_mean_sd && c.measured.mrtx1257_day7_percent_mean_sd) };
  }
};
