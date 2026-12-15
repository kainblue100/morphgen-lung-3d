import * as THREE from 'three';

const $ = id => document.getElementById(id);
const HYBRID = './data/hybrid/', DYN = `${HYBRID}dynamics/`, BREAST = './data/breast/';
const TRAVEL = 3.2, DURATION = 6, EARLY_HOURS = (DURATION - TRAVEL) * 6, N = 720;
let app, data, model, signatures, target, vessel, routeLine, points, signalWeights;
let ready = false, loadError = '', active = false, auto = false, manualCamera = false, arrived = false;
let demoT = 0, startStamp = 0, firstSignal = null, lastSignal = -1, sim = null, simT = 0;
let linkedError = '', volumeRelative = 1, saved = null, events = [], lastReport = { reset: null };
const exposure = {}, offsets = new Float32Array(N), arriveAt = new Float32Array(N), diffusion = [];

async function waitForApp() { while (!window.__app?.ready) await new Promise(resolve => setTimeout(resolve, 60)); return window.__app; }
async function fetchJSON(url) { const r = await fetch(url); if (!r.ok) throw new Error(`HTTP ${r.status}: ${url}`); return r.json(); }
async function binary(url) { const r = await fetch(url); if (!r.ok) throw new Error(`HTTP ${r.status}: ${url}`); const raw = await r.arrayBuffer(), bytes = new Uint8Array(raw); return bytes[0] === 0x1f && bytes[1] === 0x8b ? new Response(new Blob([raw]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer() : raw; }
function rngFactory(seed) { return function() { let t = seed += 0x6D2B79F5; t = Math.imul(t ^ t >>> 15, t | 1); t ^= t + Math.imul(t ^ t >>> 7, t | 61); return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
const random = rngFactory(42);
function normal() { const u = Math.max(random(), 1e-9), v = random(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }
for (let i = 0; i < N; i++) offsets[i] = -Math.min(80, Math.abs(normal()) * 18);
function smooth(a, b, value) { const u = Math.max(0, Math.min(1, (value - a) / (b - a || 1e-9))); return u * u * (3 - 2 * u); }
function arcOf(path) { const arc = [0]; for (let i = 1; i < path.length; i++) arc.push(arc[i - 1] + Math.hypot(path[i][0] - path[i-1][0], path[i][1] - path[i-1][1], path[i][2] - path[i-1][2])); return arc; }
function sampleArc(path, arc, distance) {
  const q = Math.max(0, Math.min(arc[arc.length - 1], distance)); let lo = 0, hi = arc.length - 1;
  while (lo + 1 < hi) { const mid = (lo + hi) >> 1; if (arc[mid] <= q) lo = mid; else hi = mid; }
  const f = (q - arc[lo]) / ((arc[hi] - arc[lo]) || 1), a = path[lo], b = path[hi];
  return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f];
}
function hashArray(array) { let h = 2166136261 >>> 0; for (let i = 0; i < array.length; i++) { h ^= Math.round(array[i] * 100000); h = Math.imul(h, 16777619) >>> 0; } return h.toString(16); }
function geometryHash(rec) { return hashArray(rec.mesh.geometry.attributes.position.array); }
function nonTargetHashes() { return Object.fromEntries(app.meshRecs.map(rec => [rec.key, `${geometryHash(rec)}:${rec.mesh.scale.x.toFixed(6)}:${rec.mesh.material.opacity.toFixed(6)}`])); }
function meshFrom(buffer, material) {
  const header = new Uint32Array(buffer, 0, 2), nv = header[0], nf = header[1];
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(buffer, 8, nv * 3), 3));
  geometry.setIndex(new THREE.BufferAttribute(new Uint32Array(buffer, 8 + nv * 12, nf * 3), 1));
  geometry.computeVertexNormals(); geometry.computeBoundingBox(); geometry.computeBoundingSphere();
  return new THREE.Mesh(geometry, material);
}
function signatureFor(key) { return signatures.signatures.find(record => record.drug_key === key) || null; }
function maxHours() { return sim?.t?.length ? sim.t[sim.t.length - 1] : Number($('breastSimDays').value) * 24; }
function simIndex(hours) { return sim?.t?.length ? Math.min(sim.t.length - 1, Math.max(0, Math.floor(hours / (maxHours() || 1) * (sim.t.length - 1)))) : 0; }
function totalDuration() { return !sim && linkedError ? DURATION : DURATION + Math.max(0, maxHours() - EARLY_HOURS) / 24; }
function timeForHours(hours) { return hours <= EARLY_HOURS ? TRAVEL + hours / 6 : DURATION + (hours - EARLY_HOURS) / 24; }
function hoursFromClock() { return demoT <= DURATION ? Math.max(0, (demoT - TRAVEL) * 6) : EARLY_HOURS + (demoT - DURATION) * 24; }
function demoWorld(xyz) { app.mdaGroup.updateWorldMatrix(true, false); return app.mdaGroup.localToWorld(new THREE.Vector3(...xyz)); }
function restoreTarget() {
  if (!target) return;
  target.geometry.attributes.position.array.set(target.userData.basePos); target.geometry.attributes.position.needsUpdate = true;
  target.geometry.attributes.color.array.set(target.userData.baseColour); target.geometry.attributes.color.needsUpdate = true;
  target.scale.setScalar(1); volumeRelative = 1; lastSignal = -1;
}
function runModel() {
  const key = $('breastDrugSelect').value, drug = model.drugs[key], dose = Number($('breastDoseIn').value), days = Number($('breastSimDays').value);
  if (!drug) throw new Error('该药物无匹配 PK／组织暴露模型');
  if (!Number.isFinite(dose) || dose <= 0) throw new Error('剂量无效');
  const signature = signatureFor(key), linked = signature?.pkpd_linked === true && Number.isFinite(signature?.response?.emax_multiplier);
  const vcScale = linked ? signature.response.emax_multiplier : 1;
  const pk = drug.pk, pd = drug.pd, dt = .25, steps = Math.round(days * 24 / dt);
  const k10 = Math.log(2) / pk.t_half_beta_h, kAlpha = Math.log(2) / pk.t_half_alpha_h, doseScale = dose / drug.dose_mgkg;
  const out = { t: [], cp: [], ct: [], vol: [], volCtl: [], virtual_cell: {
    status: linked ? 'linked' : 'expression_only_not_linked', signature_id: signature?.id || null,
    response_score: signature?.response?.response_score ?? null, emax_multiplier: vcScale,
    note: linked ? 'MDA-MB-231 L1000 签名调节探索性 Emax；非实测疗效' : '仅展示表达签名，不调节体积'
  } };
  let volume = 1, control = 1;
  for (let step = 0; step <= steps; step++) {
    const t = step * dt, absorption = 1 - Math.exp(-pk.ka_per_h * t);
    const cp = pk.cmax_um_plasma * doseScale * absorption * (pk.alpha_fraction * Math.exp(-kAlpha * t) + (1 - pk.alpha_fraction) * Math.exp(-k10 * t));
    const previousCt = out.ct.length ? out.ct[out.ct.length - 1] : 0;
    const ct = Math.max(0, previousCt + dt * (pk.tumor_uptake.k_in_per_h * cp - pk.tumor_uptake.k_out_per_h * previousCt));
    const kill = t > pd.apoptosis_delay_h ? pd.emax_kill_per_h * vcScale * Math.pow(ct, pd.hill) / (Math.pow(pd.ec50_um, pd.hill) + Math.pow(ct, pd.hill)) : 0;
    volume = Math.max(0, volume + dt * (model.growth.growth_rate_per_hour * volume * (1 - 1 / model.growth.carrying_capacity_rel) - kill * volume) - dt * model.myeloid_clearance.max_clearance_per_h * kill * volume * 10);
    control += dt * model.growth.growth_rate_per_hour * control * (1 - 1 / model.growth.carrying_capacity_rel);
    if (step % 4 === 0) { out.t.push(t); out.cp.push(cp); out.ct.push(ct); out.vol.push(volume); out.volCtl.push(control); }
  }
  return out;
}
function startResponse() {
  const key = $('breastDrugSelect').value, drug = model.drugs[key];
  linkedError = ''; sim = null; simT = 0; restoreTarget();
  if (!drug) linkedError = '该药物只有 24 h 表达签名，缺少匹配 PK／组织暴露与体积疗效数据';
  else if (!Number.isFinite(Number($('breastDoseIn').value)) || Number($('breastDoseIn').value) <= 0) linkedError = '剂量无效';
  else if (!exposure[key]?.length || !exposure[key].some(value => value > 0)) linkedError = `${key} 缺少 MDA 561 组织暴露文件`;
  if (linkedError) {
    $('breastDrugNote').textContent = `无数据：${linkedError}；不回退均匀递送，不生成缩瘤。`;
    events.push({ type: 'response_blocked', reason: linkedError, t: demoT }); updateUI(); return false;
  }
  sim = runModel();
  $('breastDrugNote').innerHTML = `<b>到达事件已启动药效时钟。</b>PK 来自文献典型小鼠参数；全 561 暴露场用于模型门槛，ROI 体积响应使用标量隔室模型，不是逐顶点实测剂量。<br><span>虚拟细胞：${sim.virtual_cell.note}；Emax ×${sim.virtual_cell.emax_multiplier.toFixed(3)}。只改变当前 MDA 目标病灶，其他网格不变。</span>`;
  events.push({ type: 'response_started', drug: key, t: demoT, virtual_cell: sim.virtual_cell }); drawCurves(); return true;
}
function applyResponse(hours) {
  if (!sim || !target) return;
  simT = Math.max(0, Math.min(maxHours(), hours)); const i = simIndex(simT);
  const relative = Math.max(0, sim.vol[i] / (sim.vol[0] || 1)), linear = Math.cbrt(Math.max(1e-9, relative));
  const position = target.geometry.attributes.position, base = target.userData.basePos, centre = target.userData.centroid;
  for (let v = 0; v < position.count; v++) for (let axis = 0; axis < 3; axis++) { const j = v * 3 + axis; position.array[j] = centre[axis] + (base[j] - centre[axis]) * linear; }
  position.needsUpdate = true; volumeRelative = relative;
}
function updateColours(t) {
  const signal = smooth(TRAVEL, TRAVEL + .65, t) * (1 - smooth(5.15, 5.85, t));
  if (signal > 0 && firstSignal === null) { firstSignal = t; events.push({ type: 'first_local_signal', t, after_arrival: t >= TRAVEL }); }
  const response = sim ? Math.min(1, Math.max(0, 1 - volumeRelative) * 1.8) : 0;
  if (Math.abs(signal - lastSignal) < 1e-5 && updateColours.lastResponse === response) return signal;
  const colours = target.geometry.attributes.color.array, base = target.userData.baseColour;
  for (let i = 0; i < signalWeights.length; i++) {
    const a = signal * signalWeights[i] * .95, j = i * 3;
    colours[j] = base[j] * (1 - a) + .06 * a; colours[j+1] = base[j+1] * (1-a) + .48*a; colours[j+2] = base[j+2] * (1-a) + a;
    colours[j] = colours[j] * (1-response) + .34*response; colours[j+1] = colours[j+1]*(1-response)+.30*response; colours[j+2] = colours[j+2]*(1-response)+.34*response;
  }
  target.geometry.attributes.color.needsUpdate = true; lastSignal = signal; updateColours.lastResponse = response; return signal;
}
updateColours.lastResponse = -1;
function drawCurve(canvas, series, colours, labels, maxT, cursor, height) {
  const ctx = canvas.getContext('2d'), w = canvas.width, h = height || canvas.height;
  ctx.clearRect(0,0,w,h); ctx.fillStyle = '#0b141d'; ctx.fillRect(0,0,w,h);
  ctx.strokeStyle = '#263845'; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(28,10); ctx.lineTo(28,h-20); ctx.lineTo(w-8,h-20); ctx.stroke();
  series.forEach((values, k) => {
    const peak = Math.max(...values, 1e-9); ctx.strokeStyle = colours[k]; ctx.lineWidth = 1.5; ctx.beginPath();
    values.forEach((value, i) => { const x = 28 + sim.t[i] / (maxT || 1) * (w-38), y = h-20-value/peak*(h-38); i ? ctx.lineTo(x,y) : ctx.moveTo(x,y); }); ctx.stroke();
    ctx.fillStyle = colours[k]; ctx.font = '9px sans-serif'; ctx.fillText(labels[k], 32 + k*125, 11);
  });
  ctx.fillStyle = '#748b99'; ctx.font = '8px sans-serif'; ctx.fillText('各自峰值归一 · 非共轴绝对浓度', w-166, h-6);
  if (cursor <= maxT) { const x = 28+cursor/(maxT||1)*(w-38); ctx.strokeStyle = '#8de2c3'; ctx.beginPath(); ctx.moveTo(x,14); ctx.lineTo(x,h-20); ctx.stroke(); }
}
function drawCurves() {
  if (!sim) { for (const id of ['breastPkCv','breastVolCv']) $(id).getContext('2d').clearRect(0,0,$(id).width,$(id).height); return; }
  const early = Math.min(72, maxHours()), indices = sim.t.map((t,i)=>t<=early?i:-1).filter(i=>i>=0);
  const sub = key => indices.map(i=>sim[key][i]);
  drawCurve($('breastPkCv'), [sub('cp'),sub('ct')], ['#e2b76f','#62b9e2'], ['血浆','组织暴露'], early, simT, 108);
  drawCurve($('breastVolCv'), [sim.volCtl,sim.vol], ['#78838a','#d987a3'], ['未给药对照','探索给药'], maxHours(), simT, 116);
}
function updateGeneBars() {
  const signature = signatureFor($('breastDrugSelect').value);
  if (!signature) { $('breastDrugGeneBars').textContent = '无签名数据'; return; }
  const fraction = Math.max(0, Math.min(1, simT / signature.treatment_hours));
  const maxAbs = Math.max(1e-9, ...signature.genes.map(g=>Math.abs(g.coefficient ?? g.delta ?? 0)));
  $('breastDrugGeneBars').innerHTML = signature.genes.map(gene => {
    const raw = (gene.coefficient ?? gene.delta ?? 0) * fraction, width = Math.abs(raw)/maxAbs*100;
    return `<div class="gene-row" title="${gene.module_label || gene.module}"><span class="gene-name">${gene.gene}</span><span class="gene-track"><span class="gene-fill" style="width:${width.toFixed(2)}%;background:${raw<0?'#6d9fc8':'#c77e9d'}"></span></span><span class="gene-value">${raw>=0?'+':''}${raw.toFixed(4)}</span></div>`;
  }).join('');
  $('breastDrugGeneBars').title = `${signature.cell_line} · ${signature.concentration} ${signature.concentration_unit} · 0 到单一 24 h 终点的显示插值，不是实测时间序列`;
}
function updateUI() {
  const key = $('breastDrugSelect').value, signature = signatureFor(key), response = signature?.response || {};
  $('breastSimTime').max = String(maxHours()); $('breastSimTime').value = String(Math.min(simT,maxHours()));
  $('breastSimTimeLabel').textContent = `${(simT/24).toFixed(2)} 天`; $('breastSimPlayBtn').textContent = auto ? '暂停' : '播放';
  $('breastDrugMetrics').innerHTML = `<div><b>${sim ? (volumeRelative*100).toFixed(1)+'%' : '无数据'}</b><small>目标相对体积 · 探索</small></div><div><b>${response.response_score == null ? '无数据' : (response.response_score*Math.min(1,simT/24)).toFixed(3)}</b><small>签名显示响应</small></div><div><b>${sim ? '×'+sim.virtual_cell.emax_multiplier.toFixed(3) : '未联动'}</b><small>Emax 调节</small></div>`;
  updateGeneBars();
}
function cameraAt(t, head) {
  if (manualCamera || !saved) return;
  const headW = demoWorld(head), siteW = demoWorld(data.site), centre = saved.lesionCentre, dir = saved.viewDir;
  if (t <= TRAVEL) { app.controls.target.copy(headW); app.camera.position.copy(headW).addScaledVector(dir,saved.followDist); }
  else if (t < 4.2) { const u=smooth(TRAVEL,4.2,t); app.controls.target.lerpVectors(siteW,centre,u); app.camera.position.lerpVectors(siteW.clone().addScaledVector(dir,saved.followDist),centre.clone().addScaledVector(dir,saved.overviewDist),u); }
  else { app.controls.target.copy(centre); app.camera.position.copy(centre).addScaledVector(dir,saved.overviewDist); }
  app.controls.update();
  app.camera.updateMatrixWorld(true);
}
function updateDemo(value) {
  if (!active || !ready) return;
  demoT = Math.max(0,Math.min(totalDuration(),value));
  if (!arrived && demoT >= TRAVEL) { arrived=true; events.push({type:'arrival_threshold_crossed',detected_at:demoT,threshold_time:TRAVEL}); startResponse(); }
  const speed = data.site_arc_um / TRAVEL, head = sampleArc(data.path,data.arc,Math.min(data.site_arc_um,speed*demoT));
  const positions = points.geometry.attributes.position.array;
  for (let i=0;i<N;i++) {
    let p;
    if (demoT <= arriveAt[i]) p=sampleArc(data.path,data.arc,speed*demoT+offsets[i]);
    else { const d=diffusion[i%diffusion.length]; p=sampleArc(d.path,d.arc,smooth(arriveAt[i],arriveAt[i]+1.1,demoT)*d.length); }
    positions[i*3]=p[0]; positions[i*3+1]=p[1]; positions[i*3+2]=p[2];
  }
  points.geometry.attributes.position.needsUpdate=true; points.material.opacity=.92*(1-smooth(5.2,DURATION,demoT)); points.visible=demoT<DURATION;
  const signal=updateColours(demoT); routeLine.visible=demoT<DURATION;
  if (arrived && sim) applyResponse(hoursFromClock());
  cameraAt(demoT,head); updateUI(); drawCurves();
  const status=!arrived ? `输送 ${demoT.toFixed(2)} s · 血管内示意示踪，目标尚未显影`
    : linkedError ? `输送已完成 · ${linkedError} · 不生成缩瘤`
    : `药效 ${(simT/24).toFixed(2)} 天 · 目标相对体积 ${(volumeRelative*100).toFixed(1)}%（探索模型）${signal>0?' · 局部显影中':''}`;
  $('breastDrugStatus').textContent=status; $('demoOverlayText').textContent=status;
  if (demoT>=totalDuration()) { auto=false; $('breastDemoBtn').textContent='重新播放送药 + 响应'; $('breastDrugStatus').textContent+=' · 已完成'; updateUI(); }
}
function startDemo(play=false) {
  if (!ready) return false;
  if (active) finishDemo();
  const spatial=window.__organSpatial?.report();
  saved={view:app.currentView,camera:app.camera.position.clone(),target:app.controls.target.clone(),gene:app.activeGene,he:Number($('heOpacity').value),spatial,
    meshes:app.meshRecs.map(rec=>({rec,visible:rec.mesh.visible,opacity:rec.mesh.material.opacity})),nonTarget:nonTargetHashes()};
  if (spatial?.active) window.__organSpatial.setNetwork(false);
  app.setView('organ'); app.clearGene(); app.setHEOpacity(0);
  for (const rec of app.meshRecs) rec.mesh.visible=false;
  target.visible=vessel.visible=points.visible=routeLine.visible=true;
  app.scene.updateMatrixWorld(true,true);
  const box=new THREE.Box3().setFromObject(target), centre=box.getCenter(new THREE.Vector3());
  saved.lesionCentre=centre;
  const entrance=demoWorld(data.path[0]),siteW=demoWorld(data.site),up=new THREE.Vector3(0,1,0);
  let routeWorldLength=0,previous=entrance;
  for(let i=1;i<data.path.length;i++){const current=demoWorld(data.path[i]);routeWorldLength+=current.distanceTo(previous);previous=current;}
  const tangent=siteW.clone().sub(entrance).normalize(),side=new THREE.Vector3().crossVectors(tangent,up);
  if(side.lengthSq()<1e-8)side.crossVectors(tangent,new THREE.Vector3(1,0,0));
  side.normalize();
  const makeView=sign=>side.clone().multiplyScalar(sign*.92).addScaledVector(up,.58).normalize();
  saved.viewDir=makeView(1);
  const right=new THREE.Vector3().crossVectors(saved.viewDir.clone().negate(),up).normalize();
  if(siteW.clone().sub(entrance).dot(right)<0)saved.viewDir=makeView(-1);
  saved.followDist=Math.max(.16,routeWorldLength*1.8);saved.overviewDist=Math.max(.08,box.getSize(new THREE.Vector3()).length()*1.65);
  active=true; auto=play; manualCamera=false; arrived=false; demoT=0; simT=0; sim=null; linkedError=''; firstSignal=null; lastSignal=-1; updateColours.lastResponse=-1; volumeRelative=1; events=[{type:'start',t:0}];
  restoreTarget(); startStamp=performance.now(); $('demoOverlay').hidden=false; document.body.classList.add('drug-demo-active');
  $('breastDemoBtn').textContent='重新开始送药 + 响应'; updateDemo(0); return true;
}
function finishDemo() {
  if (!active || !saved) return;
  const previous=saved; active=false; auto=false; points.visible=routeLine.visible=target.visible=vessel.visible=false;
  restoreTarget(); sim=null; simT=0; $('demoOverlay').hidden=true; document.body.classList.remove('drug-demo-active');
  for (const item of previous.meshes) { item.rec.mesh.visible=item.visible; item.rec.mesh.material.opacity=item.opacity; }
  app.setView(previous.view,false); if (previous.gene) app.setGene(previous.gene); app.setHEOpacity(previous.he);
  if (previous.spatial?.active) { window.__organSpatial?.showSlice(previous.spatial.slice,false); window.__organSpatial?.setNetwork(true); }
  app.camera.position.copy(previous.camera); app.controls.target.copy(previous.target); app.controls.update();
  lastReport.reset={camera:app.camera.position.distanceTo(previous.camera)<1e-6&&app.controls.target.distanceTo(previous.target)<1e-6,
    geometry:geometryHash({mesh:target})===hashArray(target.userData.basePos),nonTarget:Object.entries(previous.nonTarget).every(([key,value])=>nonTargetHashes()[key]===value),
    tracer:!points.visible,targetHidden:!target.visible,overlay:$('demoOverlay').hidden};
  saved=null; $('breastDemoBtn').textContent='送药 + 时间响应'; $('breastDrugStatus').textContent='已恢复进入前构图、实测边界、材质与空间层。'; updateUI(); drawCurves();
}
function resetDemo() { if (active) finishDemo(); else { restoreTarget(); sim=null; simT=0; linkedError=''; updateUI(); drawCurves(); $('breastDrugStatus').textContent=ready?'未启动：无药、无示踪。':'送达禁用：缺少已核验路径。'; } }
function syncDrug() {
  const key=$('breastDrugSelect').value, noPK=!model.drugs[key];
  $('breastDoseIn').disabled=noPK; $('breastSimDays').disabled=noPK; $('breastDoseUnit').textContent=noPK?'无 PK／剂量数据':'mg/kg';
  if (noPK) { $('breastDoseIn').value=''; $('breastDrugNote').textContent='吉西他滨仅有 MDA-MB-231 L1000 表达签名；缺少匹配 PK、组织暴露和疗效数据，不生成缩瘤。'; }
  else { if (!$('breastDoseIn').value) $('breastDoseIn').value=String(model.drugs[key].dose_mgkg); $('breastDrugNote').textContent='文献参数探索；到达前目标不亮、不缩瘤，其他网格不变。'; }
  simT=0; updateUI();
}
function report() { return { ready,loadError,active,t:demoT,arrived,arrivalThreshold:TRAVEL,firstSignal,events:events.slice(),autoPlaying:auto,
  volumeRelative,simTimeHours:simT,hasLinkedSim:!!sim,linkedError,responseDurationSeconds:totalDuration(),sliderHours:Number($('breastSimTime').value),
  targetVisible:target?.visible,tracerVisible:points?.visible,overlayVisible:!$('demoOverlay').hidden,targetGeometryHash:target?hashArray(target.geometry.attributes.position.array):null,
  baseGeometryHash:target?hashArray(target.userData.basePos):null,nonTarget:nonTargetHashes(),routeVerified:data?.verification||null,
  exposureCounts:Object.fromEntries(Object.entries(exposure).map(([key,value])=>[key,value.length])),reset:lastReport.reset}; }

app=await waitForApp();
try {
  [data,model,signatures]=await Promise.all([fetchJSON(`${DYN}mda_demo.json`),fetchJSON(`${DYN}drug_model2.json`),fetchJSON(`${BREAST}virtual_cell_signatures.json`)]);
  if (!data.delivery_enabled || !data.verification.route_all_voxels_inside_c3_mask || !data.verification.diffusion_all_voxels_inside_target_mask) throw new Error('路径或局部掩膜未通过源清单核验');
  const [targetBuffer,vesselBuffer,signalBuffer,doxExposure,pacExposure]=await Promise.all([
    binary(`${HYBRID}${data.target.display_mesh||data.target.mesh}`),binary(`${HYBRID}mda_demo_route_tube.bin.gz`),binary(`${DYN}${data.target.signal}`),
    binary(`${DYN}exposure_doxorubicin_mda_mets561.bin`),binary(`${DYN}exposure_paclitaxel_mda_mets561.bin`)]);
  signalWeights=new Float32Array(signalBuffer); exposure.doxorubicin=new Float32Array(doxExposure); exposure.paclitaxel=new Float32Array(pacExposure);
  target=meshFrom(targetBuffer,new THREE.MeshPhysicalMaterial({color:0xffffff,vertexColors:true,roughness:.78,metalness:0,clearcoat:.04,clearcoatRoughness:.82,envMapIntensity:.45}));
  if (signalWeights.length!==target.geometry.attributes.position.count) throw new Error('目标显影权重与顶点数不符');
  const colours=new Float32Array(signalWeights.length*3),base=new THREE.Color('#ac739e'),positions=target.geometry.attributes.position;
  for (let i=0;i<signalWeights.length;i++) { const tissue=.94+.045*Math.sin(positions.getX(i)*.071+positions.getZ(i)*.029)*Math.sin(positions.getY(i)*.063-positions.getZ(i)*.037); colours[i*3]=base.r*tissue; colours[i*3+1]=base.g*tissue; colours[i*3+2]=base.b*tissue; }
  target.geometry.setAttribute('color',new THREE.BufferAttribute(colours.slice(),3)); target.userData={basePos:new Float32Array(positions.array),baseColour:colours,centroid:target.geometry.boundingBox.getCenter(new THREE.Vector3()).toArray(),id:data.target.id};
  vessel=meshFrom(vesselBuffer,new THREE.MeshPhysicalMaterial({color:0xa9565b,transparent:true,opacity:.58,roughness:.68,clearcoat:.06,clearcoatRoughness:.78,depthWrite:true}));
  routeLine=new THREE.Line(new THREE.BufferGeometry().setFromPoints(data.path.map(p=>new THREE.Vector3(...p))),new THREE.LineBasicMaterial({color:0x8fb6c9,transparent:true,opacity:.34,depthWrite:false}));routeLine.renderOrder=30;
  const tracerGeometry=new THREE.BufferGeometry(); tracerGeometry.setAttribute('position',new THREE.BufferAttribute(new Float32Array(N*3),3));
  points=new THREE.Points(tracerGeometry,new THREE.PointsMaterial({color:0x1688e8,size:5.4,sizeAttenuation:false,transparent:true,opacity:.96,depthTest:false,depthWrite:false,toneMapped:false}));points.frustumCulled=false;points.renderOrder=60;
  target.visible=vessel.visible=routeLine.visible=points.visible=false; app.mdaGroup.add(target,vessel,routeLine,points);
  for (const path of data.diffusion_paths) { const arc=arcOf(path); diffusion.push({path,arc,length:arc[arc.length-1]}); }
  const speed=data.site_arc_um/TRAVEL; for (let i=0;i<N;i++) arriveAt[i]=(data.site_arc_um-offsets[i])/speed;
  ready=true; $('breastDemoBtn').disabled=false; $('breastDrugStatus').textContent='已核验：同标本单病灶、单路线；未启动时无药、无示踪。';
  syncDrug();
} catch(error) { loadError=String(error.message||error); $('breastDemoBtn').disabled=true; $('breastDrugStatus').textContent=`无数据或路径未通过核验：${loadError}`; console.error(error); }
$('breastDemoBtn').addEventListener('click',()=>startDemo(true));
$('breastDrugReset').addEventListener('click',resetDemo); $('demoOverlayReset').addEventListener('click',resetDemo);
$('breastSimPlayBtn').addEventListener('click',()=>{ if (!ready) return; if (!active) { startDemo(true); return; } if (demoT>=totalDuration()) { startDemo(true); return; } auto=!auto; if (auto) startStamp=performance.now()-demoT*1000; updateUI(); });
$('breastSimTime').addEventListener('input',event=>{ if (!ready) return; if (!active) startDemo(false); auto=false; updateDemo(timeForHours(Number(event.target.value))); });
$('breastDrugSelect').addEventListener('change',()=>{ if (active) finishDemo(); syncDrug(); });
$('breastSimDays').addEventListener('change',()=>{ if (active&&arrived) { startResponse(); updateDemo(demoT); } else updateUI(); });
app.controls.addEventListener('start',()=>{ if (active) manualCamera=true; });
function frame(now) { requestAnimationFrame(frame); if (active&&auto) updateDemo((now-startStamp)/1000); }
requestAnimationFrame(frame);
window.__breastDrug={ready:()=>ready,start:()=>startDemo(false),play:()=>startDemo(true),setT(seconds){if(!active)startDemo(false);auto=false;updateDemo(Number(seconds));app.renderOnce();return report();},setHours(hours){if(!active)startDemo(false);auto=false;updateDemo(timeForHours(Number(hours)));app.renderOnce();return report();},reset:resetDemo,report};
