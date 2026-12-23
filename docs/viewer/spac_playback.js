/* SPAC-seq/TARDIS display-only playback. Measured spatial expression remains in
 * spac_perturbation.js; this module never treats it as longitudinal tracking. */
export function createSpacPlayback({ THREE, root, focusData, getContext, fitBox }) {
  const TRAIL_STEPS = 12;
  const TRAIL_FRAME_SPAN = 24;
  const MAX_AGENTS = 240;
  const colors = { 3: new THREE.Color(0x71d4c2), 4: new THREE.Color(0xe4ba6c) };
  const labels = { 3: 'CD8⁺ T 显示代理', 4: '巨噬细胞显示代理' };
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(MAX_AGENTS*TRAIL_STEPS*2*3), 3).setUsage(THREE.DynamicDrawUsage));
  geometry.setAttribute('color', new THREE.BufferAttribute(new Float32Array(MAX_AGENTS*TRAIL_STEPS*2*3), 3).setUsage(THREE.DynamicDrawUsage));
  const lines = new THREE.LineSegments(geometry, new THREE.LineBasicMaterial({
    vertexColors: true, transparent: true, opacity: .88, depthTest: false,
    depthWrite: false, blending: THREE.AdditiveBlending,
  }));
  lines.name = 'SPAC display-only agent trajectories';
  lines.frustumCulled = false; lines.visible = false; lines.renderOrder = 4;
  geometry.setDrawRange(0, 0); root.add(lines);

  const guide = document.createElement('div');
  guide.id = 'spacSceneGuide'; guide.className = 'interaction-guide'; guide.hidden = true;
  guide.setAttribute('role', 'status');
  guide.innerHTML = `
    <div class="interaction-guide-title"><span>中心肿瘤 ROI · 多类型代理轨迹</span><small>SPAC 模型演示 · 非实测追踪</small></div>
    <div class="interaction-guide-key"><b style="--key:#b97282">粉色：肿瘤代理（位置固定）</b><b style="--key:#71d4c2">青色：CD8⁺ T 代理</b><b style="--key:#e4ba6c">金色：巨噬细胞代理</b></div>
    <div id="spacPlaybackNarrative">播放后显示服务器已有轨迹；可拖动旋转、滚轮缩放。</div>
    <div class="interaction-guide-note">实测 SPAC 位置与 25-NN 表达差在右侧面板；两组不是同一细胞前后追踪，也未配准到这个三维病灶。外围轨迹可缩小查看。</div>`;
  document.getElementById('viewport').appendChild(guide);

  let active = false;
  let metrics = freshMetrics();
  function freshMetrics() {
    return { active: false, trailVisible: false, trailSegments: 0, movingAgents: 0,
      trailTypes: [], endpointMaxError: 0, currentMaxDisplacement: 0,
      focusAgents: 0, focusFrames: 0, focusTrailAgents: 0, focusBounds: null,
      focusAgentIds: [], trailAgentIds: [], sourceSha256: null,
      usesMeasuredTracking: false, usesQspCoordinates: false,
      coordinateSource: 'server playback_focus.json + existing SPAC agent binary; browser interpolation only' };
  }
  function position(data, agentCount, agent, frame, target) {
    const last = data.agents.length/(agentCount*3)-1;
    const f0 = Math.floor(THREE.MathUtils.clamp(frame, 0, last));
    const f1 = Math.min(f0+1, last), u = frame-f0;
    const a = (f0*agentCount+agent)*3, b = (f1*agentCount+agent)*3;
    for (let c=0;c<3;c++) target.setComponent(c, data.agents[a+c]+(data.agents[b+c]-data.agents[a+c])*u);
    return target;
  }
  function clear(preserveScene = false) {
    const { lesion, vessel, routeLine } = getContext();
    active = false; lines.visible = false; guide.hidden = true; geometry.setDrawRange(0, 0);
    metrics = freshMetrics();
    if (!preserveScene) {
      if (lesion) {
        lesion.material.transparent = false; lesion.material.opacity = 1;
        lesion.material.depthWrite = true; lesion.material.needsUpdate = true;
      }
      if (vessel) vessel.material.opacity = .92;
      if (routeLine) routeLine.material.opacity = .5;
    }
  }
  function focus() {
    const { state, lesion, vessel, routeLine, lung } = getContext();
    const v = state.variant, data = state.data, config = focusData.variants[v?.id];
    if (state.evidenceMode !== 'model' || v?.mode !== 'spac' || !data?.agents || !config) return false;
    clear(); active = true;
    lesion.material.transparent = true; lesion.material.opacity = .14;
    lesion.material.depthWrite = false; lesion.material.needsUpdate = true;
    vessel.material.opacity = .16; routeLine.material.opacity = .12;
    lung.visible = false; document.getElementById('lungToggle').checked = false;
    const box = new THREE.Box3(new THREE.Vector3(...config.box_min), new THREE.Vector3(...config.box_max));
    fitBox(box, new THREE.Vector3(1.12,.72,1.36), .0001);
    metrics.active = true; metrics.focusAgents = config.focus_agent_ids.length;
    metrics.focusFrames = config.n_frames; metrics.focusTrailAgents = config.trail_agent_ids.length;
    metrics.focusBounds = { min: config.box_min.slice(), max: config.box_max.slice() };
    metrics.focusAgentIds = config.focus_agent_ids.slice(); metrics.trailAgentIds = config.trail_agent_ids.slice();
    metrics.sourceSha256 = config.source_sha256;
    guide.hidden = false;
    document.getElementById('spacPlaybackNarrative').textContent = `中心肿瘤 ROI：${config.focus_agent_ids.length} 个固定肿瘤代理用于取景；${config.trail_agent_ids.length} 条源轨迹保留，播放后显示最近 24 帧。`;
    return true;
  }
  function update() {
    const { state } = getContext();
    const v = state.variant, data = state.data, config = focusData.variants[v?.id];
    if (state.evidenceMode !== 'model' || v?.mode !== 'spac' || !data?.agents || !config) {
      if (active) clear();
      return;
    }
    const show = active && state.started && state.frame > 0 && document.getElementById('agentToggle').checked;
    lines.visible = show; guide.hidden = !active;
    metrics.trailVisible = show; metrics.trailSegments = 0; metrics.movingAgents = 0;
    metrics.trailTypes = []; metrics.endpointMaxError = 0; metrics.currentMaxDisplacement = 0;
    const types = new Set();
    let maxDisplacement = 0;
    for (const agent of config.trail_agent_ids) types.add(labels[v.agent_groups[agent]]);
    if (show) {
      const positions = geometry.attributes.position.array, vertexColors = geometry.attributes.color.array;
      const start = Math.max(0,state.frame-TRAIL_FRAME_SPAN);
      const previous = new THREE.Vector3(), current = new THREE.Vector3(), expected = new THREE.Vector3(), initialPoint = new THREE.Vector3();
      let vertex = 0, segments = 0, trailAgents = 0;
      for (const agent of config.trail_agent_ids) {
        const group = v.agent_groups[agent], base = colors[group];
        for (let step=0;step<TRAIL_STEPS;step++) {
          const frame = start+(state.frame-start)*step/(TRAIL_STEPS-1);
          position(data,v.n_agents,agent,frame,current);
          if (step>0) {
            const fade = .28+.72*step/(TRAIL_STEPS-1);
            for (const point of [previous,current]) {
              positions[vertex*3]=point.x; positions[vertex*3+1]=point.y; positions[vertex*3+2]=point.z;
              vertexColors[vertex*3]=base.r*fade; vertexColors[vertex*3+1]=base.g*fade; vertexColors[vertex*3+2]=base.b*fade; vertex++;
            }
            segments++;
          }
          previous.copy(current);
        }
        position(data,v.n_agents,agent,state.frame,expected);
        metrics.endpointMaxError = Math.max(metrics.endpointMaxError,current.distanceTo(expected));
        position(data,v.n_agents,agent,0,initialPoint);
        maxDisplacement = Math.max(maxDisplacement,current.distanceTo(initialPoint));
        trailAgents++;
      }
      geometry.attributes.position.needsUpdate = true; geometry.attributes.color.needsUpdate = true;
      geometry.setDrawRange(0,vertex);
      metrics.trailSegments = segments; metrics.movingAgents = trailAgents;
    } else {
      geometry.setDrawRange(0,0);
      const current = new THREE.Vector3(), initialPoint = new THREE.Vector3();
      for (const agent of config.trail_agent_ids) {
        position(data,v.n_agents,agent,state.frame,current); position(data,v.n_agents,agent,0,initialPoint);
        maxDisplacement = Math.max(maxDisplacement,current.distanceTo(initialPoint));
      }
    }
    metrics.trailTypes = [...types]; metrics.currentMaxDisplacement = maxDisplacement;
    const time = v.times[Math.min(v.n_frames-1,Math.floor(state.frame))];
    document.getElementById('spacPlaybackNarrative').textContent = show
      ? `${time.toFixed(1)} 天 · ${metrics.movingAgents} 个移动代理 · ${metrics.trailTypes.join('／')} · 当前最大显示位移 ${maxDisplacement.toFixed(1)} µm（沿用 MDA 显示坐标，非实测迁移）。`
      : `中心肿瘤 ROI 已入镜；${config.trail_agent_ids.length} 条源轨迹保留。播放后显示最近 24 帧，外围轨迹可缩小查看。`;
  }
  // Event objects are truthy: passing clear directly as a listener accidentally
  // enabled preserveScene and left the tumour translucent after Reset.
  document.getElementById('resetBtn')?.addEventListener('click', () => clear());
  for (const id of ['localBtn','overviewBtn','cellViewBtn','cellContextBtn','interactionViewBtn','resetViewBtn','measuredModeBtn']) {
    document.getElementById(id)?.addEventListener('click', () => clear(true));
  }
  document.getElementById('variantSelect')?.addEventListener('change', () => clear(true));
  document.getElementById('lungToggle')?.addEventListener('change', () => clear(true));
  const api = { focus, update, clear, getState: () => ({...metrics,active,trailVisible:lines.visible,guideVisible:!guide.hidden}) };
  window.__spacPlayback = api;
  return api;
}
