/* SPAC-seq/TARDIS measured spatial-expression comparison, independent of the 3D surrogate. */
const panelState = {
  data: null,
  comparison: 'icam1',
  gene: null,
  loadPromise: null,
  error: null,
  requestToken: 0,
};
const $ = id => document.getElementById(id);
const esc = value => String(value).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt = value => Number.isFinite(value) ? value.toFixed(3) : '—';

export function initSpacPerturbationPanel() {
  $('spacPanel').innerHTML = `
    <div class="spac-heading"><h2>扰动前后空间转录组</h2><button id="spacExpandBtn" type="button" title="放大地图">放大</button></div>
    <p class="spac-evidence">原文实测空转 · 独立于上方非实测三维演示</p>
    <label class="section-label" for="spacCompareSelect">实验与目标扰动</label>
    <select id="spacCompareSelect"><option value="icam1">sgIcam1 · 肺转移 Visium HD</option><option value="cd44">sgCd44 · Day7_rep2 Stereo-seq</option></select>
    <div id="spacSampleInfo" class="spac-sample"></div>
    <label class="section-label" for="spacGeneSelect">显示基因</label>
    <select id="spacGeneSelect" disabled></select>
    <div id="spacMapStatus" class="spac-status" role="status">选择空间 CRISPR 方法后读取官方数据。</div>
    <div class="spac-map-grid" id="spacMapGrid" hidden>
      <figure><figcaption id="spacControlCaption">对照</figcaption><canvas id="spacControlMap"></canvas></figure>
      <figure><figcaption id="spacPerturbedCaption">扰动</figcaption><canvas id="spacPerturbedMap"></canvas></figure>
    </div>
    <figure class="spac-delta-wrap" id="spacDeltaWrap" hidden><figcaption id="spacDeltaCaption">局部组间差</figcaption><canvas id="spacDeltaMap"></canvas></figure>
    <div class="spac-legend" id="spacLegend" hidden><span>低表达</span><i class="spac-expression-scale"></i><span>高表达</span><span>下调</span><i class="spac-delta-scale"></i><span>上调</span></div>
    <div class="spac-table-wrap" id="spacTableWrap" hidden><table><thead><tr><th>基因</th><th>对照</th><th>扰动</th><th>Δ</th></tr></thead><tbody id="spacStatsRows"></tbody></table></div>
    <p class="spac-note" id="spacMethodNote" hidden></p>
    <dialog id="spacDialog" class="spac-dialog" aria-labelledby="spacDialogTitle">
      <div class="spac-dialog-head"><div><h2 id="spacDialogTitle">空间表达对照</h2><p id="spacDialogSubtitle"></p></div><button id="spacCloseBtn" type="button" aria-label="关闭放大视图">关闭</button></div>
      <div class="spac-dialog-grid">
        <figure><figcaption id="spacControlLargeCaption">对照</figcaption><canvas id="spacControlLarge"></canvas></figure>
        <figure><figcaption id="spacPerturbedLargeCaption">扰动</figcaption><canvas id="spacPerturbedLarge"></canvas></figure>
        <figure><figcaption id="spacDeltaLargeCaption">局部组间差</figcaption><canvas id="spacDeltaLarge"></canvas></figure>
      </div>
      <p class="spac-note">三图共享原文空间坐标；表达两图共享颜色上限。差值是每个扰动位置周围 25 个最近对照位置与 25 个最近扰动位置的均值差，不是同一细胞前后相减。为减少离群坐标造成的留白，仅隐藏共同坐标 1%–99% 显示窗外的点，统计不裁剪。</p>
    </dialog>`;
  $('spacCompareSelect').addEventListener('change', event => setSpacComparison(event.target.value));
  $('spacGeneSelect').addEventListener('change', event => setSpacGene(event.target.value));
  $('spacExpandBtn').addEventListener('click', openSpacDialog);
  $('spacCloseBtn').addEventListener('click', closeSpacDialog);
  $('spacDialog').addEventListener('click', event => { if (event.target === $('spacDialog')) closeSpacDialog(); });
  $('spacDialog').addEventListener('close', () => { $('spacExpandBtn').setAttribute('aria-expanded', 'false'); });
  window.__spacPerturbation = {
    getState: () => ({ comparison: panelState.comparison, gene: panelState.gene, loaded: !!panelState.data, error: panelState.error, dialogOpen: $('spacDialog').open, visible: !$('spacPanel').hidden }),
    setComparison: setSpacComparison,
    setGene: setSpacGene,
    open: openSpacDialog,
    close: closeSpacDialog,
    getStats: () => panelState.data?.comparisons[panelState.comparison]?.statistics || null,
  };
}

export async function updateSpacPerturbationPanel(mode, variant) {
  const visible = mode?.id === 'spac';
  $('spacPanel').hidden = !visible;
  if (!visible) {
    if ($('spacDialog')?.open) closeSpacDialog();
    return;
  }
  const comparison = variant.id === 'spac_cd44' ? 'cd44' : 'icam1';
  const token = ++panelState.requestToken;
  if (panelState.comparison !== comparison) panelState.gene = null;
  panelState.comparison = comparison;
  $('spacCompareSelect').value = comparison;
  await ensureSpacData();
  if (token !== panelState.requestToken || !panelState.data) return;
  renderSpacPanel();
}

async function ensureSpacData() {
  if (panelState.data || panelState.loadPromise) return panelState.loadPromise;
  panelState.error = null;
  $('spacMapStatus').textContent = '正在读取服务器预计算的官方 SPAC-seq 空间表达…';
  panelState.loadPromise = fetch('./data/hybrid/dynamics/spac_perturbation/spatial_expression.json')
    .then(response => { if (!response.ok) throw new Error(`HTTP ${response.status}`); return response.json(); })
    .then(data => {
      if (data.schema_version !== 1 || !data.comparisons?.icam1 || !data.comparisons?.cd44) throw new Error('空间表达产物结构不完整');
      panelState.data = data;
      panelState.error = null;
      return data;
    })
    .catch(error => {
      panelState.error = String(error.message || error);
      $('spacMapStatus').textContent = `读取失败：${panelState.error}`;
      window.__drugErrors?.push(`SPAC expression: ${panelState.error}`);
      return null;
    });
  return panelState.loadPromise;
}

function setSpacComparison(id) {
  if (!['icam1', 'cd44'].includes(id)) return;
  panelState.comparison = id;
  panelState.gene = null;
  $('spacCompareSelect').value = id;
  if (panelState.data) renderSpacPanel();
}

function setSpacGene(gene) {
  const comparison = panelState.data?.comparisons[panelState.comparison];
  if (!comparison?.genes.includes(gene)) return;
  panelState.gene = gene;
  $('spacGeneSelect').value = gene;
  renderSpacMaps(); renderSpacStats();
}

function renderSpacPanel() {
  const comparison = panelState.data.comparisons[panelState.comparison];
  if (!comparison) return;
  if (!comparison.genes.includes(panelState.gene)) panelState.gene = comparison.genes[0];
  $('spacGeneSelect').innerHTML = comparison.genes.map(gene => `<option value="${esc(gene)}">${esc(gene)}</option>`).join('');
  $('spacGeneSelect').value = panelState.gene;
  $('spacGeneSelect').disabled = false;
  $('spacSampleInfo').innerHTML = `<b>${esc(comparison.sample)}</b> · ${esc(comparison.platform)}<br>${esc(comparison.control_label)} ${comparison.groups.control.n_total.toLocaleString()} 个；${esc(comparison.perturbed_label)} ${comparison.groups.perturbed.n_total.toLocaleString()} 个。`;
  $('spacMapStatus').textContent = `${panelState.gene} · log1p(CP10K) 组均值差 ${fmt(comparison.statistics[panelState.gene].delta)} · 每组最多显示 ${comparison.display_cap.toLocaleString()} 个位置`;
  for (const id of ['spacMapGrid', 'spacDeltaWrap', 'spacLegend', 'spacTableWrap', 'spacMethodNote']) $(id).hidden = false;
  $('spacMethodNote').textContent = comparison.limitation;
  $('spacControlCaption').textContent = comparison.control_label;
  $('spacPerturbedCaption').textContent = comparison.perturbed_label;
  $('spacControlLargeCaption').textContent = comparison.control_label;
  $('spacPerturbedLargeCaption').textContent = comparison.perturbed_label;
  renderSpacMaps(); renderSpacStats();
}

function renderSpacStats() {
  const comparison = panelState.data.comparisons[panelState.comparison];
  const gene = panelState.gene;
  const genes = [gene, ...comparison.genes.filter(item => item !== gene).sort((a,b) => Math.abs(comparison.statistics[b].delta)-Math.abs(comparison.statistics[a].delta)).slice(0,5)];
  $('spacStatsRows').innerHTML = genes.map(item => {
    const stat = comparison.statistics[item];
    return `<tr class="${item===gene?'is-selected':''}"><td><button type="button" data-spac-gene="${esc(item)}" title="显示 ${esc(item)} 空间表达">${esc(item)}</button></td><td>${fmt(stat.control_mean)}</td><td>${fmt(stat.perturbed_mean)}</td><td class="${stat.delta>0?'up':stat.delta<0?'down':''}">${stat.delta>0?'+':''}${fmt(stat.delta)}</td></tr>`;
  }).join('');
  for (const button of $('spacStatsRows').querySelectorAll('button[data-spac-gene]')) button.addEventListener('click', () => setSpacGene(button.dataset.spacGene));
}

function quantile(sorted, q) {
  const position = (sorted.length-1)*q, lower = Math.floor(position), upper = Math.ceil(position);
  return sorted[lower]+(sorted[upper]-sorted[lower])*(position-lower);
}

function sharedRobustBounds(xy) {
  const xs = xy.map(point => point[0]).sort((a,b) => a-b), ys = xy.map(point => point[1]).sort((a,b) => a-b);
  const bounds = {minX:quantile(xs,.01),maxX:quantile(xs,.99),minY:quantile(ys,.01),maxY:quantile(ys,.99)};
  if (bounds.maxX <= bounds.minX) { bounds.minX = xs[0]; bounds.maxX = xs[xs.length-1]; }
  if (bounds.maxY <= bounds.minY) { bounds.minY = ys[0]; bounds.maxY = ys[ys.length-1]; }
  return bounds;
}

function drawMap(canvas, xy, values, options) {
  const rect = canvas.getBoundingClientRect();
  if (!rect.width || !rect.height) return;
  const ratio = Math.min(devicePixelRatio || 1, 2);
  canvas.width = Math.round(rect.width*ratio); canvas.height = Math.round(rect.height*ratio);
  const ctx = canvas.getContext('2d'); ctx.scale(ratio,ratio);
  ctx.fillStyle = '#101b20'; ctx.fillRect(0,0,rect.width,rect.height);
  if (!xy.length) { ctx.fillStyle = '#b8c6ca'; ctx.fillText('无满足条件的位置',10,22); return; }
  const bounds = options.bounds, pad = 8;
  const sx = (rect.width-2*pad)/Math.max(1e-9,bounds.maxX-bounds.minX), sy = (rect.height-2*pad)/Math.max(1e-9,bounds.maxY-bounds.minY), scale = Math.min(sx,sy);
  const usedW = (bounds.maxX-bounds.minX)*scale, usedH = (bounds.maxY-bounds.minY)*scale, ox = (rect.width-usedW)/2, oy = (rect.height-usedH)/2;
  const radius = options.large ? 2.1 : 1.35;
  let shown = 0;
  for (let i=0;i<xy.length;i++) {
    if (xy[i][0]<bounds.minX || xy[i][0]>bounds.maxX || xy[i][1]<bounds.minY || xy[i][1]>bounds.maxY) continue;
    const x = ox+(xy[i][0]-bounds.minX)*scale, y = rect.height-(oy+(xy[i][1]-bounds.minY)*scale);
    ctx.fillStyle = options.color(values[i]); ctx.beginPath(); ctx.arc(x,y,radius,0,Math.PI*2); ctx.fill(); shown++;
  }
  canvas.dataset.displayedPoints = String(shown); canvas.dataset.totalPoints = String(xy.length);
  canvas.setAttribute('aria-label', `${options.label}，显示 ${shown}/${xy.length} 个空间位置，${panelState.gene}`);
}

function renderSpacMaps() {
  const comparison = panelState.data.comparisons[panelState.comparison], gene = panelState.gene;
  const groups = comparison.groups, stat = comparison.statistics[gene];
  const allXY = [...groups.control.xy, ...groups.perturbed.xy];
  const bounds = sharedRobustBounds(allXY);
  const expressionColor = value => {
    const t = Math.max(0,Math.min(1,value/Math.max(1e-9,stat.expression_scale)));
    const r = Math.round(38+(226-38)*t), g = Math.round(61+(160-61)*t), b = Math.round(72+(113-72)*t);
    return `rgb(${r},${g},${b})`;
  };
  const deltaColor = value => {
    const t = Math.max(-1,Math.min(1,value/Math.max(1e-9,stat.delta_scale)));
    if (t < 0) { const u=-t; return `rgb(${Math.round(238+(64-238)*u)},${Math.round(240+(145-240)*u)},${Math.round(235+(210-235)*u)})`; }
    return `rgb(${Math.round(238+(224-238)*t)},${Math.round(240+(122-240)*t)},${Math.round(235+(72-235)*t)})`;
  };
  const deltaCaption = `${gene} · 局部 Δ（25-NN 扰动−对照）`;
  $('spacDeltaCaption').textContent = deltaCaption; $('spacDeltaLargeCaption').textContent = deltaCaption;
  for (const large of [false,true]) {
    drawMap($('spacControl'+(large?'Large':'Map')), groups.control.xy, groups.control.expression[gene], {bounds,color:expressionColor,large,label:comparison.control_label});
    drawMap($('spacPerturbed'+(large?'Large':'Map')), groups.perturbed.xy, groups.perturbed.expression[gene], {bounds,color:expressionColor,large,label:comparison.perturbed_label});
    drawMap($('spacDelta'+(large?'Large':'Map')), comparison.delta.xy, comparison.delta.values[gene], {bounds,color:deltaColor,large,label:deltaCaption});
  }
  $('spacMethodNote').textContent = `${comparison.limitation} 三图共享合并坐标的 1%–99% 稳健显示窗；窗外位置仅不绘制，统计仍使用全部合格位置。`;
  $('spacDialogTitle').textContent = `${comparison.sample} · ${gene}`;
  $('spacDialogSubtitle').textContent = `${comparison.control_label} vs ${comparison.perturbed_label} · log1p(CP10K)；Δ 色标 ±${fmt(stat.delta_scale)}；共同坐标显示窗 1%–99%`;
}

function openSpacDialog() {
  if (!panelState.data || $('spacPanel').hidden) return;
  renderSpacMaps();
  $('spacExpandBtn').setAttribute('aria-expanded','true');
  $('spacDialog').showModal();
  requestAnimationFrame(renderSpacMaps);
}
function closeSpacDialog() { if ($('spacDialog').open) $('spacDialog').close(); }
