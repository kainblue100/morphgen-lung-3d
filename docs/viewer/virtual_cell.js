/* Real SigCom LINCS perturbation-signature viewer.
 * No STATE/CellularAI inference, paired absolute expression, or clinical efficacy is claimed.
 */
const VC_URL = './data/hybrid/dynamics/virtual_cell_signatures.json';
const state = { data: null, signature: null, module: 'all', query: '', error: null, loading: false };
const $ = id => document.getElementById(id);
const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const num = (value, digits = 6) => value === null || value === undefined || value === '' || !Number.isFinite(Number(value))
  ? '未提供' : Number(value).toFixed(digits);
const signed = (value, digits = 6) => value === null || value === undefined || !Number.isFinite(Number(value))
  ? '未提供' : `${Number(value) >= 0 ? '+' : ''}${Number(value).toFixed(digits)}`;

function currentDrugKey() { return $('drugSel')?.value || 'doxorubicin'; }
function currentDrugLabel() { return $('drugSel')?.selectedOptions?.[0]?.textContent || currentDrugKey(); }

function makePanel() {
  const dialog = document.createElement('section');
  dialog.id = 'vcDialog'; dialog.className = 'vc-dialog'; dialog.setAttribute('role', 'dialog');
  dialog.setAttribute('aria-modal', 'true'); dialog.setAttribute('aria-labelledby', 'vcTitle');
  dialog.innerHTML = `
    <header class="vc-head"><div><h2 id="vcTitle">当前药物 · 虚拟细胞表达与送药联动<span class="vc-badge">统一药物选择</span></h2><div class="vc-sub">SigCom LINCS L1000 Level 5 · MDA-MB-231 · 24 h · 非原版 STATE / CellularAI 推理</div></div><button id="vcCloseBtn" aria-label="关闭虚拟细胞视窗">关闭 Esc</button></header>
    <div class="vc-body">
      <div class="vc-toolbar">
        <div id="vcActiveDrug" class="vc-notice" style="margin:0;flex:1 1 340px"></div>
        <label>功能模块<select id="vcModule"><option value="all">全部基因</option><option value="proliferation">增殖</option><option value="apoptosis">凋亡</option><option value="stress">应激</option></select></label>
        <label>基因检索<input id="vcSearch" placeholder="例如 MKI67" autocomplete="off"></label>
        <button id="vcCsvBtn">导出当前表格 CSV</button>
      </div>
      <div id="vcNotice" class="vc-notice" role="status"></div><div id="vcMeta" class="vc-meta"></div><div id="vcCards" class="vc-cards"></div>
      <div class="vc-section"><h3>参考零点与给药后差异表达系数热图</h3><div class="vc-legend"><span>负向 CD 系数</span><span class="vc-gradient"></span><span>正向 CD 系数</span><span>参考零点 0 是无差异的显示约定，不是实测 DMSO 绝对表达</span></div><canvas id="vcHeatmap" class="vc-canvas" width="760" height="560" aria-label="所选基因的 LINCS CD 系数热图"></canvas></div>
      <div class="vc-section"><h3>基因差异表达系数与来源统计</h3><div class="vc-tablewrap"><table class="vc-table"><thead><tr><th>基因 / 模块</th><th>参考零点</th><th>给药后 CD-coefficient</th><th>Δ 系数</th><th>归一化 CD</th><th>全签名 |CD| 排名</th><th>其他统计</th></tr></thead><tbody id="vcRows"></tbody></table></div></div>
      <div class="vc-section"><h3>响应分数如何进入当前送药动画</h3><div id="vcFormula" class="vc-formula"></div></div>
      <div class="vc-section"><h3>数据来源与适用边界</h3><div id="vcSource"></div></div>
    </div><footer class="vc-foot">药物由上方“送药、药效与虚拟细胞”面板统一选择；本视窗不再提供第二套给药控件。CD-coefficient 不是 log₂FC、绝对 UMI 或配对前后表达；分数只调节探索性 PK/PD，不是临床疗效或剂量建议。</footer>`;
  document.body.appendChild(dialog);
  $('vcCloseBtn').onclick = closePanel;
  dialog.addEventListener('keydown', e => {
    if (e.key === 'Escape') { e.preventDefault(); closePanel(); }
    if (e.key === 'Tab') {
      const controls = [...dialog.querySelectorAll('button:not(:disabled), select, input, a[href]')];
      if (!controls.length) return;
      const first = controls[0], last = controls[controls.length - 1];
      if (e.shiftKey && document.activeElement === first) { e.preventDefault(); last.focus(); }
      else if (!e.shiftKey && document.activeElement === last) { e.preventDefault(); first.focus(); }
    }
  });
  $('vcModule').onchange = () => { state.module = $('vcModule').value; renderGenes(); };
  $('vcSearch').oninput = () => { state.query = $('vcSearch').value.trim().toUpperCase(); renderGenes(); };
  $('vcCsvBtn').onclick = exportCsv;
}

function renderLoadError() {
  if (!$('vcNotice') || !state.error) return;
  state.signature = null;
  $('vcActiveDrug').innerHTML = `<b>当前送药药物：${esc(currentDrugLabel())}</b><br>药物只在主面板选择。`;
  $('vcNotice').className = 'vc-notice vc-error';
  $('vcNotice').textContent = `无数据：${state.error}；不回退为虚构表达、均匀递送或默认疗效。`;
  for (const id of ['vcMeta', 'vcCards', 'vcFormula', 'vcSource']) if ($(id)) $(id).innerHTML = '';
  for (const id of ['vcModule', 'vcSearch', 'vcCsvBtn']) if ($(id)) $(id).disabled = true;
  if ($('vcRows')) $('vcRows').innerHTML = '<tr><td colspan="7">无数据：签名文件不可用</td></tr>';
  const canvas = $('vcHeatmap');
  if (canvas) {
    canvas.height = 150;
    const ctx = canvas.getContext('2d'); ctx.fillStyle = '#10151a'; ctx.fillRect(0,0,canvas.width,canvas.height);
    ctx.font = '14px system-ui'; ctx.fillStyle = '#e5b2b2'; ctx.fillText('无数据：签名文件不可用，未绘制表达热图',18,68);
  }
}

function clearExpression(message) {
  state.signature = null;
  $('vcActiveDrug').innerHTML = `<b>当前送药药物：${esc(currentDrugLabel())}</b><br>与主面板和送药动画使用同一药物选择。`;
  $('vcNotice').className = 'vc-notice vc-error'; $('vcNotice').textContent = message;
  for (const id of ['vcMeta', 'vcCards', 'vcFormula', 'vcSource']) $(id).innerHTML = '';
  for (const id of ['vcModule', 'vcSearch', 'vcCsvBtn']) $(id).disabled = true;
  $('vcRows').innerHTML = '<tr><td colspan="7">无数据：当前药物没有可用的 LINCS 表达签名</td></tr>';
  const canvas = $('vcHeatmap'), ctx = canvas.getContext('2d');
  canvas.height = 150; ctx.fillStyle = '#10151a'; ctx.fillRect(0,0,canvas.width,canvas.height);
  ctx.font = '14px system-ui'; ctx.fillStyle = '#e5b2b2'; ctx.fillText('无数据：不借用其他药物的表达签名',18,68);
}

function openPanel() {
  if (!$('vcDialog')) makePanel();
  $('vcDialog').classList.add('open');
  $('vcCloseBtn').focus();
  if (state.error) renderLoadError();
  else if (!state.data && !state.loading) loadData();
  else if (state.data) selectDrug(currentDrugKey());
}
function closePanel() { if ($('vcDialog')) $('vcDialog').classList.remove('open'); if ($('vcOpenBtn')) $('vcOpenBtn').focus(); }

function installModel(data) {
  window.__virtualCellModel = {
    get(drug) { return data?.signatures?.find(s => s.drug_key === drug) || null; },
    responseScale(drug) {
      const s = this.get(drug);
      return s?.pkpd_linked === true && Number.isFinite(s.response?.emax_multiplier) ? s.response.emax_multiplier : null;
    },
    status() { return { loaded: !!data, error: state.error }; }
  };
}

async function loadData() {
  if (state.loading) return;
  state.loading = true;
  if ($('vcOpenBtn')) $('vcOpenBtn').textContent = '正在载入当前药物的真实签名…';
  try {
    const response = await fetch(VC_URL, { cache: 'no-store' });
    if (!response.ok) throw new Error(`HTTP ${response.status}：服务器未提供签名文件`);
    const data = await response.json();
    if (!Array.isArray(data.signatures) || !data.signatures.length) throw new Error('签名为空');
    state.data = data; state.error = null; installModel(data);
    if ($('vcDialog')) selectDrug(currentDrugKey());
    if ($('vcOpenBtn')) { $('vcOpenBtn').disabled = false; $('vcOpenBtn').textContent = '查看当前药物的基因表达与联动依据'; }
  } catch (error) {
    state.data = null; state.signature = null; state.error = String(error.message || error); installModel(null);
    renderLoadError();
    if ($('vcOpenBtn')) $('vcOpenBtn').textContent = '当前药物表达：无数据（点击查看）';
  } finally { state.loading = false; }
}

function selectDrug(drugKey) {
  if (!state.data || !$('vcDialog')) return;
  const signature = state.data.signatures.find(s => s.drug_key === drugKey);
  if (!signature) {
    clearExpression(`${currentDrugLabel()}：没有匹配的 LINCS 表达签名；不显示其他药物的热图或响应分数。MRTX1257 的肺癌 IMC 证据请直接在主面板查看。`);
    return;
  }
  selectSignature(signature.id);
}

function selectSignature(id) {
  if (!state.data) return;
  state.signature = state.data.signatures.find(s => s.id === id) || null;
  if (!state.signature) return;
  for (const id of ['vcModule', 'vcSearch', 'vcCsvBtn']) $(id).disabled = false;
  $('vcActiveDrug').innerHTML = `<b>当前送药药物：${esc(currentDrugLabel())}</b><br>实验签名：${esc(state.signature.drug_name)} · ${num(state.signature.concentration, 2)} ${esc(state.signature.concentration_unit)} · ${state.signature.treatment_hours} h。药物只在主面板选择。`;
  renderSummary(); renderGenes();
}

function renderSummary() {
  const s = state.signature, r = s.response;
  $('vcNotice').className = 'vc-notice';
  $('vcNotice').innerHTML = `<b>这是已发表真实给药实验的 Level 5 共识差异表达签名，不是重新运行 STATE 或 Illumina CellularAI。</b> 借鉴“扰动 → 表达状态 → 表型响应”的思路；只有当前药物具有 PK/PD 参数时才联动体积。体外 24 h 表达不能直接代表数天后的组织缩小。`;
  $('vcMeta').innerHTML = [
    ['细胞', `${s.cell_line} (${s.cellosaurus})`], ['实验环境', s.context], ['处理', `${s.treatment_hours} h · ${num(s.concentration, 2)} ${s.concentration_unit}`],
    ['对照', s.control], ['签名 / 批次', `${s.source.cmap_id} · ${s.source.data_level}`], ['处理 / 对照细胞数', '未随签名提供']
  ].map(([a,b]) => `<div><b>${esc(a)}</b>${esc(b)}</div>`).join('');
  const linked = s.pkpd_linked === true;
  const cards = [
    ['增殖下降分数', r.proliferation_score, '负向归一化 CD 系数的贡献，0–1'],
    ['凋亡激活分数', r.apoptosis_score, '正向归一化 CD 系数的贡献，0–1'],
    ['应激激活分数', r.stress_score, '正向归一化 CD 系数的贡献，0–1'],
    ['Emax 调节系数', r.emax_multiplier, linked ? '已接入当前探索性 PK/PD' : '仅表达展示：无 PK/PD，不缩瘤']
  ];
  $('vcCards').innerHTML = cards.map(([a,b,c]) => `<div class="vc-card"><div class="vc-label">${a}</div><div class="vc-value">${num(b,3)}</div><small>${c}</small></div>`).join('');
  $('vcFormula').innerHTML = `${esc(state.data.meta.response_formula)}<br>本条件：response_score = ${num(r.response_score,6)}；Emax′ = Emax × ${num(r.emax_multiplier,6)}。<br>${linked ? '当前药物具有探索性 PK/PD，系数在服务器写入签名，浏览器不重新训练模型。' : '<b>无数据：缺少该药物的 PK/PD 与组织暴露参数，因此禁止联动体积缩小。</b>'}`;
  const integrity = s.source.reported_sha256_matches_download
    ? '<span class="vc-ok">源记录 SHA-256 与实下载文件一致。</span>'
    : '<span class="vc-hash-warning">源记录与实下载 SHA-256 不一致：未通过哈希核验；文件大小与记录一致，但不能据此宣称完整性验证通过。</span>';
  $('vcSource').innerHTML = `<p><b>${esc(s.source.dataset)}</b> · ${esc(s.source.license)} · 原始签名 ${s.source.n_source_rows.toLocaleString()} 个基因</p><p>源记录：<a class="vc-source" target="_blank" rel="noopener" href="${esc(s.source.record_url)}">${esc(s.source.record_url)}</a><br>数据集：<a class="vc-source" target="_blank" rel="noopener" href="${esc(s.source.dataset_url)}">${esc(s.source.dataset_url)}</a></p><p>表达单位：${esc(s.expression.unit)}。<br>${esc(s.expression.baseline_definition)}。<br>${esc(s.expression.post_definition)}。Δ = CD-coefficient − 0。log₂FC、baseMean、padj、处理／对照细胞数均未随签名提供，不以 0 或 NA 冒充实测值。</p><p>${integrity}</p><details class="vc-hashes"><summary>查看两种 SHA-256</summary><code>源记录：${esc(s.source.reported_sha256)}</code><code>实下载：${esc(s.source.downloaded_sha256)}</code></details><p>方法参考：STATE 的上下文扰动预测思想；未下载或运行其权重。Illumina CellularAI 的 2026 Virtual Cell Challenge 任务为 CRISPRi 敲低响应，与本药物签名不是同一任务。</p>`;
}

function selectedGenes() {
  const s = state.signature;
  if (!s) return [];
  return s.genes.filter(g => (state.module === 'all' || g.module === state.module) && (!state.query || g.gene.toUpperCase().includes(state.query)))
    .slice().sort((a,b) => Math.abs(b.coefficient) - Math.abs(a.coefficient));
}
function heatColor(v) {
  const limit = state.data?.meta?.display_effect_limit || 1;
  const q = Math.max(-limit, Math.min(limit, Number(v) || 0)) / limit, base = [24,35,44];
  const target = q >= 0 ? [228,108,98] : [57,121,187], a = Math.abs(q);
  return `rgb(${base.map((x,i)=>Math.round(x+(target[i]-x)*a)).join(',')})`;
}
function drawHeatmap(genes) {
  const canvas = $('vcHeatmap'), ctx = canvas.getContext('2d'), rows = genes.slice(0,24);
  const rowH = 21, top = 42, left = 128, colW = 220;
  canvas.width = 760; canvas.height = Math.max(150, top + Math.max(rows.length,1) * rowH + 26);
  ctx.fillStyle = '#10151a'; ctx.fillRect(0,0,canvas.width,canvas.height);
  ctx.font = '12px system-ui'; ctx.fillStyle = '#c9d9e2'; ctx.fillText('基因',12,24); ctx.fillText('参考零点',left+45,24); ctx.fillText('24 h CD 系数',left+colW+55,24);
  if (!rows.length) { ctx.fillStyle = '#e5b2b2'; ctx.fillText('无数据：当前筛选没有基因',14,60); return; }
  rows.forEach((g,i) => {
    const y = top + i*rowH;
    ctx.fillStyle = '#b7c8d2'; ctx.fillText(g.gene,12,y+14);
    ctx.fillStyle = heatColor(0); ctx.fillRect(left,y,colW,rowH-3);
    ctx.fillStyle = heatColor(g.coefficient); ctx.fillRect(left+colW+8,y,colW,rowH-3);
    ctx.fillStyle = '#eef4f7'; ctx.fillText('0.000000',left+78,y+14); ctx.fillText(signed(g.coefficient,6),left+colW+78,y+14);
  });
}
function renderGenes() {
  if (!state.signature) return;
  const genes = selectedGenes(); drawHeatmap(genes);
  $('vcRows').innerHTML = genes.length ? genes.map(g => `<tr><td><b>${esc(g.gene)}</b><span class="vc-module">${esc(g.module_label || g.module)}</span></td><td>${num(g.baseline,6)}</td><td class="${g.coefficient>=0?'vc-up':'vc-down'}">${signed(g.coefficient,6)}</td><td class="${g.delta>=0?'vc-up':'vc-down'}">${signed(g.delta,6)}</td><td>${signed(g.normalized_effect,4)}</td><td>${Number.isFinite(g.rank_abs) ? g.rank_abs.toLocaleString() : '未提供'}</td><td>log₂FC / baseMean / padj 未提供</td></tr>`).join('') : '<tr><td colspan="7">无数据：当前筛选没有基因</td></tr>';
}
function exportCsv() {
  const genes = selectedGenes(); if (!genes.length) return;
  const columns = ['gene','module','effect_type','baseline','coefficient','delta','normalized_effect','rank_abs','log2FoldChange','baseMean','padj','n_cells_trt','n_cells_ctrl'];
  const text = columns.join(',') + '\n' + genes.map(g => columns.map(k => `"${String(g[k] ?? '').replace(/"/g,'""')}"`).join(',')).join('\n');
  const url = URL.createObjectURL(new Blob(['\ufeff' + text],{type:'text/csv;charset=utf-8'}));
  const a = document.createElement('a'); a.href = url; a.download = `${state.signature.id}_CD_coefficients.csv`; a.click();
  setTimeout(() => URL.revokeObjectURL(url), 0);
}

const openButton = $('vcOpenBtn');
if (openButton) openButton.onclick = openPanel;
window.__virtualCellCtl = {
  open: openPanel, close: closePanel, load: loadData, selectDrug,
  select(id) {
    const signature = state.data?.signatures?.find(s => s.id === id);
    if (signature && $('drugSel') && $('drugSel').value !== signature.drug_key) {
      $('drugSel').value = signature.drug_key;
      $('drugSel').dispatchEvent(new Event('change'));
    } else {
      if (!$('vcDialog')) makePanel();
      if (signature) selectSignature(id);
    }
  },
  filter(module = 'all', query = '') {
    state.module = module; state.query = String(query).trim().toUpperCase();
    if ($('vcModule')) $('vcModule').value = module;
    if ($('vcSearch')) $('vcSearch').value = query;
    renderGenes();
  },
  selectedGenes,
  report() { const s = state.signature, r = s?.response; return { loaded: !!state.data, error: state.error, signature: s?.id, drug: s?.drug_key, unifiedDrug: currentDrugKey(), independentDrugSelectors: document.querySelectorAll('#vcDrug').length, source: s?.source?.record_url, response: r || null, visibleGenes: selectedGenes().length, panelOpen: !!$('vcDialog')?.classList.contains('open'), errors: window.__errs || [] }; },
  validate() {
    const signatures = state.data?.signatures || [], issues = [];
    for (const s of signatures) {
      if (!s.source?.record_url || !s.cell_line || !s.control || !s.treatment_hours || !s.source?.data_level) issues.push(`${s.id}:metadata`);
      if (!s.source?.reported_sha256 || !s.source?.downloaded_sha256 || typeof s.source?.reported_sha256_matches_download !== 'boolean') issues.push(`${s.id}:integrity`);
      if (s.n_cells_trt !== null || s.n_cells_ctrl !== null) issues.push(`${s.id}:unexpected_cell_counts`);
      for (const g of s.genes) {
        if (Math.abs((g.treated - g.baseline) - g.delta) > 1e-9 || Math.abs(g.treated - g.coefficient) > 1e-12 || g.baseline !== 0) issues.push(`${s.id}:${g.gene}:arithmetic`);
        if (g.log2FoldChange !== null || g.baseMean !== null || g.padj !== null) issues.push(`${s.id}:${g.gene}:unexpected_statistics`);
      }
    }
    const distinct = new Set(signatures.map(s => JSON.stringify(s.response))).size === signatures.length;
    const gem = signatures.find(s => s.drug_key === 'gemcitabine');
    if (gem?.pkpd_linked !== false) issues.push('gemcitabine:must_not_link_pkpd');
    return { signatures: signatures.length, distinct_responses: distinct, issues, pass: signatures.length >= 3 && distinct && !issues.length };
  }
};
installModel(null);
loadData();
