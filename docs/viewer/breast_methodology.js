const $ = id => document.getElementById(id);
const D = './data/breast/';
const fmt = n => Number(n).toLocaleString('zh-CN');
async function json(file) {
  const response = await fetch(D + file);
  if (!response.ok) throw new Error(`HTTP ${response.status}: ${file}`);
  return response.json();
}
function row(cells) { return `<tr>${cells.map((v, i) => `<td${i > 0 && typeof v === 'number' ? ' class="num"' : ''}>${v}</td>`).join('')}</tr>`; }

async function init() {
  const [evidence, expression, connectivity] = await Promise.all([
    json('breast_evidence.json'), json('xenium_expression.json'), json('xenium_connectivity.json'),
  ]);
  document.querySelector('#datasetTable tbody').innerHTML = evidence.datasets.map(d => row([
    d.title,
    `${d.object}：${fmt(d.n_objects)}${d.n_measured != null ? `；实测 ${fmt(d.n_measured)}；合成 ${fmt(d.n_synthetic)}` : ''}`,
    d.n_types ? `${d.n_types} 类` : '—',
    d.status,
  ])).join('');
  const total = evidence.datasets.find(d => d.id === 'xenium').n_objects;
  const types = Object.entries(evidence.xenium_type_counts).sort((a, b) => b[1] - a[1]);
  document.querySelector('#typeTable tbody').innerHTML = types.map(([name, count]) => row([
    name.replaceAll('_', ' '), fmt(count), `${(count / total * 100).toFixed(2)}%`,
  ])).join('');
  document.querySelector('#geneTable tbody').innerHTML = expression.genes.map(gene => {
    const s = expression.gene_stats[gene];
    return row([gene, fmt(s.nonzero_cells), `${(s.nonzero_fraction * 100).toFixed(2)}%`, s.mean_umi.toFixed(3), fmt(s.max_umi), s.p98_log1p_umi.toFixed(3)]);
  }).join('');
  $('missingGenes').textContent = expression.genes_missing_from_panel.length
    ? `未包含：${expression.genes_missing_from_panel.join('、')}。最终导出 ${expression.n_genes} 个实测基因。`
    : '候选基因全部存在。';
  document.querySelector('#roiTable tbody').innerHTML = connectivity.rois.map(r => row([
    r.replicate, fmt(r.n_cells_roi), fmt(r.n_tumour_cells_roi), fmt(r.n_immune_cells_roi),
    `${fmt(r.n_display_nodes)} / ${fmt(r.n_display_edges)}`, r.mean_degree_within_25um_full_roi.toFixed(3),
  ])).join('');
  document.querySelector('#drugTable tbody').innerHTML = evidence.drug_signatures.map(d => row([
    d.drug_name, `${d.cell_line} / ${d.treatment_hours} h`, d.response_score == null ? '无数据' : d.response_score.toFixed(4),
    d.emax_multiplier == null ? '无数据' : d.emax_multiplier.toFixed(4), d.hash_match === false ? '未通过（已标注）' : '见来源清单',
  ])).join('');
  $('drugMethod').textContent = `${evidence.drug_method} ${evidence.drug_caution}`;
  const hashes = Object.entries(evidence.artifact_hashes).map(([name, hash]) => `<li><span class="mono">${name}</span><br><span class="mono small">${hash}</span></li>`).join('');
  $('buildReceipt').innerHTML = `<strong>服务器数值构建回执</strong><br>已生成 ${evidence.figure_files.length} 张统计／原始布局图、${expression.n_genes} 个基因统计和 ${connectivity.rois.length} 个 ROI 清单。以下是统计图 SHA-256：<ul>${hashes}</ul>`;
  $('methodStatus').textContent = `已读取：4 数据集 · ${expression.n_genes} 基因 · ${connectivity.rois.length} ROI`;
  window.__method = {
    ready: true, datasetRows: evidence.datasets.length, typeRows: types.length,
    geneRows: expression.genes.length, roiRows: connectivity.rois.length,
    drugRows: evidence.drug_signatures.length, sections: document.querySelectorAll('.step').length,
    expression, connectivity,
  };
}

const links = [...document.querySelectorAll('.sidebar nav a')];
if ('IntersectionObserver' in window) {
  const observer = new IntersectionObserver(entries => {
    const visible = entries.filter(e => e.isIntersecting).sort((a, b) => b.intersectionRatio - a.intersectionRatio)[0];
    if (!visible) return;
    links.forEach(a => a.classList.toggle('active', a.getAttribute('href') === `#${visible.target.id}`));
  }, { rootMargin: '-15% 0px -65% 0px', threshold: [0, 0.1, 0.3] });
  document.querySelectorAll('.step').forEach(section => observer.observe(section));
}
window.__method = { ready: false };
init().catch(error => {
  console.error(error);
  $('methodStatus').textContent = `读取失败：${error.message}`;
  __errs.push(String(error.stack || error));
});
