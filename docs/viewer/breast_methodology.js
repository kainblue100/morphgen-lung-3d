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
  const [evidence, expression, connectivity, integrated] = await Promise.all([
    json('breast_evidence.json'), json('xenium_expression.json'), json('xenium_connectivity.json'), json('integrated/manifest.json'),
  ]);
  const mriFaces = Object.values(integrated.mri.meshes).reduce((sum, m) => sum + m.faces, 0);
  document.querySelector('#organModalityTable tbody').innerHTML = [
    ['Duke Breast_MRI_001', `DICOM SEG ${integrated.mri.segmentation.number_of_frames} 帧；448×448`, `${fmt(mriFaces)} 个显示面；原始网格另存`, 'MRI 分割；全乳框架，不是病理连续切片'],
    ['HT206B1 / DeepSpatial', `${fmt(integrated.roi.n_cells)} 个重建细胞`, `${integrated.roi.types.length} 类；${integrated.roi.expression.n_genes} 基因预测表达`, '重建推断；表达不是原始 UMI'],
    ['HT206B1 / Visium', `${integrated.roi.visium.slices.length} 层 H5AD；${fmt(integrated.roi.visium.n_spots)} spots`, `${integrated.roi.expression.n_genes} 基因原始 UMI 与逐 spot 回查`, '实测 spots；标称 Z 层距未独立核验'],
    ['MDA_lung2 / 光片', `${fmt(integrated.light_sheet.verts)} 顶点血管铸型`, `${fmt(integrated.light_sheet.faces)} 面；矩匹配仿射`, '乳腺癌肺转移小鼠；跨标本合成架构'],
  ].map(row).join('');
  $('organGeometryReceipt').textContent = Object.entries(integrated.mri.meshes).map(([key, m]) => `${key}: ${fmt(m.faces)} 面，显示体素合并 ${m.display_bin_voxels}×，到原始网格顶点 p95 距离 ${m.display_simplification.p95_um.toFixed(1)} µm`).join('；');
  $('organTransformReceipt').textContent = `HT206B1 均匀缩放=${integrated.roi.to_patient.uniform_scale.toFixed(4)}；MDA 三轴缩放=${integrated.light_sheet.to_patient.axis_scale.map(x => x.toFixed(3)).join(' / ')}；两者独立地标 TRE=未验证。完整 4×4 正逆矩阵见 manifest。`;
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
  $('buildReceipt').innerHTML = `<strong>服务器数值构建回执</strong><br>已生成 ${evidence.figure_files.length} 张统计／原始布局图、${expression.n_genes} 个基因统计和 ${connectivity.rois.length} 个 ROI 清单。器官整合另有 ${Object.keys(integrated.outputs).length} 个带哈希产物。以下是统计图 SHA-256：<ul>${hashes}</ul>`;
  $('methodStatus').textContent = `已读取：4 模态整合 · ${fmt(integrated.roi.visium.n_spots)} 实测 spots · ${expression.n_genes} Xenium 基因`;
  window.__method = {
    ready: true, datasetRows: evidence.datasets.length, typeRows: types.length,
    geneRows: expression.genes.length, roiRows: connectivity.rois.length,
    drugRows: evidence.drug_signatures.length, sections: document.querySelectorAll('.step').length,
    expression, connectivity, integrated, organModalityRows: 4,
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
