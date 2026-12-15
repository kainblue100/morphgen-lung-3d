/* MorphGen methodology: render server-generated tables and source credits. */
(() => {
  'use strict';
  const $ = (selector) => document.querySelector(selector);
  const esc = (value) => String(value ?? '').replace(/[&<>"']/g, (c) => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const fmt = (value, digits = 4) => Number.isFinite(Number(value)) ? Number(value).toFixed(digits) : '未提供';
  const fail = (selector, message, colspan = 1) => {
    const el = $(selector);
    if (el) el.innerHTML = `<tbody><tr><td colspan="${colspan}" class="loading">${esc(message)}</td></tr></tbody>`;
  };

  async function loadData() {
    try {
      const [statsResponse, creditsResponse] = await Promise.all([
        fetch('./methodology/methodology_stats.json'),
        fetch('./methodology/credits.json')
      ]);
      if (!statsResponse.ok || !creditsResponse.ok) throw new Error(`HTTP ${statsResponse.status}/${creditsResponse.status}`);
      const stats = await statsResponse.json();
      const credits = await creditsResponse.json();
      renderMatrix(stats.scrna.raw_sparse_excerpt);
      renderLincs(stats.virtual_cell);
      renderCredits(credits);
      document.documentElement.dataset.methodologyReady = 'true';
      window.__methodology = {
        stats,
        credits,
        sectionCount: document.querySelectorAll('[data-step]').length,
        imageCount: document.images.length
      };
    } catch (error) {
      fail('#scMatrix', `矩阵片段读取失败：${error.message}`);
      fail('#lincsRaw', `原始签名片段读取失败：${error.message}`, 2);
      fail('#signatureStats', `签名统计读取失败：${error.message}`, 6);
      const creditList = $('#creditList');
      if (creditList) creditList.textContent = `论文图 credits 读取失败：${error.message}`;
      document.documentElement.dataset.methodologyReady = 'error';
      window.__methodologyError = String(error);
    }
  }

  function renderMatrix(raw) {
    const head = `<thead><tr><th>稀疏矩阵行</th>${raw.columns.map((g) => `<th>${esc(g)}</th>`).join('')}</tr></thead>`;
    const body = raw.rows.map((row, i) => `<tr><td>${esc(row)}</td>${raw.values[i].map((v) => `<td class="num">${esc(Number.isInteger(v) ? v : Number(v).toFixed(3))}</td>`).join('')}</tr>`).join('');
    $('#scMatrix').innerHTML = `${head}<tbody>${body}</tbody>`;
  }

  function renderLincs(model) {
    $('#lincsRaw').innerHTML = `<thead><tr><th>symbol</th><th>CD-coefficient</th></tr></thead><tbody>${model.raw_excerpt_doxorubicin.map((row) => `<tr><td>${esc(row.symbol)}</td><td class="num">${esc(row['CD-coefficient'])}</td></tr>`).join('')}</tbody>`;
    $('#signatureStats').innerHTML = `<thead><tr><th>药物</th><th>签名 ID</th><th>响应分数</th><th>Emax 系数</th><th>接入体积</th><th>哈希</th></tr></thead><tbody>${model.signatures.map((s) => `<tr><td>${esc(s.drug_name)}</td><td class="mono"><a href="${esc(s.source.record_url)}" target="_blank" rel="noopener">${esc(s.id)}</a></td><td class="num">${fmt(s.response.response_score, 6)}</td><td class="num">${fmt(s.response.emax_multiplier, 6)}</td><td>${s.pkpd_linked ? '是，探索性联动' : '否，仅表达'}</td><td><span class="badge synthetic">未通过</span></td></tr>`).join('')}</tbody>`;
  }

  function renderCredits(credits) {
    $('#creditList').innerHTML = credits.map((c) => `<article class="credit-item"><strong>${esc(c.article)} · ${esc(c.figure_id)}</strong><p>${esc(c.caption)}</p><p><a href="${esc(c.article_url)}" target="_blank" rel="noopener">原文</a> · <a href="${esc(c.image_url)}" target="_blank" rel="noopener">出版方原图</a> · <a href="./methodology/${esc(c.file)}" target="_blank">本地归档</a></p><p class="muted">${esc(c.license)} · ${esc(c.display)} · SHA-256 <span class="mono">${esc(c.sha256)}</span></p></article>`).join('');
  }

  async function loadConnectivity() {
    try {
      const response = await fetch('./data/coda/connectivity/tumor_connectivity.json');
      if (!response.ok) throw new Error(`HTTP ${response.status}`);
      const data = await response.json();
      if (data.schema !== 'morphgen-coda-tumour-connectivity-v1' || !data.summary || !data.verification) {
        throw new Error('连接性清单结构不完整');
      }
      renderConnectivity(data);
      document.documentElement.dataset.connectivityReady = 'true';
      window.__methodologyConnectivity = { summary: data.summary, verification: data.verification };
    } catch (error) {
      fail('#connectivityStats', `连接性统计读取失败：${error.message}`, 3);
      fail('#connectivityQc', `连接性质控读取失败：${error.message}`, 2);
      document.documentElement.dataset.connectivityReady = 'error';
      window.__methodologyConnectivityError = String(error);
    }
  }

  function renderConnectivity(data) {
    const summary = data.summary;
    const selected = summary.selected_component;
    const num = (value) => Number(value).toLocaleString('zh-CN');
    const rows = [
      ['全肺 class-4 标签', `${num(summary.source_cancer_voxels)} 体素`, '原始分类体中的全部 cancer 标签'],
      ['26 邻域三维分量', num(summary.components_26_connected), '包括微小分量，不代表 4,325 个独立肿瘤'],
      ['至少 4 体素的分量', num(summary.components_with_at_least_4_voxels), '进入分量统计表的体积门槛'],
      ['符合示例条件的分量', num(summary.eligible_demonstration_components), '≥20 体素、Z 跨度 ≥20 µm、至少一个多岛层'],
      ['固定规则选中的示例', `#${num(selected.id)}`, `${num(selected.voxels)} 体素；${fmt(selected.volume_mm3, 8)} mm³`],
      ['实测 Z 范围', `z=${selected.z_first_zero_based}–${selected.z_last_zero_based}`, `${data.slices.length} 个已有层；跨度 ${num(selected.z_span_um)} µm`],
      ['二维分离现象', `${num(selected.multi_island_slices)} 个多岛层`, `单层最多 ${num(selected.max_islands_in_one_slice)} 个独立二维岛`],
      ['跨层质心图', `${num(summary.selected_nodes)} 节点 / ${num(summary.selected_edges)} 边`, `${num(summary.selected_graph_connected_components)} 个图连通分量；边均来自实测体素接触`],
      ['显示用表面网格', `${num(summary.mesh_vertices)} 顶点 / ${num(summary.mesh_faces)} 面`, '仅显示降采样；不改变上述原始体素统计'],
    ];
    $('#connectivityStats').innerHTML = `<thead><tr><th>统计项</th><th>服务器结果</th><th>解释</th></tr></thead><tbody>${rows.map((row) => `<tr><td>${esc(row[0])}</td><td class="num">${esc(row[1])}</td><td>${esc(row[2])}</td></tr>`).join('')}</tbody>`;
    const labels = {
      source_voxel_count_matches_project_report: '原始 cancer 体素数与项目报告一致',
      selected_has_multiple_2d_islands: '示例至少一层包含多个二维岛',
      selected_graph_is_one_component: '跨层岛图保持单一连通分量',
      edges_only_between_adjacent_measured_z: '边仅连接相邻的实测 Z 层',
      no_cross_specimen_transform: '未使用 MDA 或其他跨标本变换',
      no_missing_section_infill: '未插值或补造缺失切片',
    };
    $('#connectivityQc').innerHTML = `<thead><tr><th>服务器验收项</th><th>结果</th></tr></thead><tbody>${Object.entries(data.verification).map(([key, passed]) => `<tr><td>${esc(labels[key] || key)}</td><td><span class="badge ${passed ? 'measured' : 'synthetic'}">${passed ? '通过' : '失败'}</span></td></tr>`).join('')}</tbody>`;
  }

  const navLinks = [...document.querySelectorAll('#stepNav a')];
  const sections = [...document.querySelectorAll('[data-step]')];
  if ('IntersectionObserver' in window) {
    const observer = new IntersectionObserver((entries) => {
      const visible = entries.filter((e) => e.isIntersecting).sort((a, b) => b.intersectionRatio - a.intersectionRatio)[0];
      if (!visible) return;
      navLinks.forEach((a) => a.classList.toggle('active', a.getAttribute('href') === `#${visible.target.id}`));
    }, { rootMargin: '-15% 0px -65% 0px', threshold: [0, .1, .4] });
    sections.forEach((section) => observer.observe(section));
  }
  loadData();
  loadConnectivity();
})();
