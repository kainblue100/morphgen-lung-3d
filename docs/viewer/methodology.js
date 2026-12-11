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
})();
