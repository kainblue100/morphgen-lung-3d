const $ = id => document.getElementById(id);
const BASE = './data/brain/fmri/';
const RUNS = ['test', 'retest'];
const CONTRASTS = ['finger', 'foot', 'lips'];
const CONDITION_LABELS = { Finger: '手指运动', Foot: '足部运动', Lips: '唇部运动', Rest: '静息／注视' };

export class BrainFMRI {
  constructor(context) {
    Object.assign(this, context);
    this.active = false;
    this.ready = false;
    this.mode = 'bold';
    this.run = 0;
    this.volume = 0;
    this.contrast = 0;
    this.speed = 5;
    this.playing = false;
    this.anchorTime = 0;
    this.anchorVolume = 0;
    this.selectedRoi = null;
    this.selectedVoxel = -1;
    this.seriesCache = new Map();
    this.raycaster = new this.THREE.Raycaster();
    this.raycaster.params.Points.threshold = 5.5;
    this.pointer = new this.THREE.Vector2();
    this.color = new this.THREE.Color();
    this.baseColor = new this.THREE.Color();
    this.warmColor = new this.THREE.Color(0xe8a074);
    this.coolColor = new this.THREE.Color(0x62b8cf);
    this.selectedColor = new this.THREE.Color(0xf1d18b);
  }

  async load() {
    const [manifestResponse, bufferResponse] = await Promise.all([
      fetch(BASE + 'manifest.json'), fetch(BASE + 'fmri_native_bold.bin'),
    ]);
    if (!manifestResponse.ok) throw new Error(`fMRI manifest HTTP ${manifestResponse.status}`);
    if (!bufferResponse.ok) throw new Error(`fMRI binary HTTP ${bufferResponse.status}`);
    this.manifest = await manifestResponse.json();
    this.buffer = await bufferResponse.arrayBuffer();
    if (this.buffer.byteLength !== this.manifest.assets.bytes) throw new Error('fMRI 资产长度与 manifest 不一致');
    const layouts = Object.fromEntries(this.manifest.assets.layout.map(item => [item.name, item]));
    const count = layout => layout.shape.reduce((a, b) => a * b, 1);
    this.positions = new Float32Array(this.buffer, layouts.positions_native_ras_mm.offset_bytes, count(layouts.positions_native_ras_mm));
    this.meanBold = new Uint8Array(this.buffer, layouts.mean_bold_uint8.offset_bytes, count(layouts.mean_bold_uint8));
    this.bold = new Int8Array(this.buffer, layouts.bold_z_int8.offset_bytes, count(layouts.bold_z_int8));
    this.glm = new Int8Array(this.buffer, layouts.glm_z_int8.offset_bytes, count(layouts.glm_z_int8));
    this.nVoxels = this.manifest.native_coordinates.display_voxel_count;
    this.nTime = this.manifest.acquisition.analysis_volumes_per_run;
    if (this.positions.length !== this.nVoxels * 3 || this.bold.length !== 2 * this.nTime * this.nVoxels) {
      throw new Error('fMRI 资产形状与 manifest 不一致');
    }
    this.buildScene();
    this.populateUI();
    this.bindUI();
    this.selectRoi(this.manifest.rois[0].id, false);
    this.setVolume(0, false);
    this.ready = true;
    return this;
  }

  buildScene() {
    const THREE = this.THREE;
    this.center = [0, 0, 0];
    for (let i = 0; i < this.nVoxels; i++) for (let axis = 0; axis < 3; axis++) this.center[axis] += this.positions[i * 3 + axis] / this.nVoxels;
    const displayPositions = new Float32Array(this.positions.length);
    let minY = Infinity;
    for (let i = 0; i < this.nVoxels; i++) {
      const x = this.positions[i * 3] - this.center[0];
      const y = this.positions[i * 3 + 1] - this.center[1];
      const z = this.positions[i * 3 + 2] - this.center[2];
      displayPositions[i * 3] = x;
      displayPositions[i * 3 + 1] = z;
      displayPositions[i * 3 + 2] = -y;
      minY = Math.min(minY, z);
    }
    this.geometry = new THREE.BufferGeometry();
    this.geometry.setAttribute('position', new THREE.BufferAttribute(displayPositions, 3));
    this.colors = new Float32Array(this.nVoxels * 3);
    this.geometry.setAttribute('color', new THREE.BufferAttribute(this.colors, 3));
    this.material = new THREE.PointsMaterial({
      size: 5.0, sizeAttenuation: true, vertexColors: true,
      transparent: true, opacity: 0.90, depthWrite: false,
    });
    this.points = new THREE.Points(this.geometry, this.material);
    this.points.name = 'ds000114-native-epi-voxels';
    this.group = new THREE.Group();
    this.group.add(this.points);
    this.group.visible = false;
    this.scene.add(this.group);
    const grid = new THREE.GridHelper(280, 14, 0x385363, 0x263b49);
    grid.position.y = minY - 12;
    grid.material.transparent = true;
    grid.material.opacity = 0.20;
    this.group.add(grid);
    this.marker = new THREE.Mesh(
      new THREE.SphereGeometry(5.2, 18, 12),
      new THREE.MeshBasicMaterial({ color: 0xf1d18b, wireframe: true, transparent: true, opacity: 0.9 }),
    );
    this.marker.visible = false;
    this.group.add(this.marker);
  }

  populateUI() {
    $('fmriRunSelect').replaceChildren(...this.manifest.runs.map((run, index) => new Option(run.label, String(index))));
    $('fmriContrastSelect').replaceChildren(...this.manifest.conditions.map((condition, index) => new Option(`${CONDITION_LABELS[condition.label]} · ${condition.label} vs rest`, String(index))));
    $('fmriRoiSelect').replaceChildren(...this.manifest.rois.map(roi => new Option(
      `${roi.name} · ${roi.source_voxel_count} 源体素`, roi.id,
    )));
    $('fmriVolumeSlider').max = String(this.nTime - 1);
    $('fmriVoxelCount').textContent = this.nVoxels.toLocaleString();
    $('fmriWindowCount').textContent = String(this.nTime);
    $('fmriTR').textContent = `${this.manifest.acquisition.tr_s} s`;
    $('fmriResolution').textContent = this.manifest.native_coordinates.display_block_size_mm.join(' × ') + ' mm';
    $('fmriBinarySize').textContent = (this.manifest.assets.bytes / 1024 / 1024).toFixed(2) + ' MB';
    $('fmriSourceLink').href = this.manifest.dataset.source_url;
    $('fmriPaperLink').href = 'https://doi.org/' + this.manifest.dataset.paper_doi;
    this.updateComparisonTable();
  }

  bindUI() {
    if (this.bound) return;
    this.bound = true;
    document.querySelectorAll('[data-fmri-view]').forEach(button => button.addEventListener('click', () => this.setMode(button.dataset.fmriView)));
    $('fmriRunSelect').addEventListener('change', event => { this.pause(); this.run = Number(event.target.value); this.setVolume(this.volume, false); this.updateComparisonTable(); });
    $('fmriContrastSelect').addEventListener('change', event => {
      this.contrast = Number(event.target.value);
      const roi = this.manifest.rois.find(item => item.contrast === CONTRASTS[this.contrast]);
      if (roi) this.selectRoi(roi.id, false);
      this.updateColors(); this.updateComparisonTable(); this.drawCharts();
    });
    $('fmriRoiSelect').addEventListener('change', event => this.selectRoi(event.target.value));
    $('fmriVolumeSlider').addEventListener('input', event => { this.pause(); this.setVolume(Number(event.target.value), false); });
    $('fmriPlayBtn').addEventListener('click', () => this.playing ? this.pause() : this.play());
    $('fmriSpeedSelect').addEventListener('change', event => { this.speed = Number(event.target.value); if (this.playing) { this.anchorTime = performance.now(); this.anchorVolume = this.volume; } });
    $('fmriResetView').addEventListener('click', () => { this.resetCamera(); this.toast('已恢复原生 EPI 体素场构图'); });
    $('fmriRotateView').addEventListener('click', event => {
      this.controls.autoRotate = !this.controls.autoRotate;
      event.currentTarget.setAttribute('aria-pressed', String(this.controls.autoRotate));
    });
  }

  activate() {
    if (!this.ready) return;
    this.active = true;
    this.group.visible = true;
    this.brainMesh.visible = false;
    this.contactGroup.visible = false;
    this.labelGroup.visible = false;
    document.body.classList.add('fmri-mode');
    for (const id of ['fmriDisplaySection', 'fmriDynamicsSection', 'fmriCompareSection']) $(id).hidden = false;
    $('sceneEyebrow').textContent = 'OPENNEURO DS000114 · MEASURED TASK fMRI';
    $('sceneTitle').textContent = '全脑 BOLD 动态与重测对照';
    $('sceneBadges').innerHTML = '<span class="badge measured">真实 fMRI</span><span class="badge segmented">原生 EPI 坐标</span><span class="badge neutral">Test / Retest</span>';
    $('datasetKicker').textContent = 'GORGOLEWSKI 2013 · OPENNEURO DS000114';
    $('datasetTitle').textContent = '同一人，两次独立运动任务扫描';
    $('datasetBody').textContent = 'sub-01 的 test 与 retest 全脑 BOLD。以 test 原生 EPI 网格为参考，retest 经同一受试者刚体对齐后重采样；没有硬贴到 fsaverage，也没有与 Merk ECoG 做跨受试者配准。';
    $('datasetStats').innerHTML = `<div><b>${this.nTime}</b><small>每次分析容积</small></div><div><b>${this.nVoxels.toLocaleString()}</b><small>显示体素</small></div><div><b>3</b><small>运动条件</small></div>`;
    document.querySelector('.trace-key').innerHTML = '<span><i class="ecog-key"></i>BOLD z</span><span><i class="grip-key"></i>任务区块</span>';
    $('traceTitle').textContent = '实测 BOLD · 当前 ROI';
    document.querySelector('.brain-warning b').textContent = '跨标本对照';
    document.querySelector('.brain-warning span').textContent = 'fMRI 与 ECoG 来自不同受试者、不同研究，不是同步采集；当前体素场未配准到 fsaverage／MNI，UBM Tiny 未在 fMRI 上运行。';
    document.querySelector('.view-help').textContent = '拖动旋转 · 滚轮缩放 · 点击体素回查 · 播放时按 TR 更新真实 BOLD';
    this.resetCamera();
    this.updateColors(); this.drawCharts();
  }

  deactivate() {
    this.active = false;
    this.pause();
    this.group.visible = false;
    this.marker.visible = false;
    $('brainDrawer').hidden = true;
    for (const id of ['fmriDisplaySection', 'fmriDynamicsSection', 'fmriCompareSection']) $(id).hidden = true;
    document.body.classList.remove('fmri-mode');
    this.brainMesh.visible = true;
    this.contactGroup.visible = $('contactsToggle').checked;
    this.labelGroup.visible = $('contactsToggle').checked;
    $('sceneEyebrow').textContent = 'UNIVERSAL BRAIN MODEL · MEASURED ECoG';
    $('sceneTitle').textContent = '大脑神经基础模型';
    $('sceneBadges').innerHTML = '<span class="badge measured">实测 ECoG</span><span class="badge segmented">群体脑模板</span><span class="badge neutral">Tiny v0.1 实跑</span>';
    $('datasetKicker').textContent = 'MERK 2022 · NEMAR NM000405';
    $('datasetTitle').textContent = '同一个受试者，同一段实测记录';
    $('datasetBody').textContent = '6 个右侧感觉运动皮层 ECoG 触点，4 个运行次。每一个热图、曲线与三维颜色都来自保留的实测记录或本次 Tiny 推理。';
    $('datasetStats').innerHTML = `<div><b>6</b><small>ECoG 触点</small></div><div><b>4</b><small>运行次</small></div><div><b>${this.ecogWindowCount}</b><small>1 秒分析窗</small></div>`;
    document.querySelector('.trace-key').innerHTML = '<span><i class="ecog-key"></i>ECoG</span><span><i class="grip-key"></i>左手握力</span>';
    document.querySelector('.view-help').textContent = '拖动旋转 · 滚轮缩放 · 右键平移 · 点击触点或皮层回查';
    this.controls.autoRotate = false;
    $('rotateView').setAttribute('aria-pressed', 'false');
    $('fmriRotateView').setAttribute('aria-pressed', 'false');
  }

  resetCamera() {
    const mobile = innerWidth < 850;
    this.controls.target.set(0, 0, 0);
    this.camera.position.set(mobile ? 260 : 190, mobile ? 150 : 105, mobile ? 350 : 265);
    this.camera.lookAt(this.controls.target);
    this.controls.update();
  }

  setMode(mode) {
    this.mode = mode;
    document.querySelectorAll('[data-fmri-view]').forEach(button => button.setAttribute('aria-pressed', String(button.dataset.fmriView === mode)));
    $('fmriViewNote').textContent = mode === 'bold'
      ? '逐 TR 显示去趋势、0.008–0.1 Hz 滤波后的实测 BOLD z 分数；不是神经元放电。'
      : '显示当前运动条件相对静息的 GLM z 图；|z| < 2 的体素压暗，不进行解剖命名。';
    this.updateColors();
  }

  play() {
    if (this.volume >= this.nTime - 1) this.setVolume(0, false);
    this.playing = true;
    this.anchorTime = performance.now();
    this.anchorVolume = this.volume;
    $('fmriPlayBtn').textContent = '暂停 BOLD';
    $('fmriPlayBtn').setAttribute('aria-pressed', 'true');
  }

  pause() {
    this.playing = false;
    if ($('fmriPlayBtn')) {
      $('fmriPlayBtn').textContent = '播放 BOLD';
      $('fmriPlayBtn').setAttribute('aria-pressed', 'false');
    }
  }

  tick(now) {
    if (!this.active || !this.playing) return;
    const elapsedVolumes = (now - this.anchorTime) / 1000 * this.speed / this.manifest.acquisition.tr_s;
    const next = Math.floor(this.anchorVolume + elapsedVolumes);
    if (next >= this.nTime - 1) {
      this.setVolume(this.nTime - 1, false);
      this.pause();
      return;
    }
    if (next !== this.volume) this.setVolume(next, false);
  }

  conditionAt(timeSeconds) {
    const event = this.manifest.events.find(item => timeSeconds >= item.onset && timeSeconds < item.onset + item.duration);
    return event ? event.trial_type : 'Rest';
  }

  setVolume(index, stop = true) {
    if (stop) this.pause();
    this.volume = Math.max(0, Math.min(this.nTime - 1, Math.round(index)));
    const seconds = this.volume * this.manifest.acquisition.tr_s;
    const condition = this.conditionAt(seconds);
    $('fmriVolumeSlider').value = String(this.volume);
    $('fmriTimeLabel').textContent = `${seconds.toFixed(1)} s`;
    $('fmriCondition').textContent = CONDITION_LABELS[condition];
    $('fmriCondition').dataset.condition = condition;
    $('fmriRunReadout').textContent = `${this.manifest.runs[this.run].label} · 容积 ${this.volume + 1}/${this.nTime}`;
    $('traceCursor').textContent = `当前容积 ${this.volume + 1} · t=${seconds.toFixed(1)} s · ${CONDITION_LABELS[condition]} · 原始时间含 dummy 为 ${(seconds + 10).toFixed(1)} s`;
    this.updateColors(); this.drawCharts();
    if (this.selectedVoxel >= 0 && !$('brainDrawer').hidden) this.showVoxel(this.selectedVoxel, false);
  }

  updateColors() {
    if (!this.geometry) return;
    const attribute = this.geometry.getAttribute('color');
    for (let i = 0; i < this.nVoxels; i++) {
      const intensity = this.meanBold[this.run * this.nVoxels + i] / 255;
      this.baseColor.setRGB(0.10 + intensity * 0.20, 0.15 + intensity * 0.22, 0.19 + intensity * 0.25);
      let value;
      if (this.mode === 'bold') {
        value = this.bold[(this.run * this.nTime + this.volume) * this.nVoxels + i] / 127 * 6;
        const strength = Math.min(Math.abs(value) / 3.0, 1);
        this.color.copy(this.baseColor).lerp(value >= 0 ? this.warmColor : this.coolColor, 0.12 + strength * 0.88);
      } else {
        value = this.glm[(this.run * 3 + this.contrast) * this.nVoxels + i] / 127 * 8;
        const strength = Math.min(Math.abs(value) / 6.0, 1);
        this.color.copy(this.baseColor).multiplyScalar(Math.abs(value) < 2 ? 0.42 : 1.0);
        if (Math.abs(value) >= 2) this.color.lerp(value >= 0 ? this.warmColor : this.coolColor, 0.38 + strength * 0.62);
      }
      if (i === this.selectedVoxel) this.color.copy(this.selectedColor);
      attribute.setXYZ(i, this.color.r, this.color.g, this.color.b);
    }
    attribute.needsUpdate = true;
  }

  selectRoi(id, open = true) {
    const roi = this.manifest.rois.find(item => item.id === id);
    if (!roi) return;
    this.selectedRoi = roi;
    this.selectedVoxel = -1;
    this.contrast = CONTRASTS.indexOf(roi.contrast);
    $('fmriContrastSelect').value = String(this.contrast);
    $('fmriRoiSelect').value = id;
    this.marker.position.copy(this.displayPosition(roi.centroid_native_ras_mm));
    this.marker.visible = true;
    if (open) {
      $('brainDrawer').hidden = false;
      $('drawerKicker').textContent = 'MEASURED fMRI CLUSTER';
      $('drawerTitle').textContent = roi.name;
      $('drawerMeta').innerHTML = `<div><small>来源</small><b>OpenNeuro ds000114 · sub-01</b></div><div><small>坐标</small><b>test scanner RAS 网格 · ${roi.centroid_native_ras_mm.map(v => v.toFixed(2)).join(', ')} mm</b></div><div><small>聚类规则</small><b>test ${roi.contrast} z ≥ 2.5 · 至少 6 个源体素</b></div><div><small>脑区命名</small><b>未做个体解剖标注</b></div>`;
      $('drawerEvidence').innerHTML = `<b>实测重测结果</b><br>峰值 z · test ${roi.peak_z_test.toFixed(3)} / retest ${roi.peak_z_retest.toFixed(3)}<br>ROI BOLD 时间序列 test–retest r：${this.format(roi.bold_test_retest_pearson)}<br>全脑 ${roi.contrast} GLM 图重测 r：${this.format(this.manifest.quality_control.whole_brain_glm_test_retest_pearson[roi.contrast])}`;
      $('drawerNote').textContent = '该簇在 test 数据中选择，retest 未参与位置选择；但同一人重测相关不代表跨受试者泛化，也不是独立几何配准误差。';
    }
    this.updateColors(); this.updateComparisonTable(); this.drawCharts();
  }

  displayPosition(native) {
    return new this.THREE.Vector3(native[0] - this.center[0], native[2] - this.center[2], -(native[1] - this.center[1]));
  }

  pick(event, pointerDown) {
    if (!this.active || !pointerDown || Math.hypot(event.clientX - pointerDown.x, event.clientY - pointerDown.y) > 5) return;
    const rect = this.renderer.domElement.getBoundingClientRect();
    this.pointer.set((event.clientX - rect.left) / rect.width * 2 - 1, -(event.clientY - rect.top) / rect.height * 2 + 1);
    this.raycaster.setFromCamera(this.pointer, this.camera);
    const hits = this.raycaster.intersectObject(this.points, false);
    if (hits.length && Number.isInteger(hits[0].index)) this.showVoxel(hits[0].index);
  }

  showVoxel(index, open = true) {
    this.selectedVoxel = index;
    this.selectedRoi = null;
    const native = Array.from(this.positions.slice(index * 3, index * 3 + 3));
    this.marker.position.copy(this.displayPosition(native));
    this.marker.visible = true;
    const time = this.volume * this.manifest.acquisition.tr_s;
    const bold = this.bold[(this.run * this.nTime + this.volume) * this.nVoxels + index] / 127 * 6;
    const zValues = CONTRASTS.map((_, contrast) => this.glm[(this.run * 3 + contrast) * this.nVoxels + index] / 127 * 8);
    if (open) $('brainDrawer').hidden = false;
    $('drawerKicker').textContent = 'MEASURED fMRI VOXEL';
    $('drawerTitle').textContent = `原生 EPI 体素 · #${index}`;
    $('drawerMeta').innerHTML = `<div><small>来源</small><b>ds000114 sub-01 · ${this.manifest.runs[this.run].id}</b></div><div><small>scanner RAS</small><b>${native.map(v => v.toFixed(2)).join(', ')} mm</b></div><div><small>显示体素尺寸</small><b>${this.manifest.native_coordinates.display_block_size_mm.join(' × ')} mm</b></div><div><small>当前任务</small><b>${CONDITION_LABELS[this.conditionAt(time)]} · ${time.toFixed(1)} s</b></div>`;
    $('drawerEvidence').innerHTML = `<b>当前真实值</b><br>BOLD z：${bold.toFixed(3)}<br>GLM Finger / Foot / Lips z：${zValues.map(v => v.toFixed(3)).join(' / ')}<br>该体素由共享脑掩膜内的 2 × 2 × 1 源体素平均形成。`;
    $('drawerNote').textContent = '坐标以 test 源 NIfTI 仿射计算，仅减去寻找质心用于屏幕居中；retest 已刚体重采样到 test 网格。抽屉保留 test scanner RAS；未映射到脑区，也未用于 UBM 推理。';
    this.updateColors(); this.updateComparisonTable(); this.drawCharts();
  }

  clearSelection() {
    this.selectedVoxel = -1;
    this.selectRoi(this.manifest.rois[0].id, false);
  }

  focusSelection() {
    const target = this.marker.visible ? this.marker.position.clone() : new this.THREE.Vector3();
    this.controls.target.copy(target);
    this.camera.position.copy(target).add(new this.THREE.Vector3(85, 55, 105));
    this.controls.update();
  }

  series(runIndex) {
    const key = `${this.selectedRoi ? this.selectedRoi.id : 'voxel-' + this.selectedVoxel}-${runIndex}`;
    if (this.seriesCache.has(key)) return this.seriesCache.get(key);
    const values = new Float32Array(this.nTime);
    if (this.selectedRoi) {
      const members = this.selectedRoi.web_members;
      for (let t = 0; t < this.nTime; t++) {
        let sum = 0;
        for (const index of members) sum += this.bold[(runIndex * this.nTime + t) * this.nVoxels + index];
        values[t] = sum / Math.max(members.length, 1) / 127 * 6;
      }
    } else if (this.selectedVoxel >= 0) {
      for (let t = 0; t < this.nTime; t++) values[t] = this.bold[(runIndex * this.nTime + t) * this.nVoxels + this.selectedVoxel] / 127 * 6;
    }
    this.seriesCache.set(key, values);
    return values;
  }

  canvas(id) {
    const canvas = $(id), ctx = canvas.getContext('2d');
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    ctx.fillStyle = '#0b141d'; ctx.fillRect(0, 0, canvas.width, canvas.height);
    return { canvas, ctx, w: canvas.width, h: canvas.height };
  }

  drawCharts() {
    if (!this.active && !this.ready) return;
    this.drawSeries('fmriBoldCanvas', true);
    this.drawSeries('waveCanvas', false);
  }

  drawSeries(id, compare) {
    const { ctx, w, h } = this.canvas(id);
    const left = 47, right = w - 15, top = 17, bottom = h - 28;
    const duration = this.nTime * this.manifest.acquisition.tr_s;
    const xAt = t => left + t / duration * (right - left);
    for (const event of this.manifest.events) {
      const condition = this.manifest.conditions.find(item => item.label === event.trial_type);
      ctx.fillStyle = condition.color + (compare ? '24' : '18');
      ctx.fillRect(xAt(event.onset), top, Math.max(1, xAt(event.onset + event.duration) - xAt(event.onset)), bottom - top);
    }
    const runsToDraw = compare ? [1 - this.run, this.run] : [this.run];
    const seriesList = runsToDraw.map(run => this.series(run));
    let limit = 2.5;
    for (const values of seriesList) for (const value of values) limit = Math.max(limit, Math.min(Math.abs(value), 5.5));
    const yAt = value => (top + bottom) / 2 - value / limit * (bottom - top) * 0.47;
    ctx.strokeStyle = 'rgba(112,146,165,.25)'; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(left, yAt(0)); ctx.lineTo(right, yAt(0)); ctx.stroke();
    ctx.fillStyle = '#718d9d'; ctx.font = `${compare ? 15 : 13}px system-ui`; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    ctx.fillText((limit / 2).toFixed(1), left - 7, yAt(limit / 2)); ctx.fillText('0', left - 7, yAt(0)); ctx.fillText((-limit / 2).toFixed(1), left - 7, yAt(-limit / 2));
    runsToDraw.forEach((run, index) => {
      const values = this.series(run);
      ctx.strokeStyle = run === this.run ? '#e2be83' : '#718696';
      ctx.globalAlpha = run === this.run ? 1 : 0.48;
      ctx.lineWidth = run === this.run ? 1.75 : 1.1;
      ctx.beginPath();
      for (let t = 0; t < this.nTime; t++) {
        const x = xAt((t + 0.5) * this.manifest.acquisition.tr_s), y = yAt(values[t]);
        t ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
      }
      ctx.stroke();
    });
    ctx.globalAlpha = 1;
    const cursorX = xAt((this.volume + 0.5) * this.manifest.acquisition.tr_s);
    ctx.strokeStyle = '#eeeaff'; ctx.lineWidth = 1.4; ctx.beginPath(); ctx.moveTo(cursorX, top); ctx.lineTo(cursorX, bottom); ctx.stroke();
    ctx.fillStyle = '#718a98'; ctx.textAlign = 'center'; ctx.fillText(compare ? `${this.manifest.runs[this.run].id} 高亮；另一运行为灰色 · 时间（s）` : '实测 BOLD z · 色块为 Finger / Foot / Lips 任务', (left + right) / 2, h - 9);
  }

  updateComparisonTable() {
    if (!this.manifest) return;
    const correlations = this.manifest.quality_control.whole_brain_glm_test_retest_pearson;
    $('fmriRetestMetrics').innerHTML = this.manifest.conditions.map(condition => `<div><span>${CONDITION_LABELS[condition.label]} · 全脑 GLM r</span><b>${this.format(correlations[condition.key])}</b></div>`).join('');
    const motion = this.manifest.quality_control.motion[this.manifest.runs[this.run].id];
    $('fmriMotionReadout').textContent = `当前 ${this.manifest.runs[this.run].id}：FD 中位数 ${motion.median_fd_mm_approx.toFixed(3)} mm · P95 ${motion.p95_fd_mm_approx.toFixed(3)} mm · >0.5 mm ${motion.frames_over_0_5mm}/${this.nTime} 帧。FD 来自本次 SimpleITK 参数近似，不是 fMRIPrep 输出。`;
  }

  format(value) { return Number.isFinite(value) ? value.toFixed(3) : '未验证'; }

  report() {
    return {
      ready: this.ready, active: this.active, mode: this.mode,
      dataset: this.manifest?.dataset.openneuro,
      subject: this.manifest?.dataset.subject,
      run: this.manifest?.runs[this.run]?.id,
      volume: this.volume, condition: this.manifest ? this.conditionAt(this.volume * this.manifest.acquisition.tr_s) : null,
      voxels: this.nVoxels, volumesPerRun: this.nTime,
      selectedRoi: this.selectedRoi?.id || null, selectedVoxel: this.selectedVoxel,
      playing: this.playing, retest: this.manifest?.quality_control.whole_brain_glm_test_retest_pearson,
    };
  }
}
