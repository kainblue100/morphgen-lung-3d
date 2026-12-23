export function createTranscriptVolume({ THREE, root, cellData, renderer, fitBox, getCamera, getControls, setStatus }) {
  const $ = id => document.getElementById(id);
  const BASE = './data/hybrid/spatial_cell_response/transcript_volume/';
  const group = new THREE.Group();
  group.name = 'measured-xenium-transcript-volume';
  group.visible = false;
  root.add(group);
  const state = {
    active: false, loaded: false, loading: null, playing: false, progress: 1,
    zStretch: 4, geneIndex: -1, typeIndex: -1, visibleCount: 0, drawCount: 0,
    zCurrent: 0, selectedTranscript: null, selectedTranscriptIndex: null, selectedCell: null, error: '', playStamp: 0, playStart: 0,
    section: false, outlines: true, viewMode: 'perspective',
    modelActive: false, modelFrame: 0, modelRecord: null, modelExposure: null,
    modelResponse: null, modelImmune: null, modelTracers: null, modelTracerStates: null,
    modelStarted: false, modelVariantLabel: '', modelMode: '', localTracerCount: 0,
    arrivedTracerCount: 0, modelColorFrame: -1, modelStatus: '',
  };
  let manifest, sourceXYZ, idWords, pointCells, pointGenes, pointQV, readoutLoading = null;
  let outlineManifest, outlineXY, outlineEdges, outlineVertexCells, outlineOffsets;
  let points, geometry, material, scanPlane, scanOutline, eligible = new Uint32Array(0);
  let outlineMesh, outlineGeometry, outlineMaterial, outlineSource, outlineCells, highlightedOutlineVertices = 0;
  let tracerPoints, tracerGeometry, tracerMaterial, tracerPositions, tracerAlpha, tracerKind;
  let volumeBox = new THREE.Box3(), planeBase = [], lastDrawProgress = -1;
  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
  const EXPOSURE_COLOR = new THREE.Color(0x62c9ee), IMMUNE_COLOR = new THREE.Color(0x83efd0), RESPONSE_COLOR = new THREE.Color(0xf2ad72);
  const TYPE_COLORS = cellData.type_colors.map(color => new THREE.Color(color));
  const PLAY_SECONDS = 12;

  async function fetchJSON(url) {
    const response = await fetch(url);
    if (!response.ok) throw new Error(`${url} · HTTP ${response.status}`);
    return response.json();
  }
  async function fetchBuffer(url) {
    const response = await fetch(url);
    if (!response.ok) throw new Error(`${url} · HTTP ${response.status}`);
    return response.arrayBuffer();
  }
  function text(id, value) { $(id).textContent = value == null ? '' : String(value); }
  function transcriptId(index) {
    return (BigInt(idWords[index * 2 + 1]) << 32n) | BigInt(idWords[index * 2]);
  }
  function mapSource(x, y, z, zStretch, target) {
    const mapping = cellData.mapping;
    const dx = (x - mapping.source_center_um[0]) * mapping.uniform_target_um_per_source_um;
    const dy = (y - mapping.source_center_um[1]) * mapping.uniform_target_um_per_source_um;
    const dz = (z - manifest.z.median_um) * mapping.uniform_target_um_per_source_um * zStretch;
    target.set(...mapping.target_center_um);
    for (let c = 0; c < 3; c++) target.setComponent(c, target.getComponent(c) + dx * mapping.target_axis_u[c] + dy * mapping.target_axis_v[c] + dz * mapping.target_normal[c]);
    return target;
  }
  function mappedPosition(index, zStretch = state.zStretch, target = new THREE.Vector3()) {
    return mapSource(sourceXYZ[index * 3], sourceXYZ[index * 3 + 1], sourceXYZ[index * 3 + 2], zStretch, target);
  }
  function responseColorScale() {
    return Math.max(0, Number(state.modelRecord?.local_response_range?.[1]) || 0);
  }
  function responseColor(cell, target) {
    target.copy(TYPE_COLORS[cellData.type_index[cell]]);
    if (!state.modelActive || !state.modelStarted) return target;
    const exposure = state.modelExposure ? state.modelExposure[cell] : 0;
    const response = state.modelResponse ? state.modelResponse[cell] : 0;
    const immune = state.modelImmune ? state.modelImmune[cell] : 0;
    if (exposure > 0) target.lerp(EXPOSURE_COLOR, Math.min(.78, exposure * 2.8));
    if (immune > 0) target.lerp(IMMUNE_COLOR, Math.min(.82, immune * 1.8));
    if (response > 0) target.lerp(RESPONSE_COLOR, Math.min(.88, response / Math.max(1e-12, responseColorScale()) * 2.4));
    return target;
  }
  function syncViewControls() {
    $('transcriptSectionBtn').textContent = state.section ? '关闭剖切' : '开启剖切';
    $('transcriptSectionBtn').setAttribute('aria-pressed', String(state.section));
    $('transcriptSideBtn').setAttribute('aria-pressed', String(state.viewMode === 'side'));
    $('transcriptOutlinesToggle').checked = state.outlines;
    $('transcriptPlayBtn').disabled = state.modelActive;
    $('transcriptPlayBtn').textContent = state.modelActive ? '药效时间由下方主时钟控制' : '▶ 沿真实 Z 轴播放（12 秒）';
    $('transcriptResponsePanel').hidden = !state.modelActive;
    $('transcriptStaticNote').hidden = state.modelActive;
    $('transcriptPanelTitle').textContent = state.modelActive ? '药效 × 真实 XYZ 空间转录组' : '真实 Z 轴 · 局部肿瘤转录组';
  }
  function buildLocalTracers() {
    const count = state.modelRecord ? state.modelRecord.n_tracers : 48;
    tracerPositions = new THREE.BufferAttribute(new Float32Array(count * 3), 3).setUsage(THREE.DynamicDrawUsage);
    tracerAlpha = new THREE.BufferAttribute(new Float32Array(count), 1).setUsage(THREE.DynamicDrawUsage);
    tracerKind = new THREE.BufferAttribute(new Float32Array(count), 1).setUsage(THREE.DynamicDrawUsage);
    tracerGeometry = new THREE.BufferGeometry();
    tracerGeometry.setAttribute('position', tracerPositions);
    tracerGeometry.setAttribute('aAlpha', tracerAlpha);
    tracerGeometry.setAttribute('aKind', tracerKind);
    tracerMaterial = new THREE.ShaderMaterial({
      transparent: true, depthWrite: false, depthTest: true, toneMapped: false,
      uniforms: { pixelRatio: { value: renderer.getPixelRatio() } },
      vertexShader: `attribute float aAlpha;attribute float aKind;varying float vAlpha;varying float vKind;uniform float pixelRatio;void main(){vAlpha=aAlpha;vKind=aKind;vec4 mv=modelViewMatrix*vec4(position,1.0);gl_Position=projectionMatrix*mv;gl_PointSize=(vKind>1.5?8.0:6.4)*pixelRatio;}`,
      fragmentShader: `varying float vAlpha;varying float vKind;void main(){if(vAlpha<.01)discard;float d=length(gl_PointCoord-vec2(.5));if(d>.5)discard;float edge=smoothstep(.5,.24,d);vec3 color=mix(vec3(.24,.67,1.0),vec3(.57,.86,1.0),step(1.5,vKind));gl_FragColor=vec4(color,vAlpha*edge);}`,
    });
    tracerPoints = new THREE.Points(tracerGeometry, tracerMaterial);
    tracerPoints.renderOrder = 3;
    tracerPoints.name = 'c3-vessel-and-intratumoral-tissue-display-tracers';
    tracerPoints.frustumCulled = false; tracerPoints.visible = false; group.add(tracerPoints);
  }
  function updateLocalTracers() {
    if (!tracerGeometry || !state.modelRecord) return;
    const record = state.modelRecord, F = record.n_frames, T = record.n_tracers;
    const frame = THREE.MathUtils.clamp(state.modelFrame, 0, F - 1), f0 = Math.floor(frame), f1 = Math.min(f0 + 1, F - 1), u = frame - f0;
    let active = 0, arrived = 0;
    for (let j = 0; j < T; j++) {
      const a = state.modelTracerStates[f0*T+j], b = state.modelTracerStates[f1*T+j];
      const visible = state.modelActive && state.modelStarted && record.has_drug_tracers && (a < 3 || b < 3);
      const targetCell = record.tracer_target_cell_indices[j];
      const typeVisible = state.typeIndex < 0 || cellData.type_index[targetCell] === state.typeIndex;
      const alpha = visible && typeVisible ? 1 : 0;
      tracerAlpha.array[j] = alpha;
      const useB = a >= 3 && b < 3, frameIndex = useB ? f1 : f0, k = (frameIndex*T+j)*3;
      let x = state.modelTracers[k], y = state.modelTracers[k+1], z = state.modelTracers[k+2];
      if (a < 3 && b < 3) {
        const q = (f1*T+j)*3;
        x += (state.modelTracers[q]-x)*u; y += (state.modelTracers[q+1]-y)*u; z += (state.modelTracers[q+2]-z)*u;
      }
      tracerPositions.array[j*3]=x;tracerPositions.array[j*3+1]=y;tracerPositions.array[j*3+2]=z;
      const kind = useB ? b : a; tracerKind.array[j] = kind;
      if (alpha > 0) { active++; if (kind === 2) arrived++; }
    }
    tracerPositions.needsUpdate=true;tracerAlpha.needsUpdate=true;tracerKind.needsUpdate=true;
    tracerPoints.visible = state.modelActive && active > 0;
    state.localTracerCount=active;state.arrivedTracerCount=arrived;
  }
  function updateModelReadout() {
    if (!state.modelActive || !state.modelRecord) return;
    const response = state.modelResponse || new Float32Array(cellData.n_cells);
    let tumourCount=0,responseSum=0,responseMax=0,changed=0;
    for(let i=0;i<cellData.n_cells;i++)if(cellData.neighbourhood.response_applicable[i]){tumourCount++;responseSum+=response[i]||0;responseMax=Math.max(responseMax,response[i]||0);if((response[i]||0)>.005)changed++;}
    const noDrug=!state.modelRecord.has_drug_tracers,colorScale=responseColorScale();
    const colorNote=colorScale>0?`按本方案最大原始指数 ${colorScale.toFixed(4)} 归一；不可跨方法比较`:'本方案无正响应，不着色';
    text('transcriptResponseSummary',`${state.modelVariantLabel} · 第 ${(state.modelFrame+1).toFixed(1)} / ${state.modelRecord.n_frames} 帧\n654 个细胞保留原始 XYZ、轮廓与 ID；${tumourCount} 个肿瘤细胞参与邻域响应映射\n局部显示示踪 ${state.localTracerCount} / ${state.modelRecord.n_tracers}；到达显示状态 ${state.arrivedTracerCount}\n肿瘤响应显示指数：均值 ${(responseSum/Math.max(1,tumourCount)).toFixed(4)}，最大 ${responseMax.toFixed(4)}；>0.005 的细胞 ${changed}\n响应颜色：${colorNote}`);
    const tracerStatus=state.localTracerCount?'蓝色点复用原方法粒子：先沿 c3 血管段，再经病灶内组织段到目标细胞；非实测供血、流向或剂量。':state.modelFrame>=state.modelRecord.n_frames-1?'局部示踪已按本方案时间序列淡出；不生成新的送达信号。':'当前帧尚未进入病灶内路径；不生成提前送达信号。';
    text('transcriptResponseStatus',noDrug?(state.modelMode==='spac'?'空间 CRISPR：无药物、无 PK；仅显示定性扰动与免疫支持邻域。':'无药对照：不生成示踪或送达信号；仅观察对照状态。'):tracerStatus);
    if(state.selectedCell!==null&&idWords&&pointQV)renderTranscriptReadout(state.selectedTranscriptIndex??state.selectedCell,false);
  }
  function setModelState(input) {
    if(!state.loaded||!input||!input.record)return;
    if(!tracerGeometry)buildLocalTracers();
    state.modelActive=true;state.modelRecord=input.record;state.modelFrame=input.frame;
    state.modelExposure=input.exposure;state.modelResponse=input.response;state.modelImmune=input.immune;
    state.modelTracers=input.tracers;state.modelTracerStates=input.tracerStates;state.modelStarted=input.started;
    state.modelVariantLabel=input.variantLabel;state.modelMode=input.mode;
    pause();updateLocalTracers();
    const integerFrame=Math.round(state.modelFrame);
    if(state.modelColorFrame!==integerFrame){state.modelColorFrame=integerFrame;updateColors();}
    updateModelReadout();syncViewControls();
  }
  function clearModelState() {
    state.modelActive=false;state.modelRecord=null;state.modelExposure=null;state.modelResponse=null;state.modelImmune=null;
    state.modelTracers=null;state.modelTracerStates=null;state.modelStarted=false;state.localTracerCount=0;state.arrivedTracerCount=0;state.modelColorFrame=-1;
    if(tracerPoints)tracerPoints.visible=false;
    if(state.loaded){updateColors();syncViewControls();}
  }
  function buildGeometry() {
    const n = manifest.n_transcripts;
    const positions = new Float32Array(n * 3), colors = new Float32Array(n * 3);
    const genes = new Float32Array(n), types = new Float32Array(n), z = new Float32Array(n);
    const p = new THREE.Vector3();
    for (let i = 0; i < n; i++) {
      mappedPosition(i, state.zStretch, p);
      positions[i * 3] = p.x; positions[i * 3 + 1] = p.y; positions[i * 3 + 2] = p.z;
      genes[i] = pointGenes[i]; types[i] = cellData.type_index[pointCells[i]]; z[i] = sourceXYZ[i * 3 + 2];
    }
    geometry = new THREE.BufferGeometry();
    geometry.setAttribute('position', new THREE.BufferAttribute(positions, 3).setUsage(THREE.DynamicDrawUsage));
    geometry.setAttribute('color', new THREE.BufferAttribute(colors, 3));
    geometry.setAttribute('aGene', new THREE.BufferAttribute(genes, 1));
    geometry.setAttribute('aType', new THREE.BufferAttribute(types, 1));
    geometry.setAttribute('aSourceZ', new THREE.BufferAttribute(z, 1));
    material = new THREE.ShaderMaterial({
      transparent: true, depthWrite: false, depthTest: true, vertexColors: true, toneMapped: false,
      uniforms: {
        selectedGene: { value: -1 }, selectedType: { value: -1 }, zLimit: { value: manifest.z.max_um },
        pixelRatio: { value: renderer.getPixelRatio() }, pointSize: { value: 2.7 },
      },
      vertexShader: `
        attribute float aGene; attribute float aType; attribute float aSourceZ;
        uniform float selectedGene; uniform float selectedType; uniform float zLimit;
        uniform float pixelRatio; uniform float pointSize;
        varying vec3 vColor; varying float vAlpha;
        void main(){
          bool hidden = aSourceZ > zLimit + 0.00001 || (selectedGene >= 0.0 && abs(aGene-selectedGene) > 0.5) || (selectedType >= 0.0 && abs(aType-selectedType) > 0.5);
          if(hidden){ gl_Position=vec4(2.0,2.0,2.0,1.0); gl_PointSize=0.0; vColor=vec3(0.0); vAlpha=0.0; return; }
          vColor=color; vAlpha=0.88;
          vec4 mv=modelViewMatrix*vec4(position,1.0); gl_Position=projectionMatrix*mv;
          gl_PointSize=pointSize*pixelRatio;
        }`,
      fragmentShader: `
        varying vec3 vColor; varying float vAlpha;
        void main(){
          if(vAlpha<0.01) discard;
          float d=length(gl_PointCoord-vec2(0.5)); if(d>0.5) discard;
          float edge=smoothstep(0.5,0.30,d);
          gl_FragColor=vec4(vColor,vAlpha*edge);
        }`,
    });
    points = new THREE.Points(geometry, material);
    points.renderOrder = 2;
    points.name = 'measured-transcripts-xyz';
    points.frustumCulled = false;
    group.add(points);
    updateColors(); rebuildEligible(); buildScanPlane();
    geometry.computeBoundingBox(); geometry.computeBoundingSphere(); volumeBox=geometry.boundingBox.clone();
    lastDrawProgress=-1; setProgress(state.progress,true);
  }
  function buildScanPlane() {
    const mapping = cellData.mapping, min = manifest.xy.min_um, max = manifest.xy.max_um;
    const corners = [[min[0],min[1]],[max[0],min[1]],[max[0],max[1]],[min[0],max[1]]];
    planeBase = corners.map(([x,y]) => {
      const dx = (x-mapping.source_center_um[0])*mapping.uniform_target_um_per_source_um;
      const dy = (y-mapping.source_center_um[1])*mapping.uniform_target_um_per_source_um;
      const p = new THREE.Vector3(...mapping.target_center_um);
      for(let c=0;c<3;c++) p.setComponent(c,p.getComponent(c)+dx*mapping.target_axis_u[c]+dy*mapping.target_axis_v[c]);
      return p;
    });
    const planeGeometry = new THREE.BufferGeometry().setFromPoints(planeBase);
    planeGeometry.setIndex([0,1,2,0,2,3]);
    scanPlane = new THREE.Mesh(planeGeometry,new THREE.MeshBasicMaterial({color:0x67c5d7,transparent:true,opacity:.055,side:THREE.DoubleSide,depthWrite:false,toneMapped:false}));
    const outlineGeometry = new THREE.BufferGeometry().setFromPoints([...planeBase,planeBase[0]]);
    scanOutline = new THREE.Line(outlineGeometry,new THREE.LineBasicMaterial({color:0x79d8e5,transparent:true,opacity:.52,depthWrite:false,toneMapped:false}));
    group.add(scanPlane,scanOutline);
  }
  function buildOutlines() {
    const source = [], cells = [], kinds = [];
    const scale = cellData.mapping.uniform_target_um_per_source_um;
    const halfHeight = cellData.mapping.cell_display_height_um / (2 * scale * state.zStretch);
    const lower = manifest.z.median_um - halfHeight, upper = manifest.z.median_um + halfHeight;
    const push = (vertex, z, kind) => {
      source.push(outlineXY[vertex * 2], outlineXY[vertex * 2 + 1], z);
      cells.push(outlineVertexCells[vertex]); kinds.push(kind);
    };
    // Two reference rings per measured XY edge. Their Z positions are display-only.
    for (let i = 0; i < outlineEdges.length; i += 2) {
      const a = outlineEdges[i], b = outlineEdges[i + 1];
      push(a, lower, 0); push(b, lower, 0); push(a, upper, 0); push(b, upper, 0);
    }
    // One guide per cell, not one per boundary vertex, to avoid visual over-density.
    for (let cell = 0; cell < outlineManifest.n_cells; cell++) {
      const vertex = outlineOffsets[cell];
      push(vertex, lower, 1); push(vertex, upper, 1);
    }
    outlineSource = new Float32Array(source); outlineCells = new Uint16Array(cells);
    const count = outlineCells.length;
    outlineGeometry = new THREE.BufferGeometry();
    outlineGeometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(count * 3), 3).setUsage(THREE.DynamicDrawUsage));
    outlineGeometry.setAttribute('color', new THREE.BufferAttribute(new Float32Array(count * 3), 3).setUsage(THREE.DynamicDrawUsage));
    outlineGeometry.setAttribute('aType', new THREE.BufferAttribute(new Float32Array(count), 1));
    outlineGeometry.setAttribute('aSourceZ', new THREE.BufferAttribute(new Float32Array(count), 1));
    outlineGeometry.setAttribute('aKind', new THREE.BufferAttribute(new Float32Array(kinds), 1));
    outlineGeometry.setAttribute('aHighlight', new THREE.BufferAttribute(new Float32Array(count), 1).setUsage(THREE.DynamicDrawUsage));
    const types = outlineGeometry.attributes.aType.array, sourceZ = outlineGeometry.attributes.aSourceZ.array;
    for (let i = 0; i < count; i++) { types[i] = cellData.type_index[outlineCells[i]]; sourceZ[i] = outlineSource[i * 3 + 2]; }
    outlineMaterial = new THREE.ShaderMaterial({
      transparent: true, depthWrite: false, depthTest: true, vertexColors: true, toneMapped: false,
      uniforms: { selectedType: { value: -1 }, zLimit: { value: manifest.z.max_um } },
      vertexShader: `
        attribute float aType; attribute float aSourceZ; attribute float aKind; attribute float aHighlight;
        uniform float selectedType;
        varying vec3 vColor; varying float vAlpha; varying float vSourceZ;
        void main(){
          bool hidden=selectedType>=0.0 && abs(aType-selectedType)>0.5;
          if(hidden){gl_Position=vec4(2.0,2.0,2.0,1.0);vColor=vec3(0.0);vAlpha=0.0;vSourceZ=aSourceZ;return;}
          vColor=color;vSourceZ=aSourceZ;vAlpha=mix(aKind<0.5?0.42:0.16,0.98,aHighlight);
          gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0);
        }`,
      fragmentShader: `
        uniform float zLimit;
        varying vec3 vColor; varying float vAlpha; varying float vSourceZ;
        void main(){
          if(vAlpha<0.01 || vSourceZ>zLimit+0.00001) discard;
          gl_FragColor=vec4(vColor,vAlpha);
        }`,
    });
    outlineMesh = new THREE.LineSegments(outlineGeometry, outlineMaterial);
    outlineMesh.name = 'measured-xy-cell-outlines-display-extrusion';
    outlineMesh.frustumCulled = false;
    group.add(outlineMesh);
    updateOutlineColors(); updateOutlinePositions();
  }
  function updateOutlinePositions() {
    if (!outlineGeometry) return;
    const positions = outlineGeometry.attributes.position.array, p = new THREE.Vector3();
    for (let i = 0; i < outlineCells.length; i++) {
      mapSource(outlineSource[i * 3], outlineSource[i * 3 + 1], outlineSource[i * 3 + 2], state.zStretch, p);
      positions[i * 3] = p.x; positions[i * 3 + 1] = p.y; positions[i * 3 + 2] = p.z;
    }
    outlineGeometry.attributes.position.needsUpdate = true;
    outlineGeometry.computeBoundingBox(); outlineGeometry.computeBoundingSphere();
  }
  function updateOutlineColors() {
    if (!outlineGeometry) return;
    const colors = outlineGeometry.attributes.color.array, highlights = outlineGeometry.attributes.aHighlight.array;
    const selectedColor = new THREE.Color(0xf5efc8), cellColor = new THREE.Color();
    highlightedOutlineVertices = 0;
    for (let i = 0; i < outlineCells.length; i++) {
      const selected = state.selectedCell === outlineCells[i];
      const color = selected ? selectedColor : responseColor(outlineCells[i], cellColor);
      colors[i * 3] = color.r; colors[i * 3 + 1] = color.g; colors[i * 3 + 2] = color.b;
      highlights[i] = selected ? 1 : 0;
      if (selected) highlightedOutlineVertices++;
    }
    outlineGeometry.attributes.color.needsUpdate = true;
    outlineGeometry.attributes.aHighlight.needsUpdate = true;
    outlineMaterial.uniforms.selectedType.value = state.typeIndex;
  }
  function updateOutlineVisibility() {
    if (outlineMesh) outlineMesh.visible = state.active && state.outlines;
  }
  function updatePositions() {
    if (!geometry) return;
    const positions = geometry.attributes.position.array, p = new THREE.Vector3();
    for (let i=0;i<manifest.n_transcripts;i++) {
      mappedPosition(i,state.zStretch,p); positions[i*3]=p.x; positions[i*3+1]=p.y; positions[i*3+2]=p.z;
    }
    geometry.attributes.position.needsUpdate=true;
    geometry.computeBoundingBox(); geometry.computeBoundingSphere(); volumeBox=geometry.boundingBox.clone();
    updateOutlinePositions();
    lastDrawProgress=-1; setProgress(state.progress,true);
  }
  function updateColors() {
    if (!geometry) return;
    const colors=geometry.attributes.color.array;
    const geneColor=new THREE.Color(0xf0b36c), cellColor=new THREE.Color();
    for(let i=0;i<manifest.n_transcripts;i++){
      const color=state.geneIndex<0?responseColor(pointCells[i],cellColor):geneColor;
      colors[i*3]=color.r;colors[i*3+1]=color.g;colors[i*3+2]=color.b;
    }
    geometry.attributes.color.needsUpdate=true;
    material.uniforms.selectedGene.value=state.geneIndex;
    material.uniforms.selectedType.value=state.typeIndex;
    material.uniforms.pointSize.value=state.geneIndex<0?2.7:3.5;
    updateOutlineColors();
  }
  function rebuildEligible() {
    if (!manifest) return;
    const indices=new Uint32Array(manifest.n_transcripts);
    let count=0;
    for(let i=0;i<manifest.n_transcripts;i++){
      if(state.geneIndex>=0&&pointGenes[i]!==state.geneIndex)continue;
      if(state.typeIndex>=0&&cellData.type_index[pointCells[i]]!==state.typeIndex)continue;
      indices[count++]=i;
    }
    eligible=count===indices.length?indices:indices.slice(0,count); lastDrawProgress=-1;
  }
  function upperBoundZ(indices, limit) {
    let low=0,high=indices===null?manifest.n_transcripts:indices.length;
    while(low<high){const mid=(low+high)>>>1;const index=indices===null?mid:indices[mid];if(sourceXYZ[index*3+2]<=limit+1e-6)low=mid+1;else high=mid;}
    return low;
  }
  function setProgress(value,force=false) {
    if(!manifest)return;
    state.progress=THREE.MathUtils.clamp(Number(value)||0,0,1);
    state.zCurrent=manifest.z.min_um+(manifest.z.max_um-manifest.z.min_um)*state.progress;
    if(force||Math.abs(state.progress-lastDrawProgress)>1e-7){
      const zLimit=state.section?state.zCurrent:manifest.z.max_um;
      state.drawCount=!state.section||state.progress===0?(!state.section?manifest.n_transcripts:0):upperBoundZ(null,zLimit);
      state.visibleCount=!state.section||state.progress===0?(!state.section?eligible.length:0):upperBoundZ(eligible,zLimit);
      geometry.setDrawRange(0,state.drawCount);
      material.uniforms.zLimit.value=zLimit;
      if(outlineMaterial)outlineMaterial.uniforms.zLimit.value=zLimit;
      const normal=new THREE.Vector3(...cellData.mapping.target_normal);
      const offset=(state.zCurrent-manifest.z.median_um)*cellData.mapping.uniform_target_um_per_source_um*state.zStretch;
      for(const object of [scanPlane,scanOutline])object.position.copy(normal).multiplyScalar(offset);
      const showPlane=state.active&&state.section&&state.progress<1;
      scanPlane.visible=showPlane;scanOutline.visible=showPlane;
      $('transcriptTimeline').value=String(Math.round(state.progress*1000));
      text('transcriptProgressLabel',state.section?`剖切 Z = ${state.zCurrent.toFixed(2)} µm · 当前 ${state.visibleCount.toLocaleString()} / ${eligible.length.toLocaleString()} 点`:`完整体积 · ${state.visibleCount.toLocaleString()} / ${eligible.length.toLocaleString()} 点`);
      lastDrawProgress=state.progress;
    }
  }
  function setSection(value) {
    state.section=Boolean(value);
    if(state.section&&state.progress>=1)setProgress(.65,true);
    else if(!state.section&&state.progress<1)setProgress(1,true);
    else setProgress(state.progress,true);
    syncViewControls();
  }
  function setOutlines(value) {
    state.outlines=Boolean(value);updateOutlineVisibility();syncViewControls();
  }
  function play() {
    if(!state.loaded||!state.active||state.modelActive)return;
    state.section=true;if(state.progress>=1)setProgress(0,true);syncViewControls();
    state.playing=true;state.playStart=state.progress;state.playStamp=performance.now();
    text('transcriptPlayBtn','暂停 Z 轴浏览');
    setStatus(`实测 XYZ 转录本 · 正在沿 Z 轴剖切揭示 · 非时间／药效动画`);
  }
  function pause() { state.playing=false;if(!state.modelActive)text('transcriptPlayBtn','▶ 沿真实 Z 轴播放（12 秒）'); }
  function reset() {
    if(!state.loaded)return;
    pause();state.geneIndex=-1;state.typeIndex=-1;state.zStretch=manifest.display.default_z_stretch;state.selectedTranscript=null;state.selectedTranscriptIndex=null;state.selectedCell=null;state.section=false;state.outlines=true;
    $('transcriptGene').value='-1';$('transcriptType').value='-1';$('transcriptZStretch').value=String(state.zStretch);
    text('transcriptStretchLabel',`Z 视觉拉伸 ×${state.zStretch}`);
    text('transcriptReadout','点击任意转录本，可回查原始 ID、基因、细胞类型、XYZ 与 QV，并高亮其真实 XY 轮廓。');
    updateColors();rebuildEligible();updatePositions();setProgress(1,true);fit();syncViewControls();
  }
  function fit() {
    if(!state.loaded)return;
    state.viewMode='perspective';getCamera().up.set(0,1,0);
    const normal=new THREE.Vector3(...cellData.mapping.target_normal).multiplyScalar(.52);
    fitBox(volumeBox,normal.add(new THREE.Vector3(1.0,.72,1.25)),.0001);syncViewControls();
  }
  function sideView() {
    if(!state.loaded)return;
    state.viewMode='side';getCamera().up.set(...cellData.mapping.target_normal);
    fitBox(volumeBox,new THREE.Vector3(...cellData.mapping.target_axis_u),.0001);syncViewControls();
  }
  function update(now) {
    if(!state.active||!state.playing)return;
    const next=state.playStart+(now-state.playStamp)/1000/PLAY_SECONDS*(1-state.playStart);
    if(next>=1){setProgress(1,true);pause();setStatus('实测 XYZ 转录本 · 完整体积 · Z 轴浏览结束');}
    else setProgress(next);
  }
  async function ensureReadoutData() {
    if(idWords&&pointQV)return;
    if(readoutLoading)return readoutLoading;
    readoutLoading=(async()=>{
      const buffers=await Promise.all(['transcript_id_words.u32','transcript_qv.f32'].map(name=>fetchBuffer(BASE+name)));
      const nextIdWords=new Uint32Array(buffers[0]),nextPointQV=new Float32Array(buffers[1]);
      if(nextIdWords.length!==manifest.n_transcripts*2||nextPointQV.length!==manifest.n_transcripts)throw new Error('点选回查二进制长度与清单不一致');
      idWords=nextIdWords;pointQV=nextPointQV;
    })().catch(error=>{readoutLoading=null;throw error;});
    return readoutLoading;
  }
  async function load() {
    if(state.loaded)return;
    if(state.loading)return state.loading;
    state.loading=(async()=>{
      [manifest,outlineManifest]=await Promise.all([fetchJSON(BASE+'manifest.json'),fetchJSON(BASE+'cell_outline_manifest.json')]);
      const names=['transcript_xyz_um.f32','transcript_cell_index.u16','transcript_gene_index.u16','cell_outline_xy_um.f32','cell_outline_edges.u32','cell_outline_vertex_cell_index.u16','cell_outline_offsets.u32'];
      const buffers=await Promise.all(names.map(name=>fetchBuffer(BASE+name)));
      sourceXYZ=new Float32Array(buffers[0]);pointCells=new Uint16Array(buffers[1]);pointGenes=new Uint16Array(buffers[2]);
      outlineXY=new Float32Array(buffers[3]);outlineEdges=new Uint32Array(buffers[4]);outlineVertexCells=new Uint16Array(buffers[5]);outlineOffsets=new Uint32Array(buffers[6]);
      if(sourceXYZ.length!==manifest.n_transcripts*3||pointCells.length!==manifest.n_transcripts||pointGenes.length!==manifest.n_transcripts)throw new Error('转录本二进制长度与清单不一致');
      if(outlineManifest.source_has_z||!outlineManifest.display_only_extrusion)throw new Error('轮廓证据标记不符合实测 XY／显示拉伸约定');
      if(outlineManifest.n_cells!==cellData.cell_ids.length||outlineManifest.cell_ids.some((id,index)=>id!==cellData.cell_ids[index]))throw new Error('轮廓细胞 ID 顺序与现有 ROI 不一致');
      if(outlineXY.length!==outlineManifest.n_vertices*2||outlineVertexCells.length!==outlineManifest.n_vertices||outlineOffsets.length!==outlineManifest.n_cells+1||outlineEdges.length!==outlineManifest.n_edges*2)throw new Error('轮廓二进制长度与清单不一致');
      state.zStretch=manifest.display.default_z_stretch;
      $('transcriptGene').innerHTML='';
      $('transcriptGene').appendChild(new Option(`全部 ${manifest.n_genes} 个基因（按细胞类型着色）`,'-1'));
      manifest.genes.forEach((gene,index)=>$('transcriptGene').appendChild(new Option(`${gene} · ${manifest.gene_counts[gene].toLocaleString()} 点`,String(index))));
      $('transcriptType').innerHTML='';$('transcriptType').appendChild(new Option('全部细胞类型','-1'));
      cellData.type_labels.forEach((label,index)=>$('transcriptType').appendChild(new Option(label,String(index))));
      $('transcriptTypeLegend').innerHTML=cellData.type_labels.map((label,index)=>`<span><i style="background:${cellData.type_colors[index]}"></i>${label}</span>`).join('');
      $('transcriptZStretch').value=String(state.zStretch);text('transcriptStretchLabel',`Z 视觉拉伸 ×${state.zStretch}`);
      buildGeometry();buildOutlines();state.loaded=true;setProgress(1,true);syncViewControls();
      text('transcriptDataSummary',`${manifest.n_transcripts.toLocaleString()} 条实测转录本 · ${manifest.n_cells} 个细胞 · ${manifest.n_genes} 个基因\n真实 Z ${manifest.z.min_um.toFixed(2)}–${manifest.z.max_um.toFixed(2)} µm · 光学 Z 步长 ${manifest.source.z_step_size_um} µm · 全部保留，未抽样\n${outlineManifest.n_cells} 个实测 XY 轮廓 · ${outlineManifest.n_vertices.toLocaleString()} 个原始顶点 · 全覆盖`);
    })().catch(error=>{state.error=String(error.message||error);state.loading=null;throw error;});
    return state.loading;
  }
  async function enter() {
    await load();state.active=true;group.visible=true;$('transcriptPanel').hidden=false;
    updateOutlineVisibility();setProgress(state.progress,true);fit();syncViewControls();
    setStatus(state.modelActive?'真实 XYZ 空间转录组 · 邻域驱动的未标定探索响应':'实测 XYZ 转录本与 XY 轮廓 · 独立 LUAD_No3 ROI · Z 轴浏览非时间动画');
  }
  function exit() { state.active=false;pause();group.visible=false;$('transcriptPanel').hidden=true;clearModelState();updateOutlineVisibility(); }
  function transcriptScreenPosition(index) {
    const p=mappedPosition(index);root.localToWorld(p);p.project(getCamera());const rect=$('scene').getBoundingClientRect();
    return{x:rect.left+(p.x+1)*rect.width/2,y:rect.top+(1-p.y)*rect.height/2};
  }
  function renderTranscriptReadout(index,updateSelection=true) {
    if(!idWords||!pointQV)return;
    const i=index,cell=pointCells[i],gene=manifest.genes[pointGenes[i]],id=transcriptId(i).toString();
    if(updateSelection){state.selectedTranscript=id;state.selectedTranscriptIndex=i;state.selectedCell=cell;updateOutlineColors();}
    let modelText='';
    if(state.modelActive&&state.modelRecord){
      const n=cellData.neighbourhood;
      modelText=`<br><b>当前帧邻域显示状态（非实测）</b><br>局部暴露 ${(state.modelExposure?.[cell]||0).toFixed(4)} · 肿瘤响应 ${(state.modelResponse?.[cell]||0).toFixed(4)} · 免疫激活 ${(state.modelImmune?.[cell]||0).toFixed(4)}<br>12-NN 血管可达 ${n.vascular_access[cell].toFixed(3)} · 间质屏障 ${n.stromal_barrier[cell].toFixed(3)} · 增殖 ${n.proliferation[cell].toFixed(3)} · 免疫支持 ${n.immune_support[cell].toFixed(3)}`;
    }
    $('transcriptReadout').innerHTML=`<b>${gene} · 转录本 ${id}</b><br>细胞 ${cellData.cell_ids[cell]} · ${cellData.type_labels[cellData.type_index[cell]]}<br>原始 XYZ：${sourceXYZ[i*3].toFixed(3)}, ${sourceXYZ[i*3+1].toFixed(3)}, ${sourceXYZ[i*3+2].toFixed(3)} µm<br>QV：${pointQV[i].toFixed(2)}${modelText}<br><span class="status">坐标与 ID 直接来自 transcripts.parquet；高亮边界来自 cell_boundaries.parquet。厚度仅为显示参考。邻域状态不是组织剂量、细胞命运或实测疗效。</span>`;
  }
  async function selectTranscript(index) {
    if(!state.loaded||index<0||index>=manifest.n_transcripts)return;
    await ensureReadoutData();
    renderTranscriptReadout(index,true);
  }
  let down=null;
  $('scene').addEventListener('pointerdown',event=>{if(state.active)down=[event.clientX,event.clientY];});
  $('scene').addEventListener('pointerup',event=>{
    if(!state.active||!state.loaded||!down||Math.hypot(event.clientX-down[0],event.clientY-down[1])>5)return;
    const rect=$('scene').getBoundingClientRect();pointer.set((event.clientX-rect.left)/rect.width*2-1,-(event.clientY-rect.top)/rect.height*2+1);
    raycaster.setFromCamera(pointer,getCamera());raycaster.params.Points.threshold=Math.max(.00001,getCamera().position.distanceTo(getControls().target)*.004);
    const hits=raycaster.intersectObject(points,false);
    const hit=hits.find(row=>{const i=row.index;return (!state.section||sourceXYZ[i*3+2]<=state.zCurrent+1e-6)&&(state.geneIndex<0||pointGenes[i]===state.geneIndex)&&(state.typeIndex<0||cellData.type_index[pointCells[i]]===state.typeIndex);});
    if(hit)selectTranscript(hit.index).catch(error=>{
      text('transcriptReadout','原始 ID／QV 回查载入失败，请再次点击。'+String(error.message||error));
      setStatus('点选回查数据载入失败；三维实测坐标与表达显示不受影响');
    });
  });
  $('transcriptPlayBtn').addEventListener('click',()=>state.playing?pause():play());
  $('transcriptResetBtn').addEventListener('click',reset);
  $('transcriptTimeline').addEventListener('input',event=>{pause();state.section=true;syncViewControls();setProgress(+event.target.value/1000,true);});
  $('transcriptGene').addEventListener('change',event=>{state.geneIndex=+event.target.value;updateColors();rebuildEligible();setProgress(state.progress,true);});
  $('transcriptType').addEventListener('change',event=>{state.typeIndex=+event.target.value;updateColors();rebuildEligible();setProgress(state.progress,true);updateLocalTracers();updateModelReadout();});
  $('transcriptZStretch').addEventListener('input',event=>{state.zStretch=+event.target.value;text('transcriptStretchLabel',`Z 视觉拉伸 ×${state.zStretch}`);updatePositions();});
  $('transcriptFitBtn').addEventListener('click',fit);
  $('transcriptSideBtn').addEventListener('click',sideView);
  $('transcriptSectionBtn').addEventListener('click',()=>{pause();setSection(!state.section);});
  $('transcriptOutlinesToggle').addEventListener('change',event=>setOutlines(event.target.checked));

  return {
    enter,exit,play,pause,reset,fit,sideView,update,setProgress,setSection,setOutlines,setModelState,clearModelState,transcriptScreenPosition,selectTranscript,
    getState:()=>({
      active:state.active,loaded:state.loaded,playing:state.playing,progress:state.progress,
      pointCount:manifest?manifest.n_transcripts:0,geneCount:manifest?manifest.n_genes:0,cellCount:manifest?manifest.n_cells:0,
      eligibleCount:eligible.length,visibleCount:state.visibleCount,drawCount:state.drawCount,zCurrent:state.zCurrent,
      zMin:manifest?manifest.z.min_um:0,zMax:manifest?manifest.z.max_um:0,zStretch:state.zStretch,
      geneIndex:state.geneIndex,typeIndex:state.typeIndex,selectedTranscript:state.selectedTranscript,selectedCell:state.selectedCell,
      selectedCellId:state.selectedCell===null?null:cellData.cell_ids[state.selectedCell],
      section:state.section,outlinesEnabled:state.outlines,outlinesVisible:outlineMesh?outlineMesh.visible:false,viewMode:state.viewMode,
      outlineCellCount:outlineManifest?outlineManifest.n_cells:0,outlineSourceVertexCount:outlineManifest?outlineManifest.n_vertices:0,
      outlineDisplayVertexCount:outlineCells?outlineCells.length:0,highlightedOutlineVertices,
      outlineTypeCellCount:outlineManifest?cellData.type_index.filter(index=>state.typeIndex<0||index===state.typeIndex).length:0,
      outlineSelectedType:outlineMaterial?outlineMaterial.uniforms.selectedType.value:-1,
      pointZLimit:material?material.uniforms.zLimit.value:0,outlineZLimit:outlineMaterial?outlineMaterial.uniforms.zLimit.value:0,
      outlineVolumeSize:outlineGeometry&&outlineGeometry.boundingBox?outlineGeometry.boundingBox.getSize(new THREE.Vector3()).toArray():[],
      outlineSourceHasZ:outlineManifest?outlineManifest.source_has_z:null,outlineDisplayOnlyExtrusion:outlineManifest?outlineManifest.display_only_extrusion:null,
      groupVisible:group.visible,planeVisible:scanPlane?scanPlane.visible:false,error:state.error,
      volumeSize:geometry&&geometry.boundingBox?geometry.boundingBox.getSize(new THREE.Vector3()).toArray():[],
      cameraPosition:getCamera().position.toArray(),cameraUp:getCamera().up.toArray(),readout:$('transcriptReadout').textContent,
      modelActive:state.modelActive,modelVariant:state.modelRecord?state.modelRecord.id:null,modelFrame:state.modelFrame,
      modelStarted:state.modelStarted,localTracerCount:state.localTracerCount,arrivedTracerCount:state.arrivedTracerCount,
      tracersVisible:tracerPoints?tracerPoints.visible:false,zPlayDisabled:$('transcriptPlayBtn').disabled,
      responsePanelVisible:!$('transcriptResponsePanel').hidden,responseSummary:$('transcriptResponseSummary').textContent,
      responseStatus:$('transcriptResponseStatus').textContent,modelResponses:state.modelResponse?Array.from(state.modelResponse):[],
      modelResponseColorScale:responseColorScale(),
      modelExposure:state.modelExposure?Array.from(state.modelExposure):[],modelImmune:state.modelImmune?Array.from(state.modelImmune):[],
      localTracerSample:tracerPositions?Array.from(tracerPositions.array.slice(0,12)):[],
    }),
    seek:value=>{pause();state.section=true;syncViewControls();setProgress(value,true);},
    selectGene:index=>{$('transcriptGene').value=String(index);$('transcriptGene').dispatchEvent(new Event('change'));},
    selectType:index=>{$('transcriptType').value=String(index);$('transcriptType').dispatchEvent(new Event('change'));},
  };
}
