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
    zCurrent: 0, selectedTranscript: null, error: '', playStamp: 0, playStart: 0,
  };
  let manifest, sourceXYZ, idWords, pointCells, pointGenes, pointQV;
  let points, geometry, material, scanPlane, scanOutline, eligible = new Uint32Array(0);
  let volumeBox = new THREE.Box3(), planeBase = [], lastDrawProgress = -1;
  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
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
  function mappedPosition(index, zStretch = state.zStretch, target = new THREE.Vector3()) {
    const mapping = cellData.mapping;
    const x = sourceXYZ[index * 3], y = sourceXYZ[index * 3 + 1], z = sourceXYZ[index * 3 + 2];
    const dx = (x - mapping.source_center_um[0]) * mapping.uniform_target_um_per_source_um;
    const dy = (y - mapping.source_center_um[1]) * mapping.uniform_target_um_per_source_um;
    const dz = (z - manifest.z.median_um) * mapping.uniform_target_um_per_source_um * zStretch;
    target.set(...mapping.target_center_um);
    for (let c = 0; c < 3; c++) target.setComponent(c, target.getComponent(c) + dx * mapping.target_axis_u[c] + dy * mapping.target_axis_v[c] + dz * mapping.target_normal[c]);
    return target;
  }
  function buildGeometry() {
    const n = manifest.n_transcripts;
    const positions = new Float32Array(n * 3), colors = new Float32Array(n * 3);
    const genes = new Float32Array(n), types = new Float32Array(n), z = new Float32Array(n);
    const p = new THREE.Vector3();
    for (let i = 0; i < n; i++) {
      mappedPosition(i, state.zStretch, p);
      positions.set([p.x, p.y, p.z], i * 3);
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
          float edge=smoothstep(0.5,0.30,d); float core=smoothstep(0.32,0.0,d);
          gl_FragColor=vec4(vColor+core*0.16,vAlpha*edge);
        }`,
    });
    points = new THREE.Points(geometry, material);
    points.name = 'measured-transcripts-xyz';
    points.frustumCulled = false;
    group.add(points);
    updateColors(); rebuildEligible(); buildScanPlane(); updatePositions();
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
  function updatePositions() {
    if (!geometry) return;
    const positions = geometry.attributes.position.array, p = new THREE.Vector3();
    for (let i=0;i<manifest.n_transcripts;i++) {
      mappedPosition(i,state.zStretch,p); positions[i*3]=p.x; positions[i*3+1]=p.y; positions[i*3+2]=p.z;
    }
    geometry.attributes.position.needsUpdate=true;
    geometry.computeBoundingBox(); geometry.computeBoundingSphere(); volumeBox=geometry.boundingBox.clone();
    lastDrawProgress=-1; setProgress(state.progress,true);
  }
  function updateColors() {
    if (!geometry) return;
    const colors=geometry.attributes.color.array, typeColors=cellData.type_colors.map(value=>new THREE.Color(value));
    const geneColor=new THREE.Color(0xf0b36c);
    for(let i=0;i<manifest.n_transcripts;i++){
      const color=state.geneIndex<0?typeColors[cellData.type_index[pointCells[i]]]:geneColor;
      colors[i*3]=color.r;colors[i*3+1]=color.g;colors[i*3+2]=color.b;
    }
    geometry.attributes.color.needsUpdate=true;
    material.uniforms.selectedGene.value=state.geneIndex;
    material.uniforms.selectedType.value=state.typeIndex;
    material.uniforms.pointSize.value=state.geneIndex<0?2.7:3.5;
  }
  function rebuildEligible() {
    if (!manifest) return;
    const indices=[];
    for(let i=0;i<manifest.n_transcripts;i++){
      if(state.geneIndex>=0&&pointGenes[i]!==state.geneIndex)continue;
      if(state.typeIndex>=0&&cellData.type_index[pointCells[i]]!==state.typeIndex)continue;
      indices.push(i);
    }
    eligible=new Uint32Array(indices); lastDrawProgress=-1;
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
      state.drawCount=state.progress===0?0:upperBoundZ(null,state.zCurrent);
      state.visibleCount=state.progress===0?0:upperBoundZ(eligible,state.zCurrent);
      geometry.setDrawRange(0,state.drawCount);
      material.uniforms.zLimit.value=state.progress===0?manifest.z.min_um-1e-5:state.zCurrent;
      const normal=new THREE.Vector3(...cellData.mapping.target_normal);
      const offset=(state.zCurrent-manifest.z.median_um)*cellData.mapping.uniform_target_um_per_source_um*state.zStretch;
      for(const object of [scanPlane,scanOutline])object.position.copy(normal).multiplyScalar(offset);
      const showPlane=state.active&&state.progress<1;
      scanPlane.visible=showPlane;scanOutline.visible=showPlane;
      $('transcriptTimeline').value=String(Math.round(state.progress*1000));
      text('transcriptProgressLabel',`Z = ${state.zCurrent.toFixed(2)} µm · 当前 ${state.visibleCount.toLocaleString()} / ${eligible.length.toLocaleString()} 点`);
      lastDrawProgress=state.progress;
    }
  }
  function play() {
    if(!state.loaded||!state.active)return;
    if(state.progress>=1)setProgress(0,true);
    state.playing=true;state.playStart=state.progress;state.playStamp=performance.now();
    text('transcriptPlayBtn','暂停 Z 轴浏览');
    setStatus(`实测 XYZ 转录本 · 正在沿 Z 轴揭示 · 非时间／药效动画`);
  }
  function pause() { state.playing=false;text('transcriptPlayBtn','▶ 沿真实 Z 轴播放（12 秒）'); }
  function reset() {
    if(!state.loaded)return;
    pause();state.geneIndex=-1;state.typeIndex=-1;state.zStretch=manifest.display.default_z_stretch;state.selectedTranscript=null;
    $('transcriptGene').value='-1';$('transcriptType').value='-1';$('transcriptZStretch').value=String(state.zStretch);
    text('transcriptStretchLabel',`Z 视觉拉伸 ×${state.zStretch}`);
    text('transcriptReadout','点击任意转录本，可回查原始 ID、基因、细胞类型、XYZ 与 QV。');
    updateColors();rebuildEligible();updatePositions();setProgress(1,true);fit();
  }
  function fit() {
    if(!state.loaded)return;
    const normal=new THREE.Vector3(...cellData.mapping.target_normal).multiplyScalar(.52);
    fitBox(volumeBox,normal.add(new THREE.Vector3(1.0,.72,1.25)),.0001);
  }
  function update(now) {
    if(!state.active||!state.playing)return;
    const next=state.playStart+(now-state.playStamp)/1000/PLAY_SECONDS*(1-state.playStart);
    if(next>=1){setProgress(1,true);pause();setStatus('实测 XYZ 转录本 · 完整体积 · Z 轴浏览结束');}
    else setProgress(next);
  }
  async function load() {
    if(state.loaded)return;
    if(state.loading)return state.loading;
    state.loading=(async()=>{
      manifest=await fetchJSON(BASE+'manifest.json');
      const buffers=await Promise.all(['transcript_xyz_um.f32','transcript_id_words.u32','transcript_cell_index.u16','transcript_gene_index.u16','transcript_qv.f32'].map(name=>fetchBuffer(BASE+name)));
      sourceXYZ=new Float32Array(buffers[0]);idWords=new Uint32Array(buffers[1]);pointCells=new Uint16Array(buffers[2]);pointGenes=new Uint16Array(buffers[3]);pointQV=new Float32Array(buffers[4]);
      if(sourceXYZ.length!==manifest.n_transcripts*3||idWords.length!==manifest.n_transcripts*2||pointCells.length!==manifest.n_transcripts||pointGenes.length!==manifest.n_transcripts||pointQV.length!==manifest.n_transcripts)throw new Error('转录本二进制长度与清单不一致');
      state.zStretch=manifest.display.default_z_stretch;
      $('transcriptGene').innerHTML='';
      $('transcriptGene').appendChild(new Option(`全部 ${manifest.n_genes} 个基因（按细胞类型着色）`,'-1'));
      manifest.genes.forEach((gene,index)=>$('transcriptGene').appendChild(new Option(`${gene} · ${manifest.gene_counts[gene].toLocaleString()} 点`,String(index))));
      $('transcriptType').innerHTML='';$('transcriptType').appendChild(new Option('全部细胞类型','-1'));
      cellData.type_labels.forEach((label,index)=>$('transcriptType').appendChild(new Option(label,String(index))));
      $('transcriptTypeLegend').innerHTML=cellData.type_labels.map((label,index)=>`<span><i style="background:${cellData.type_colors[index]}"></i>${label}</span>`).join('');
      $('transcriptZStretch').value=String(state.zStretch);text('transcriptStretchLabel',`Z 视觉拉伸 ×${state.zStretch}`);
      buildGeometry();state.loaded=true;setProgress(1,true);
      text('transcriptDataSummary',`${manifest.n_transcripts.toLocaleString()} 条实测转录本 · ${manifest.n_cells} 个细胞 · ${manifest.n_genes} 个基因\n真实 Z ${manifest.z.min_um.toFixed(2)}–${manifest.z.max_um.toFixed(2)} µm · 光学 Z 步长 ${manifest.source.z_step_size_um} µm · 全部保留，未抽样`);
    })().catch(error=>{state.error=String(error.message||error);state.loading=null;throw error;});
    return state.loading;
  }
  async function enter() {
    await load();state.active=true;group.visible=true;$('transcriptPanel').hidden=false;
    setProgress(state.progress,true);fit();
    setStatus('实测 XYZ 转录本 · 独立 LUAD_No3 ROI · Z 轴浏览非时间动画');
  }
  function exit() { state.active=false;pause();group.visible=false;$('transcriptPanel').hidden=true; }
  function transcriptScreenPosition(index) {
    const p=mappedPosition(index);root.localToWorld(p);p.project(getCamera());const rect=$('scene').getBoundingClientRect();
    return{x:rect.left+(p.x+1)*rect.width/2,y:rect.top+(1-p.y)*rect.height/2};
  }
  let down=null;
  $('scene').addEventListener('pointerdown',event=>{if(state.active)down=[event.clientX,event.clientY];});
  $('scene').addEventListener('pointerup',event=>{
    if(!state.active||!state.loaded||!down||Math.hypot(event.clientX-down[0],event.clientY-down[1])>5)return;
    const rect=$('scene').getBoundingClientRect();pointer.set((event.clientX-rect.left)/rect.width*2-1,-(event.clientY-rect.top)/rect.height*2+1);
    raycaster.setFromCamera(pointer,getCamera());raycaster.params.Points.threshold=Math.max(.00001,getCamera().position.distanceTo(getControls().target)*.004);
    const hits=raycaster.intersectObject(points,false);
    const hit=hits.find(row=>{const i=row.index;return sourceXYZ[i*3+2]<=state.zCurrent+1e-6&&(state.geneIndex<0||pointGenes[i]===state.geneIndex)&&(state.typeIndex<0||cellData.type_index[pointCells[i]]===state.typeIndex);});
    if(!hit)return;
    const i=hit.index,cell=pointCells[i],gene=manifest.genes[pointGenes[i]],id=transcriptId(i).toString();
    state.selectedTranscript=id;
    $('transcriptReadout').innerHTML=`<b>${gene} · 转录本 ${id}</b><br>细胞 ${cellData.cell_ids[cell]} · ${cellData.type_labels[cellData.type_index[cell]]}<br>原始 XYZ：${sourceXYZ[i*3].toFixed(3)}, ${sourceXYZ[i*3+1].toFixed(3)}, ${sourceXYZ[i*3+2].toFixed(3)} µm<br>QV：${pointQV[i].toFixed(2)}<br><span class="status">坐标与 ID 直接来自 transcripts.parquet；未生成 Z。</span>`;
  });
  $('transcriptPlayBtn').addEventListener('click',()=>state.playing?pause():play());
  $('transcriptResetBtn').addEventListener('click',reset);
  $('transcriptTimeline').addEventListener('input',event=>{pause();setProgress(+event.target.value/1000,true);});
  $('transcriptGene').addEventListener('change',event=>{state.geneIndex=+event.target.value;updateColors();rebuildEligible();setProgress(state.progress,true);});
  $('transcriptType').addEventListener('change',event=>{state.typeIndex=+event.target.value;updateColors();rebuildEligible();setProgress(state.progress,true);});
  $('transcriptZStretch').addEventListener('input',event=>{state.zStretch=+event.target.value;text('transcriptStretchLabel',`Z 视觉拉伸 ×${state.zStretch}`);updatePositions();});
  $('transcriptFitBtn').addEventListener('click',fit);

  return {
    enter,exit,play,pause,reset,fit,update,setProgress,transcriptScreenPosition,
    getState:()=>({
      active:state.active,loaded:state.loaded,playing:state.playing,progress:state.progress,
      pointCount:manifest?manifest.n_transcripts:0,geneCount:manifest?manifest.n_genes:0,cellCount:manifest?manifest.n_cells:0,
      eligibleCount:eligible.length,visibleCount:state.visibleCount,drawCount:state.drawCount,zCurrent:state.zCurrent,
      zMin:manifest?manifest.z.min_um:0,zMax:manifest?manifest.z.max_um:0,zStretch:state.zStretch,
      geneIndex:state.geneIndex,typeIndex:state.typeIndex,selectedTranscript:state.selectedTranscript,
      groupVisible:group.visible,planeVisible:scanPlane?scanPlane.visible:false,error:state.error,
      volumeSize:geometry&&geometry.boundingBox?geometry.boundingBox.getSize(new THREE.Vector3()).toArray():[],
      readout:$('transcriptReadout').textContent,
    }),
    seek:value=>{pause();setProgress(value,true);},
    selectGene:index=>{$('transcriptGene').value=String(index);$('transcriptGene').dispatchEvent(new Event('change'));},
    selectType:index=>{$('transcriptType').value=String(index);$('transcriptType').dispatchEvent(new Event('change'));},
  };
}
