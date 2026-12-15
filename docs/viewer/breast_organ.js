import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { RoomEnvironment } from 'three/addons/environments/RoomEnvironment.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { RenderPass } from 'three/addons/postprocessing/RenderPass.js';
import { UnrealBloomPass } from 'three/addons/postprocessing/UnrealBloomPass.js';
import { OutputPass } from 'three/addons/postprocessing/OutputPass.js';

const $ = id => document.getElementById(id);
const params = new URLSearchParams(location.search);
const STRIDE = [1, 2, 4, 8].includes(Number(params.get('stride'))) ? Number(params.get('stride')) : 4;
const DATA = './data/breast/integrated/';
const V = 'organ-integration-1';
const format = n => Number(n).toLocaleString('zh-CN');
const PALETTE = ['#d887a5','#6fc3b3','#e0b876','#72a9d2','#ac8bc9','#ca776c','#8abf77','#d497c1','#74b7c7','#b6a171','#9099d0','#c5837c','#7fb79a','#d2a16f'];
const VIEW_COPY = {
  organ: {title:'全乳器官与跨标本架构', note:'Duke MRI 提供全乳、纤维腺体与肿块分割；HT206B1 以均匀缩放、旋转和平移放入肿块，MDA 光片仅以发明仿射提供血管架构。', badges:[['MRI 分割','segmented'],['跨标本放置','cross'],['无独立 TRE','neutral']]},
  local: {title:'HT206B1 局部病理体积', note:'回到 HT206B1 原始注册坐标。细胞类型与表达来自 DeepSpatial 重建；组织、血管和腺体来自 H&E 分割与 SDF 插值。', badges:[['DeepSpatial 重建','inferred'],['H&E 分割','segmented'],['预测表达 ≠ UMI','neutral']]},
  visium: {title:'HT206B1 实测 Visium 回查', note:'四层 spots 使用同病例 H5AD 的注册坐标与原始 UMI。点击 spot 可查看切片 ID、原始行和 12 个基因，并定位对应 H&E 原片。', badges:[['16,666 实测 spots','measured'],['原始 UMI','measured'],['Z 层距待核验','neutral']]}
};

async function fetchJSON(url) { const r = await fetch(url); if (!r.ok) throw new Error(`HTTP ${r.status}: ${url}`); return r.json(); }
async function gunz(url) { const r = await fetch(url); if (!r.ok) throw new Error(`HTTP ${r.status}: ${url}`); return (r.headers.get('Content-Encoding') || '').includes('gzip') ? r.arrayBuffer() : new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer(); }
async function fetchJSONGz(url) { return JSON.parse(new TextDecoder().decode(await gunz(url))); }
function toast(message) { $('toast').textContent = message; $('toast').classList.add('show'); clearTimeout(toast.timer); toast.timer = setTimeout(() => $('toast').classList.remove('show'), 2800); }
function hashRand(n) { const x = Math.sin(n * 127.1 + 311.7) * 43758.5453; return x - Math.floor(x); }
function colorOf(name, i = 0) { let h = 0; for (const c of String(name)) h = (h * 31 + c.charCodeAt(0)) >>> 0; return PALETTE[(h + i) % PALETTE.length]; }
function organicGeometry(detail, amplitude, seed) {
  const g = new THREE.SphereGeometry(1, detail, Math.max(5, detail - 2));
  const p = g.attributes.position;
  for (let i = 0; i < p.count; i++) {
    const x=p.getX(i), y=p.getY(i), z=p.getZ(i);
    const n=Math.sin(x*2.7+seed)*Math.cos(y*3.1+seed*1.7)+.6*Math.sin(y*4.3+z*2.9+seed*2.3)+.4*Math.sin(z*5.1+x*3.7+seed*.9);
    const s=1+amplitude*n/2; p.setXYZ(i,x*s,y*s,z*s);
  }
  g.computeVertexNormals(); return g;
}
function aspectFor(name) {
  if (/Fibroblast/.test(name)) return [.62,.68,2.0];
  if (/Endothelial|Pericyte/.test(name)) return [.68,.72,1.75];
  if (/Basal|myoepithelial/.test(name)) return [.85,.85,1.25];
  return [1,1,1.08];
}
function threeMatrix(record) { return new THREE.Matrix4().set(...record.matrix_row_major.flat()); }

let manifest, currentView = 'organ', zStretch = 80, cellScale = 2.2, activeGene = '', selected = null;
let cellBuffer, cellIds, predicted, spotBuffer, spotIds, spotUMI, cutaway = false, cellLayer = true, renderingPaused = false;
let sliceIsolation = null, nDisplayedCells = 0;
const typeRecs = [], spotRecs = [], meshRecs = [], planeRecs = [], materials = [];
const cellTypeVisible = new Map(), spotTypeVisible = new Map();
const layerState = new Map();
const pointer = new THREE.Vector2(), raycaster = new THREE.Raycaster();
let pointerDown = null;

const renderer = new THREE.WebGLRenderer({canvas:$('c3d'),antialias:true,preserveDrawingBuffer:true,powerPreference:'high-performance'});
renderer.localClippingEnabled = true;
renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 1.65));
renderer.outputColorSpace = THREE.SRGBColorSpace;
renderer.toneMapping = THREE.ACESFilmicToneMapping;
renderer.toneMappingExposure = 1.12;
const scene = new THREE.Scene(); scene.background = new THREE.Color(0x080e15);
const pmrem = new THREE.PMREMGenerator(renderer); scene.environment = pmrem.fromScene(new RoomEnvironment(), .04).texture;
const camera = new THREE.PerspectiveCamera(40, 1, .001, 50);
const controls = new OrbitControls(camera, renderer.domElement); controls.enableDamping=true; controls.dampingFactor=.065; controls.autoRotateSpeed=.55;
scene.add(new THREE.HemisphereLight(0xe4eef0,0x241b23,1.45));
const keyLight=new THREE.DirectionalLight(0xffe7df,2.1);keyLight.position.set(2.8,3.8,4);scene.add(keyLight);
const fillLight=new THREE.DirectionalLight(0x91c8dc,1.0);fillLight.position.set(-3,.2,2);scene.add(fillLight);
const rimLight=new THREE.DirectionalLight(0xd59aab,.7);rimLight.position.set(-1,2.5,-3);scene.add(rimLight);
const composer=new EffectComposer(renderer);composer.addPass(new RenderPass(scene,camera));const bloom=new UnrealBloomPass(new THREE.Vector2(1,1),.12,.18,.88);composer.addPass(bloom);composer.addPass(new OutputPass());
const worldRoot=new THREE.Group(),localRoot=new THREE.Group(),mriGroup=new THREE.Group(),mdaGroup=new THREE.Group(),roiGroup=new THREE.Group();
const roiMeshGroup=new THREE.Group(),cellGroup=new THREE.Group(),spotGroup=new THREE.Group(),heGroup=new THREE.Group();
worldRoot.add(mriGroup,mdaGroup);roiGroup.add(roiMeshGroup,cellGroup,spotGroup,heGroup);scene.add(worldRoot,localRoot);
roiGroup.matrixAutoUpdate=false;mdaGroup.matrixAutoUpdate=false;
const clipPlane=new THREE.Plane(new THREE.Vector3(-1,0,0),.04);
const nucGeo=organicGeometry(7,.07,1.3),cytGeo=organicGeometry(8,.14,4.1),spotGeo=new THREE.SphereGeometry(1,10,6);
const dummy=new THREE.Object3D(),euler=new THREE.Euler(),instanceMatrix=new THREE.Matrix4();
const halo=new THREE.Mesh(new THREE.SphereGeometry(1,12,8),new THREE.MeshBasicMaterial({color:0xffd782,wireframe:true,transparent:true,opacity:.9,depthTest:false}));halo.visible=false;halo.renderOrder=40;roiGroup.add(halo);

function trackMaterial(m) { materials.push(m); return m; }
function meshStyle(key) {
  return {
    breast:{label:'全乳外壳',detail:'MRI SEG',color:'#c49aa3',opacity:.14,rough:.82,evidence:'segmented'},
    fgt:{label:'纤维腺体组织',detail:'MRI SEG',color:'#779c8e',opacity:.40,rough:.77,evidence:'segmented'},
    tumor:{label:'Structural Tumor',detail:'MRI SEG',color:'#a94f64',opacity:.90,rough:.67,evidence:'segmented'},
    mda_vessels:{label:'光片血管架构',detail:'跨标本变形',color:'#a94c58',opacity:.88,rough:.54,evidence:'synthetic'},
    roi_tissue:{label:'HT206 组织实体',detail:'H&E + SDF',color:'#b58d98',opacity:.12,rough:.78,evidence:'segmented'},
    roi_vessels:{label:'HT206 血管 / 管腔',detail:'H&E + SDF',color:'#b35462',opacity:.90,rough:.55,evidence:'segmented'},
    roi_glands:{label:'HT206 腺体 / 导管',detail:'H&E + SDF',color:'#629b88',opacity:.86,rough:.62,evidence:'segmented'}
  }[key];
}
async function loadMesh(key, info, parent, views) {
  const style=meshStyle(key),buffer=await gunz(`${DATA}${info.file}?v=${V}`),header=new Uint32Array(buffer,0,2),nv=header[0],nf=header[1];
  const vertices=new Float32Array(buffer,8,nv*3),faces=new Uint32Array(buffer,8+nv*12,nf*3);
  if (faces.length && faces.reduce((max, value) => Math.max(max, value), 0) >= nv) throw new Error(`${key}: face index out of range`);
  const geometry=new THREE.BufferGeometry();geometry.setAttribute('position',new THREE.BufferAttribute(vertices,3));geometry.setIndex(new THREE.BufferAttribute(faces,1));geometry.computeVertexNormals();geometry.computeBoundingSphere();
  const material=trackMaterial(new THREE.MeshPhysicalMaterial({color:style.color,transparent:true,opacity:style.opacity,roughness:style.rough,metalness:0,clearcoat:.04,clearcoatRoughness:.8,side:THREE.DoubleSide,depthWrite:style.opacity>.55,envMapIntensity:.65}));
  const mesh=new THREE.Mesh(geometry,material);parent.add(mesh);meshRecs.push({key,mesh,info,views,style,vertices,faces});
}
function applyClipping() { for(const m of materials){m.clippingPlanes=cutaway?[clipPlane]:null;m.needsUpdate=true;} }
function updateHE() {
  const opacity=Number($('heOpacity').value);
  for(const rec of planeRecs){rec.mesh.visible=opacity>0&&(sliceIsolation===null||rec.sliceId===sliceIsolation);rec.material.opacity=opacity;}
}
function updateVisibility() {
  worldRoot.visible=currentView==='organ';localRoot.visible=currentView!=='organ';
  for(const rec of meshRecs){rec.mesh.visible=layerState.get(rec.key)!==false&&rec.views.includes(currentView);}
  cellGroup.visible=currentView!=='visium'&&cellLayer;spotGroup.visible=currentView==='visium';
  for(const rec of typeRecs){const on=cellTypeVisible.get(rec.ti)!==false;rec.nuc.visible=rec.cyt.visible=on;}
  for(const rec of spotRecs)rec.mesh.visible=spotTypeVisible.get(rec.ti)!==false;
  document.querySelectorAll('[data-layer]').forEach(input=>{const rec=meshRecs.find(r=>r.key===input.dataset.layer);input.disabled=!rec.views.includes(currentView);});
  $('cellLayerToggle').disabled=currentView==='visium';
  updateHE();updateHalo();
}
function applyDisplayMaterials() {
  for(const rec of typeRecs){rec.nuc.material.opacity=currentView==='organ'?.12:.96;rec.nuc.material.transparent=currentView==='organ';rec.nuc.material.depthWrite=currentView!=='organ';rec.cyt.material.opacity=currentView==='organ'?.018:Number($('cytoOpacity').value);}
  updateVisibility();
}
function applyRoiTransform() {
  if(currentView==='organ'){worldRoot.add(roiGroup);roiGroup.matrix.copy(threeMatrix(manifest.roi.to_patient));}
  else{
    localRoot.add(roiGroup);const min=manifest.roi.bbox.min,max=manifest.roi.bbox.max,cx=(min[0]+max[0])/2,cy=(min[1]+max[1])/2,cz=(min[2]+max[2])/2;
    roiGroup.matrix.makeScale(1,1,zStretch);roiGroup.matrix.setPosition(-cx,-cy,-cz*zStretch);
  }
  roiGroup.matrixWorldNeedsUpdate=true;
}
function resetView() {
  controls.autoRotate=false;$('rotateView').setAttribute('aria-pressed','false');controls.target.set(0,0,0);
  if(currentView==='organ')camera.position.set(1.55,.85,2.15);else camera.position.set(.85,.65,1.35);
  controls.update();
}
function setView(view,moveCamera=true) {
  if(!VIEW_COPY[view])return false;currentView=view;document.body.dataset.view=view;sliceIsolation=null;
  document.querySelectorAll('[data-view]').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.view===view)));
  $('sceneTitle').textContent=VIEW_COPY[view].title;$('viewNote').textContent=VIEW_COPY[view].note;$('sceneBadges').innerHTML=VIEW_COPY[view].badges.map(([t,c])=>`<span class="badge ${c}">${t}</span>`).join('');
  const local=view!=='organ';cellScale=view==='organ'?.8:view==='local'?2.2:1;$('cellSize').value=cellScale;$('cellSizeValue').textContent=cellScale.toFixed(1);$('zStretch').disabled=!local;
  applyRoiTransform();layoutCells();layoutSpots();applyDisplayMaterials();renderTypeList();updateLegend();updateDrawer();
  if(moveCamera)resetView();return true;
}

function expressionColor(value,stat){const t=Math.max(0,Math.min(1,Math.log1p(value)/Math.max(1e-9,stat.p98_log1p_value)));const stops=[[.07,.12,.17],[.12,.49,.55],[.86,.76,.39],[.91,.42,.39]],q=t*3,i=Math.min(2,Math.floor(q)),f=q-i;return new THREE.Color().setRGB(...stops[i].map((v,k)=>v+(stops[i+1][k]-v)*f));}
function applyTypeColors(){for(const rec of typeRecs){const base=new THREE.Color(colorOf(rec.name,rec.ti));for(let k=0;k<rec.sourceIndices.length;k++){rec.nuc.setColorAt(k,base.clone().multiplyScalar(.58));rec.cyt.setColorAt(k,base.clone().lerp(new THREE.Color(0xffffff),.12));}rec.nuc.instanceColor.needsUpdate=rec.cyt.instanceColor.needsUpdate=true;}for(const rec of spotRecs){const base=new THREE.Color(colorOf(rec.name,rec.ti));for(let k=0;k<rec.sourceIndices.length;k++)rec.mesh.setColorAt(k,base);rec.mesh.instanceColor.needsUpdate=true;}}
function setGene(gene){activeGene=gene&&manifest.roi.expression.genes.includes(gene)?gene:'';$('geneSelect').value=activeGene;if(!activeGene){applyTypeColors();updateLegend();return;}const gi=manifest.roi.expression.genes.indexOf(activeGene),G=manifest.roi.expression.genes.length;
  for(const rec of typeRecs){const stat=manifest.roi.expression.gene_stats[activeGene];for(let k=0;k<rec.sourceIndices.length;k++){const color=expressionColor(predicted[rec.sourceIndices[k]*G+gi],stat);rec.nuc.setColorAt(k,color.clone().multiplyScalar(.82));rec.cyt.setColorAt(k,color);}rec.nuc.instanceColor.needsUpdate=rec.cyt.instanceColor.needsUpdate=true;}
  for(const rec of spotRecs){const stat=manifest.roi.visium.gene_stats[activeGene];for(let k=0;k<rec.sourceIndices.length;k++)rec.mesh.setColorAt(k,expressionColor(spotUMI[rec.sourceIndices[k]*G+gi],stat));rec.mesh.instanceColor.needsUpdate=true;}updateLegend();}
function updateLegend(){if(!activeGene){$('geneLegend').hidden=true;return;}const vis=currentView==='visium',stat=(vis?manifest.roi.visium:manifest.roi.expression).gene_stats[activeGene];$('legendGene').textContent=activeGene;$('legendUnit').textContent=vis?'log1p（原始 UMI）':'log1p（重建预测值）';$('legendMax').textContent=stat.p98_log1p_value.toFixed(2);$('geneLegend').hidden=false;$('expressionNote').textContent=vis?'当前着色和点选均为同病例 Visium 原始 UMI，不插补、不平滑。':'当前细胞表达是 DeepSpatial 重建预测值，不是原始 UMI；切到“实测 Visium”可核对原始计数。';}
function compensateZStretch(matrix){if(currentView==='organ')return matrix;const e=matrix.elements;e[2]/=zStretch;e[6]/=zStretch;e[10]/=zStretch;return matrix;}
function layoutCells(){for(const rec of typeRecs){const aspect=rec.aspect;for(let k=0;k<rec.sourceIndices.length;k++){const i=rec.sourceIndices[k],x=cellBuffer[i*6],y=cellBuffer[i*6+1],z=cellBuffer[i*6+2];dummy.position.set(x,y,z);euler.set(hashRand(k*3+rec.ti*131)*6.283,hashRand(k*3+1+rec.ti*131)*6.283,hashRand(k*3+2+rec.ti*131)*6.283);dummy.quaternion.setFromEuler(euler);dummy.scale.set(cellBuffer[i*6+3]*cellScale*aspect[0],cellBuffer[i*6+3]*cellScale*aspect[1],cellBuffer[i*6+3]*cellScale*aspect[2]);dummy.updateMatrix();rec.nuc.setMatrixAt(k,compensateZStretch(dummy.matrix));dummy.scale.set(cellBuffer[i*6+4]*cellScale*aspect[0],cellBuffer[i*6+4]*cellScale*aspect[1],cellBuffer[i*6+4]*cellScale*aspect[2]);dummy.updateMatrix();rec.cyt.setMatrixAt(k,compensateZStretch(dummy.matrix));}rec.nuc.instanceMatrix.needsUpdate=rec.cyt.instanceMatrix.needsUpdate=true;rec.nuc.computeBoundingSphere();rec.cyt.computeBoundingSphere();}updateHalo();}
function layoutSpots(){for(const rec of spotRecs){for(let k=0;k<rec.sourceIndices.length;k++){const source=rec.sourceIndices[k];dummy.position.set(spotBuffer[source*6],spotBuffer[source*6+1],spotBuffer[source*6+2]);dummy.quaternion.identity();const r=spotBuffer[source*6+3],isolated=sliceIsolation!==null&&spotIds[source].slice_id!==sliceIsolation;dummy.scale.set(isolated?0:r,isolated?0:r,isolated?0:2.2);dummy.updateMatrix();rec.mesh.setMatrixAt(k,compensateZStretch(dummy.matrix));}rec.mesh.instanceMatrix.needsUpdate=true;rec.mesh.computeBoundingSphere();}updateHalo();}
function updateHalo(){if(!selected||!selected.rec){halo.visible=false;return;}const rec=selected.rec,mesh=selected.kind==='spot'?rec.mesh:rec.nuc;if((selected.kind==='spot')!==(currentView==='visium')){halo.visible=false;return;}mesh.getMatrixAt(selected.instanceId,instanceMatrix);instanceMatrix.decompose(halo.position,halo.quaternion,halo.scale);halo.scale.multiplyScalar(1.55);halo.visible=true;}
function geneRows(values,stats,integer){const G=manifest.roi.expression.genes;return G.map((gene,i)=>{const raw=Number(values[i])||0,width=Math.min(100,Math.log1p(Math.max(0,raw))/Math.max(1e-9,stats[gene].p98_log1p_value)*100),display=integer?String(raw):raw.toFixed(3);return `<div class="gene-row"><span class="gene-name">${gene}</span><span class="gene-track"><span class="gene-fill" style="width:${width.toFixed(2)}%"></span></span><span class="gene-value">${display}</span></div>`;}).join('');}
function selectCell(index,rec=null,instanceId=null){if(index<0||index>=manifest.roi.n_cells)return false;if(!rec){rec=typeRecs.find(r=>r.sourceIndices.includes(index));if(rec)instanceId=rec.sourceIndices.indexOf(index);}selected={kind:'cell',globalIndex:index,rec,instanceId};if(!rec){halo.position.set(cellBuffer[index*6],cellBuffer[index*6+1],cellBuffer[index*6+2]);halo.visible=false;}else updateHalo();updateDrawer();return true;}
function selectSpot(index,rec=null,instanceId=null){if(index<0||index>=manifest.roi.visium.n_spots)return false;if(!rec){rec=spotRecs.find(r=>r.sourceIndices.includes(index));if(!rec)return false;instanceId=rec.sourceIndices.indexOf(index);}selected={kind:'spot',globalIndex:index,rec,instanceId};updateHalo();updateDrawer();return true;}
function updateDrawer(){if(!selected){$('cellDrawer').hidden=true;return;}const G=manifest.roi.expression.genes.length,i=selected.globalIndex,spot=selected.kind==='spot';$('cellDrawer').hidden=false;$('drawerKicker').textContent=spot?'MEASURED VISIUM SPOT':'DEEPSPATIAL RECONSTRUCTED CELL';$('drawerTitle').textContent=spot?'实测 spot 表达图谱':'重建细胞表达图谱';$('showSourceSlice').disabled=!spot;
  if(spot){const source=spotIds[i],slice=manifest.roi.visium.slices[source.slice_id],values=Array.from(spotUMI.slice(i*G,i*G+G));$('cellMeta').innerHTML=`<div><small>主导细胞类别</small><b>${manifest.roi.visium.types[spotBuffer[i*6+5]|0]}</b></div><div><small>切片 / 原始行</small><b>${source.slice_id} / ${source.source_row}</b></div><div><small>spot_id</small><b>${source.spot_id}</b></div><div><small>清单 Z</small><b>${slice.z_um.join(' / ')} µm</b></div><div><small>注册坐标 X / Y</small><b>${spotBuffer[i*6].toFixed(2)} / ${spotBuffer[i*6+1].toFixed(2)} µm</b></div><div><small>表达语义</small><b>12 基因原始 UMI</b></div>`;$('cellGeneBars').innerHTML=geneRows(values,manifest.roi.visium.gene_stats,true);$('drawerNote').textContent='spot 直径 55 µm；主导类别是来源标签，不代表单细胞分割。可定位同一切片的 H&E 原片。';}
  else{const values=Array.from(predicted.slice(i*G,i*G+G));$('cellMeta').innerHTML=`<div><small>重建细胞类型</small><b>${manifest.roi.types[cellBuffer[i*6+5]|0]}</b></div><div><small>原始全局行</small><b>${i}</b></div><div><small>cell_id</small><b>${cellIds[i]}</b></div><div><small>注册 Z</small><b>${cellBuffer[i*6+2].toFixed(4)} µm</b></div><div><small>注册坐标 X / Y</small><b>${cellBuffer[i*6].toFixed(2)} / ${cellBuffer[i*6+1].toFixed(2)} µm</b></div><div><small>表达语义</small><b>DeepSpatial 预测，非 UMI</b></div>`;$('cellGeneBars').innerHTML=geneRows(values,manifest.roi.expression.gene_stats,false);$('drawerNote').textContent='坐标与现有 HT206B1 细胞资产逐行一致；细胞核与胞质仅为显示符号。';}}
function focusSelected(){if(!selected)return;roiGroup.updateWorldMatrix(true,true);const target=roiGroup.localToWorld(halo.position.clone()),direction=new THREE.Vector3(.65,.42,1).normalize();controls.target.copy(target);camera.position.copy(target).addScaledVector(direction,currentView==='organ'?.10:.07);controls.update();}
function showSourceSlice(){if(!selected||selected.kind!=='spot')return;sliceIsolation=spotIds[selected.globalIndex].slice_id;$('heOpacity').value=.7;$('heValue').textContent='0.70';updateHE();layoutSpots();roiGroup.updateWorldMatrix(true,true);const target=roiGroup.localToWorld(halo.position.clone()),direction=new THREE.Vector3(.06,.10,1).normalize();controls.target.copy(target);camera.position.copy(target).addScaledVector(direction,.30);controls.update();toast(`仅显示第 ${sliceIsolation} 层 H&E 原片与对应 spots`);}
function renderTypeList(){const vis=currentView==='visium',types=vis?manifest.roi.visium.types:manifest.roi.types,counts=vis?manifest.roi.visium.types.map((_,ti)=>spotRecs.find(r=>r.ti===ti)?.sourceIndices.length||0):manifest.roi.types.map((_,ti)=>typeRecs.find(r=>r.ti===ti)?.sourceIndices.length||0);$('typeList').innerHTML=types.map((name,ti)=>`<label class="type-item"><input type="checkbox" data-${vis?'spot':'cell'}-type="${ti}" checked><span class="swatch" style="background:${colorOf(name,ti)}"></span><span>${name.replaceAll('_',' ')}</span><span class="count">${format(counts[ti])}</span></label>`).join('');document.querySelectorAll('[data-cell-type]').forEach(input=>{input.checked=cellTypeVisible.get(Number(input.dataset.cellType))!==false;input.addEventListener('change',()=>{cellTypeVisible.set(Number(input.dataset.cellType),input.checked);updateVisibility();});});document.querySelectorAll('[data-spot-type]').forEach(input=>{input.checked=spotTypeVisible.get(Number(input.dataset.spotType))!==false;input.addEventListener('change',()=>{spotTypeVisible.set(Number(input.dataset.spotType),input.checked);updateVisibility();});});}
function renderLayers(){$('meshList').innerHTML=meshRecs.map(rec=>`<label class="mesh-item"><input type="checkbox" data-layer="${rec.key}" checked><span class="swatch" style="background:${rec.style.color}"></span><span>${rec.style.label}</span><small class="evidence-${rec.style.evidence}">${rec.style.detail}</small></label>`).join('');document.querySelectorAll('[data-layer]').forEach(input=>{const key=input.dataset.layer;input.checked=layerState.get(key)!==false;input.addEventListener('change',()=>{layerState.set(key,input.checked);updateVisibility();});});}

async function buildCells(){cellBuffer=new Float32Array(await gunz(`${DATA}${manifest.roi.cell_file}?v=${V}`));if(cellBuffer.length!==manifest.roi.n_cells*6)throw new Error('细胞二进制长度不符');const byType=manifest.roi.types.map(()=>[]);for(let i=0;i<cellBuffer.length/6;i++)byType[cellBuffer[i*6+5]|0].push(i);for(const [ti,name] of manifest.roi.types.entries()){const indices=byType[ti].filter((_,k)=>k%STRIDE===0);if(!indices.length)continue;const count=indices.length,nuc=new THREE.InstancedMesh(nucGeo,trackMaterial(new THREE.MeshStandardMaterial({color:0xffffff,roughness:.5,metalness:0})),count),cyt=new THREE.InstancedMesh(cytGeo,trackMaterial(new THREE.MeshStandardMaterial({color:0xffffff,transparent:true,opacity:.2,roughness:.3,depthWrite:false})),count),rec={ti,name,nuc,cyt,sourceIndices:Uint32Array.from(indices),aspect:aspectFor(name)};nuc.userData={kind:'cell',typeRec:rec};cellGroup.add(cyt,nuc);typeRecs.push(rec);cellTypeVisible.set(ti,true);nDisplayedCells+=count;}
  predicted=new Float32Array(await gunz(`${DATA}${manifest.roi.expression.data_file}?v=${V}`));cellIds=await fetchJSONGz(`${DATA}${manifest.roi.expression.cell_index_file}?v=${V}`);if(predicted.length!==manifest.roi.n_cells*manifest.roi.expression.n_genes||cellIds.length!==manifest.roi.n_cells)throw new Error('预测表达或细胞索引长度不符');}
async function buildSpots(){spotBuffer=new Float32Array(await gunz(`${DATA}${manifest.roi.visium.spot_file}?v=${V}`));spotUMI=new Uint16Array(await gunz(`${DATA}${manifest.roi.visium.data_file}?v=${V}`));spotIds=await fetchJSONGz(`${DATA}${manifest.roi.visium.spot_index_file}?v=${V}`);const n=manifest.roi.visium.n_spots,G=manifest.roi.expression.genes.length;if(spotBuffer.length!==n*6||spotUMI.length!==n*G||spotIds.length!==n)throw new Error('Visium spots、UMI 或索引长度不符');const byType=manifest.roi.visium.types.map(()=>[]);for(let i=0;i<n;i++)byType[spotBuffer[i*6+5]|0].push(i);for(const [ti,name] of manifest.roi.visium.types.entries()){const indices=byType[ti];if(!indices.length)continue;const mesh=new THREE.InstancedMesh(spotGeo,trackMaterial(new THREE.MeshStandardMaterial({color:0xffffff,roughness:.52,transparent:true,opacity:.94,depthWrite:true})),indices.length),rec={ti,name,mesh,sourceIndices:Uint32Array.from(indices)};indices.forEach((source,k)=>{dummy.position.set(spotBuffer[source*6],spotBuffer[source*6+1],spotBuffer[source*6+2]);dummy.quaternion.identity();const r=spotBuffer[source*6+3];dummy.scale.set(r,r,2.2);dummy.updateMatrix();mesh.setMatrixAt(k,dummy.matrix);});mesh.instanceMatrix.needsUpdate=true;mesh.userData={kind:'spot',typeRec:rec};spotGroup.add(mesh);spotRecs.push(rec);spotTypeVisible.set(ti,true);}}
async function buildHE(){const loader=new THREE.TextureLoader();for(const [sliceId,s] of manifest.roi.slices.entries()){const texture=await loader.loadAsync(`${DATA}${s.tex}?v=${V}`);texture.colorSpace=THREE.SRGBColorSpace;const material=trackMaterial(new THREE.MeshBasicMaterial({map:texture,transparent:true,opacity:0,side:THREE.DoubleSide,depthWrite:false})),w=manifest.roi.slide_um[0],h=manifest.roi.slide_um[1],mesh=new THREE.Mesh(new THREE.PlaneGeometry(w,h),material);mesh.position.set(w/2,h/2,s.z_um);heGroup.add(mesh);planeRecs.push({mesh,material,sliceId});}}
function resize(){const top=innerWidth<=560?60:68,w=innerWidth,h=innerHeight-top;renderer.setSize(w,h);composer.setSize(w,h);composer.setPixelRatio(renderer.getPixelRatio());camera.aspect=w/Math.max(1,h);camera.updateProjectionMatrix();}
function renderOnce(){composer.render();}
function animate(){requestAnimationFrame(animate);if(renderingPaused)return;controls.update();renderOnce();}

async function init(){
  manifest=await fetchJSON(`${DATA}manifest.json?v=${V}`);$('datasetTitle').textContent='Duke 001 × HT206B1 × MDA';$('datasetDescription').textContent='可复用四适配器管线：DICOM SEG、DeepSpatial、Visium 与光片网格。每层保留来源、坐标、证据级别和正逆变换。';$('datasetStats').innerHTML=`<div><b>${manifest.mri.segmentation.number_of_frames}</b><small>DICOM SEG 帧</small></div><div><b>${format(manifest.roi.n_cells)}</b><small>重建细胞</small></div><div><b>${format(manifest.roi.visium.n_spots)}</b><small>实测 spots</small></div>`;
  const min=manifest.mri.bbox.min,max=manifest.mri.bbox.max,center=min.map((v,i)=>(v+max[i])/2),size=Math.max(...max.map((v,i)=>v-min[i]));worldRoot.scale.setScalar(1/size);worldRoot.position.set(-center[0]/size,-center[1]/size,-center[2]/size);const localW=manifest.roi.bbox.max[0]-manifest.roi.bbox.min[0];localRoot.scale.setScalar(1/localW);
  for(const key of ['breast','fgt','tumor']){layerState.set(key,true);await loadMesh(key,manifest.mri.meshes[key],mriGroup,['organ']);}
  layerState.set('mda_vessels',true);await loadMesh('mda_vessels',manifest.light_sheet,mdaGroup,['organ']);mdaGroup.matrix.copy(threeMatrix(manifest.light_sheet.to_patient));
  for(const key of ['tissue','vessels','glands']){const id=`roi_${key}`;layerState.set(id,true);await loadMesh(id,manifest.roi.meshes[key],roiMeshGroup,['organ','local']);}
  $('loadingText').textContent='构建 DeepSpatial 细胞与预测表达…';await buildCells();$('loadingText').textContent='核对四层 Visium 原始 UMI…';await buildSpots();await buildHE();applyTypeColors();layoutCells();renderLayers();
  $('geneSelect').innerHTML+=manifest.roi.expression.genes.map(g=>`<option value="${g}">${g}</option>`).join('');const rt=manifest.roi.to_patient,lt=manifest.light_sheet.to_patient;$('transformSummary').innerHTML=`<div><b>HT206B1 → MRI 患者坐标</b><span>${rt.type}；uniform scale=${rt.uniform_scale.toFixed(4)}；独立 TRE=未验证。均匀缩放+旋转+平移，不把局部厚度拉成整个肿块。</span></div><div><b>MDA_lung2 → MRI 纤维腺体区域</b><span>${lt.type}；axis scale=${lt.axis_scale.map(x=>x.toFixed(3)).join(' / ')}；发明仿射，不代表真实乳腺供血。</span></div><div><b>源坐标回查</b><span>细胞最大逐行坐标差 ${manifest.roi.coordinate_match_max_abs_um.join(' / ')} µm；Visium 使用 slice_id + source_row + spot_id。</span></div>`;
  $('strideSelect').value=String(STRIDE);setView(params.get('view')||'organ');applyClipping();resize();$('loading').hidden=true;window.__app.ready=true;
}

document.querySelectorAll('[data-view]').forEach(b=>b.addEventListener('click',()=>setView(b.dataset.view)));
document.querySelectorAll('[data-collapse]').forEach(button=>button.addEventListener('click',()=>{const body=$(button.dataset.collapse),collapsed=body.classList.toggle('collapsed');button.setAttribute('aria-expanded',String(!collapsed));button.lastElementChild.textContent=collapsed?'+':'−';}));
$('panelToggle').addEventListener('click',()=>{const hidden=document.body.classList.toggle('panel-hidden');$('panelToggle').setAttribute('aria-pressed',String(!hidden));});
$('zStretch').addEventListener('input',e=>{zStretch=Number(e.target.value);$('zValue').textContent=e.target.value;applyRoiTransform();layoutCells();layoutSpots();});
$('heOpacity').addEventListener('input',e=>{$('heValue').textContent=Number(e.target.value).toFixed(2);sliceIsolation=null;updateHE();layoutSpots();});
$('cytoOpacity').addEventListener('input',e=>{$('cytoValue').textContent=Number(e.target.value).toFixed(2);applyDisplayMaterials();});
$('cellSize').addEventListener('input',e=>{cellScale=Number(e.target.value);$('cellSizeValue').textContent=cellScale.toFixed(1);layoutCells();});
$('cellLayerToggle').addEventListener('change',e=>{cellLayer=e.target.checked;updateVisibility();});
$('cutawayToggle').addEventListener('change',e=>{cutaway=e.target.checked;applyClipping();});
$('strideSelect').addEventListener('change',e=>{const p=new URLSearchParams(location.search);p.set('stride',e.target.value);location.search=p;});
$('resetView').addEventListener('click',resetView);$('rotateView').addEventListener('click',e=>{controls.autoRotate=!controls.autoRotate;e.target.setAttribute('aria-pressed',String(controls.autoRotate));});
$('geneSelect').addEventListener('change',e=>setGene(e.target.value));$('clearGene').addEventListener('click',()=>setGene(''));$('pickHint').addEventListener('click',()=>toast(currentView==='visium'?'点击一个 spot 查看原始 UMI，并可定位其 H&E 原片。':'点击细胞核查看该重建细胞的 12 基因预测表达；原始 UMI 请切到实测 Visium。'));
$('allLayers').addEventListener('click',()=>{for(const key of layerState.keys())layerState.set(key,true);document.querySelectorAll('[data-layer]').forEach(i=>i.checked=true);updateVisibility();});
$('resetLayers').addEventListener('click',()=>{for(const key of layerState.keys())layerState.set(key,true);document.querySelectorAll('[data-layer]').forEach(i=>i.checked=true);for(const rec of typeRecs)cellTypeVisible.set(rec.ti,true);for(const rec of spotRecs)spotTypeVisible.set(rec.ti,true);renderTypeList();updateVisibility();});
$('closeDrawer').addEventListener('click',()=>{selected=null;halo.visible=false;$('cellDrawer').hidden=true;});$('focusCell').addEventListener('click',focusSelected);$('showSourceSlice').addEventListener('click',showSourceSlice);
renderer.domElement.addEventListener('pointerdown',e=>{pointerDown=[e.clientX,e.clientY];});renderer.domElement.addEventListener('pointerup',e=>{if(!pointerDown||Math.hypot(e.clientX-pointerDown[0],e.clientY-pointerDown[1])>5)return;const rect=renderer.domElement.getBoundingClientRect();pointer.set((e.clientX-rect.left)/rect.width*2-1,-(e.clientY-rect.top)/rect.height*2+1);raycaster.setFromCamera(pointer,camera);const objects=currentView==='visium'?spotRecs.filter(r=>r.mesh.visible).map(r=>r.mesh):typeRecs.filter(r=>r.nuc.visible&&cellGroup.visible).map(r=>r.nuc),hit=raycaster.intersectObjects(objects,false)[0];if(hit&&Number.isInteger(hit.instanceId)){const rec=hit.object.userData.typeRec,index=rec.sourceIndices[hit.instanceId];currentView==='visium'?selectSpot(index,rec,hit.instanceId):selectCell(index,rec,hit.instanceId);}});
addEventListener('resize',resize);
window.__app={ready:false,renderer,scene,camera,controls,worldRoot,localRoot,roiGroup,mdaGroup,THREE,meshRecs,typeRecs,spotRecs,planeRecs,
  get manifest(){return manifest;},get currentView(){return currentView;},get nDisplayedCells(){return nDisplayedCells;},get cellBuffer(){return cellBuffer;},get predicted(){return predicted;},get spotUMI(){return spotUMI;},get cellIds(){return cellIds;},get spotIds(){return spotIds;},get activeGene(){return activeGene;},get selected(){return selected;},get cutaway(){return cutaway;},get cellLayer(){return cellLayer;},get sliceIsolation(){return sliceIsolation;},get zStretch(){return zStretch;},
  setView,setGene,clearGene:()=>setGene(''),selectCell,selectSpot,resetView,renderOnce,setRenderPaused:v=>{renderingPaused=Boolean(v);},setCutaway:v=>{cutaway=Boolean(v);$('cutawayToggle').checked=cutaway;applyClipping();},setCellLayerVisible:v=>{cellLayer=Boolean(v);$('cellLayerToggle').checked=cellLayer;updateVisibility();},setHEOpacity:v=>{$('heOpacity').value=v;$('heValue').textContent=Number(v).toFixed(2);updateHE();},showSourceSlice};
animate();try{await init();}catch(error){console.error(error);$('loadingText').textContent=`载入失败：${error.message}`;$('loading').classList.add('error');__errs.push(String(error.stack||error));}
