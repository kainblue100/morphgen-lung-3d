"""Server-side data and Playwright acceptance for multimodal organ integration."""
import asyncio
import gzip
import json
import os
from pathlib import Path
import numpy as np
from playwright.async_api import async_playwright

BASE = os.environ.get('ORGAN_ATLAS_BASE', 'http://127.0.0.1:8878')
DATA = Path(os.environ.get('ORGAN_ATLAS_DATA', '/mnt/storage/bzhang/morphgen/runs/breast_integration/preview/data/breast/integrated'))
OUT = Path(os.environ.get('ORGAN_ATLAS_OUT', '/mnt/storage/bzhang/morphgen/runs/organ_integration/acceptance'))
OUT.mkdir(parents=True, exist_ok=True)
report = {'base': BASE, 'checks': {}, 'console_errors': [], 'page_errors': [], 'http_errors': [], 'failures': []}


def check(name, condition, detail=None):
    report['checks'][name] = {'pass': bool(condition), 'detail': detail}
    if not condition:
        report['failures'].append(name)


def static_checks():
    m = json.loads((DATA / 'manifest.json').read_text())
    check('manifest_schema', m['schema_version'] == 'morphgen-organ-integration-v1', m['schema_version'])
    check('seg_frame_groups', m['mri']['segmentation']['label_frame_counts'] == {'breast': 160, 'fgt': 92, 'tumor': 21}, m['mri']['segmentation'])
    check('source_inventory', len(m['sources']) == 7 and all(s['sha256'] and s['bytes'] > 0 for s in m['sources']), len(m['sources']))
    check('coordinate_match', max(m['roi']['coordinate_match_max_abs_um']) == 0, m['roi']['coordinate_match_max_abs_um'])
    check('expression_semantics', m['roi']['expression']['kind'] == 'deepspatial_reconstructed_prediction' and m['roi']['visium']['kind'] == 'raw_visium_umi', {'cell': m['roi']['expression']['kind'], 'visium': m['roi']['visium']['kind']})
    check('no_false_tre', m['roi']['to_patient']['independent_landmark_tre_um'] is None and m['light_sheet']['to_patient']['independent_landmark_tre_um'] is None, 'cross-specimen TRE remains unverified')
    for key, info in m['mri']['meshes'].items():
        with gzip.open(DATA / info['file'], 'rb') as fh:
            buf = fh.read()
        nv, nf = np.frombuffer(buf, np.uint32, 2)
        verts = np.frombuffer(buf, np.float32, nv * 3, 8)
        faces = np.frombuffer(buf, np.uint32, nf * 3, 8 + nv * 12)
        budget = {'breast': 60000, 'fgt': 40000, 'tumor': 10000}[key]
        check(f'mesh_{key}', nv == info['verts'] and nf == info['faces'] and nf <= budget * 1.2 and np.isfinite(verts).all() and faces.max() < nv, {'nv': int(nv), 'nf': int(nf), 'budget': budget, 'bin': info['display_bin_voxels']})
    with gzip.open(DATA / m['roi']['expression']['data_file'], 'rb') as fh:
        predicted = np.frombuffer(fh.read(), np.float32)
    with gzip.open(DATA / m['roi']['visium']['data_file'], 'rb') as fh:
        umi = np.frombuffer(fh.read(), np.uint16)
    check('matrix_shapes', len(predicted) == m['roi']['n_cells'] * 12 and len(umi) == m['roi']['visium']['n_spots'] * 12, {'predicted': len(predicted), 'umi': len(umi)})
    check('matrix_values', np.isfinite(predicted).all() and predicted.min() >= 0 and umi.min() >= 0, {'predicted_max': float(predicted.max()), 'umi_max': int(umi.max())})
    report['manifest_summary'] = {'cells': m['roi']['n_cells'], 'spots': m['roi']['visium']['n_spots'], 'genes': m['roi']['expression']['genes'], 'mesh_faces': {k: v['faces'] for k, v in m['mri']['meshes'].items()}}


async def shot(page, name):
    await page.evaluate('''() => { if (window.__app?.ready) { __app.renderOnce(); __app.setRenderPaused(true); } }''')
    await page.screenshot(path=str(OUT / f'{name}.png'), full_page=True, timeout=120000)


async def browser_checks():
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox', '--use-angle=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'])
        context = await browser.new_context(viewport={'width': 1024, 'height': 768}, device_scale_factor=1)
        page = await context.new_page(); page.set_default_timeout(120000)
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda err: report['page_errors'].append(str(err)))
        page.on('response', lambda res: report['http_errors'].append({'status': res.status, 'url': res.url}) if res.status >= 400 else None)
        await page.goto(f'{BASE}/breast_organ.html?stride=8', wait_until='domcontentloaded')
        try:
            await page.wait_for_function('window.__app?.ready === true', timeout=120000)
        except Exception:
            failure_state = await page.evaluate('({app:!!window.__app,ready:window.__app?.ready,errs:window.__errs||[],loading:document.getElementById("loadingText")?.textContent})')
            (OUT / 'startup_failure.json').write_text(json.dumps({'state': failure_state, 'console': report['console_errors'], 'page': report['page_errors'], 'http': report['http_errors']}, ensure_ascii=False, indent=2))
            await page.screenshot(path=str(OUT / 'startup_failure.png'), full_page=True)
            raise
        await page.evaluate('__app.setRenderPaused(true)')
        state = await page.evaluate('''() => ({view:__app.currentView,meshes:__app.meshRecs.length,cells:__app.nDisplayedCells,
          predicted:__app.predicted.length,umi:__app.spotUMI.length,cellIds:__app.cellIds.length,spotIds:__app.spotIds.length,
          visible:__app.meshRecs.filter(r=>r.mesh.visible).map(r=>r.key),world:__app.worldRoot.visible,local:__app.localRoot.visible,errs:__errs})''')
        check('organ_initial', state['view'] == 'organ' and state['meshes'] == 7 and state['world'] and not state['local'] and len(state['visible']) == 7 and not state['errs'], state)
        check('browser_matrix_integrity', state['predicted'] == 125545 * 12 and state['umi'] == 16666 * 12 and state['cellIds'] == 125545 and state['spotIds'] == 16666, state)
        geometry = await page.evaluate('''() => __app.meshRecs.map(r=>({key:r.key,itemSize:r.mesh.geometry.attributes.position.itemSize,
          count:r.mesh.geometry.attributes.position.count,expected:r.vertices.length/3,radius:r.mesh.geometry.boundingSphere?.radius}))''')
        check('browser_geometry_integrity', all(g['itemSize'] == 3 and g['count'] == g['expected'] and np.isfinite(g['radius']) for g in geometry), geometry)
        matrix = await page.evaluate('''() => {const expected=__app.manifest.roi.to_patient.matrix_row_major.flat(),e=__app.roiGroup.matrix.elements,
          actual=[0,1,2,3].flatMap(row=>[0,1,2,3].map(column=>e[column*4+row]));
          return {maxAbs:Math.max(...expected.map((v,i)=>Math.abs(v-actual[i])))};}''')
        check('row_major_transform', matrix['maxAbs'] < 1e-6, matrix)
        await shot(page, 'organ_overview_1024')
        await page.set_viewport_size({'width': 1440, 'height': 1000}); await page.wait_for_timeout(500)
        await page.evaluate('__app.setGene("MKI67")')
        gene = await page.evaluate('({gene:__app.activeGene,legend:document.getElementById("legendUnit").textContent})')
        check('organ_predicted_gene', gene['gene'] == 'MKI67' and '预测' in gene['legend'], gene)
        await shot(page, 'organ_mki67_1440')

        await page.evaluate('__app.setView("local")')
        local = await page.evaluate('''() => ({view:__app.currentView,world:__app.worldRoot.visible,local:__app.localRoot.visible,
          cells:__app.roiGroup.children.find(g=>g.type==='Group'&&g.children.some(c=>c.isInstancedMesh))?.visible,
          z:__app.roiGroup.matrix.elements[10],expected:__app.zStretch,visible:__app.meshRecs.filter(r=>r.mesh.visible).map(r=>r.key)})''')
        check('local_coordinate_view', local['view'] == 'local' and not local['world'] and local['local'] and abs(local['z'] - local['expected']) < 1e-6 and set(local['visible']) == {'roi_tissue','roi_vessels','roi_glands'}, local)
        cell_shape = await page.evaluate('''() => {const a=__app,T=a.THREE,rec=a.typeRecs.find(r=>r.sourceIndices.length),m=new T.Matrix4();a.scene.updateMatrixWorld(true);rec.nuc.getMatrixAt(0,m);m.premultiply(rec.nuc.matrixWorld);
          const e=m.elements,lengths=[new T.Vector3(e[0],e[1],e[2]).length(),new T.Vector3(e[4],e[5],e[6]).length(),new T.Vector3(e[8],e[9],e[10]).length()];
          return {lengths,ratio:Math.max(...lengths)/Math.min(...lengths),finite:lengths.every(Number.isFinite)};}''')
        check('local_cells_keep_shape', cell_shape['finite'] and 0 < cell_shape['ratio'] < 5, cell_shape)
        await page.evaluate('__app.setHEOpacity(.55);__app.selectCell(0)')
        selected = await page.evaluate('({selected:__app.selected.globalIndex,bars:document.querySelectorAll("#cellGeneBars .gene-row").length,planes:__app.planeRecs.filter(p=>p.mesh.visible).length,note:document.getElementById("drawerNote").textContent})')
        check('local_cell_clickback', selected['selected'] == 0 and selected['bars'] == 12 and selected['planes'] == 4 and '显示符号' in selected['note'], selected)
        await shot(page, 'local_cell_expression')
        await page.evaluate('__app.setCutaway(true)')
        clipped = await page.evaluate('__app.meshRecs.every(r=>r.mesh.material.clippingPlanes?.length===1)&&__app.typeRecs.every(r=>r.nuc.material.clippingPlanes?.length===1)')
        await page.evaluate('__app.setCellLayerVisible(false)')
        off = await page.evaluate('!__app.cellLayer')
        await page.evaluate('__app.setCellLayerVisible(true);__app.setCutaway(false)')
        restored = await page.evaluate('__app.cellLayer&&__app.meshRecs.every(r=>!r.mesh.material.clippingPlanes?.length)')
        check('local_display_controls', clipped and off and restored, {'clipped': clipped, 'off': off, 'restored': restored})
        await page.evaluate('__app.setHEOpacity(0);__app.setGene("EPCAM")')
        await shot(page, 'local_epcam_1440')

        await page.evaluate('__app.setView("visium")')
        visium = await page.evaluate('''() => ({view:__app.currentView,spots:__app.spotRecs.reduce((n,r)=>n+r.sourceIndices.length,0),
          visible:__app.spotRecs.every(r=>r.mesh.visible),legend:document.getElementById("legendUnit").textContent,
          meshes:__app.meshRecs.filter(r=>r.mesh.visible).length})''')
        check('visium_measured_view', visium['view'] == 'visium' and visium['spots'] == 16666 and visium['visible'] and '原始 UMI' in visium['legend'] and visium['meshes'] == 0, visium)
        await page.evaluate('__app.renderOnce();__app.setRenderPaused(true)')
        point = await page.evaluate('''() => {const app=__app,T=app.THREE,m=new T.Matrix4(),v=new T.Vector3(),rect=app.renderer.domElement.getBoundingClientRect();app.scene.updateMatrixWorld(true);app.camera.updateMatrixWorld(true);for(const rec of app.spotRecs){for(let k=0;k<Math.min(200,rec.sourceIndices.length);k++){rec.mesh.getMatrixAt(k,m);v.setFromMatrixPosition(m).applyMatrix4(rec.mesh.matrixWorld).project(app.camera);const x=rect.left+(v.x+1)*rect.width/2,y=rect.top+(1-v.y)*rect.height/2;if(v.z>-1&&v.z<1&&x>410&&x<1330&&y>150&&y<850)return{x,y};}}return null;}''')
        check('visium_projected_spot_available', point is not None, point)
        if point:
            await page.mouse.click(point['x'], point['y']); await page.wait_for_timeout(700)
        picked = await page.evaluate('''() => ({kind:__app.selected?.kind,index:__app.selected?.globalIndex,bars:document.querySelectorAll('#cellGeneBars .gene-row').length,
          source:__app.selected?__app.spotIds[__app.selected.globalIndex]:null})''')
        check('visium_actual_pointer_pick', picked['kind'] == 'spot' and picked['index'] >= 0 and picked['bars'] == 12 and picked['source'], picked)
        if picked['kind'] == 'spot':
            await page.locator('#showSourceSlice').click()
            source = await page.evaluate('''() => {const expected=__app.spotIds[__app.selected.globalIndex].slice_id,m=new __app.THREE.Matrix4();let visibleSpots=0,wrongSlice=0;
              for(const rec of __app.spotRecs){for(let k=0;k<rec.sourceIndices.length;k++){rec.mesh.getMatrixAt(k,m);const e=m.elements;if(Math.hypot(e[0],e[1],e[2])>1e-10){visibleSpots++;if(__app.spotIds[rec.sourceIndices[k]].slice_id!==expected)wrongSlice++;}}}
              return {isolated:__app.sliceIsolation,visible:__app.planeRecs.filter(p=>p.mesh.visible).map(p=>p.sliceId),opacity:__app.planeRecs[0].material.opacity,
              expected,visibleSpots,wrongSlice};}''')
            check('visium_source_slice', source['isolated'] == source['expected'] and source['visible'] == [source['expected']] and abs(source['opacity'] - .7) < 1e-6, source)
            check('visium_spot_slice_isolation', source['visibleSpots'] > 0 and source['visibleSpots'] < 16666 and source['wrongSlice'] == 0, source)
        await shot(page, 'visium_source_slice')

        await page.evaluate('__app.setView("organ");__app.setHEOpacity(0);__app.setCutaway(false)')
        breast = await page.evaluate('''() => {const rec=__app.meshRecs.find(r=>r.key==='breast');rec.mesh.visible=false;const off=!rec.mesh.visible;rec.mesh.visible=true;return{off,on:rec.mesh.visible};}''')
        check('layer_visibility_restore', breast['off'] and breast['on'], breast)
        for width in (375, 768, 1024, 1440):
            await page.set_viewport_size({'width': width, 'height': 900}); await page.wait_for_timeout(400)
            layout = await page.evaluate('({w:innerWidth,scroll:document.documentElement.scrollWidth,canvas:document.getElementById("c3d").getBoundingClientRect().width,panel:document.getElementById("panel").getBoundingClientRect().width})')
            check(f'responsive_{width}', layout['scroll'] <= width and layout['canvas'] == width and layout['panel'] > 0, layout)
        await page.set_viewport_size({'width': 1440, 'height': 1000}); await page.evaluate('__app.clearGene();__app.resetView()')
        await shot(page, 'organ_final_1440')
        report['performance'] = await page.evaluate('({render:__app.renderer.info.render,memory:__app.renderer.info.memory,devicePixelRatio:__app.renderer.getPixelRatio()})')
        report['final_window_errors'] = await page.evaluate('window.__errs || []')
        check('zero_window_errors', not report['final_window_errors'], report['final_window_errors'])
        check('zero_console_errors', not report['console_errors'], report['console_errors'])
        check('zero_page_errors', not report['page_errors'], report['page_errors'])
        check('zero_http_errors', not report['http_errors'], report['http_errors'])
        await browser.close()


static_checks()
asyncio.run(browser_checks())
report['status'] = 'PASS' if not report['failures'] else 'FAIL'
(OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps({'status': report['status'], 'failures': report['failures'], 'checks': len(report['checks']), 'output': str(OUT)}, ensure_ascii=False, indent=2))
if report['failures']:
    raise SystemExit(2)
