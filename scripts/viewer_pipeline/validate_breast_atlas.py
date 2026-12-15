"""Server-side Playwright acceptance for the MorphGen breast atlas."""
import asyncio
import json
import os
from pathlib import Path
from playwright.async_api import async_playwright

BASE = os.environ.get('BREAST_ATLAS_BASE', 'http://127.0.0.1:8877')
OUT = Path(os.environ.get('BREAST_ATLAS_OUT', '/mnt/storage/bzhang/morphgen/runs/breast_integration/acceptance_full'))
OUT.mkdir(parents=True, exist_ok=True)
report = {'base': BASE, 'checks': {}, 'console_errors': [], 'page_errors': [], 'http_errors': [], 'failures': []}


def check(name, condition, detail=None):
    report['checks'][name] = {'pass': bool(condition), 'detail': detail}
    if not condition:
        report['failures'].append(name)


async def shot(page, name):
    # Stop continuous WebGL draws before capture; otherwise SwiftShader can
    # starve Chromium's screenshot channel with dense instanced specimens.
    await page.evaluate('''() => {
      if (window.__app?.ready) {
        __app.renderOnce();
        __app.setRenderPaused(true);
      }
    }''')
    await page.screenshot(path=str(OUT / f'{name}.png'), full_page=True, timeout=120000)
    # Stay paused between captures. Every later capture explicitly renders the
    # current state once, so controls and data checks remain fully exercised.


async def main():
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox', '--use-angle=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'])
        context = await browser.new_context(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1)
        page = await context.new_page()
        page.set_default_timeout(120000)
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda err: report['page_errors'].append(str(err)))
        page.on('response', lambda res: report['http_errors'].append({'status': res.status, 'url': res.url}) if res.status >= 400 else None)

        # Xenium: data integrity, actual pointer pick, expression and adjacency.
        await page.goto(f'{BASE}/breast.html?case=xenium&stride=4', wait_until='domcontentloaded')
        await page.wait_for_function('window.__app', timeout=60000)
        await page.evaluate('__app.setRenderPaused(true)')
        await page.wait_for_function('window.__app?.ready === true', timeout=180000)
        stats = await page.evaluate('''() => ({n:__app.nCells, displayed:__app.nDisplayed, genes:__app.expressionMeta.n_genes,
          types:__app.typeRecs.length, source:__app.sourceIndex.length, rois:__app.connectivity.rois.length,
          binary:__app.expressionCounts.length, errs:__errs})''')
        check('xenium_integrity', stats['n'] == 286532 and stats['genes'] == 30 and stats['source'] == 286532 and stats['binary'] == 286532 * 30 and stats['types'] == 20 and stats['rois'] == 2 and not stats['errs'], stats)
        await page.evaluate('__app.setGene("MKI67")')
        gene = await page.evaluate('''() => ({gene:__app.activeGene, hidden:document.getElementById('geneLegend').hidden, text:document.getElementById('legendGene').textContent})''')
        check('xenium_gene_overlay', gene['gene'] == 'MKI67' and not gene['hidden'] and gene['text'] == 'MKI67', gene)
        await shot(page, 'xenium_mki67_1440')
        await page.evaluate('__app.clearGene()')
        point = await page.evaluate('''() => {
          const app=__app, THREE=app.THREE, m=new THREE.Matrix4(), v=new THREE.Vector3();
          const rect=app.renderer.domElement.getBoundingClientRect();
          app.root.updateMatrixWorld(true); app.camera.updateMatrixWorld(true);
          for (const rec of app.typeRecs) {
            for (let k=0;k<Math.min(rec.sourceIndices.length,160);k++) {
              rec.nuc.getMatrixAt(k,m); v.setFromMatrixPosition(m).applyMatrix4(rec.nuc.matrixWorld).project(app.camera);
              const x=rect.left+(v.x+1)*rect.width/2, y=rect.top+(1-v.y)*rect.height/2;
              if (v.z>-1&&v.z<1&&x>430&&x<1250&&y>150&&y<850) return {x,y};
            }
          }
          return null;
        }''')
        check('xenium_projected_cell_available', point is not None, point)
        if point:
            await page.mouse.click(point['x'], point['y'])
            await page.wait_for_timeout(800)
        selection = await page.evaluate('''() => ({selected:__app.selectedIndex, hidden:document.getElementById('cellDrawer').hidden,
          bars:document.querySelectorAll('#cellGeneBars .gene-row').length,
          source:__app.selectedIndex>=0?__app.sourceIndex[__app.selectedIndex]:null,
          values:__app.selectedIndex>=0?Array.from(__app.expressionCounts.slice(__app.selectedIndex*30,__app.selectedIndex*30+30)):[]})''')
        check('xenium_actual_pointer_pick', selection['selected'] >= 0 and not selection['hidden'] and selection['bars'] == 30 and selection['source'] and len(selection['values']) == 30, selection)
        await shot(page, 'xenium_cell_expression')
        await page.evaluate('__app.toggleNetwork(true)')
        network = await page.evaluate('''() => ({on:__app.networkVisible, rois:__app.connectivity.rois.map(r=>({nodes:r.n_display_nodes,edges:r.n_display_edges,cells:r.n_cells_roi}))})''')
        check('xenium_adjacency', network['on'] and len(network['rois']) == 2 and all(r['nodes'] <= 1800 and r['edges'] > 0 for r in network['rois']), network)
        await shot(page, 'xenium_connectivity')
        await page.evaluate('__app.toggleNetwork(false)')
        await page.locator('[data-type]').first.uncheck()
        hidden_type = await page.evaluate('__app.typeRecs[0].nuc.visible === false && __app.typeRecs[0].cyt.visible === false')
        await page.locator('#allTypes').click()
        restored_type = await page.evaluate('__app.typeRecs.every(r=>r.nuc.visible&&r.cyt.visible)')
        check('xenium_type_visibility', hidden_type and restored_type, {'hidden': hidden_type, 'restored': restored_type})
        await page.evaluate('__app.setDrugTime(12)')
        drug = await page.evaluate('''() => ({time:__app.drugTime,bars:document.querySelectorAll('#drugGeneBars .gene-row').length,metrics:document.getElementById('drugMetrics').innerText})''')
        check('virtual_cell_timeline', drug['time'] == 12 and drug['bars'] == 33, drug)

        # Responsive viewer: preserve function and avoid horizontal overflow.
        for width in (375, 768, 1024, 1440):
            await page.set_viewport_size({'width': width, 'height': 900})
            await page.wait_for_timeout(600)
            layout = await page.evaluate('''() => ({w:innerWidth,scroll:document.documentElement.scrollWidth,
              panel:document.getElementById('panel').getBoundingClientRect().toJSON(),
              canvas:document.getElementById('c3d').getBoundingClientRect().toJSON()})''')
            check(f'viewer_responsive_{width}', layout['scroll'] <= width and layout['canvas']['width'] == width and layout['panel']['width'] > 0, layout)
            await shot(page, f'xenium_{width}')

        # Independent specimen views.
        for case, stride, expected, meshes in [('ht397', 8, 588479, 3), ('ht206', 2, 125545, 3), ('p29', 1, 28311, 0)]:
            await page.set_viewport_size({'width': 1440, 'height': 1000})
            await page.goto(f'{BASE}/breast.html?case={case}&stride={stride}', wait_until='domcontentloaded')
            await page.wait_for_function('window.__app', timeout=60000)
            await page.evaluate('__app.setRenderPaused(true)')
            await page.wait_for_function('window.__app?.ready === true', timeout=180000)
            state = await page.evaluate('''() => ({caseId:__app.caseId,n:__app.nCells,eligible:__app.nEligible,displayed:__app.nDisplayed,
              meshes:__app.meshRecs.length,synthetic:__app.includeSynthetic,errs:__errs,
              microvesselU31:(() => {const rec=__app.meshRecs.find(r=>r.key==='microvessels'); if(!rec) return null;
                let corrected=0,legacy=0; for(let i=2;i<rec.vertices.length;i+=3){
                  if(Math.abs(rec.vertices[i]-150)<=1.5001) corrected++;
                  if(Math.abs(rec.vertices[i]-155)<=1.5001) legacy++;
                } return {corrected,legacy};})(),
              expressionUnavailable:!document.getElementById('expressionUnavailable').hidden})''')
            check(f'{case}_specimen', state['caseId'] == case and state['eligible'] == expected and state['meshes'] == meshes and not state['synthetic'] and not state['errs'] and state['expressionUnavailable'], state)
            if case == 'ht397':
                check('ht397_measured_default', state['n'] == 2468182 and state['eligible'] == 588479, state)
                check('ht397_microvessel_z_alignment', state['microvesselU31'] and state['microvesselU31']['corrected'] == 116984 and state['microvesselU31']['legacy'] == 0, state['microvesselU31'])
            await shot(page, f'{case}_1440')
            if case == 'ht206':
                organ = await page.evaluate('''() => ({
                  mode:__app.renderMode, cellVisible:__app.cellGroup.visible,
                  tissue:__app.meshRecs.find(r=>r.key==='tissue').mesh.material.opacity,
                  vessels:__app.meshRecs.find(r=>r.key==='vessels').mesh.material.opacity,
                  glands:__app.meshRecs.find(r=>r.key==='glands').mesh.material.opacity,
                  nucleus:__app.typeRecs[0].nuc.material.opacity,
                  cytoplasm:__app.typeRecs[0].cyt.material.opacity,
                  he:__app.planeMats.map(m=>m.opacity),
                  heDisabled:document.getElementById('heOpacity').disabled,
                  cytoDisabled:document.getElementById('cytoOpacity').disabled,
                  meshesVisible:__app.meshRecs.every(r=>r.mesh.visible),
                  badge:document.getElementById('renderModeBadge').textContent})''')
                check('ht206_organ_mode', organ['mode'] == 'organ' and organ['cellVisible'] and abs(organ['tissue'] - .10) < 1e-6 and abs(organ['vessels'] - .97) < 1e-6 and abs(organ['glands'] - .90) < 1e-6 and abs(organ['nucleus'] - .10) < 1e-6 and abs(organ['cytoplasm'] - .018) < 1e-6 and max(organ['he']) == 0 and organ['heDisabled'] and organ['cytoDisabled'] and organ['meshesVisible'] and '非新测量' in organ['badge'], organ)
                await shot(page, 'ht206_organ')
                await page.locator('#cutawayToggle').check()
                cutaway = await page.evaluate('''() => {
                  const materials=[...__app.meshRecs.map(r=>r.mesh.material),...__app.typeRecs.flatMap(r=>[r.nuc.material,r.cyt.material]),...__app.planeMats];
                  return {enabled:__app.cutawayEnabled,checked:document.getElementById('cutawayToggle').checked,
                    local:__app.renderer.localClippingEnabled,materials:materials.length,
                    clipped:materials.filter(m=>m.clippingPlanes&&m.clippingPlanes.length===1).length,
                    plane:__app.clipPlane.normal.toArray(),constant:__app.clipPlane.constant};
                }''')
                check('ht206_organ_cutaway', cutaway['enabled'] and cutaway['checked'] and cutaway['local'] and cutaway['materials'] > 0 and cutaway['clipped'] == cutaway['materials'] and cutaway['plane'] == [-1,0,0], cutaway)
                await shot(page, 'ht206_organ_cutaway')
                await page.locator('#cellLayerToggle').uncheck()
                cells_off = await page.evaluate('!__app.cellGroup.visible && !__app.cellLayerVisible && __app.meshRecs.every(r=>r.mesh.visible)')
                await page.locator('#cellLayerToggle').check()
                cells_on = await page.evaluate('__app.cellGroup.visible && __app.cellLayerVisible')
                check('ht206_organ_cell_layer', cells_off and cells_on, {'off': cells_off, 'on': cells_on})
                await page.locator('#cutawayToggle').uncheck()
                await page.locator('#evidenceMode').click()
                evidence = await page.evaluate('''() => {
                  const materials=[...__app.meshRecs.map(r=>r.mesh.material),...__app.typeRecs.flatMap(r=>[r.nuc.material,r.cyt.material]),...__app.planeMats];
                  return {mode:__app.renderMode,cutaway:__app.cutawayEnabled,cellVisible:__app.cellGroup.visible,
                    tissue:__app.meshRecs.find(r=>r.key==='tissue').mesh.material.opacity,
                    vessels:__app.meshRecs.find(r=>r.key==='vessels').mesh.material.opacity,
                    glands:__app.meshRecs.find(r=>r.key==='glands').mesh.material.opacity,
                    nucleus:__app.typeRecs[0].nuc.material.opacity,cytoplasm:__app.typeRecs[0].cyt.material.opacity,
                    he:__app.planeMats.map(m=>m.opacity),unclipped:materials.every(m=>!m.clippingPlanes||m.clippingPlanes.length===0),
                    sliders:!document.getElementById('heOpacity').disabled&&!document.getElementById('cytoOpacity').disabled,
                    meshesVisible:__app.meshRecs.every(r=>r.mesh.visible)};
                }''')
                check('ht206_evidence_restore', evidence['mode'] == 'evidence' and not evidence['cutaway'] and evidence['cellVisible'] and abs(evidence['tissue'] - .13) < 1e-6 and abs(evidence['vessels'] - .86) < 1e-6 and abs(evidence['glands'] - .55) < 1e-6 and evidence['nucleus'] == 1 and abs(evidence['cytoplasm'] - .22) < 1e-6 and max(evidence['he']) == 0 and evidence['unclipped'] and evidence['sliders'] and evidence['meshesVisible'], evidence)
                await shot(page, 'ht206_evidence')

        await page.goto(f'{BASE}/breast.html?case=ht397&stride=8&synthetic=1', wait_until='domcontentloaded')
        await page.wait_for_function('window.__app', timeout=60000)
        await page.evaluate('__app.setRenderPaused(true)')
        await page.wait_for_function('window.__app?.ready === true', timeout=180000)
        synth = await page.evaluate('({eligible:__app.nEligible,displayed:__app.nDisplayed,on:__app.includeSynthetic,errs:__errs})')
        check('ht397_explicit_synthetic', synth['on'] and synth['eligible'] == 2468182 and not synth['errs'], synth)

        # Method archive and all generated images.
        await page.goto(f'{BASE}/breast_methodology.html', wait_until='domcontentloaded')
        await page.wait_for_function('window.__method?.ready === true', timeout=120000)
        # Lazy figures below the fold must be loaded before both the image
        # assertions and full-page capture; otherwise Chromium can capture
        # while their intrinsic dimensions are still changing the layout.
        await page.evaluate('''async () => {
          document.documentElement.style.scrollBehavior = 'auto';
          for (const image of document.images) {
            image.scrollIntoView({block:'center', behavior:'instant'});
            if (!image.complete) await new Promise(resolve => {
              image.addEventListener('load', resolve, {once:true});
              image.addEventListener('error', resolve, {once:true});
            });
          }
          scrollTo({top:0, behavior:'instant'});
          await new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
        }''')
        await page.wait_for_function("[...document.images].every(i => i.complete && i.naturalWidth > 0)", timeout=120000)
        method = await page.evaluate('''() => ({datasets:__method.datasetRows,types:__method.typeRows,genes:__method.geneRows,
          rois:__method.roiRows,drugs:__method.drugRows,sections:__method.sections,organModalities:__method.organModalityRows,
          images:[...document.images].map(i=>({src:i.src,ok:i.complete&&i.naturalWidth>0})),errs:__errs})''')
        check('method_statistics', method['datasets'] == 4 and method['types'] == 20 and method['genes'] == 30 and method['rois'] == 2 and method['drugs'] == 3 and method['sections'] == 11 and method['organModalities'] == 4 and not method['errs'], method)
        check('method_images', all(i['ok'] for i in method['images']), method['images'])
        for width in (1440, 768, 375):
            await page.set_viewport_size({'width': width, 'height': 1000})
            overflow = await page.evaluate('document.documentElement.scrollWidth <= innerWidth')
            check(f'method_responsive_{width}', overflow, {'width': width})
            await shot(page, f'method_{width}')

        # Atlas entry: both organs are listed; body hover/focus drives the right workspace.
        await page.set_viewport_size({'width': 1440, 'height': 1000})
        await page.goto(f'{BASE}/index.html', wait_until='domcontentloaded')
        await page.wait_for_function('window.__atlasCtl && window.__atlasCtl.visible()', timeout=180000)
        atlas = await page.evaluate('''() => ({breastDisabled:document.getElementById('atlasBreastNav').disabled,
          breastText:document.getElementById('atlasBreastNav').innerText,
          marker:document.querySelector('.atlas-marker-breast').href,
          method:document.getElementById('atlasBreastMethodologyLink').href,
          lungEnabled:!document.getElementById('enterLungBtn').disabled,
          breastEnter:document.getElementById('enterBreastBtn').href,
          models:document.querySelectorAll('[data-model]').length,
          state:__atlasCtl.report()})''')
        check('atlas_breast_entry', not atlas['breastDisabled'] and '可进入' in atlas['breastText'] and atlas['marker'].endswith('/breast_organ.html') and atlas['method'].endswith('/breast_methodology.html') and atlas['lungEnabled'] and atlas['breastEnter'].endswith('/breast_organ.html') and atlas['models'] == 2, atlas)
        check('atlas_default_right_workspace', atlas['state']['activeOrgan'] == 'lung' and atlas['state']['lungDetailVisible'] and not atlas['state']['breastDetailVisible'], atlas['state'])
        await shot(page, 'atlas_breast_entry')
        await page.locator('.atlas-marker-breast').hover(); await page.wait_for_timeout(250)
        breast_hover = await page.evaluate('({state:__atlasCtl.report(),url:location.href})')
        check('atlas_body_breast_hover', breast_hover['state']['activeOrgan'] == 'breast' and breast_hover['state']['breastDetailVisible'] and not breast_hover['state']['lungDetailVisible'] and breast_hover['url'].endswith('/index.html'), breast_hover)
        await shot(page, 'atlas_breast_hover')
        await page.locator('#atlasLungs').hover(); await page.wait_for_timeout(250)
        lung_hover = await page.evaluate('__atlasCtl.report()')
        check('atlas_body_lung_hover', lung_hover['activeOrgan'] == 'lung' and lung_hover['lungDetailVisible'] and not lung_hover['breastDetailVisible'], lung_hover)
        await page.locator('.atlas-marker-breast').focus(); await page.wait_for_timeout(150)
        keyboard_preview = await page.evaluate('__atlasCtl.report()')
        check('atlas_keyboard_preview', keyboard_preview['activeOrgan'] == 'breast' and keyboard_preview['breastDetailVisible'], keyboard_preview)
        for width in (375, 768):
            await page.set_viewport_size({'width': width, 'height': 1000}); await page.wait_for_timeout(350)
            layout = await page.evaluate('''() => ({width:innerWidth,scroll:document.documentElement.scrollWidth,
              models:[...document.querySelectorAll('[data-model]')].map(el=>({visible:el.getBoundingClientRect().width>0,select:el.querySelector('.atlas-model-select').getBoundingClientRect().width>0}))})''')
            check(f'atlas_responsive_{width}', layout['scroll'] <= width and len(layout['models']) == 2 and all(m['visible'] and m['select'] for m in layout['models']), layout)
            await shot(page, f'atlas_responsive_{width}')
        await page.set_viewport_size({'width': 1440, 'height': 1000}); await page.wait_for_timeout(250)
        await page.locator('#atlasBreastNav').click()
        await page.wait_for_url('**/breast_organ.html', timeout=30000)
        check('atlas_breast_navigation', page.url.endswith('/breast_organ.html'), page.url)

        report['final_window_errors'] = await page.evaluate('window.__errs || []')
        check('zero_page_errors', not report['page_errors'], report['page_errors'])
        check('zero_console_errors', not report['console_errors'], report['console_errors'])
        check('zero_http_errors', not report['http_errors'], report['http_errors'])
        await browser.close()
    report['status'] = 'PASS' if not report['failures'] else 'FAIL'
    (OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
    print(json.dumps({'status': report['status'], 'failures': report['failures'], 'checks': len(report['checks']), 'console_errors': report['console_errors'], 'http_errors': report['http_errors'], 'output': str(OUT)}, ensure_ascii=False, indent=2))
    if report['failures']:
        raise SystemExit(2)

asyncio.run(main())
