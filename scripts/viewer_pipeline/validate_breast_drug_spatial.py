"""Server-side acceptance for breast same-slice adjacency and MDA drug timeline."""
import asyncio
import gzip
import json
import os
from pathlib import Path

import numpy as np
from playwright.async_api import async_playwright

BASE = os.environ.get('BREAST_ACCEPT_BASE', 'http://127.0.0.1:8879')
ROOT = Path(os.environ.get('BREAST_ACCEPT_DATA', '/mnt/storage/bzhang/morphgen/runs/breast_integration/preview'))
OUT = Path(os.environ.get('BREAST_ACCEPT_OUT', '/mnt/storage/bzhang/morphgen/runs/organ_integration/acceptance_drug_spatial'))
OUT.mkdir(parents=True, exist_ok=True)
report = {'base': BASE, 'checks': {}, 'failures': [], 'console_errors': [], 'page_errors': [], 'http_errors': []}


def check(name, condition, detail=None):
    report['checks'][name] = {'pass': bool(condition), 'detail': detail}
    if not condition:
        report['failures'].append(name)


def static_checks():
    data = ROOT / 'data/breast/integrated'
    ledger = json.loads((data / 'ht206_connectivity.json').read_text())
    manifest = json.loads((data / 'manifest.json').read_text())
    with gzip.open(data / manifest['roi']['cell_file'], 'rb') as handle:
        cells = np.frombuffer(handle.read(), np.float32).reshape(-1, 6)
    levels = np.asarray([s['z_um'] for s in manifest['roi']['slices']])
    check('adjacency_schema', ledger['schema_version'] == 'breast-ht206-slice-adjacency-1.0' and ledger['specimen_id'] == 'HT206B1', ledger['schema_version'])
    check('adjacency_slice_tolerance', ledger['slice_z_tolerance_um'] == 1.0, ledger['slice_z_tolerance_um'])
    for record in ledger['slices']:
        sid = record['slice_id']
        nodes = np.asarray(record['nodes'], dtype=np.int32)
        edges = np.asarray(record['edges'], dtype=np.int32)
        nearest = np.abs(cells[nodes, 2, None] - levels[None, :]).argmin(axis=1)
        residual = np.abs(cells[nodes, 2] - levels[nearest])
        check(f'slice_{sid}_node_provenance', len(nodes) == record['n_display_nodes'] and np.all(nearest == sid) and residual.max(initial=0) <= 1.0, {'nodes': len(nodes), 'max_residual': float(residual.max(initial=0))})
        check(f'slice_{sid}_edge_integrity', len(edges) == record['n_display_edges'] and np.all(edges >= 0) and np.all(edges < len(nodes)) and np.all(edges[:, 0] != edges[:, 1]), {'edges': len(edges)})
        check(f'slice_{sid}_anchor_honesty', record['anchor_type'] == 'Proliferating' or record['n_tumour_cells_roi'] > 0, record['anchor_type'])
    demo = json.loads((ROOT / 'data/hybrid/dynamics/mda_demo.json').read_text())
    check('drug_same_specimen_route', demo['specimen'] == 'MDA_lung2' and demo['delivery_enabled'] and demo['verification']['route_all_voxels_inside_c3_mask'] and demo['verification']['diffusion_all_voxels_inside_target_mask'], demo['verification'])
    check('drug_unverified_flow_label', demo['verification']['independent_perfusion_validation'] == 'unverified' and demo['verification']['flow_direction_validation'] == 'unverified' and '示意路径' in demo['route_status'], demo['route_status'])


async def main():
    static_checks()
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox', '--use-angle=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'])
        page = await browser.new_page(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1)
        page.set_default_timeout(120000)
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda err: report['page_errors'].append(str(err)))
        page.on('response', lambda res: report['http_errors'].append({'status': res.status, 'url': res.url}) if res.status >= 400 else None)
        await page.goto(f'{BASE}/breast_organ.html?stride=8', wait_until='domcontentloaded')
        await page.wait_for_function('window.__app?.ready && window.__breastDrug?.ready() && window.__organSpatial?.report().ready', timeout=120000)
        await page.evaluate('__app.setRenderPaused(true)')

        async def drug_report():
            return await page.evaluate('__breastDrug.report()')

        async def set_t(value):
            return await page.evaluate('value => __breastDrug.setT(value)', value)

        async def shot(name):
            await page.evaluate('__app.renderOnce()')
            await page.screenshot(path=str(OUT / f'{name}.png'), full_page=True, timeout=120000)

        initial = await drug_report()
        check('drug_initial_no_tracer', initial['ready'] and not initial['active'] and not initial['tracerVisible'] and not initial['overlayVisible'], initial)
        await page.locator('[data-collapse="drugBody"]').click()
        await set_t(0)
        t0 = await drug_report(); baseline = t0['nonTarget']
        check('drug_t0_no_early_response', t0['active'] and t0['targetVisible'] and t0['tracerVisible'] and not t0['arrived'] and t0['volumeRelative'] == 1 and not t0['hasLinkedSim'], t0)
        await shot('drug_0s')
        t2 = await set_t(2)
        check('drug_t2_before_arrival', not t2['arrived'] and t2['firstSignal'] is None and t2['volumeRelative'] == 1 and t2['targetGeometryHash'] == t2['baseGeometryHash'], t2)
        await shot('drug_2s')
        t4 = await set_t(4)
        check('drug_t4_arrival_before_signal', t4['arrived'] and t4['firstSignal'] is not None and t4['firstSignal'] >= t4['arrivalThreshold'] and t4['hasLinkedSim'], t4)
        check('drug_t4_non_target_unchanged', t4['nonTarget'] == baseline, {'before': baseline, 'after': t4['nonTarget']})
        await shot('drug_4s')
        t6 = await set_t(6)
        check('drug_t6_local_response_clock', t6['arrived'] and t6['simTimeHours'] > 0 and t6['nonTarget'] == baseline, t6)
        await shot('drug_6s')
        jumped = await set_t(0); jumped = await set_t(6)
        event_types = [event['type'] for event in jumped['events']]
        check('drug_jump_frame_threshold', 'arrival_threshold_crossed' in event_types and 'response_started' in event_types and jumped['arrived'], jumped['events'])
        await page.evaluate("__breastDrug.setHours(24)")
        day1 = await drug_report()
        check('drug_timeline_seek_24h', abs(day1['simTimeHours'] - 24) < 1e-6 and abs(day1['sliderHours'] - 24) < 1e-6 and not day1['autoPlaying'], day1)
        await shot('drug_day1')
        await page.locator('#breastSimPlayBtn').click(); await page.wait_for_timeout(350)
        playing = await drug_report()
        await page.locator('#breastSimPlayBtn').click(); paused1 = await drug_report(); await page.wait_for_timeout(250); paused2 = await drug_report()
        check('drug_play_pause', playing['autoPlaying'] and not paused1['autoPlaying'] and abs(paused2['t'] - paused1['t']) < 1e-6, {'playing': playing['autoPlaying'], 't1': paused1['t'], 't2': paused2['t']})
        await page.locator('#breastDrugReset').click(); reset = await drug_report()
        check('drug_reset_restores_scene', all(reset['reset'].values()), reset['reset'])
        check('drug_reset_no_tracer', not reset['active'] and not reset['tracerVisible'] and not reset['overlayVisible'] and reset['targetGeometryHash'] == reset['baseGeometryHash'], reset)

        await page.locator('#breastDrugSelect').select_option('gemcitabine')
        no_pk = await set_t(6)
        check('drug_missing_pk_blocks_response', no_pk['arrived'] and not no_pk['hasLinkedSim'] and no_pk['linkedError'] and no_pk['volumeRelative'] == 1 and no_pk['targetGeometryHash'] == no_pk['baseGeometryHash'], no_pk)
        await page.locator('#breastDrugReset').click(); await page.locator('#breastDrugSelect').select_option('doxorubicin')

        await page.locator('[data-collapse="networkBody"]').click()
        await page.locator('#networkToggle').click()
        spatial3 = await page.evaluate('__organSpatial.report()')
        check('spatial_same_slice_graph', spatial3['active'] and spatial3['view'] == 'local' and spatial3['graphVisible'] and spatial3['slice'] == 3 and spatial3['crossSliceEdges'] == 0 and spatial3['maxResidual'] <= 1, spatial3)
        check('spatial_he_link', spatial3['heSlices'] == [3], spatial3['heSlices'])
        await shot('spatial_slice3')
        await page.locator('#networkSlice').select_option('2')
        spatial2 = await page.evaluate('__organSpatial.report()')
        check('spatial_slice_switch', spatial2['slice'] == 2 and spatial2['graphVisible'] and spatial2['heSlices'] == [2] and spatial2['crossSliceEdges'] == 0, spatial2)
        await page.locator('#networkSlice').select_option('1')
        spatial1 = await page.evaluate('__organSpatial.report()')
        check('spatial_non_tumour_anchor_label', spatial1['anchor'] == 'Proliferating' and '非肿瘤富集' in await page.locator('#networkStats').inner_text(), spatial1)
        await page.locator('#networkSlice').select_option('3')
        node = await page.evaluate('''() => {const s=__organSpatial.report();return fetch('./data/breast/integrated/ht206_connectivity.json').then(r=>r.json()).then(d=>{const r=d.slices.find(x=>x.slice_id===3),counts=r.nodes.map((_,i)=>r.edges.filter(e=>e[0]===i||e[1]===i).length),i=counts.indexOf(Math.max(...counts));return r.nodes[i];});}''')
        await page.evaluate('index => __organSpatial.selectCell(index)', node); await page.wait_for_timeout(100)
        selection = await page.evaluate('({selected:__app.selected?.globalIndex,bars:document.querySelectorAll("#cellGeneBars .gene-row").length,text:document.getElementById("networkSelection").textContent})')
        check('spatial_cell_neighbour_expression_link', selection['selected'] == node and selection['bars'] == 12 and '显示图度' in selection['text'], selection)
        await shot('spatial_cell_neighbours')
        await page.locator('#networkToggle').click()
        off = await page.evaluate('({report:__organSpatial.report(),nuc:__app.typeRecs.every(r=>r.nuc.material.opacity===.96),planes:__app.planeRecs.filter(p=>p.mesh.visible).length})')
        check('spatial_off_restores_cells', not off['report']['active'] and not off['report']['graphVisible'] and off['nuc'] and off['planes'] == 4, off)
        await page.evaluate('__app.setView("visium")')
        hidden = await page.evaluate('__organSpatial.report()')
        check('spatial_no_visium_crosslink', hidden['view'] == 'visium' and not hidden['graphVisible'], hidden)

        for width in (375, 768, 1024, 1440):
            await page.set_viewport_size({'width': width, 'height': 900}); await page.wait_for_timeout(250)
            layout = await page.evaluate('({width:innerWidth,scroll:document.documentElement.scrollWidth,canvas:document.getElementById("c3d").getBoundingClientRect().width,panel:document.getElementById("panel").getBoundingClientRect().width})')
            check(f'responsive_{width}', layout['scroll'] <= width and layout['canvas'] == width and layout['panel'] > 0, layout)
        await page.set_viewport_size({'width': 1440, 'height': 1000}); await page.evaluate('__app.setView("organ");__app.resetView()'); await shot('final_organ')
        report['performance'] = await page.evaluate('({render:__app.renderer.info.render,memory:__app.renderer.info.memory,pixelRatio:__app.renderer.getPixelRatio()})')
        report['window_errors'] = await page.evaluate('window.__errs || []')
        check('zero_window_errors', not report['window_errors'], report['window_errors'])
        check('zero_console_errors', not report['console_errors'], report['console_errors'])
        check('zero_page_errors', not report['page_errors'], report['page_errors'])
        check('zero_http_errors', not report['http_errors'], report['http_errors'])
        await browser.close()


asyncio.run(main())
report['status'] = 'PASS' if not report['failures'] else 'FAIL'
(OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps({'status': report['status'], 'failures': report['failures'], 'checks': len(report['checks']), 'output': str(OUT)}, ensure_ascii=False, indent=2))
if report['failures']:
    raise SystemExit(2)
