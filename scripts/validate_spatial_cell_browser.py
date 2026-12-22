# -*- coding: utf-8 -*-
"""Server-only Chromium acceptance for the cell-level spatial drug view."""
import asyncio
import json
from pathlib import Path
import socket
import subprocess
import sys
import urllib.request
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN = ROOT / 'runs/drug_model_literature'
SHOTS = RUN / 'validation'
SHOTS.mkdir(parents=True, exist_ok=True)
SERVER_LOG = (RUN / 'spatial_cell_validation_http.log').open('w')
with socket.socket() as sock:
    sock.bind(('127.0.0.1', 0))
    PORT = sock.getsockname()[1]
BASE = f'http://127.0.0.1:{PORT}/viewer/'
proc = subprocess.Popen([sys.executable, '-m', 'http.server', str(PORT), '--bind', '127.0.0.1', '--directory', str(ROOT/'docs')], stdout=SERVER_LOG, stderr=subprocess.STDOUT)
report = {'base': BASE, 'checks': [], 'states': {}, 'console_errors': [], 'page_errors': [], 'http_404': [], 'screenshots': []}


def check(condition, name, details=None):
    entry = {'pass': bool(condition), 'name': name}
    if details is not None:
        entry['details'] = details
    report['checks'].append(entry)
    print(('PASS ' if condition else 'FAIL ') + name, flush=True)


def max_route_deviation(points):
    demo = json.loads((ROOT/'docs/viewer/data/hybrid/dynamics/mda_demo.json').read_text())
    path = demo['path']
    worst = 0.0
    for n in range(0, len(points), 3):
        p = points[n:n+3]
        best = float('inf')
        for a, b in zip(path, path[1:]):
            ab = [b[k]-a[k] for k in range(3)]
            den = sum(x*x for x in ab)
            t = max(0.0, min(1.0, sum((p[k]-a[k])*ab[k] for k in range(3))/max(den, 1e-20)))
            dist = sum((p[k]-a[k]-t*ab[k])**2 for k in range(3))**.5
            best = min(best, dist)
        worst = max(worst, best)
    return worst


async def state(page):
    return await page.evaluate('window.__drugModels.getState()')


async def shot(page, name, locator=None):
    path = SHOTS / f'spatial_cell_{name}.png'
    if locator:
        await page.locator(locator).screenshot(path=str(path))
    else:
        await page.screenshot(path=str(path), full_page=True)
    report['screenshots'].append(str(path))


async def main():
    for _ in range(60):
        try:
            urllib.request.urlopen(BASE + 'drug_models.html', timeout=1).read(16)
            break
        except Exception:
            await asyncio.sleep(.2)
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox', '--disable-dev-shm-usage'])
        context = await browser.new_context(viewport={'width': 1600, 'height': 1050}, ignore_https_errors=True, device_scale_factor=1)
        page = await context.new_page()
        page.set_default_timeout(45000)
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda error: report['page_errors'].append(str(error)))
        page.on('response', lambda response: report['http_404'].append(response.url) if response.status == 404 else None)
        await page.goto(BASE + 'drug_models.html', wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels && window.__drugModels.getState().cellCount === 654 && document.getElementById('loading').hidden")
        initial = await state(page)
        check(initial['viewMode'] == 'tissue' and not initial['cellVisible'], 'initial view preserves tissue context')
        check(initial['cellVertices'] > 10000, 'real cell polygons produce a nontrivial 3D mesh', initial['cellVertices'])
        check(initial['cellCount'] == 654, '654 measured Xenium cells loaded')
        check(await page.locator('#cellTypeLegend span').count() == 10, 'ten composite cell classes in legend')
        check(await page.locator('#geneSelect option').count() == 24, '24 measured genes selectable')
        check(await page.locator('#cellSelect option').count() == 654, 'every cell has keyboard-accessible selector')

        # Tissue tumour enlargement relative to the full-organ overview.
        await page.evaluate('window.__drugModels.fitLocal()')
        local_distance = (await state(page))['cameraDistance']
        await page.evaluate('window.__drugModels.fitOverview()')
        overview_distance = (await state(page))['cameraDistance']
        check(local_distance < overview_distance*.35, 'tumour close-up is substantially enlarged', {'local': local_distance, 'overview': overview_distance})
        await page.evaluate('window.__drugModels.fitLocal()')
        await shot(page, 'tumour_closeup')

        # Arrival-driven automatic transition; no cell response before delivery.
        await page.evaluate("window.__drugModels.selectMode('qsp')")
        await page.evaluate("window.__drugModels.loadVariant('qsp_immune_high')")
        await page.evaluate('window.__drugModels.reset()')
        before = await state(page)
        check(before['started'] == False and before['selectedCellResponse'] == 0 and not before['cellVisible'], 'no drug means no cell response or auto entry')
        await shot(page, 'before_arrival')
        await page.evaluate('window.__drugModels.seek(0.02)')
        arrived = await state(page)
        check(arrived['exposureMean'] > 0 and arrived['arrivalSeen'], 'local exposure crosses arrival threshold')
        check(arrived['viewMode'] == 'cells' and arrived['cellVisible'] and arrived['cellPanelVisible'], 'arrival automatically enters cell-level tumour view')
        check('CD8—肿瘤互作特写' in arrived['cellViewScope'] and arrived['focusPair']['immune_type'] == 'CD8⁺ T', 'arrival focuses a traceable CD8-tumour pair')
        check(arrived['interactionFocus'] and arrived['interactionRingsVisible'] and arrived['interactionRingCount'] == 2, 'focus mode highlights exactly the CD8-tumour pair')
        check(arrived['interactionGuideVisible'] and '初始' in arrived['interactionNarrative'] and 'µm' in arrived['distanceLabel'], 'guided overlay explains cell identities and current distance')
        check(await page.locator('#cd8Anchor').is_visible() and await page.locator('#tumourAnchor').is_visible(), 'CD8 and tumour names are anchored directly beside the cells')
        check(arrived['trailSegments'] == 12, 'focus mode isolates one twelve-segment immune trajectory')
        check(arrived['lesionOpacity'] == .08 and arrived['vesselOpacity'] == .28 and not arrived['agentsVisible'], 'measured context is translucent without synthetic agent occlusion')
        check(arrived['cellCount'] == 654 and arrived['cellVertices'] > 10000, 'full measured cell layer remains visible after arrival')
        check(arrived['cellMotionLoaded'] and arrived['cellMotionEnabled'] and arrived['cellMotionMax'] > 0, 'QSP immune display motion is active after arrival', arrived['cellMotionMax'])
        check(arrived['interactionEdges'] == 14 and arrived['interactionDistance'] > 0, 'fourteen fixed immune-tumour neighbourhood edges are visible')
        check(arrived['flowVisible'] and arrived['flowParticles'] == 64 and arrived['hemoPanelVisible'], 'blood-flow tracer and reference panel are active')
        check('没有 MDA_lung2' in arrived['lymphGap'] and '不绘制绿色淋巴管' in arrived['lymphGap'], 'missing same-specimen lymphatic data is explicit')
        source_text = await page.locator('#cellSource').inner_text()
        check('跨标本显示' in source_text and '不是同标本配准' in source_text, 'cross-specimen limitation visible in cell panel')
        await shot(page, 'arrival_cell_types')
        await page.locator('#cellAllBtn').click()
        all_cells = await state(page)
        check('全部 654' in all_cells['cellViewScope'] and all_cells['cameraDistance'] > arrived['cameraDistance']*1.8, 'full ROI button restores all-cell context', {'all_scope': all_cells['cellViewScope'], 'all_distance': all_cells['cameraDistance'], 'local_distance': arrived['cameraDistance']})
        check(not all_cells['interactionFocus'] and not all_cells['interactionRingsVisible'] and not all_cells['interactionGuideVisible'] and all_cells['trailSegments'] > 12, 'all-cell view restores full context and hides pair annotations')
        await shot(page, 'all_cells')
        await page.locator('#cellFocusBtn').click()
        check('12-NN' in (await state(page))['cellViewScope'], 'selected-cell neighbourhood button restores close-up')

        # Gene expression, response colouring and per-cell evidence readout.
        await page.evaluate("window.__drugModels.setCellColor('gene','MKI67')")
        gene_state = await state(page)
        check(gene_state['cellColorMode'] == 'gene' and gene_state['gene'] == 'MKI67', 'MKI67 spatial expression overlay active')
        check('log1p' in await page.locator('#legendTitle').inner_text(), 'expression scale visible in legend')
        await shot(page, 'gene_MKI67')
        tumour_index = arrived['focusPair']['tumour_cell']
        cd8_index = arrived['focusPair']['immune_cell']
        await page.evaluate('i => window.__drugModels.selectCell(i)', cd8_index)
        check('CD8' in await page.locator('#cellReadout').inner_text(), 'cell selector retrieves CD8 cell annotation')
        check('邻域响应仅对肿瘤细胞计算' in await page.locator('#cellReadout').inner_text(), 'non-tumour cells do not receive tumour response score')
        cd8_early = await state(page)
        cd8_point_early = await page.evaluate('i => window.__drugModels.cellScreenPosition(i)', cd8_index)
        await page.evaluate('window.__drugModels.seek(0.5)')
        cd8_late = await state(page)
        cd8_point_late = await page.evaluate('i => window.__drugModels.cellScreenPosition(i)', cd8_index)
        pixel_motion = ((cd8_point_late['x']-cd8_point_early['x'])**2 + (cd8_point_late['y']-cd8_point_early['y'])**2)**.5
        check(cd8_early['selectedCellDisplacement'] > 0 and cd8_late['selectedCellDisplacement'] > 0 and pixel_motion > 1,
              'CD8 cell visibly moves with QSP time', {'early_um': cd8_early['selectedCellDisplacement'], 'late_um': cd8_late['selectedCellDisplacement'], 'screen_px': pixel_motion})
        check('QSP 显示位移' in await page.locator('#cellReadout').inner_text(), 'cell readout labels model-driven displacement')
        check(cd8_late['trailSegments'] > 0 and cd8_late['interactionEdges'] == 14, 'immune trails and all neighbourhood edges remain visible at mid-course')
        check(abs(cd8_late['interactionDistance']-cd8_early['interactionDistance']) > 1e-5, 'focus-pair distance changes with model-driven motion')
        deviation = max_route_deviation(cd8_late['flowPositions'])
        check(deviation < 1e-3, 'all 64 blood-flow tracers stay on the continuous path', deviation)
        flow_repeat = cd8_late['flowPositions']
        await page.evaluate('window.__drugModels.seek(0.1)')
        await page.evaluate('window.__drugModels.seek(0.5)')
        check((await state(page))['flowPositions'] == flow_repeat, 'blood-flow tracer phases are deterministic after seek and replay')
        await page.evaluate('window.__drugModels.focusInteraction()')
        label_a = await page.locator('#cd8Anchor').bounding_box()
        await page.evaluate('window.__drugModels.seek(0.55)')
        label_b = await page.locator('#cd8Anchor').bounding_box()
        label_motion = ((label_b['x']-label_a['x'])**2 + (label_b['y']-label_a['y'])**2)**.5
        check(label_motion > .1, 'CD8 label follows the moving cell in screen space', label_motion)
        await page.evaluate('window.__drugModels.seek(0.5)')
        await shot(page, 'qsp_immune_motion_mid')
        await page.locator('#trailToggle').uncheck()
        check((await state(page))['trailSegments'] == 0, 'trail toggle removes trajectory geometry')
        await page.locator('#trailToggle').check()
        await page.locator('#interactionToggle').uncheck()
        check((await state(page))['interactionEdges'] == 0, 'interaction toggle removes neighbourhood edges')
        await page.locator('#interactionToggle').check()
        await page.locator('#bloodFlowToggle').uncheck()
        check((await state(page))['flowParticles'] == 0, 'blood-flow toggle removes tracers without affecting drug state')
        await page.locator('#bloodFlowToggle').check()
        await page.locator('#cellContextBtn').click()
        check('血管—细胞同屏' in (await state(page))['cellViewScope'], 'vessel-cell context button restores the shared path and ROI')
        await shot(page, 'vessel_cell_context')
        await page.evaluate('window.__drugModels.focusInteraction()')
        await page.evaluate('i => window.__drugModels.selectCell(i)', tumour_index)
        readout = await page.locator('#cellReadout').inner_text()
        check('12-NN' in readout and '邻域：' in readout and '最近内皮细胞' in readout, 'selected tumour cell exposes neighbourhood evidence')
        check('血管可达' in readout and '增殖' in readout and '免疫支持' in readout and '间质屏障' in readout, 'all four neighbourhood predictors displayed')
        check('NKX2-1' in readout and 'CD274' in readout and 'GZMB' in readout, 'selected cell displays measured gene values')
        await page.evaluate("window.__drugModels.setCellColor('response')")
        check((await state(page))['cellColorMode'] == 'response', 'neighbourhood response view active')
        await shot(page, 'neighbourhood_response')
        await shot(page, 'selected_cell_readout', '#cellPanel')

        # Actual canvas picking, using a projected measured cell center.
        pick_index = tumour_index
        point = await page.evaluate('i => window.__drugModels.cellScreenPosition(i)', pick_index)
        await page.mouse.click(point['x'], point['y'])
        picked = await state(page)
        check(picked['selectedCell'] >= 0 and picked['selectedCell'] < 654, '3D canvas raycast selects a valid cell', {'requested': pick_index, 'picked': picked['selectedCell'], 'point': point})
        report['states']['canvas_pick'] = picked

        # Late response follows the QSP trajectory and is heterogeneous by neighbourhood.
        await page.evaluate('i => window.__drugModels.selectCell(i)', tumour_index)
        await page.evaluate('window.__drugModels.seek(1)')
        final_high = await state(page)
        check(final_high['selectedCellResponse'] > 0, 'high-immune QSP produces cell-level response after arrival', final_high['selectedCellResponse'])
        await shot(page, 'qsp_high_final_cells')
        await page.locator('#cellMotionToggle').uncheck()
        motion_off = await state(page)
        check(motion_off['cellMotionMax'] == 0, 'motion toggle restores all measured display positions')
        await page.locator('#cellMotionToggle').check()
        motion_on = await state(page)
        check(motion_on['cellMotionMax'] > 0, 'motion toggle restores QSP immune displacement')

        # Control never creates a treatment response, even with manual cell view.
        await page.evaluate('window.__drugModels.reset()')
        reset = await state(page)
        check(reset['viewMode'] == 'tissue' and not reset['cellVisible'] and reset['lesionOpacity'] == 1 and reset['vesselOpacity'] == .92, 'reset restores tissue composition and materials')
        check(reset['selectedCellResponse'] == 0 and reset['cellMotionMax'] == 0 and not reset['started'], 'reset clears cell response, motion and delivery state')
        await page.evaluate("window.__drugModels.loadVariant('qsp_control')")
        await page.evaluate('window.__drugModels.enterCellView()')
        await page.evaluate('window.__drugModels.seek(1)')
        control = await state(page)
        check(control['cellVisible'] and control['selectedCellResponse'] == 0 and control['exposureMean'] == 0, 'untreated control has no exposure or cell response')
        check(control['cellMotionMax'] > 0, 'untreated control permits baseline immune motion without drug response')

        # Automatic entry can be disabled; manual inspection remains available before treatment.
        await page.evaluate("window.__drugModels.loadVariant('qsp_immune_high')")
        await page.locator('#autoCellToggle').uncheck()
        await page.evaluate('window.__drugModels.seek(1)')
        no_auto = await state(page)
        check(no_auto['viewMode'] == 'tissue' and not no_auto['cellVisible'], 'auto-entry opt-out preserves tissue view')
        await page.evaluate('window.__drugModels.reset()')
        await page.locator('#cellViewBtn').click()
        manual = await state(page)
        check(manual['cellVisible'] and manual['selectedCellResponse'] == 0, 'manual pre-treatment cell inspection has no drug response')
        await page.locator('#localBtn').click()
        check((await state(page))['viewMode'] == 'tissue', 'tumour close-up button returns from cell view')

        # One-button guided playback must be understandable without manual timeline setup.
        await page.locator('#interactionViewBtn').click()
        guided_initial = await state(page)
        check(guided_initial['interactionFocus'] and guided_initial['interactionGuideVisible'] and not guided_initial['playing'] and '尚未播放' in guided_initial['interactionNarrative'], 'guided interaction opens at a labelled, paused initial state')
        await page.locator('#interactionPlayBtn').click()
        await page.wait_for_timeout(650)
        guided_play = await state(page)
        check(guided_play['playing'] and guided_play['frame'] > 0 and guided_play['interactionGuideVisible'], 'one-button interaction playback advances model time')
        await shot(page, 'qsp_interaction_guided')
        await page.locator('#interactionPlayBtn').click()
        check(not (await state(page))['playing'], 'the same guided button pauses playback')

        report['states'].update({'initial': initial, 'before_arrival': before, 'arrived': arrived, 'final_high': final_high, 'control': control, 'no_auto': no_auto, 'manual': manual, 'guided_play': guided_play})
        report['performance'] = await page.evaluate("({resources:performance.getEntriesByType('resource').length,encodedBytes:performance.getEntriesByType('resource').reduce((s,e)=>s+(e.encodedBodySize||0),0)})")
        check(not report['console_errors'], 'zero browser console errors', report['console_errors'])
        check(not report['page_errors'], 'zero uncaught page errors', report['page_errors'])
        check(not report['http_404'], 'zero HTTP 404 responses', report['http_404'])
        await browser.close()


try:
    asyncio.run(main())
except Exception as error:
    report['fatal'] = repr(error)
    print('FATAL', repr(error), flush=True)
finally:
    proc.terminate()
    try:
        proc.wait(timeout=5)
    except subprocess.TimeoutExpired:
        proc.kill(); proc.wait()
    SERVER_LOG.close()
    report['passed'] = not report.get('fatal') and all(c['pass'] for c in report['checks']) and not report['console_errors'] and not report['page_errors'] and not report['http_404']
    report['server_pid_stopped'] = proc.poll() is not None
    (RUN/'spatial_cell_browser_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
    print(json.dumps({'passed': report['passed'], 'checks': len(report['checks']), 'failed': [c['name'] for c in report['checks'] if not c['pass']], 'console_errors': len(report['console_errors']), 'page_errors': len(report['page_errors']), '404': len(report['http_404']), 'screenshots': len(report['screenshots']), 'fatal': report.get('fatal')}, ensure_ascii=False, indent=2), flush=True)
