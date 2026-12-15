# -*- coding: utf-8 -*-
"""Server-side browser acceptance for the CODA tumour 3D connectivity exhibit."""
import asyncio
import json
import os
import socket
import subprocess
import sys
from pathlib import Path

from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview')
PAGE_PATH = os.environ.get('CONNECTIVITY_PAGE', 'drug_demo_preview.html')
if PAGE_PATH not in {'drug_demo_preview.html', 'hybrid.html'}:
    raise ValueError(f'Unsupported connectivity page: {PAGE_PATH}')
OUT = ROOT / ('acceptance_tumor_connectivity' if PAGE_PATH == 'drug_demo_preview.html' else 'acceptance_hybrid_connectivity')
OUT.mkdir(exist_ok=True)
MANIFEST = ROOT / 'data/coda/connectivity/tumor_connectivity.json'


def free_port():
    with socket.socket() as sock:
        sock.bind(('127.0.0.1', 0))
        return sock.getsockname()[1]


async def main():
    port = free_port()
    server = subprocess.Popen(
        [sys.executable, '-m', 'http.server', str(port), '--bind', '127.0.0.1', '--directory', str(ROOT)],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    base = f'http://127.0.0.1:{port}'
    data = json.loads(MANIFEST.read_text(encoding='utf-8'))
    selected = data['summary']['selected_component']
    report = {
        'host': 'bzhang@10.13.8.200', 'preview_root': str(ROOT), 'page': PAGE_PATH,
        'preview_url': base + '/' + PAGE_PATH, 'manifest': str(MANIFEST),
        'build_report': str(MANIFEST.parent / 'build_report.json'),
        'selected_component': selected, 'checks': {}, 'viewports': {}, 'screenshots': [],
        'console_errors': [], 'page_errors': [], 'request_failed': [], 'http_errors': [],
    }
    try:
        await asyncio.sleep(1)
        async with async_playwright() as p:
            browser = await p.chromium.launch(headless=True, args=['--no-sandbox'])
            page = await browser.new_page(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1)
            page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
            page.on('pageerror', lambda exc: report['page_errors'].append(exc.stack or str(exc)))
            page.on('requestfailed', lambda req: report['request_failed'].append({'url': req.url, 'failure': str(req.failure)}))
            page.on('response', lambda res: report['http_errors'].append({'url': res.url, 'status': res.status}) if res.status >= 400 else None)
            await page.goto(base + '/' + PAGE_PATH, wait_until='domcontentloaded', timeout=90000)
            await page.wait_for_function(
                'window.__connectivityCtl && window.__app && !document.getElementById("tcOpenBtn").disabled',
                timeout=90000,
            )
            if PAGE_PATH == 'drug_demo_preview.html':
                await page.wait_for_function('window.__demoCtl && window.__demoCtl.ready() && window.__atlasCtl', timeout=90000)
                report['checks']['human_atlas_first'] = await page.evaluate('__atlasCtl.visible()')
                await page.click('#enterLungBtn')
                await page.wait_for_function('!__atlasCtl.visible()', timeout=30000)
            else:
                report['checks']['legacy_model_ready'] = await page.evaluate('!!window.__simCtl && document.getElementById("c3d").width > 0')
            report['checks']['panel_is_last'] = await page.evaluate("document.getElementById('panel').lastElementChild.id === 'connectivityPanel'")
            await page.locator('#connectivityPanel').evaluate('(e) => e.open = true')
            await page.locator('#connectivityPanel').scroll_into_view_if_needed()
            report['panel_summary'] = await page.locator('#tcSummary').inner_text()
            panel_shot = OUT / 'connectivity_panel_entry.png'
            await page.screenshot(path=str(panel_shot), full_page=False)
            report['screenshots'].append(str(panel_shot))
            await page.click('#tcOpenBtn')
            await page.wait_for_function("__connectivityCtl.report().panelOpen && __connectivityCtl.validate().pass", timeout=60000)
            validation = await page.evaluate('__connectivityCtl.validate()')
            report['runtime_validation'] = validation
            report['checks']['manifest_and_webgl_valid'] = validation['pass']
            initial = await page.evaluate('__connectivityCtl.report()')
            report['initial_state'] = initial
            report['checks']['selected_component_and_counts'] = bool(
                initial['selectedComponent'] == selected['id']
                and initial['sourceVoxels'] == data['summary']['source_cancer_voxels']
                and initial['components'] == data['summary']['components_26_connected']
                and initial['nodes'] == data['summary']['selected_nodes']
                and initial['edges'] == data['summary']['selected_edges']
                and initial['meshVertices'] == data['summary']['mesh_vertices']
                and initial['meshFaces'] == data['summary']['mesh_faces']
            )
            report['checks']['webgl_canvas_has_pixels'] = await page.evaluate("document.getElementById('tc3d').toDataURL('image/png').length > 10000")

            await page.click('#tcMultiBtn')
            multi = await page.evaluate('__connectivityCtl.report()')
            report['multi_island_state'] = multi
            report['checks']['multi_island_focus'] = multi['currentIslands'] == selected['max_islands_in_one_slice'] and multi['currentZ'] == 66
            desktop = OUT / 'connectivity_desktop_1440.png'
            await page.screenshot(path=str(desktop), full_page=False)
            report['screenshots'].append(str(desktop))

            # Click the largest island using the same physical-to-canvas projection as the exhibit.
            click_point = await page.evaluate('''async () => {
              const d = await (await fetch('./data/coda/connectivity/tumor_connectivity.json')).json();
              const z = __connectivityCtl.report().currentZ;
              const slice = d.slices.find(s => s.z_zero_based === z);
              const canvas = document.getElementById('tcSlice');
              const rect = canvas.getBoundingClientRect();
              const width = rect.width, height = rect.height;
              const points = d.slices.flatMap(s => s.islands.flatMap(i => i.contours_xy_um.flatMap(p => p)));
              const xs = points.map(p => p[0]), ys = points.map(p => p[1]);
              const b = {minX:Math.min(...xs), maxX:Math.max(...xs), minY:Math.min(...ys), maxY:Math.max(...ys)};
              const margin = {left:56, right:28, top:58, bottom:42};
              const scale = Math.min((width-margin.left-margin.right)/(b.maxX-b.minX), (height-margin.top-margin.bottom)/(b.maxY-b.minY));
              const usedW = (b.maxX-b.minX)*scale, usedH = (b.maxY-b.minY)*scale;
              const left = margin.left+(width-margin.left-margin.right-usedW)/2;
              const top = margin.top+(height-margin.top-margin.bottom-usedH)/2;
              const island = slice.islands.reduce((a,b) => a.voxels > b.voxels ? a : b);
              const c = island.centroid_yxz_um;
              return {x:rect.left+left+(c[1]-b.minX)*scale, y:rect.top+top+(b.maxY-c[0])*scale, voxels:island.voxels};
            }''')
            await page.mouse.click(click_point['x'], click_point['y'])
            island_text = await page.locator('#tcIslandInfo').inner_text()
            report['island_click_text'] = island_text
            report['checks']['island_click_reads_measured_values'] = '当前选中：岛' in island_text and f"{click_point['voxels']:,}" in island_text

            await page.locator('#tcGraph').uncheck()
            report['checks']['graph_toggle_off'] = not (await page.evaluate('__connectivityCtl.report()'))['graphVisible']
            await page.locator('#tcGraph').check()
            report['checks']['graph_toggle_on'] = (await page.evaluate('__connectivityCtl.report()'))['graphVisible']
            target_z = 67
            await page.locator('#tcZ').evaluate('(e,z) => { e.value=z; e.dispatchEvent(new Event("input")); }', target_z)
            report['checks']['z_slider'] = (await page.evaluate('__connectivityCtl.report()'))['currentZ'] == target_z
            before_play = await page.evaluate('__connectivityCtl.report()')
            await page.click('#tcPlayBtn')
            await page.wait_for_timeout(850)
            during_play = await page.evaluate('__connectivityCtl.report()')
            await page.click('#tcPlayBtn')
            after_pause = await page.evaluate('__connectivityCtl.report()')
            report['checks']['play_and_pause'] = during_play['playing'] and during_play['currentZ'] != before_play['currentZ'] and not after_pause['playing']

            await page.keyboard.press('Escape')
            report['checks']['escape_closes_and_restores_focus'] = await page.evaluate("!__connectivityCtl.report().panelOpen && document.activeElement.id === 'tcOpenBtn'")
            await page.click('#tcOpenBtn')
            await page.wait_for_function('__connectivityCtl.report().panelOpen && __connectivityCtl.report().sceneReady')
            report['checks']['close_reopen_preserves_scene'] = await page.evaluate('__connectivityCtl.validate().pass')

            # Deliberate 404 is isolated from positive-path error collectors.
            missing = await browser.new_page(viewport={'width': 1024, 'height': 800})
            await missing.route('**/data/coda/connectivity/tumor_connectivity.json', lambda route: route.fulfill(status=404, body='{"missing":true}', content_type='application/json'))
            await missing.goto(base + '/' + PAGE_PATH, wait_until='domcontentloaded', timeout=90000)
            await missing.wait_for_function("document.getElementById('tcSummary').textContent.includes('无数据')", timeout=90000)
            report['checks']['missing_manifest_disables_without_geometry'] = await missing.evaluate("document.getElementById('tcOpenBtn').disabled && !document.getElementById('tcDialog') && !__connectivityCtl.report().loaded")
            await missing.close()

            await page.evaluate('__connectivityCtl.focusMultiIsland()')
            for width, height in [(375, 812), (768, 900), (1024, 900), (1440, 1000)]:
                await page.set_viewport_size({'width': width, 'height': height})
                await page.evaluate('if (window.__app.layout) __app.layout(); else dispatchEvent(new Event("resize"))')
                await page.wait_for_timeout(250)
                overflow = await page.evaluate('''() => {
                  const r = document.getElementById('tcDialog').getBoundingClientRect();
                  return {viewport:innerWidth, documentWidth:document.documentElement.scrollWidth,
                    bodyWidth:document.body.scrollWidth,
                    horizontalOverflow:document.documentElement.scrollWidth>innerWidth+1,
                    dialogWithinViewport:r.left>=-1 && r.right<=innerWidth+1};
                }''')
                report['viewports'][str(width)] = overflow
                if width in [375, 1440]:
                    path = OUT / f'connectivity_viewport_{width}.png'
                    await page.screenshot(path=str(path), full_page=False)
                    report['screenshots'].append(str(path))
            report['runtime_final'] = await page.evaluate('__connectivityCtl.report()')
            report['resource_count'] = await page.evaluate("performance.getEntriesByType('resource').length")
            await browser.close()
    finally:
        server.terminate()
        try:
            server.wait(timeout=10)
        except subprocess.TimeoutExpired:
            server.kill()
    report['passed'] = bool(
        all(value is True for value in report['checks'].values() if isinstance(value, bool))
        and set(report['viewports']) == {'375', '768', '1024', '1440'}
        and all(not value['horizontalOverflow'] and value['dialogWithinViewport'] for value in report['viewports'].values())
        and not report['console_errors'] and not report['page_errors']
        and not report['request_failed'] and not report['http_errors']
    )
    (OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not report['passed']:
        raise SystemExit(2)


asyncio.run(main())
