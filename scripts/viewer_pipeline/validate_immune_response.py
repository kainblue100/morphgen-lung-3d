# -*- coding: utf-8 -*-
"""Server-side browser acceptance for the literature-linked immune animation."""
import asyncio
import json
import socket
import subprocess
import sys
from pathlib import Path
import numpy as np
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview')
OUT = ROOT / 'acceptance_immune_response'
OUT.mkdir(exist_ok=True)
DYN = ROOT / 'data/hybrid/dynamics'


def free_port():
    with socket.socket() as s:
        s.bind(('127.0.0.1', 0))
        return s.getsockname()[1]


async def main():
    port = free_port()
    server = subprocess.Popen([sys.executable, '-m', 'http.server', str(port), '--bind', '127.0.0.1', '--directory', str(ROOT)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    base = f'http://127.0.0.1:{port}'
    demo = json.loads((DYN / 'mda_demo.json').read_text(encoding='utf-8'))
    vertices = np.asarray(demo['path'] + [p for path in demo['diffusion_paths'] for p in path], dtype=float)
    allowed_min = vertices.min(axis=0) - 1e-3
    allowed_max = vertices.max(axis=0) + 1e-3
    build_log = json.loads((DYN / 'immune_response_build_log.json').read_text(encoding='utf-8'))
    report = {
        'host': 'bzhang@10.13.8.200', 'preview_root': str(ROOT), 'preview_url': base + '/drug_demo_preview.html',
        'build_log': str(DYN / 'immune_response_build_log.json'), 'checks': {}, 'series': {},
        'viewports': {}, 'screenshots': [], 'console_errors': [], 'page_errors': [], 'request_failed': [], 'http_errors': [],
        'allowed_coordinate_bounds_um': {'min': allowed_min.tolist(), 'max': allowed_max.tolist()},
        'geometry_build_verification': build_log['verification']
    }
    try:
        await asyncio.sleep(1)
        async with async_playwright() as p:
            browser = await p.chromium.launch(headless=True, args=['--no-sandbox'])
            page = await browser.new_page(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1)
            page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
            page.on('pageerror', lambda exc: report['page_errors'].append(str(exc)))
            page.on('requestfailed', lambda req: report['request_failed'].append({'url': req.url, 'failure': str(req.failure)}))
            page.on('response', lambda res: report['http_errors'].append({'url': res.url, 'status': res.status}) if res.status >= 400 else None)
            await page.goto(base + '/drug_demo_preview.html', wait_until='domcontentloaded', timeout=90000)
            try:
                await page.wait_for_function('window.__immuneCtl && window.__demoCtl && window.__demoCtl.ready()', timeout=30000)
            except Exception as exc:
                report['wait_error'] = str(exc)
                report['window_errors'] = await page.evaluate('window.__errs || []')
                await page.screenshot(path=str(OUT / 'load_failure.png'), full_page=False)
                (OUT / 'load_failure.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
                print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)
                raise
            await page.click('#enterLungBtn')
            await page.evaluate('document.getElementById("simDays").value="30"; document.getElementById("simDays").dispatchEvent(new Event("change"))')
            await page.wait_for_timeout(300)
            report['checks']['lung_model_entered'] = await page.locator('#immuneEvidenceWrap').is_visible()
            report['checks']['default_off'] = await page.evaluate('''() => {
              const r=__immuneCtl.report(); return !r.enabled && !r.generated && Object.values(r.types).every(t=>!t.visible && t.visibleCount===0);
            }''')
            await page.evaluate('__demoCtl.start(); __demoCtl.setT(2)')
            await page.evaluate('document.getElementById("immOn").checked=true; document.getElementById("immOn").dispatchEvent(new Event("change"))')
            before = await page.evaluate('__immuneCtl.render(), __immuneCtl.report()')
            report['checks']['no_signal_before_arrival'] = not before['arrived'] and not before['generated'] and all(not t['visible'] for t in before['types'].values())
            non_target_before = await page.evaluate('__demoCtl.report().nonTargetHashes')
            for h in [0, 48, 72, 96, 120, 168, 192, 264, 336]:
                state = await page.evaluate(f'__immuneCtl.seek({h}), __immuneCtl.report()')
                report['series'][str(h)] = state
                if h in [0, 72, 168, 336]:
                    path = OUT / f'immune_{h:03d}h.png'
                    await page.screenshot(path=str(path), full_page=False)
                    report['screenshots'].append(str(path))
            report['checks']['mdsc_decrease_then_partial_recovery'] = (
                report['series']['0']['types']['mdsc']['displayIndex'] > report['series']['48']['types']['mdsc']['displayIndex'] and
                report['series']['264']['types']['mdsc']['displayIndex'] > report['series']['120']['types']['mdsc']['displayIndex'])
            report['checks']['dc_delayed'] = report['series']['72']['types']['dc']['visibleCount'] == 0 and report['series']['96']['types']['dc']['visibleCount'] > 0
            report['checks']['cd8_later_than_dc'] = report['series']['96']['types']['cd8']['visibleCount'] == 0 and report['series']['120']['types']['cd8']['visibleCount'] > 0
            report['checks']['activation_halos'] = report['series']['168']['types']['dc']['haloVisible'] and report['series']['168']['types']['cd8']['haloVisible']
            non_target_after = await page.evaluate('__demoCtl.report().nonTargetHashes')
            report['checks']['non_target_lesions_unchanged'] = non_target_before == non_target_after
            report['checks']['direct_low_frame_seek'] = report['series']['336']['arrived'] and report['series']['336']['generated'] and abs(report['series']['336']['hours'] - 336) < 1e-6
            bounds_ok = True
            for h, state in report['series'].items():
                for key, cell in state['types'].items():
                    b = cell['bounds']
                    bounds_ok = bounds_ok and bool(np.all(np.asarray(b[0]) >= allowed_min) and np.all(np.asarray(b[1]) <= allowed_max))
            report['checks']['positions_within_declared_roi_bounds'] = bounds_ok
            report['checks']['series_semantics'] = await page.evaluate('__immuneCtl.validateSeries()')
            path = OUT / 'immune_evidence_panel.png'
            await page.locator('#immuneEvidence').evaluate('(e)=>e.open=true')
            await page.locator('#immuneEvidence').scroll_into_view_if_needed()
            await page.locator('#immuneEvidenceWrap').screenshot(path=str(path))
            report['screenshots'].append(str(path))
            # Start in autoplay, then pause; a second click resumes deterministically.
            pause = await page.evaluate('''() => { __demoCtl.play(); document.getElementById('simPlayBtn').click(); return __demoCtl.report(); }''')
            report['checks']['pause'] = not pause['autoPlaying']
            # Replay after reset: identical evidence time must produce identical positions.
            await page.evaluate('__demoCtl.reset(); __demoCtl.start(); __immuneCtl.seek(192)')
            replay_a = await page.evaluate('__immuneCtl.report()')
            await page.evaluate('__demoCtl.reset(); __demoCtl.start(); __immuneCtl.seek(192)')
            replay_b = await page.evaluate('__immuneCtl.report()')
            report['checks']['replay_deterministic'] = all(replay_a['types'][k]['positionHash'] == replay_b['types'][k]['positionHash'] for k in replay_a['types'])
            await page.evaluate('__demoCtl.reset(); __immuneCtl.render()')
            reset = await page.evaluate('__immuneCtl.report()')
            report['checks']['reset_hides_immune'] = not reset['active'] and not reset['generated'] and all(not t['visible'] for t in reset['types'].values())
            # PTX must expose a gap rather than reuse the DOX curve.
            await page.evaluate('document.getElementById("drugSel").value="paclitaxel"; document.getElementById("drugSel").dispatchEvent(new Event("change"))')
            await page.evaluate('__demoCtl.start(); __immuneCtl.seek(192)')
            ptx = await page.evaluate('__immuneCtl.report()')
            report['ptx'] = ptx
            report['checks']['ptx_no_immune_extrapolation'] = ptx['arrived'] and not ptx['generated'] and ptx['evidenceStatus'] == 'evidence_gap_no_matching_monotherapy_time_series' and all(not t['visible'] for t in ptx['types'].values())
            report['checks']['ptx_gap_visible'] = '无匹配的单药' in await page.locator('#immuneSummary').inner_text()
            # Restore DOX and run the pre-existing delivery regression suite.
            await page.evaluate('__demoCtl.reset(); document.getElementById("immOn").checked=false; document.getElementById("immOn").dispatchEvent(new Event("change"))')
            await page.evaluate('document.getElementById("drugSel").value="doxorubicin"; document.getElementById("drugSel").dispatchEvent(new Event("change"))')
            report['original_delivery_acceptance'] = await page.evaluate('__demoCtl.runAcceptance()')
            for width, height in [(375, 812), (768, 900), (1024, 900), (1440, 1000)]:
                await page.set_viewport_size({'width': width, 'height': height})
                await page.evaluate('__app.layout(); __demoCtl.reset(); __demoCtl.start(); document.getElementById("immOn").checked=true; document.getElementById("immOn").dispatchEvent(new Event("change")); __immuneCtl.seek(168)')
                await page.wait_for_timeout(100)
                overflow = await page.evaluate('''() => ({viewport:innerWidth,documentWidth:document.documentElement.scrollWidth,bodyWidth:document.body.scrollWidth,horizontalOverflow:document.documentElement.scrollWidth>innerWidth+1})''')
                report['viewports'][str(width)] = overflow
                if width in [375, 1440]:
                    path = OUT / f'immune_viewport_{width}.png'
                    await page.screenshot(path=str(path), full_page=False)
                    report['screenshots'].append(str(path))
            await browser.close()
    finally:
        server.terminate()
        try: server.wait(timeout=10)
        except subprocess.TimeoutExpired: server.kill()
    original = report.get('original_delivery_acceptance', {})
    original_keys = [
        'baseline_no_drug_no_tracer', 'target_dark_before_arrival', 'no_shrink_before_arrival',
        'non_target_lesions_unchanged', 'low_frame_jump_does_not_miss_arrival', 'first_signal_after_arrival',
        'linked_response_starts_after_arrival', 'target_volume_decreases_with_time',
        'target_geometry_follows_volume_curve', 'response_panel_and_slider_linked',
        'no_immune_layer_by_default', 'diffusion_confined_to_declared_paths', 'route_confined_to_vessel',
        'replay_deterministic', 'reset_restores', 'missing_path_or_data_blocks_delivery'
    ]
    report['checks']['original_delivery_regression'] = all(original.get(k) for k in original_keys)
    report['passed'] = bool(all(v is True for k, v in report['checks'].items() if isinstance(v, bool)) and
        all(not v['horizontalOverflow'] for v in report['viewports'].values()) and
        set(report['viewports']) == {'375', '768', '1024', '1440'} and
        not report['console_errors'] and not report['page_errors'] and not report['request_failed'] and not report['http_errors'])
    (OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({'passed': report['passed'], 'checks': report['checks'], 'viewports': report['viewports'],
                      'console_errors': report['console_errors'], 'page_errors': report['page_errors'],
                      'request_failed': report['request_failed'], 'http_errors': report['http_errors'],
                      'screenshots': report['screenshots']}, ensure_ascii=False, indent=2))
    if not report['passed']:
        raise SystemExit(2)

asyncio.run(main())
