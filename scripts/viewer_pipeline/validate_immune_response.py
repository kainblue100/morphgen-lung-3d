# -*- coding: utf-8 -*-
"""Server-side browser acceptance for 3LL lung-cancer IMC immune mapping."""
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
    evidence = json.loads((DYN / 'immune_response_evidence.json').read_text(encoding='utf-8'))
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
    report['checks']['source_cohort_6_mice_12_rois'] = evidence['evidence_cohort']['imc_mice'] == 6 and evidence['evidence_cohort']['roi_count'] == 12
    report['checks']['source_cells_and_mouse_aggregation'] = evidence['evidence_cohort']['classified_cells_in_counts_table'] == 266530 and build_log['verification']['mouse_level_not_roi_pseudoreplication']
    report['checks']['old_breast_melanoma_sources_absent'] = not any(k in evidence['sources'] for k in ['alizadeh2014', 'zhao2024', 'mattarollo2011'])
    report['checks']['independent_animals_not_pretend_paired'] = 'not longitudinal' in evidence['evidence_cohort']['animal_pairing']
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
                await page.wait_for_function('window.__immuneCtl && window.__demoCtl && window.__demoCtl.ready() && window.__atlasCtl', timeout=60000)
            except Exception as exc:
                report['wait_error'] = str(exc)
                report['window_errors'] = await page.evaluate('window.__errs || []')
                await page.screenshot(path=str(OUT / 'load_failure.png'), full_page=False)
                (OUT / 'load_failure.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
                print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)
                raise
            report['checks']['human_atlas_first'] = await page.evaluate('__atlasCtl.visible()')
            await page.click('#enterLungBtn')

            async def select_drug(key):
                await page.evaluate('''k => { const e=document.getElementById('drugSel'); e.value=k; e.dispatchEvent(new Event('change')); }''', key)
                await page.wait_for_timeout(80)

            await select_drug('mrtx1257')
            report['checks']['mrtx_pkpd_controls_disabled'] = await page.evaluate("document.getElementById('doseIn').disabled && document.getElementById('doseBtn').disabled && document.getElementById('simDays').disabled")
            report['checks']['mrtx_compute_does_not_fallback'] = await page.evaluate('''() => { try { __simCtl.compute(); return false; } catch(e) { return String(e).includes('禁止回退'); } }''')
            report['checks']['default_off'] = await page.evaluate('''() => { const r=__immuneCtl.report(); return !r.enabled && !r.generated && Object.values(r.types).every(t=>!t.visible && t.visibleCount===0); }''')
            await page.evaluate("__demoCtl.start(); __demoCtl.setT(2); document.getElementById('immOn').checked=true; document.getElementById('immOn').dispatchEvent(new Event('change'))")
            before = await page.evaluate('__immuneCtl.render(), __immuneCtl.report()')
            report['checks']['no_signal_before_arrival'] = not before['arrived'] and not before['generated'] and all(not t['visible'] for t in before['types'].values())
            non_target_before = await page.evaluate('__demoCtl.report().nonTargetHashes')
            for h in [0, 24, 72, 120, 168]:
                state = await page.evaluate(f'__immuneCtl.seek({h}), __immuneCtl.report()')
                report['series'][str(h)] = state
                if h in [0, 72, 168]:
                    path = OUT / f'immune_{h:03d}h.png'
                    await page.screenshot(path=str(path), full_page=False)
                    report['screenshots'].append(str(path))
            day7 = report['series']['168']
            report['checks']['mrtx_day7_generated'] = day7['generated'] and abs(day7['hours'] - 168) < 1e-6 and day7['evidenceStatus'] == 'measured_lung_imc_cross_specimen_display_available'
            report['checks']['mrtx_no_shrink_or_pkpd'] = not day7['hasLinkedSim'] and await page.evaluate('__demoCtl.report().volumeRelative === 1')
            report['checks']['cd8_and_macrophages_increase'] = all(report['series']['168']['types'][k]['displayIndex'] > report['series']['0']['types'][k]['displayIndex'] for k in ['cd8', 'macrophages'])
            report['checks']['neutrophils_decrease'] = report['series']['168']['types']['neutrophils']['displayIndex'] < report['series']['0']['types']['neutrophils']['displayIndex']
            non_target_after = await page.evaluate('__demoCtl.report().nonTargetHashes')
            report['checks']['non_target_lesions_unchanged'] = non_target_before == non_target_after
            report['checks']['direct_low_frame_seek'] = day7['arrived'] and day7['generated'] and abs(day7['hours'] - 168) < 1e-6
            bounds_ok = True
            for state in report['series'].values():
                for cell in state['types'].values():
                    b = cell['bounds']
                    bounds_ok = bounds_ok and bool(np.all(np.asarray(b[0]) >= allowed_min) and np.all(np.asarray(b[1]) <= allowed_max))
            report['checks']['positions_within_declared_roi_bounds'] = bounds_ok
            report['checks']['series_semantics'] = await page.evaluate('__immuneCtl.validateSeries()')
            path = OUT / 'immune_evidence_panel.png'
            await page.locator('#immuneEvidence').evaluate('(e)=>e.open=true')
            await page.locator('#immuneEvidenceWrap').scroll_into_view_if_needed()
            await page.locator('#immuneEvidenceWrap').screenshot(path=str(path))
            report['screenshots'].append(str(path))
            pause = await page.evaluate("() => { __demoCtl.play(); document.getElementById('simPlayBtn').click(); return __demoCtl.report(); }")
            report['checks']['pause'] = not pause['autoPlaying']
            await page.evaluate('__demoCtl.reset(); __demoCtl.start(); __immuneCtl.seek(168)')
            replay_a = await page.evaluate('__immuneCtl.report()')
            await page.evaluate('__demoCtl.reset(); __demoCtl.start(); __immuneCtl.seek(168)')
            replay_b = await page.evaluate('__immuneCtl.report()')
            report['checks']['replay_deterministic'] = all(replay_a['types'][k]['positionHash'] == replay_b['types'][k]['positionHash'] for k in replay_a['types'])
            await page.evaluate('__demoCtl.reset(); __immuneCtl.render()')
            reset = await page.evaluate('__immuneCtl.report()')
            report['checks']['reset_hides_immune'] = not reset['active'] and not reset['generated'] and all(not t['visible'] for t in reset['types'].values())

            for key in ['doxorubicin', 'paclitaxel']:
                await select_drug(key)
                await page.evaluate('__demoCtl.start(); __immuneCtl.seek(168)')
                state = await page.evaluate('__immuneCtl.render(), __immuneCtl.report()')
                report[key] = state
                report['checks'][key + '_no_immune_reuse'] = state['arrived'] and not state['generated'] and state['evidenceStatus'] == 'evidence_gap_no_matching_lung_imc' and all(not t['visible'] for t in state['types'].values())
                report['checks'][key + '_gap_visible'] = '无匹配的肺癌' in await page.locator('#immuneSummary').inner_text()

            await page.evaluate("__demoCtl.reset(); document.getElementById('immOn').checked=false; document.getElementById('immOn').dispatchEvent(new Event('change'))")
            await select_drug('doxorubicin')
            report['original_delivery_acceptance'] = await page.evaluate('__demoCtl.runAcceptance()')
            await select_drug('mrtx1257')
            for width, height in [(375, 812), (768, 900), (1024, 900), (1440, 1000)]:
                await page.set_viewport_size({'width': width, 'height': height})
                await page.evaluate("__app.layout(); __demoCtl.reset(); __demoCtl.start(); document.getElementById('immOn').checked=true; document.getElementById('immOn').dispatchEvent(new Event('change')); __immuneCtl.seek(168)")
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
    semantics = report['checks'].get('series_semantics', {})
    semantics_ok = bool(semantics) and all(v is not False for k, v in semantics.items() if k not in ['times', 'series'])
    report['passed'] = bool(all(v is True for v in report['checks'].values() if isinstance(v, bool)) and semantics_ok and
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
