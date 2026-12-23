# -*- coding: utf-8 -*-
"""Server-side Chromium acceptance for SPAC display-only tumour playback."""
import asyncio
import array
import hashlib
import json
from pathlib import Path
import socket
import subprocess
import sys
import urllib.request
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN = ROOT / 'runs/spac_playback'
SHOTS = RUN / 'validation'
SHOTS.mkdir(parents=True, exist_ok=True)
SERVER_LOG = (RUN / 'validation_http.log').open('w')
with socket.socket() as sock:
    sock.bind(('127.0.0.1', 0)); PORT = sock.getsockname()[1]
BASE = f'http://127.0.0.1:{PORT}/viewer/'
proc = subprocess.Popen([sys.executable, '-m', 'http.server', str(PORT), '--bind', '127.0.0.1', '--directory', str(ROOT/'docs')], stdout=SERVER_LOG, stderr=subprocess.STDOUT)
report = {'base': BASE, 'checks': [], 'console_errors': [], 'page_errors': [], 'http_404': [], 'screenshots': [], 'source_files': {}}

def check(condition, name, details=None):
    entry = {'pass': bool(condition), 'name': name}
    if details is not None: entry['details'] = details
    report['checks'].append(entry)
    print(('PASS ' if condition else 'FAIL ') + name, flush=True)

def source_info(variant_id):
    manifest = json.loads((ROOT/'docs/viewer/data/hybrid/dynamics/drug_literature/manifest.json').read_text())
    focus = json.loads((ROOT/'docs/viewer/data/hybrid/dynamics/spac_perturbation/playback_focus.json').read_text())
    variant = next(v for v in manifest['variants'] if v['id'] == variant_id)
    config = focus['variants'][variant_id]
    path = ROOT/'docs/viewer/data/hybrid/dynamics'/variant['agent_file']
    raw = path.read_bytes()
    values = array.array('f'); values.frombytes(raw)
    if sys.byteorder != 'little': values.byteswap()
    expected = variant['n_frames']*variant['n_agents']*3
    assert len(values) == expected
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == config['source_sha256']
    report['source_files'][variant_id] = {'path': str(path), 'sha256': digest, 'float_count': len(values), 'frames': variant['n_frames'], 'agents': variant['n_agents'], 'focus_agents': len(config['focus_agent_ids']), 'trail_agents': len(config['trail_agent_ids'])}
    return config

async def shot(page, name):
    path = SHOTS/name
    await page.screenshot(path=str(path), full_page=True)
    report['screenshots'].append(str(path))

async def main():
    for _ in range(60):
        try:
            urllib.request.urlopen(BASE+'drug_models.html', timeout=1).read(16); break
        except Exception:
            await asyncio.sleep(.2)
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox', '--disable-dev-shm-usage'])
        context = await browser.new_context(viewport={'width': 1600, 'height': 1100}, ignore_https_errors=True, device_scale_factor=1)
        page = await context.new_page(); page.set_default_timeout(60000)
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda error: report['page_errors'].append(str(error)))
        page.on('response', lambda response: report['http_404'].append(response.url) if response.status == 404 else None)
        await page.goto(BASE+'drug_models.html', wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels && window.__drugModels.getState().evidenceMode==='measured'")
        await page.locator('#modelModeBtn').click(); await page.locator('#mode-spac').click()
        await page.wait_for_function("window.__spacPerturbation?.getState().loaded && window.__spacPlayback")
        await page.locator('#variantSelect').select_option('spac_icam1')
        await page.wait_for_function("window.__drugModels.getState().variant==='spac_icam1' && !window.__drugModels.getState().playDisabled")
        initial = await page.evaluate('window.__drugModels.getState()')
        check(initial['agentsVisible'] and initial['visibleAgents'] == 240, 'SPAC initial view has all 240 display agents', initial['visibleAgents'])
        check(not await page.evaluate('window.__spacPlayback.getState().active'), 'SPAC playback focus is off before play')
        await shot(page, '00_before_play.png')
        # This legacy suite audits the original synthetic-agent trajectory layer.
        # The default unified XYZ response is covered by the six-method suite;
        # opt out here so the independent legacy trajectory mechanism is tested.
        check(await page.locator('#autoFocusChange').is_checked(), 'SPAC defaults to the unified 3D transcript close-up')
        await page.locator('#autoFocusChange').uncheck()
        await page.locator('#speed').select_option('2')
        await page.locator('#playBtn').click()
        await page.evaluate('window.__spacPlayback.focus()')
        await page.wait_for_function("window.__spacPlayback.getState().active && window.__drugModels.getState().playing")
        focused = await page.evaluate('window.__spacPlayback.getState()')
        check(focused['focusAgents'] == 72 and focused['focusTrailAgents'] == 120 and focused['focusFrames'] == 41, 'explicit legacy focus enters the server-defined centre tumour ROI while retaining all source frames and trails', focused)
        check(focused['guideVisible'] and not focused['usesMeasuredTracking'] and not focused['usesQspCoordinates'], 'guide explicitly separates synthetic trajectories from measured tracking and QSP', focused)
        expected = source_info('spac_icam1')
        error = max(abs(a-b) for key in ('min','max') for a,b in zip(focused['focusBounds'][key],expected['box_'+key]))
        check(error < .002 and focused['sourceSha256'] == expected['source_sha256'], 'camera bounds and source hash exactly match the server ROI manifest', error)
        during = await page.evaluate('window.__drugModels.getState()')
        check(during['cameraDistance'] < initial['cameraDistance'], 'playback actually zooms in rather than shrinking the tumour', {'before':initial['cameraDistance'],'after':during['cameraDistance']})
        check(during['lesionOpacity'] < .2, 'tumour becomes transparent for internal playback', during['lesionOpacity'])
        check(during['agentsVisible'] and not during['cellVisible'], 'SPAC agents shown without mixing the Xenium QSP cell layer')
        check(not during['particlesVisible'] and not during['flowVisible'] and during['visibleParticles'] == 0, 'SPAC has no drug particles or QSP blood-flow layer')
        await page.wait_for_function("window.__drugModels.getState().frame>=3 && window.__drugModels.getState().frame<12")
        early = await page.evaluate('window.__spacPlayback.getState()')
        check(early['trailVisible'] and early['trailSegments'] == 1320 and early['movingAgents'] == 120, 'early Icam1 playback draws both immune trajectory types for 120 moving agents', early)
        check(early['endpointMaxError'] < .002, 'early trajectory endpoints match interpolated source positions', early['endpointMaxError'])
        check(early['currentMaxDisplacement'] > 0, 'early playback has measurable source displacement', early['currentMaxDisplacement'])
        await shot(page, '01_icam1_early.png')
        await page.wait_for_function("window.__drugModels.getState().frame>=18 && window.__drugModels.getState().frame<30")
        middle = await page.evaluate('window.__spacPlayback.getState()')
        check(middle['trailVisible'] and middle['trailSegments'] == 1320 and len(middle['trailTypes']) == 2, 'middle Icam1 playback preserves both trajectory layers', middle)
        check(middle['currentMaxDisplacement'] > early['currentMaxDisplacement'], 'source displacement advances during playback', {'early':early['currentMaxDisplacement'],'middle':middle['currentMaxDisplacement']})
        check(middle['endpointMaxError'] < .002, 'middle trajectory endpoints match source positions', middle['endpointMaxError'])
        await shot(page, '02_icam1_middle.png')
        await page.wait_for_function("window.__drugModels.getState().frame>=40 && !window.__drugModels.getState().playing", timeout=20000)
        late = await page.evaluate('window.__spacPlayback.getState()')
        check(late['trailVisible'] and late['trailSegments'] == 1320 and late['movingAgents'] == 120, 'late Icam1 playback keeps every moving trajectory in the same focused scene', late)
        check(abs(late['currentMaxDisplacement']-132.255) < .02, 'Icam1 final maximum displacement matches server source binary', late['currentMaxDisplacement'])
        check(late['endpointMaxError'] < .002, 'final trajectory endpoints match source positions', late['endpointMaxError'])
        stats = await page.evaluate('window.__spacPerturbation.getStats()')
        check(abs(stats['Icam1']['delta']+.2251) < .001 and abs(stats['Spp1']['delta']-.5028) < .001, 'measured expression statistics remain unchanged by playback')
        await shot(page, '03_icam1_late.png')
        await page.locator('#resetBtn').click()
        reset = await page.evaluate('window.__spacPlayback.getState()')
        reset_main = await page.evaluate('window.__drugModels.getState()')
        check(not reset['active'] and not reset['trailVisible'] and not reset['guideVisible'] and reset['trailSegments'] == 0, 'reset removes SPAC focus guide and trajectories', reset)
        check(abs(reset_main['lesionOpacity']-1) < .001 and reset_main['frame'] == 0 and not reset_main['started'], 'reset restores tumour material and initial frame')
        await shot(page, '04_reset.png')
        await page.locator('#variantSelect').select_option('spac_cd44')
        await page.wait_for_function("window.__drugModels.getState().variant==='spac_cd44' && !window.__drugModels.getState().playDisabled")
        source_info('spac_cd44')
        await page.evaluate('window.__drugModels.play(); window.__spacPlayback.focus()')
        await page.wait_for_function("window.__spacPlayback.getState().active")
        await page.evaluate('window.__drugModels.seek(1)')
        cd44 = await page.evaluate('window.__spacPlayback.getState()')
        check(cd44['trailVisible'] and cd44['movingAgents'] == 60 and cd44['trailTypes'] == ['CD8⁺ T 显示代理'], 'Cd44 displays only the 60 moving CD8 agents; static tumour and macrophages create no fake trails', cd44)
        check(cd44['trailSegments'] == 660 and abs(cd44['currentMaxDisplacement']-214.655) < .02, 'Cd44 trajectory count and final displacement match source binary', cd44)
        check(cd44['endpointMaxError'] < .002, 'Cd44 trajectory endpoints match source positions', cd44['endpointMaxError'])
        await shot(page, '05_cd44_late.png')
        await page.locator('#variantSelect').select_option('spac_control')
        await page.wait_for_function("window.__drugModels.getState().variant==='spac_control' && !window.__drugModels.getState().playDisabled")
        source_info('spac_control')
        await page.evaluate('window.__drugModels.play(); window.__spacPlayback.focus()')
        await page.wait_for_function("window.__spacPlayback.getState().active")
        await page.evaluate('window.__drugModels.seek(.5)')
        control = await page.evaluate('window.__spacPlayback.getState()')
        check(control['movingAgents'] == 120 and len(control['trailTypes']) == 2 and control['trailSegments'] == 1320, 'control uses its own source trajectories without borrowing QSP or Cd44 motion', control)
        check(control['endpointMaxError'] < .002, 'control trajectory endpoints match source positions', control['endpointMaxError'])
        check(not report['console_errors'], 'zero console errors', report['console_errors'])
        check(not report['page_errors'], 'zero page errors', report['page_errors'])
        check(not report['http_404'], 'zero HTTP 404', report['http_404'])
        report['performance'] = await page.evaluate("({resources:performance.getEntriesByType('resource').length,encodedBytes:performance.getEntriesByType('resource').reduce((s,e)=>s+(e.encodedBodySize||0),0)})")
        await browser.close()
    report['passed'] = sum(x['pass'] for x in report['checks']); report['failed'] = sum(not x['pass'] for x in report['checks'])
    (RUN/'browser_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print(f"RESULT {report['passed']} passed, {report['failed']} failed", flush=True)
    if report['failed']: raise SystemExit(1)

try:
    asyncio.run(main())
finally:
    proc.terminate(); proc.wait(timeout=10); SERVER_LOG.close()
