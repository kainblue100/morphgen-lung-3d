from __future__ import annotations

import hashlib
import json
import os
import platform
import socket
import threading
import time
import traceback
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-brain')
DOCS = ROOT / 'docs'
DATA = DOCS / 'viewer/data/brain'
OUT = ROOT / 'runs/brain_acceptance'
OUT.mkdir(parents=True, exist_ok=True)
manifest = json.loads((DATA / 'manifest.json').read_text(encoding='utf-8'))
checks = []


def record(name, ok, detail=''):
    checks.append({'name': name, 'status': 'PASS' if ok else 'FAIL', 'detail': detail})
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}", flush=True)


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


for name, expected in manifest['assets'].items():
    path = DATA / name
    record(f'asset hash: {name}', path.exists() and path.stat().st_size == expected['bytes'] and sha256(path) == expected['sha256'])
record('all four runs present', manifest['recording']['run_window_counts'].keys() == {'0', '1', '2', '3'}, str(manifest['recording']['run_window_counts']))
record('actual token shape', manifest['model']['token_shape'] == [manifest['recording']['window_count'], 12, 192], str(manifest['model']['token_shape']))
record('pinned model revision', manifest['model']['revision'] == 'ac2d45b0aa5da5dd93c96b5ae90b2204d1b9a769')
record('only iEEG ran inference', manifest['devices']['ieeg']['status'] == 'real_inference_complete' and all(v['status'] == 'not_run' for k, v in manifest['devices'].items() if k != 'ieeg'))
record('brain source has no random values', 'Math.random' not in (DOCS / 'viewer/brain_organ.js').read_text(encoding='utf-8'))


class QuietHandler(SimpleHTTPRequestHandler):
    def log_message(self, fmt, *args):
        pass


with socket.socket() as s:
    s.bind(('127.0.0.1', 0))
    port = s.getsockname()[1]
handler = partial(QuietHandler, directory=str(DOCS))
httpd = ThreadingHTTPServer(('127.0.0.1', port), handler)
httpd.daemon_threads = True
thread = threading.Thread(target=httpd.serve_forever, daemon=True)
thread.start()
base = f'http://127.0.0.1:{port}/viewer/'
browser = None

try:
    with sync_playwright() as p:
        executable = '/home/bzhang/.cache/ms-playwright/chromium-1259/chrome-linux64/chrome'
        browser = p.chromium.launch(executable_path=executable, headless=True, args=['--no-sandbox', '--disable-dev-shm-usage', '--enable-unsafe-swiftshader', '--use-angle=swiftshader'])
        context = browser.new_context(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1)
        page = context.new_page()
        errors, bad_responses, failed_requests = [], [], []
        page.on('pageerror', lambda e: errors.append(str(e)))
        page.on('console', lambda m: errors.append(m.text) if m.type == 'error' else None)
        page.on('response', lambda r: bad_responses.append(f'{r.status} {r.url}') if r.status >= 400 else None)
        page.on('requestfailed', lambda r: failed_requests.append(f'{r.url}: {r.failure}'))
        started = time.time()
        page.goto(base + 'brain_organ.html', wait_until='networkidle', timeout=120000)
        page.wait_for_function('window.__brainReady === true', timeout=120000)
        report = page.evaluate('window.__brainApp.report()')
        record('desktop cold load', report['ready'], json.dumps(report, ensure_ascii=False))
        record('cold load under 30 s', time.time() - started < 30, f'{time.time()-started:.2f}s')
        record('real 3D geometry rendered', report['vertices'] > 10000 and report['faces'] > 20000 and report['contacts'] == 6, f"{report['vertices']} vertices; {report['faces']} faces")
        record('all windows loaded', report['windows'] == manifest['recording']['window_count'])
        page.screenshot(path=str(OUT / '01_brain_desktop.png'))

        for device in ['eeg', 'meg', 'fmri', 'fnirs']:
            page.locator(f'[data-device="{device}"]').click()
            state = page.evaluate('window.__brainApp.state.device')
            note = page.locator('#deviceNote').inner_text()
            disabled = page.locator('#runSelect').is_disabled()
            record(f'{device} honest no-data mode', state == device and '未运行' in note and disabled and page.locator('body').evaluate("e=>e.classList.contains('no-device-data')"))
        page.locator('[data-device="ieeg"]').click()
        record('return to iEEG', page.evaluate('window.__brainApp.state.device') == 'ieeg' and not page.locator('#runSelect').is_disabled())

        page.locator('[data-view="signal"]').click()
        record('measured signal mode', page.evaluate('window.__brainApp.state.view') == 'signal')
        page.screenshot(path=str(OUT / '02_brain_signal.png'))
        page.locator('[data-view="tokens"]').click()
        record('real token mode', page.evaluate('window.__brainApp.state.view') == 'tokens')
        page.locator('[data-collapse="tokenBody"]').click()
        page.locator('#channelSelect').select_option('2')
        record('contact drawer and channel selection', page.evaluate('window.__brainApp.state.selectedChannel') == 2 and 'Run 0' in page.locator('#drawerMeta').inner_text())
        record('token readout is finite', 'NaN' not in page.locator('#tokenReadout').inner_text() and 'token L2' in page.locator('#tokenReadout').inner_text())
        page.screenshot(path=str(OUT / '03_brain_tokens.png'))

        page.locator('#runSelect').select_option('1')
        page.wait_for_timeout(250)
        record('run 1 switches real output', page.evaluate('window.__brainApp.state.run') == 1)
        wave = page.locator('#waveCanvas').evaluate('c=>c.getContext("2d").getImageData(0,0,c.width,c.height).data.length')
        record('run 1 has no misleading trace cursor', '切回 Run 0' in page.locator('#traceCursor').inner_text())
        record('run 1 token readout remains finite', 'NaN' not in page.locator('#tokenReadout').inner_text())
        page.locator('#runSelect').select_option('0')
        page.evaluate('window.__brainApp.setWindow(20)')
        before = page.evaluate('window.__brainApp.state.window')
        page.locator('#playBtn').click()
        page.wait_for_timeout(1200)
        after = page.evaluate('window.__brainApp.state.window')
        record('analysis-window playback advances', after != before, f'{before} -> {after}')
        page.locator('#playBtn').click()
        record('playback pauses', not page.evaluate('window.__brainApp.state.playing'))
        page.evaluate('window.__brainApp.setWindow(20)')

        color_before = page.evaluate("(()=>{const m=window.__brainApp.scene.getObjectByName('fsaverage-pial');const a=m.geometry.attributes.color.array;let s=0;for(let i=0;i<a.length;i+=97)s+=a[i];return s})()")
        page.locator('#parcellationToggle').check()
        color_after = page.evaluate("(()=>{const m=window.__brainApp.scene.getObjectByName('fsaverage-pial');const a=m.geometry.attributes.color.array;let s=0;for(let i=0;i<a.length;i+=97)s+=a[i];return s})()")
        record('cortical parcellation changes mesh colors', color_before != color_after and page.evaluate('window.__brainApp.state.parcellation'))
        page.evaluate('window.__brainApp.showRegion(5)')
        record('region selection opens evidence drawer', page.evaluate('window.__brainApp.state.region') == 5 and '群体模板' in page.locator('#drawerMeta').inner_text())
        page.screenshot(path=str(OUT / '04_brain_parcellation.png'))
        page.locator('#parcellationToggle').uncheck()
        page.locator('#closeDrawer').click()

        page.locator('#cutawayToggle').check()
        clip_count = page.evaluate("window.__brainApp.scene.getObjectByName('fsaverage-pial').material.clippingPlanes.length")
        record('cutaway applies real clipping plane', clip_count == 1 and not page.locator('#cutSlider').is_disabled())
        page.locator('#cutSlider').evaluate("e=>{e.value=25;e.dispatchEvent(new Event('input',{bubbles:true}))}")
        record('cutaway slider updates physical position', page.evaluate("window.__brainApp.scene.getObjectByName('fsaverage-pial').material.clippingPlanes[0].constant") == 25)
        page.screenshot(path=str(OUT / '05_brain_cutaway.png'))
        page.locator('#cutawayToggle').uncheck()
        page.locator('#opacitySlider').evaluate("e=>{e.value=.5;e.dispatchEvent(new Event('input',{bubbles:true}))}")
        record('opacity control updates material', abs(page.evaluate("window.__brainApp.scene.getObjectByName('fsaverage-pial').material.opacity") - .5) < 1e-6)
        page.locator('#opacitySlider').evaluate("e=>{e.value=.94;e.dispatchEvent(new Event('input',{bubbles:true}))}")
        page.locator('#contactsToggle').uncheck()
        record('contact visibility toggle works', not page.evaluate("window.__brainApp.scene.children.filter(x=>x.type==='Group').some(x=>x.children.some(y=>y.userData.channel!==undefined) && x.visible)"))
        page.locator('#contactsToggle').check()
        page.locator('#rotateView').click()
        record('auto rotation toggle works', page.evaluate('window.__brainApp.controls.autoRotate'))
        page.locator('#rotateView').click()
        page.locator('#panelToggle').click()
        record('panel hide works', page.locator('body').evaluate("e=>e.classList.contains('panel-hidden')"))
        page.locator('#panelToggle').click()
        page.locator('[data-view="anatomy"]').click()
        page.evaluate('window.__brainApp.showChannel(0)')
        page.locator('#focusSelection').click()
        record('contact focus updates camera target', page.evaluate("window.__brainApp.controls.target.distanceTo(window.__brainApp.scene.children.flatMap(x=>x.children||[]).find(x=>x.userData.channel===0).position)") < 1e-6)
        page.locator('#resetView').click()
        page.locator('#closeDrawer').click()
        record('desktop has zero JS errors', not errors, str(errors))
        record('desktop has zero HTTP errors', not bad_responses, str(bad_responses))
        record('desktop has zero failed local requests', not [x for x in failed_requests if f'127.0.0.1:{port}' in x], str(failed_requests))

        page.goto(base + 'brain_methodology.html', wait_until='networkidle', timeout=120000)
        page.wait_for_function("document.getElementById('loadStatus').textContent.includes('已核验')", timeout=30000)
        record('methodology shows actual run manifest', 'token' in page.locator('#loadStatus').inner_text() and 'r =' in page.locator('#ubmMean').inner_text())
        record('raw measured trace image loaded', page.locator('.raw-figure img').evaluate('e=>e.complete && e.naturalWidth>500'))
        page.screenshot(path=str(OUT / '06_brain_methodology.png'), full_page=True)

        page.goto(base + 'drug_demo_preview.html', wait_until='domcontentloaded', timeout=120000)
        page.wait_for_function('window.__atlasCtl !== undefined', timeout=120000)
        atlas = page.evaluate('window.__atlasCtl.report()')
        record('atlas brain entry enabled', atlas['brainEnabled'] and atlas['lungEnabled'] and atlas['breastEnabled'], json.dumps(atlas, ensure_ascii=False))
        page.locator('#atlasBrainPanelSelect').click()
        record('atlas brain detail opens', page.evaluate('window.__atlasCtl.report().brainDetailVisible'))
        page.screenshot(path=str(OUT / '07_atlas_brain_entry.png'))
        page.locator('#enterBrainBtn').click()
        page.wait_for_url('**/brain_organ.html', timeout=30000)
        page.wait_for_function('window.__brainReady === true', timeout=120000)
        record('atlas brain link opens working 3D page', page.evaluate('window.__brainApp.report().ready'))

        page.goto(base + 'drug_demo_preview.html', wait_until='domcontentloaded', timeout=120000)
        page.wait_for_function('window.__atlasCtl !== undefined', timeout=120000)
        page.locator('#enterLungBtn').click()
        page.wait_for_function('window.__app && window.__app.renderer && window.__appReadyWithAtlas === true', timeout=120000)
        record('lung entry regression', page.locator('body').evaluate("e=>e.classList.contains('lung-active')") and page.evaluate('!!window.__app && !!window.__app.renderer'))
        page.evaluate('window.__atlasCtl.back()')
        record('lung return-to-atlas regression', page.evaluate('window.__atlasCtl.visible()'))

        page.goto(base + 'breast_organ.html', wait_until='domcontentloaded', timeout=120000)
        page.wait_for_function('window.__app && window.__app.ready === true', timeout=120000)
        record('breast page regression', page.evaluate('window.__app.ready'))
        context.close()

        mobile_context = browser.new_context(viewport={'width': 390, 'height': 844}, device_scale_factor=1, is_mobile=True, has_touch=True)
        mobile = mobile_context.new_page()
        mobile_errors = []
        mobile.on('pageerror', lambda e: mobile_errors.append(str(e)))
        mobile.goto(base + 'brain_organ.html', wait_until='networkidle', timeout=120000)
        mobile.wait_for_function('window.__brainReady === true', timeout=120000)
        record('mobile cold load', mobile.evaluate('window.__brainApp.report().ready'))
        record('mobile no horizontal overflow', mobile.evaluate('document.documentElement.scrollWidth <= innerWidth + 1'), str(mobile.evaluate('({width:innerWidth,scroll:document.documentElement.scrollWidth})')))
        mobile.locator('[data-device="eeg"]').click()
        record('mobile device control works', mobile.evaluate('window.__brainApp.state.device') == 'eeg')
        mobile.locator('[data-device="ieeg"]').click()
        mobile.screenshot(path=str(OUT / '08_brain_mobile.png'))
        record('mobile zero JS errors', not mobile_errors, str(mobile_errors))
        mobile_context.close()
        browser.close()
        browser = None
except Exception as exc:
    record('validation execution', False, f'{exc}\n{traceback.format_exc()}')
    if browser is not None:
        browser.close()
finally:
    httpd.shutdown()
    httpd.server_close()
    thread.join(timeout=5)

report = {
    'server': platform.node(),
    'timestamp': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
    'source_head': os.popen(f'git -C {ROOT} rev-parse HEAD').read().strip(),
    'model_revision': manifest['model']['revision'],
    'checks': checks,
    'passed': sum(c['status'] == 'PASS' for c in checks),
    'failed': sum(c['status'] == 'FAIL' for c in checks),
    'screenshots': sorted(p.name for p in OUT.glob('*.png')),
    'http_server_stopped': not thread.is_alive(),
}
(OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({'passed': report['passed'], 'failed': report['failed'], 'server_stopped': report['http_server_stopped'], 'output': str(OUT)}, indent=2), flush=True)
raise SystemExit(1 if report['failed'] else 0)
