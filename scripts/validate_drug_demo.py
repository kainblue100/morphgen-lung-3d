# -*- coding: utf-8 -*-
"""Server-only browser acceptance for KIMI-DRUG-DEMO-01-ROI."""
import functools, http.server, json, os, socketserver, threading, time
from pathlib import Path
from playwright.sync_api import sync_playwright

BASE = Path('/mnt/storage/bzhang/morphgen')
ROOT = BASE / 'runs/drug_demo_preview'
OUT = ROOT / 'acceptance'
OUT.mkdir(parents=True, exist_ok=True)
LOG = []

def log(msg):
    line = f'[{time.strftime("%Y-%m-%d %H:%M:%S")}] {msg}'
    print(line, flush=True); LOG.append(line)

class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, fmt, *args): pass

Handler = functools.partial(Quiet, directory=str(ROOT))
server = socketserver.ThreadingTCPServer(('127.0.0.1', 0), Handler)
port = server.server_address[1]
thread = threading.Thread(target=server.serve_forever, daemon=True)
thread.start()
url = f'http://127.0.0.1:{port}/drug_demo_preview.html'
log(f'private server preview {url}')
report = {'preview_url_temporary': url, 'server_root': str(ROOT), 'checks': {}, 'screenshots': {}}

try:
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, args=['--no-sandbox', '--disable-dev-shm-usage', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        context = browser.new_context(viewport={'width': 1440, 'height': 900}, device_scale_factor=1)
        page = context.new_page()
        console_errors, page_errors, failed, bad_responses = [], [], [], []
        page.on('console', lambda msg: console_errors.append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda exc: page_errors.append(str(exc)))
        page.on('requestfailed', lambda req: failed.append(f'{req.url}: {req.failure}'))
        page.on('response', lambda res: bad_responses.append(f'{res.status} {res.url}') if res.status >= 400 else None)
        log('load preview')
        page.goto(url, wait_until='domcontentloaded', timeout=120000)
        page.wait_for_function('window.__demoCtl && window.__demoCtl.ready()', timeout=120000)
        page.wait_for_timeout(1200)
        if page.locator('#atlas').is_visible():
            page.locator('#enterLungBtn').click(); page.wait_for_timeout(500)
        report['initial'] = page.evaluate('window.__demoCtl.report()')
        report['checks']['zero_console_errors'] = not console_errors and not page_errors
        report['checks']['zero_404'] = not bad_responses
        report['checks']['zero_request_failures'] = not failed
        log('run deterministic acceptance')
        report['acceptance'] = page.evaluate('window.__demoCtl.runAcceptance()')
        for key, value in report['acceptance'].items():
            if isinstance(value, bool): report['checks'][key] = value
        log('capture 0/2/4/6/10 second delivery-response keyframes')
        page.evaluate('window.__demoCtl.start()')
        for t in (0, 2, 4, 6, 10):
            state = page.evaluate(f'window.__demoCtl.setT({t})')
            page.wait_for_timeout(150)
            path = OUT / f'frame_{t}s.png'
            page.screenshot(path=str(path), full_page=False)
            report['screenshots'][f'{t}s'] = str(path)
            report[f'state_{t}s'] = state
            log(f'captured {path}')
        page.locator('#explorer').scroll_into_view_if_needed(); page.wait_for_timeout(150)
        panel_path = OUT / 'response_panel_10s.png'; page.screenshot(path=str(panel_path), full_page=False)
        report['screenshots']['response_panel_10s'] = str(panel_path)
        report['checks']['volume_visible_in_panel_at_10s'] = '目标相对体积' in page.locator('#simClock').inner_text()
        log('check cutaway, data colours, rotation and reset')
        page.evaluate('window.__demoCtl.start()')
        page.evaluate('window.__demoCtl.setT(4)')
        page.locator('#demoClip').check(); page.wait_for_timeout(100)
        cut = OUT / 'cutaway_4s.png'; page.screenshot(path=str(cut)); report['screenshots']['cutaway'] = str(cut)
        report['checks']['cutaway_applies'] = page.evaluate("(()=>{let n=-1;__app.scene.traverse(o=>{if(o.userData&&o.userData.id==='MDA_lung2:ROI01:c2:label-4')n=o.material.clippingPlanes.length});return n})()") > 0
        page.locator('#demoClip').uncheck()
        page.locator('#demoData').check(); page.wait_for_timeout(100)
        data = OUT / 'data_mode_4s.png'; page.screenshot(path=str(data)); report['screenshots']['data_mode'] = str(data)
        page.locator('#demoData').uncheck()
        before = page.evaluate('window.__app.camera.position.toArray()')
        page.mouse.move(380, 410); page.mouse.down(); page.mouse.move(480, 450, steps=8); page.mouse.up(); page.wait_for_timeout(200)
        after = page.evaluate('window.__app.camera.position.toArray()')
        report['checks']['rotation_changes_camera'] = before != after
        page.locator('#demoResetBtn').click(); page.wait_for_timeout(100)
        report['checks']['reset_button_restores_idle'] = not page.evaluate('window.__demoCtl.report().active')
        page.evaluate('window.__demoCtl.play()'); page.wait_for_timeout(7000)
        auto_state = page.evaluate('window.__demoCtl.report()')
        report['checks']['real_clock_enters_linked_response'] = auto_state['active'] and auto_state['hasLinkedSim'] and auto_state['simTimeHours'] > 0 and any(e['type'] == 'arrival_threshold_crossed' for e in auto_state['events'])
        report['auto_play_response'] = auto_state
        page.wait_for_timeout(6500)
        auto_final = page.evaluate('window.__demoCtl.report()')
        report['checks']['real_clock_response_completes_without_auto_reset'] = auto_final['active'] and not auto_final['autoPlaying'] and auto_final['simTimeHours'] >= 167.9
        report['auto_play_final'] = auto_final
        page.evaluate('window.__demoCtl.reset()')
        report['final'] = page.evaluate('window.__demoCtl.report()')
        report['runtime'] = {
            'console_errors': console_errors, 'page_errors': page_errors,
            'request_failures': failed, 'http_errors': bad_responses,
            'resource_count': page.evaluate("performance.getEntriesByType('resource').length"),
            'resource_transfer_bytes': page.evaluate("performance.getEntriesByType('resource').reduce((a,e)=>a+(e.transferSize||0),0)"),
        }
        report['checks']['zero_console_errors'] = not console_errors and not page_errors and not report['final']['errors']
        report['checks']['zero_404'] = not bad_responses
        report['checks']['zero_request_failures'] = not failed
        log('load current public version as control')
        control = context.new_page()
        control_errors = []
        control.on('pageerror', lambda exc: control_errors.append(str(exc)))
        try:
            control.goto('https://kainblue100.github.io/morphgen-lung-3d/viewer/hybrid.html', wait_until='domcontentloaded', timeout=120000)
            control.wait_for_function('window.__app && window.__simCtl', timeout=120000)
            control.wait_for_timeout(800)
            report['online_control'] = {
                'url': control.url,
                'version_expected': '025277a',
                'has_independent_demo_button': control.evaluate("!!document.getElementById('demoBtn')"),
                'coda_vessel_visible_default': control.evaluate("!!document.querySelector('canvas') && window.__app.scene.children.length > 0 && (()=>{let found=false;__app.scene.traverse(o=>{if(o.userData&&o.userData.key==='coda_vasculature_warped')found=o.visible});return found})()"),
                'errors': control_errors,
            }
            path = OUT / 'online_control.png'; control.screenshot(path=str(path)); report['screenshots']['online_control'] = str(path)
        except Exception as exc:
            report['online_control'] = {'error': str(exc), 'errors': control_errors}
        control.close()
        browser.close()
finally:
    server.shutdown(); server.server_close(); thread.join(timeout=5)
    log('temporary server stopped')

bool_checks = [v for v in report['checks'].values() if isinstance(v, bool)]
report['all_pass'] = bool(bool_checks) and all(bool_checks)
report['log'] = LOG
with open(OUT / 'acceptance_report.json', 'w', encoding='utf-8') as f:
    json.dump(report, f, ensure_ascii=False, indent=2)
with open(OUT / 'acceptance.log', 'w', encoding='utf-8') as f:
    f.write('\n'.join(LOG) + '\n')
log(f"ALL_PASS={report['all_pass']}")
print(json.dumps({'all_pass': report['all_pass'], 'checks': report['checks'], 'runtime': report.get('runtime'), 'online_control': report.get('online_control')}, ensure_ascii=False, indent=2), flush=True)
