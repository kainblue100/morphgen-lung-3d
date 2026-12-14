# -*- coding: utf-8 -*-
"""Server-only real-browser acceptance for atlas, airway and Visium overlay."""
import functools, http.server, json, socketserver, threading, time
from pathlib import Path
from playwright.sync_api import sync_playwright

BASE = Path('/mnt/storage/bzhang/morphgen')
ROOT = BASE / 'runs/drug_demo_preview'
OUT = ROOT / 'acceptance_atlas_spatial'
OUT.mkdir(parents=True, exist_ok=True)
LOG = []
def log(msg):
    line = f'[{time.strftime("%Y-%m-%d %H:%M:%S")}] {msg}'
    print(line, flush=True); LOG.append(line)
class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, fmt, *args): pass
server = socketserver.ThreadingTCPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=str(ROOT)))
port = server.server_address[1]
thread = threading.Thread(target=server.serve_forever, daemon=True); thread.start()
url = f'http://127.0.0.1:{port}/drug_demo_preview.html'
report = {'preview_url_temporary': url, 'server_root': str(ROOT), 'checks': {}, 'screenshots': {}}
try:
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, args=['--no-sandbox','--disable-dev-shm-usage','--use-angle=swiftshader','--enable-unsafe-swiftshader'])
        context = browser.new_context(viewport={'width': 1440, 'height': 900}, device_scale_factor=1)
        page = context.new_page()
        page.set_default_timeout(120000)
        console_errors, page_errors, failed, bad = [], [], [], []
        page.on('console', lambda msg: console_errors.append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda exc: page_errors.append(str(exc)))
        page.on('requestfailed', lambda req: failed.append(f'{req.url}: {req.failure}'))
        page.on('response', lambda res: bad.append(f'{res.status} {res.url}') if res.status >= 400 else None)
        log('load human atlas and wait for complete app')
        page.goto(url, wait_until='domcontentloaded', timeout=120000)
        page.wait_for_function('window.__appReadyWithAtlas && window.__demoCtl && window.__demoCtl.ready()', timeout=120000)
        page.wait_for_timeout(800)
        report['atlas'] = page.evaluate('window.__atlasCtl.report()')
        report['checks']['atlas_initially_visible'] = report['atlas']['atlasVisible']
        report['checks']['future_organ_slots_disabled'] = report['atlas']['futureOrgansDisabled'] == 6
        report['checks']['planned_cancer_modules'] = report['atlas']['futureCancerModules'] == ['食管癌', '乳腺癌', '肝癌']
        page.screenshot(path=str(OUT/'atlas.png')); report['screenshots']['atlas'] = str(OUT/'atlas.png')
        page.locator('#enterLungBtn').click(); page.wait_for_timeout(500)
        report['checks']['lung_entry_works'] = not page.evaluate('window.__atlasCtl.visible()')
        page.screenshot(path=str(OUT/'lung_overview.png')); report['screenshots']['lung_overview'] = str(OUT/'lung_overview.png')
        log('toggle real CODA airway independently')
        page.locator('#airwayBtn').click(); page.wait_for_timeout(350)
        report['airway'] = page.evaluate('window.__airwayCtl.report()')
        report['checks']['airway_button_reveals_coda_bronchioles'] = report['airway']['visible'] and not report['airway']['compareEnabled']
        page.screenshot(path=str(OUT/'airway.png')); report['screenshots']['airway'] = str(OUT/'airway.png')
        page.locator('#airwayBtn').click()
        log('enable measured Visium overlay and switch genes')
        camera_before = page.evaluate('window.__app.camera.position.toArray()')
        page.locator('#spatialBtn').click()
        page.wait_for_function('window.__spatialCtl.report().active && window.__spatialCtl.report().ready', timeout=120000)
        page.wait_for_timeout(500)
        s5 = page.evaluate('window.__spatialCtl.report()')
        report['spatial_s5'] = s5
        report['checks']['s5_real_spot_count'] = s5['spotCount'] == 1170
        report['checks']['finite_embedded_positions'] = s5['finitePositions']
        report['checks']['log_scale_not_raw_count_claim'] = 'log-normalized' in s5['expressionScale'] and 'not raw UMI' in s5['expressionScale']
        report['checks']['forced_mapping_explicit'] = s5['mapping']['status'] == 'FORCED_CROSS_SPECIMEN_DISPLAY_MAPPING' and s5['mapping']['z_policy'].startswith('One measured section')
        page.screenshot(path=str(OUT/'spatial_S5_MKI67.png')); report['screenshots']['spatial_S5_MKI67'] = str(OUT/'spatial_S5_MKI67.png')
        page.locator('#spatialGene').select_option('VEGFA'); page.wait_for_timeout(250)
        report['checks']['gene_selector_updates_layer'] = page.evaluate('window.__spatialCtl.report().gene') == 'VEGFA'
        log('click an actual projected spot')
        xy = page.evaluate('''(()=>{const a=__app,r=a.renderer.domElement.getBoundingClientRect();a.root.updateMatrixWorld(true);a.camera.updateMatrixWorld(true);
          const pts=a.root.children.find(o=>o.userData&&o.userData.measuredExpression);const p=pts.geometry.attributes.position;
          const v=new a.THREE.Vector3().fromBufferAttribute(p,42).applyMatrix4(a.root.matrixWorld).project(a.camera);
          return {x:r.left+(v.x+1)*r.width/2,y:r.top+(1-v.y)*r.height/2};})()''')
        page.mouse.click(xy['x'], xy['y']); page.wait_for_timeout(250)
        selected = page.evaluate('window.__spatialCtl.report()')
        report['selected_spot'] = selected
        report['checks']['spot_click_displays_expression'] = selected['selectedSpot'] >= 0 and selected['value'] is not None
        page.screenshot(path=str(OUT/'spatial_S5_spot.png')); report['screenshots']['spatial_S5_spot'] = str(OUT/'spatial_S5_spot.png')
        page.locator('#spatialSlice').select_option('S7')
        page.wait_for_function('window.__spatialCtl.report().ready && window.__spatialCtl.report().slice === "S7" && window.__spatialCtl.report().spotCount === 1105', timeout=120000)
        page.wait_for_timeout(350)
        report['checks']['s7_slice_switch_works'] = page.evaluate('window.__spatialCtl.report().spotCount') == 1105
        page.screenshot(path=str(OUT/'spatial_S7_VEGFA.png')); report['screenshots']['spatial_S7_VEGFA'] = str(OUT/'spatial_S7_VEGFA.png')
        page.locator('#spatialBtn').click(); page.wait_for_timeout(250)
        camera_after = page.evaluate('window.__app.camera.position.toArray()')
        report['checks']['spatial_close_restores_camera'] = camera_before == camera_after
        report['checks']['spatial_close_hides_points'] = not page.evaluate('window.__spatialCtl.report().pointsVisible')
        log('return to atlas and enter through keyboard')
        page.locator('#atlasBackBtn').click(); page.wait_for_timeout(150)
        report['checks']['back_to_atlas_works'] = page.evaluate('window.__atlasCtl.visible()')
        page.locator('#atlasLungs').focus(); page.keyboard.press('Enter'); page.wait_for_timeout(250)
        report['checks']['keyboard_lung_entry_works'] = not page.evaluate('window.__atlasCtl.visible()')
        log('run unchanged drug-demo regression')
        report['drug_acceptance'] = page.evaluate('window.__demoCtl.runAcceptance()')
        for key, value in report['drug_acceptance'].items():
            if isinstance(value, bool): report['checks']['drug_' + key] = value
        page.evaluate('window.__demoCtl.reset()')
        report['runtime'] = {'console_errors': console_errors, 'page_errors': page_errors,
            'request_failures': failed, 'http_errors': bad,
            'resource_count': page.evaluate("performance.getEntriesByType('resource').length"),
            'resource_transfer_bytes': page.evaluate("performance.getEntriesByType('resource').reduce((a,e)=>a+(e.transferSize||0),0)")}
        report['checks']['zero_console_errors'] = not console_errors and not page_errors and not page.evaluate('window.__errs')
        report['checks']['zero_404'] = not bad
        report['checks']['zero_request_failures'] = not failed
        browser.close()
finally:
    server.shutdown(); server.server_close(); thread.join(timeout=5)
    log('temporary server stopped')
report['all_pass'] = bool(report['checks']) and all(report['checks'].values())
report['log'] = LOG
with open(OUT/'acceptance_report.json','w',encoding='utf-8') as f: json.dump(report,f,ensure_ascii=False,indent=2)
with open(OUT/'acceptance.log','w',encoding='utf-8') as f: f.write('\n'.join(LOG)+'\n')
log(f"ALL_PASS={report['all_pass']}")
print(json.dumps({'all_pass':report['all_pass'],'checks':report['checks'],'runtime':report.get('runtime')},ensure_ascii=False,indent=2),flush=True)
