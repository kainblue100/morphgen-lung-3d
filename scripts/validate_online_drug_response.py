# -*- coding: utf-8 -*-
"""Server-only acceptance of deployed GitHub Pages drug response and LINCS virtual cell."""
import json
import os
import time
import urllib.request
from pathlib import Path

from playwright.sync_api import sync_playwright

COMMIT = os.environ.get('MORPHGEN_COMMIT', '52d92f363f2dc135712b177e4a6072eb76603ee2')
PAGE_URL = f'https://kainblue100.github.io/morphgen-lung-3d/viewer/drug_demo_preview.html?v={COMMIT[:7]}'
OUT = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/acceptance')
OUT.mkdir(parents=True, exist_ok=True)
report = {'commit': COMMIT, 'page_url': PAGE_URL, 'checks': {}}

# Pages can lag the git ref briefly. Poll at a bounded 10-second interval.
deadline = time.time() + 240
while True:
    try:
        with urllib.request.urlopen(PAGE_URL, timeout=30) as response:
            html = response.read().decode('utf-8')
        marker = 'function startLinkedResponse()' in html and './virtual_cell.js' in html and '__virtualCellModel' in html
        report['checks']['pages_serves_new_virtual_cell_version'] = marker
        if marker:
            break
    except Exception as exc:
        report['pages_poll_error'] = str(exc)
    if time.time() >= deadline:
        raise RuntimeError('GitHub Pages did not serve the virtual-cell version within 240 s')
    time.sleep(10)

with sync_playwright() as p:
    browser = p.chromium.launch(headless=True, args=['--no-sandbox', '--disable-dev-shm-usage', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
    page = browser.new_page(viewport={'width': 1440, 'height': 1000})
    page.set_default_timeout(120000)
    console_errors, page_errors, failed, bad = [], [], [], []
    page.on('console', lambda msg: console_errors.append(msg.text) if msg.type == 'error' else None)
    page.on('pageerror', lambda exc: page_errors.append(str(exc)))
    page.on('requestfailed', lambda req: failed.append(f'{req.url}: {req.failure}'))
    page.on('response', lambda res: bad.append(f'{res.status} {res.url}') if res.status >= 400 else None)
    page.goto(PAGE_URL, wait_until='domcontentloaded', timeout=120000)
    page.wait_for_function('window.__demoCtl && window.__demoCtl.ready() && window.__virtualCellCtl && window.__virtualCellCtl.report().loaded', timeout=120000)
    if page.locator('#atlas').is_visible():
        page.locator('#enterLungBtn').click()
        page.wait_for_timeout(500)
    vc = page.evaluate('window.__virtualCellCtl.validate()')
    report['virtual_cell_validation'] = vc
    report['checks']['three_real_lincs_signatures_valid'] = vc['pass'] and vc['signatures'] == 3
    report['checks']['distinct_signature_responses'] = vc['distinct_responses']
    report['virtual_cell_linkage'] = page.evaluate('''(()=>{
      const out={gemScale:__virtualCellModel.responseScale('gemcitabine'),gemOption:[...document.querySelectorAll('#drugSel option')].some(o=>o.value==='gemcitabine')};
      for(const drug of ['doxorubicin','paclitaxel']) {document.getElementById('drugSel').value=drug;const sim=__simCtl.compute();out[drug]=sim.virtual_cell;}
      return out;
    })()''')
    for drug in ('doxorubicin', 'paclitaxel'):
        linked = report['virtual_cell_linkage'][drug]
        report['checks'][f'{drug}_online_signature_emax_linkage'] = linked['status'] == 'linked' and linked['signature_id'] and linked['source'].startswith('https://lincs-dcic.s3.amazonaws.com/') and 0.75 <= linked['emax_multiplier_applied'] <= 1.25
    report['checks']['gemcitabine_online_expression_only'] = report['virtual_cell_linkage']['gemScale'] is None and not report['virtual_cell_linkage']['gemOption']
    page.locator('#vcOpenBtn').click()
    page.wait_for_timeout(300)
    page.screenshot(path=str(OUT / 'online_virtual_cell.png'))
    report['virtual_cell_screenshot'] = str(OUT / 'online_virtual_cell.png')
    page.keyboard.press('Escape')
    acceptance = page.evaluate('window.__demoCtl.runAcceptance()')
    report['acceptance'] = acceptance
    for key, value in acceptance.items():
        if isinstance(value, bool):
            report['checks'][key] = value
    page.evaluate('window.__demoCtl.start()')
    report['state_10s'] = page.evaluate('window.__demoCtl.setT(10)')
    page.locator('#explorer').scroll_into_view_if_needed()
    page.wait_for_timeout(250)
    screenshot = OUT / 'online_drug_response.png'
    page.screenshot(path=str(screenshot))
    report['screenshot'] = str(screenshot)
    report['runtime'] = {
        'console_errors': console_errors,
        'page_errors': page_errors,
        'request_failures': failed,
        'http_errors': bad,
        'resource_count': page.evaluate("performance.getEntriesByType('resource').length"),
        'resource_transfer_bytes': page.evaluate("performance.getEntriesByType('resource').reduce((a,e)=>a+(e.transferSize||0),0)"),
    }
    report['checks']['zero_console_errors'] = not console_errors and not page_errors and not page.evaluate('window.__errs')
    report['checks']['zero_404'] = not bad
    report['checks']['zero_request_failures'] = not failed
    browser.close()

report['all_pass'] = bool(report['checks']) and all(report['checks'].values())
with open(OUT / 'online_acceptance_report.json', 'w', encoding='utf-8') as handle:
    json.dump(report, handle, ensure_ascii=False, indent=2)
print(json.dumps({'all_pass': report['all_pass'], 'page_url': PAGE_URL, 'commit': COMMIT,
                  'checks': report['checks'], 'runtime': report.get('runtime')}, ensure_ascii=False, indent=2), flush=True)
if not report['all_pass']:
    raise SystemExit(1)
