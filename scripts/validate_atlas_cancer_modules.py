# -*- coding: utf-8 -*-
"""Server-only browser acceptance for the multi-cancer human atlas cover."""
import functools
import http.server
import json
import os
import socketserver
import threading
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

BASE = Path('/mnt/storage/bzhang/morphgen')
ROOT = BASE / 'runs/site_preview'
OUT = Path(os.environ.get('ATLAS_OUT', str(ROOT / 'acceptance_atlas_cancer_modules')))
OUT.mkdir(parents=True, exist_ok=True)
PUBLIC_URL = os.environ.get('ATLAS_PUBLIC_URL')
LOG = []


def log(message):
    line = f'[{time.strftime("%Y-%m-%d %H:%M:%S")}] {message}'
    print(line, flush=True)
    LOG.append(line)


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, fmt, *args):
        pass


server = None
thread = None
if PUBLIC_URL:
    url = PUBLIC_URL
else:
    server = socketserver.ThreadingTCPServer(
        ('127.0.0.1', 0), functools.partial(Quiet, directory=str(ROOT)))
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    url = f'http://127.0.0.1:{port}/'

report = {
    'url': url,
    'release_commit': os.environ.get('RELEASE_COMMIT'),
    'server_root': str(ROOT),
    'checks': {},
    'viewports': {},
    'screenshots': {},
}

try:
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, args=[
            '--no-sandbox', '--disable-dev-shm-usage', '--use-angle=swiftshader',
            '--enable-unsafe-swiftshader'])
        context = browser.new_context(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1)
        page = context.new_page()
        page.set_default_timeout(120000)
        console_errors, page_errors, failed, bad = [], [], [], []
        page.on('console', lambda msg: console_errors.append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda exc: page_errors.append(str(exc)))
        page.on('requestfailed', lambda req: failed.append(f'{req.url}: {req.failure}'))
        page.on('response', lambda res: bad.append(f'{res.status} {res.url}') if res.status >= 400 else None)

        log('load atlas cover and wait for complete application')
        page.goto(url, wait_until='domcontentloaded', timeout=120000)
        page.wait_for_function('window.__atlasCtl && window.__appReadyWithAtlas', timeout=120000)
        page.wait_for_function("document.querySelector('.human-figure img')?.complete && document.querySelector('.human-figure img')?.naturalWidth === 1024")
        page.wait_for_timeout(700)

        atlas = page.evaluate('window.__atlasCtl.report()')
        report['atlas'] = atlas
        report['checks']['atlas_initially_visible'] = atlas['atlasVisible']
        report['checks']['three_planned_cancer_modules'] = atlas['futureCancerModules'] == ['食管癌', '乳腺癌', '肝癌']
        report['checks']['unavailable_organs_disabled'] = atlas['futureOrgansDisabled'] == 6
        report['checks']['lung_remains_enabled'] = atlas['lungEnabled']

        for width, height in [(1440, 1000), (1024, 900), (768, 900), (375, 844)]:
            log(f'check responsive cover at {width}x{height}')
            page.set_viewport_size({'width': width, 'height': height})
            page.wait_for_timeout(350)
            metrics = page.evaluate('''() => {
              const visible = el => {
                const s = getComputedStyle(el), r = el.getBoundingClientRect();
                return s.display !== 'none' && s.visibility !== 'hidden' && r.width > 0 && r.height > 0;
              };
              const within = r => r.left >= -1 && r.right <= innerWidth + 1 && r.top >= -1 && r.bottom <= innerHeight + 1;
              const figure = document.querySelector('.human-figure').getBoundingClientRect();
              const lung = document.querySelector('#atlasLungs').getBoundingClientRect();
              const markers = [...document.querySelectorAll('.atlas-marker-copy')].filter(visible);
              const chips = [...document.querySelectorAll('.atlas-mobile-modules span')].filter(visible);
              const labels = [...markers, ...chips].map(el => ({text: el.textContent, rect: el.getBoundingClientRect().toJSON()}));
              const labelRects = labels.map(x => x.rect);
              const overlaps = [];
              for (let i = 0; i < labelRects.length; i++) for (let j = i + 1; j < labelRects.length; j++) {
                const a = labelRects[i], b = labelRects[j];
                if (Math.min(a.right,b.right) > Math.max(a.left,b.left) && Math.min(a.bottom,b.bottom) > Math.max(a.top,b.top)) overlaps.push([labels[i].text, labels[j].text]);
              }
              const navText = document.querySelector('.atlas-organ-list').innerText;
              const navHeights = [...document.querySelectorAll('.atlas-organ')].map(el => el.getBoundingClientRect().height);
              return {
                width: innerWidth,
                scrollWidth: document.documentElement.scrollWidth,
                noHorizontalOverflow: document.documentElement.scrollWidth <= innerWidth + 1,
                figureWithinViewport: within(figure),
                lungWithinViewport: within(lung),
                lungTargetAtLeast44px: lung.width >= 44 && lung.height >= 44,
                markerMode: markers.length === 3 && chips.length === 0,
                compactMode: markers.length === 0 && chips.length === 3,
                labelsWithinViewport: labelRects.length === 3 && labelRects.every(within),
                labelOverlaps: overlaps,
                navIncludesNewModules: navText.includes('乳腺 / Breast') && navText.includes('食管 / Esophagus') && navText.includes('肝脏 / Liver'),
                navRowsCompact: navHeights.every(height => height <= 64)
              };
            }''')
            report['viewports'][str(width)] = metrics
            report['checks'][f'{width}_no_horizontal_overflow'] = metrics['noHorizontalOverflow']
            report['checks'][f'{width}_figure_and_lung_visible'] = metrics['figureWithinViewport'] and metrics['lungWithinViewport']
            report['checks'][f'{width}_lung_target_size'] = metrics['lungTargetAtLeast44px']
            report['checks'][f'{width}_three_labels_visible'] = metrics['markerMode'] if width > 1280 else metrics['compactMode']
            report['checks'][f'{width}_labels_within_viewport'] = metrics['labelsWithinViewport']
            report['checks'][f'{width}_labels_do_not_overlap'] = not metrics['labelOverlaps']
            report['checks'][f'{width}_navigation_lists_modules'] = metrics['navIncludesNewModules']
            report['checks'][f'{width}_navigation_rows_compact'] = metrics['navRowsCompact']
            screenshot = OUT / f'atlas_{width}.png'
            page.screenshot(path=str(screenshot), full_page=True)
            report['screenshots'][str(width)] = str(screenshot)

        log('verify lung hotspot and return navigation remain functional')
        page.set_viewport_size({'width': 1440, 'height': 1000})
        page.locator('#atlasLungs').click()
        page.wait_for_timeout(400)
        report['checks']['lung_hotspot_enters_model'] = not page.evaluate('window.__atlasCtl.visible()')
        page.locator('#atlasBackBtn').click()
        page.wait_for_timeout(250)
        report['checks']['back_restores_cover'] = page.evaluate('window.__atlasCtl.visible()')
        page.locator('#atlasLungs').focus()
        page.keyboard.press('Enter')
        page.wait_for_timeout(250)
        report['checks']['keyboard_lung_entry_works'] = not page.evaluate('window.__atlasCtl.visible()')

        report['runtime'] = {
            'console_errors': console_errors,
            'page_errors': page_errors,
            'request_failures': failed,
            'http_errors': bad,
            'resource_count': page.evaluate("performance.getEntriesByType('resource').length"),
            'resource_transfer_bytes': page.evaluate("performance.getEntriesByType('resource').reduce((a,e)=>a+(e.transferSize||0),0)"),
        }
        report['checks']['zero_console_or_page_errors'] = not console_errors and not page_errors and not page.evaluate('window.__errs')
        report['checks']['zero_http_errors'] = not bad
        report['checks']['zero_request_failures'] = not failed
        browser.close()
finally:
    if server:
        server.shutdown()
        server.server_close()
    if thread:
        thread.join(timeout=5)
    log('temporary server stopped' if server else 'public acceptance finished')

report['all_pass'] = bool(report['checks']) and all(report['checks'].values())
report['log'] = LOG
with open(OUT / 'report.json', 'w', encoding='utf-8') as f:
    json.dump(report, f, ensure_ascii=False, indent=2)
with open(OUT / 'acceptance.log', 'w', encoding='utf-8') as f:
    f.write('\n'.join(LOG) + '\n')
log(f'ALL_PASS={report["all_pass"]}')
print(json.dumps({'all_pass': report['all_pass'], 'checks': report['checks'], 'runtime': report.get('runtime')}, ensure_ascii=False, indent=2), flush=True)
