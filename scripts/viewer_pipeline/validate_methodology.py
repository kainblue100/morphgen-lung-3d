# -*- coding: utf-8 -*-
"""Server-side Playwright acceptance for methodology.html and model entry."""
import asyncio, json, socket, subprocess, sys, time
from pathlib import Path
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview')
OUT = ROOT / 'acceptance_methodology'
OUT.mkdir(exist_ok=True)

def free_port():
    with socket.socket() as s:
        s.bind(('127.0.0.1', 0))
        return s.getsockname()[1]

async def main():
    port = free_port()
    server = subprocess.Popen([sys.executable, '-m', 'http.server', str(port), '--bind', '127.0.0.1', '--directory', str(ROOT)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    base = f'http://127.0.0.1:{port}'
    report = {'host': 'bzhang@10.13.8.200', 'preview_root': str(ROOT), 'viewports': {}, 'checks': {}, 'console_errors': [], 'page_errors': [], 'request_failed': [], 'http_errors': [], 'screenshots': []}
    try:
        await asyncio.sleep(1)
        async with async_playwright() as p:
            browser = await p.chromium.launch(headless=True, args=['--no-sandbox'])
            page = await browser.new_page(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1)
            page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
            page.on('pageerror', lambda exc: report['page_errors'].append(str(exc)))
            page.on('requestfailed', lambda req: report['request_failed'].append({'url': req.url, 'failure': str(req.failure)}))
            page.on('response', lambda res: report['http_errors'].append({'url': res.url, 'status': res.status}) if res.status >= 400 else None)
            await page.goto(base + '/methodology.html', wait_until='networkidle', timeout=90000)
            await page.wait_for_function("document.documentElement.dataset.methodologyReady === 'true'", timeout=30000)
            await page.wait_for_function("document.documentElement.dataset.connectivityReady === 'true'", timeout=30000)
            report['checks']['dynamic_tables'] = await page.evaluate("""() => ({
              matrixRows: document.querySelectorAll('#scMatrix tbody tr').length,
              lincsRows: document.querySelectorAll('#lincsRaw tbody tr').length,
              signatureRows: document.querySelectorAll('#signatureStats tbody tr').length,
              connectivityRows: document.querySelectorAll('#connectivityStats tbody tr').length,
              connectivityQcRows: document.querySelectorAll('#connectivityQc tbody tr').length,
              connectivityPassed: Object.values(window.__methodologyConnectivity?.verification || {}).every(Boolean),
              credits: document.querySelectorAll('.credit-item').length,
              sections: document.querySelectorAll('[data-step]').length,
              figures: document.images.length
            })""")
            # Trigger every lazy image and verify actual decoded content.
            images = page.locator('img')
            for i in range(await images.count()):
                await images.nth(i).scroll_into_view_if_needed(timeout=10000)
                await page.wait_for_timeout(45)
            await page.wait_for_timeout(1200)
            report['checks']['images'] = await page.evaluate("""() => ({
              total: document.images.length,
              loaded: [...document.images].filter(i => i.complete && i.naturalWidth > 0).length,
              broken: [...document.images].filter(i => !i.complete || i.naturalWidth === 0).map(i => i.src)
            })""")
            # Navigation anchors must resolve to existing sections.
            report['checks']['anchors'] = await page.evaluate("""() => [...document.querySelectorAll('a[href^="#"]')].map(a => ({href:a.getAttribute('href'), ok:!!document.querySelector(a.getAttribute('href'))}))""")
            captures = [
                (1440, 1000, '#page-title', 'desktop_1440_top.png'),
                (1440, 1000, '#visium', 'desktop_1440_visium.png'),
                (1440, 1000, '#virtual-cell', 'desktop_1440_virtual_cell.png'),
                (1440, 1000, '#connectivity', 'desktop_1440_connectivity.png'),
                (1024, 900, '#dynamics', 'laptop_1024_dynamics.png'),
                (768, 900, '#sources', 'tablet_768_sources.png'),
                (375, 812, '#page-title', 'mobile_375_top.png'),
                (375, 812, '#route-a', 'mobile_375_routeA.png'),
                (375, 812, '#connectivity', 'mobile_375_connectivity.png'),
            ]
            for width, height, selector, filename in captures:
                await page.set_viewport_size({'width': width, 'height': height})
                await page.locator(selector).scroll_into_view_if_needed()
                await page.wait_for_timeout(250)
                overflow = await page.evaluate("""() => ({
                  viewport: innerWidth,
                  documentWidth: document.documentElement.scrollWidth,
                  bodyWidth: document.body.scrollWidth,
                  horizontalOverflow: document.documentElement.scrollWidth > innerWidth + 1
                })""")
                report['viewports'][str(width)] = overflow
                path = OUT / filename
                await page.screenshot(path=str(path), full_page=False)
                report['screenshots'].append(str(path))
            # Actual model-atlas link click must reach the methodology page.
            model = await browser.new_page(viewport={'width': 1440, 'height': 1000})
            await model.goto(base + '/drug_demo_preview.html', wait_until='domcontentloaded', timeout=90000)
            await model.wait_for_selector('#atlasMethodologyLink', state='visible', timeout=90000)
            report['checks']['model_panel_link'] = await model.locator('#methodologyLink').get_attribute('href')
            await model.screenshot(path=str(OUT/'model_atlas_method_link.png'), full_page=False)
            report['screenshots'].append(str(OUT/'model_atlas_method_link.png'))
            async with model.expect_navigation(wait_until='domcontentloaded', timeout=30000):
                await model.locator('#atlasMethodologyLink').click()
            report['checks']['model_entry_destination'] = model.url
            report['checks']['model_entry_reached'] = model.url.endswith('/methodology.html')
            await model.close()
            await browser.close()
    finally:
        server.terminate()
        try: server.wait(timeout=10)
        except subprocess.TimeoutExpired: server.kill()
    d = report['checks']
    report['passed'] = bool(
        d.get('dynamic_tables', {}).get('matrixRows') == 6 and
        d.get('dynamic_tables', {}).get('lincsRows') == 8 and
        d.get('dynamic_tables', {}).get('signatureRows') == 3 and
        d.get('dynamic_tables', {}).get('connectivityRows') == 9 and
        d.get('dynamic_tables', {}).get('connectivityQcRows') == 6 and
        d.get('dynamic_tables', {}).get('connectivityPassed') and
        d.get('dynamic_tables', {}).get('credits') == 10 and
        d.get('dynamic_tables', {}).get('sections') == 11 and
        d.get('images', {}).get('total', 0) >= 30 and
        d.get('images', {}).get('loaded') == d.get('images', {}).get('total') and
        not d.get('images', {}).get('broken') and
        all(x['ok'] for x in d.get('anchors', [])) and
        all(not v['horizontalOverflow'] for v in report['viewports'].values()) and
        set(report['viewports']) == {'375','768','1024','1440'} and
        d.get('model_entry_reached') and
        not report['console_errors'] and not report['page_errors'] and
        not report['request_failed'] and not report['http_errors']
    )
    (OUT/'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not report['passed']:
        raise SystemExit(2)

asyncio.run(main())
