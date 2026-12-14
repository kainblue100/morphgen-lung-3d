# -*- coding: utf-8 -*-
"""Server-side acceptance of the GitHub Pages root entry and human atlas."""
import asyncio
import json
import socket
import subprocess
import sys
from pathlib import Path
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen/runs/site_preview')
OUT = ROOT / 'acceptance_root_entry'
OUT.mkdir(exist_ok=True)


def free_port():
    with socket.socket() as s:
        s.bind(('127.0.0.1', 0))
        return s.getsockname()[1]


async def main():
    port = free_port()
    server = subprocess.Popen(
        [sys.executable, '-m', 'http.server', str(port), '--bind', '127.0.0.1', '--directory', str(ROOT)],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    report = {
        'host': 'bzhang@10.13.8.200', 'preview_root': str(ROOT), 'checks': {},
        'console_errors': [], 'page_errors': [], 'request_failed': [], 'http_errors': [], 'screenshots': [],
    }
    try:
        await asyncio.sleep(1)
        async with async_playwright() as p:
            browser = await p.chromium.launch(headless=True, args=['--no-sandbox'])
            page = await browser.new_page(viewport={'width': 1440, 'height': 1000})
            page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
            page.on('pageerror', lambda exc: report['page_errors'].append(str(exc)))
            page.on('requestfailed', lambda req: report['request_failed'].append({'url': req.url, 'failure': str(req.failure)}))
            page.on('response', lambda res: report['http_errors'].append({'url': res.url, 'status': res.status}) if res.status >= 400 else None)
            await page.goto(f'http://127.0.0.1:{port}/', wait_until='domcontentloaded', timeout=90000)
            await page.wait_for_function('window.__atlasCtl && window.__demoCtl && window.__demoCtl.ready()', timeout=90000)
            await page.wait_for_function("document.querySelector('.human-figure img')?.complete && document.querySelector('.human-figure img')?.naturalWidth === 1024", timeout=30000)
            report['checks']['root_redirects_to_current_viewer'] = page.url.endswith('/viewer/drug_demo_preview.html')
            report['checks']['human_atlas_first'] = await page.evaluate('__atlasCtl.visible()')
            report['checks']['original_skeletal_image_loaded'] = await page.evaluate("document.querySelector('.human-figure img').src.endsWith('/assets/human_skeletal_scan.png') && document.querySelector('.human-figure img').naturalHeight === 1460")
            report['viewports'] = {}
            for width, height in [(375, 812), (768, 900), (1024, 900), (1440, 1000)]:
                await page.set_viewport_size({'width': width, 'height': height})
                await page.wait_for_timeout(200)
                report['viewports'][str(width)] = await page.evaluate('''() => {
                  const r = document.querySelector('.human-figure').getBoundingClientRect();
                  return {viewport: innerWidth, documentWidth: document.documentElement.scrollWidth,
                    horizontalOverflow: document.documentElement.scrollWidth > innerWidth + 1,
                    figureWithinViewport: r.left >= -1 && r.right <= innerWidth + 1};
                }''')
                if width in [375, 1440]:
                    shot = OUT / ('root_human_atlas_mobile.png' if width == 375 else 'root_human_atlas.png')
                    await page.screenshot(path=str(shot), full_page=False)
                    report['screenshots'].append(str(shot))
            await page.set_viewport_size({'width': 1440, 'height': 1000})
            await page.click('#atlasLungs')
            await page.wait_for_function('!__atlasCtl.visible()', timeout=30000)
            report['checks']['lung_hotspot_enters_model'] = True
            await page.evaluate('__atlasCtl.back()')
            await page.wait_for_function('__atlasCtl.visible()', timeout=30000)
            await page.click('#enterLungBtn')
            await page.wait_for_function('!__atlasCtl.visible()', timeout=30000)
            report['checks']['lung_button_enters_model'] = True
            report['checks']['model_canvas_visible'] = await page.locator('#c3d').is_visible()
            lung = OUT / 'root_lung_model.png'
            await page.screenshot(path=str(lung), full_page=False)
            report['screenshots'].append(str(lung))
            source = (ROOT / 'index.html').read_text(encoding='utf-8')
            report['checks']['route_a_fallback_preserved'] = './route-a.html' in source
            report['checks']['methodology_fallback_preserved'] = './viewer/methodology.html' in source
            await browser.close()
    finally:
        server.terminate()
        try:
            server.wait(timeout=10)
        except subprocess.TimeoutExpired:
            server.kill()
    report['passed'] = bool(
        all(report['checks'].values())
        and set(report.get('viewports', {})) == {'375', '768', '1024', '1440'}
        and all(not v['horizontalOverflow'] and v['figureWithinViewport'] for v in report['viewports'].values())
        and not report['console_errors'] and not report['page_errors']
        and not report['request_failed'] and not report['http_errors']
    )
    (OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not report['passed']:
        raise SystemExit(2)


asyncio.run(main())
