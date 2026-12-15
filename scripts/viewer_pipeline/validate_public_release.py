# -*- coding: utf-8 -*-
"""Verify the deployed GitHub Pages release from the authorized server."""
import asyncio
import hashlib
import json
import os
import time
from pathlib import Path

import requests
from playwright.async_api import async_playwright

COMMIT = os.environ.get('RELEASE_COMMIT', '445e78f')
BASE = 'https://kainblue100.github.io/morphgen-lung-3d'
SERVER = Path('/mnt/storage/bzhang/morphgen/runs')
OUT = SERVER / 'site_preview/acceptance_public_release'
OUT.mkdir(parents=True, exist_ok=True)
FILES = {
    'index.html': SERVER / 'site_preview/index.html',
    'viewer/drug_demo_preview.html': SERVER / 'drug_demo_preview/drug_demo_preview.html',
    'viewer/index.html': SERVER / 'drug_demo_preview/index.html',
    'viewer/hybrid.html': SERVER / 'drug_demo_preview/hybrid.html',
    'viewer/atlas_spatial.js': SERVER / 'drug_demo_preview/atlas_spatial.js',
    'viewer/atlas_spatial.css': SERVER / 'drug_demo_preview/atlas_spatial.css',
    'viewer/assets/human_skeletal_scan.png': SERVER / 'drug_demo_preview/assets/human_skeletal_scan.png',
    'viewer/assets/human_skeletal_scan.json': SERVER / 'drug_demo_preview/assets/human_skeletal_scan.json',
    'viewer/immune_response.js': SERVER / 'drug_demo_preview/immune_response.js',
    'viewer/virtual_cell.js': SERVER / 'drug_demo_preview/virtual_cell.js',
    'viewer/tumor_connectivity.css': SERVER / 'drug_demo_preview/tumor_connectivity.css',
    'viewer/tumor_connectivity.js': SERVER / 'drug_demo_preview/tumor_connectivity.js',
    'viewer/data/coda/connectivity/tumor_connectivity.json': SERVER / 'drug_demo_preview/data/coda/connectivity/tumor_connectivity.json',
    'viewer/data/coda/connectivity/coda_tumor_connectivity_mesh.bin.gz': SERVER / 'drug_demo_preview/data/coda/connectivity/coda_tumor_connectivity_mesh.bin.gz',
    'viewer/data/coda/connectivity/tumor_connectivity_poster.png': SERVER / 'drug_demo_preview/data/coda/connectivity/tumor_connectivity_poster.png',
    'viewer/data/coda/connectivity/tumor_connectivity_components.csv': SERVER / 'drug_demo_preview/data/coda/connectivity/tumor_connectivity_components.csv',
    'viewer/methodology.html': SERVER / 'drug_demo_preview/methodology.html',
    'viewer/methodology/credits.json': SERVER / 'drug_demo_preview/methodology/credits.json',
    'viewer/methodology/viewer_virtual_cell.png': SERVER / 'drug_demo_preview/methodology/viewer_virtual_cell.png',
    'viewer/methodology/lung_imc_raw_spatial.png': SERVER / 'drug_demo_preview/methodology/lung_imc_raw_spatial.png',
    'viewer/methodology/cole2024_fig1.jpg': SERVER / 'drug_demo_preview/methodology/cole2024_fig1.jpg',
    'viewer/methodology/cole2024_fig3.jpg': SERVER / 'drug_demo_preview/methodology/cole2024_fig3.jpg',
    'viewer/data/hybrid/dynamics/immune_response_evidence.json': SERVER / 'drug_demo_preview/data/hybrid/dynamics/immune_response_evidence.json',
    'viewer/data/hybrid/dynamics/mda_demo_immune.bin': SERVER / 'drug_demo_preview/data/hybrid/dynamics/mda_demo_immune.bin',
}


def digest(content):
    return hashlib.sha256(content).hexdigest()


async def main():
    report = {
        'host': 'bzhang@10.13.8.200', 'commit': COMMIT, 'base': BASE,
        'files': {}, 'checks': {}, 'console_errors': [], 'page_errors': [],
        'request_failed': [], 'http_errors': [], 'screenshots': [],
    }
    deadline = time.time() + 360
    while time.time() < deadline:
        pending = []
        for name, path in FILES.items():
            response = requests.get(f'{BASE}/{name}?release={COMMIT}', timeout=60)
            expected = digest(path.read_bytes())
            actual = digest(response.content) if response.status_code == 200 else None
            report['files'][name] = {'status': response.status_code, 'expected_sha256': expected, 'actual_sha256': actual}
            if response.status_code != 200 or actual != expected:
                pending.append(name)
        report['pending_files'] = pending
        if not pending:
            break
        time.sleep(15)
    report['checks']['all_deployed_hashes_match'] = not report['pending_files']
    if report['pending_files']:
        (OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
        raise RuntimeError(f"Deployment hash mismatch: {report['pending_files']}")

    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox'])
        page = await browser.new_page(viewport={'width': 1440, 'height': 1000})
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda exc: report['page_errors'].append(str(exc)))
        page.on('requestfailed', lambda req: report['request_failed'].append({'url': req.url, 'failure': str(req.failure)}))
        page.on('response', lambda res: report['http_errors'].append({'url': res.url, 'status': res.status}) if res.status >= 400 else None)
        await page.goto(f'{BASE}/?release={COMMIT}', wait_until='domcontentloaded', timeout=90000)
        await page.wait_for_function('window.__atlasCtl && window.__demoCtl && window.__demoCtl.ready()', timeout=90000)
        report['checks']['public_root_redirects'] = page.url.startswith(f'{BASE}/viewer/drug_demo_preview.html')
        report['checks']['public_human_atlas_first'] = await page.evaluate('__atlasCtl.visible()')
        human = OUT / 'public_human_atlas.png'
        await page.screenshot(path=str(human), full_page=False)
        report['screenshots'].append(str(human))
        await page.click('#enterLungBtn')
        await page.wait_for_function('!__atlasCtl.visible()', timeout=30000)
        report['checks']['public_lung_entry'] = await page.locator('#c3d').is_visible()
        lung = OUT / 'public_lung_model.png'
        await page.screenshot(path=str(lung), full_page=False)
        report['screenshots'].append(str(lung))

        await page.wait_for_function("window.__connectivityCtl && !document.getElementById('tcOpenBtn').disabled", timeout=60000)
        report['checks']['public_connectivity_last_panel'] = await page.evaluate("document.getElementById('panel').lastElementChild.id === 'connectivityPanel'")
        await page.locator('#connectivityPanel').evaluate('(e) => e.open = true')
        await page.locator('#connectivityPanel').scroll_into_view_if_needed()
        await page.click('#tcOpenBtn')
        await page.wait_for_function('__connectivityCtl.report().panelOpen && __connectivityCtl.validate().pass', timeout=60000)
        await page.click('#tcMultiBtn')
        report['public_connectivity_runtime'] = await page.evaluate('__connectivityCtl.report()')
        report['checks']['public_connectivity_valid'] = await page.evaluate('__connectivityCtl.validate().pass')
        report['checks']['public_connectivity_four_islands'] = report['public_connectivity_runtime']['currentZ'] == 66 and report['public_connectivity_runtime']['currentIslands'] == 4
        connectivity = OUT / 'public_tumor_connectivity.png'
        await page.screenshot(path=str(connectivity), full_page=False)
        report['screenshots'].append(str(connectivity))
        await page.keyboard.press('Escape')

        await page.goto(f'{BASE}/viewer/hybrid.html?release={COMMIT}', wait_until='domcontentloaded', timeout=90000)
        await page.wait_for_function("window.__simCtl && window.__connectivityCtl && !document.getElementById('tcOpenBtn').disabled", timeout=90000)
        report['checks']['public_legacy_connectivity_last_panel'] = await page.evaluate("document.getElementById('panel').lastElementChild.id === 'connectivityPanel'")
        await page.locator('#connectivityPanel').evaluate('(e) => e.open = true')
        await page.locator('#connectivityPanel').scroll_into_view_if_needed()
        await page.click('#tcOpenBtn')
        await page.wait_for_function('__connectivityCtl.report().panelOpen && __connectivityCtl.validate().pass', timeout=60000)
        await page.click('#tcMultiBtn')
        report['public_legacy_connectivity_runtime'] = await page.evaluate('__connectivityCtl.report()')
        report['checks']['public_legacy_connectivity_valid'] = await page.evaluate('__connectivityCtl.validate().pass')
        report['checks']['public_legacy_connectivity_four_islands'] = report['public_legacy_connectivity_runtime']['currentZ'] == 66 and report['public_legacy_connectivity_runtime']['currentIslands'] == 4
        legacy = OUT / 'public_hybrid_tumor_connectivity.png'
        await page.screenshot(path=str(legacy), full_page=False)
        report['screenshots'].append(str(legacy))
        await page.keyboard.press('Escape')

        await page.goto(f'{BASE}/viewer/index.html?release={COMMIT}', wait_until='domcontentloaded', timeout=90000)
        await page.wait_for_function('window.__atlasCtl && window.__demoCtl && window.__demoCtl.ready()', timeout=90000)
        report['checks']['public_viewer_index_redirects'] = page.url.startswith(f'{BASE}/viewer/drug_demo_preview.html')
        report['checks']['public_viewer_index_shows_atlas'] = await page.evaluate('__atlasCtl.visible()')

        await page.goto(f'{BASE}/viewer/methodology.html?release={COMMIT}', wait_until='networkidle', timeout=90000)
        await page.wait_for_function("document.documentElement.dataset.methodologyReady === 'true'", timeout=30000)
        images = page.locator('img')
        for i in range(await images.count()):
            await images.nth(i).scroll_into_view_if_needed(timeout=10000)
            await page.wait_for_timeout(120)
        # Lazy images can still be decoding after the final scroll. Wait for the
        # actual pixels instead of mistaking network latency for broken assets.
        await page.wait_for_function("[...document.images].every(i => i.complete && i.naturalWidth > 0)", timeout=90000)
        image_check = await page.evaluate("""() => ({
          total: document.images.length,
          loaded: [...document.images].filter(i => i.complete && i.naturalWidth > 0).length,
          broken: [...document.images].filter(i => !i.complete || i.naturalWidth === 0).map(i => i.src),
          credits: document.querySelectorAll('.credit-item').length
        })""")
        report['checks']['public_methodology_images'] = image_check
        report['checks']['public_methodology_ok'] = bool(
            image_check['total'] == 41 and image_check['loaded'] == 41
            and not image_check['broken'] and image_check['credits'] == 10
        )
        method = OUT / 'public_methodology_dynamics.png'
        await page.locator('#dynamics').scroll_into_view_if_needed()
        await page.screenshot(path=str(method), full_page=False)
        report['screenshots'].append(str(method))
        await browser.close()
    report['passed'] = bool(
        all(v is True for k, v in report['checks'].items() if isinstance(v, bool))
        and not report['console_errors'] and not report['page_errors']
        and not report['request_failed'] and not report['http_errors']
    )
    (OUT / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not report['passed']:
        raise SystemExit(2)


asyncio.run(main())
