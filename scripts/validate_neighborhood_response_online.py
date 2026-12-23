# -*- coding: utf-8 -*-
"""Server-run post-deployment smoke acceptance for the public GitHub Pages viewer."""
import asyncio
import json
from pathlib import Path
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN = ROOT / 'runs/drug_model_literature'
SHOTS = RUN / 'validation' / 'neighborhood_response_online'
SHOTS.mkdir(parents=True, exist_ok=True)
BASE = 'https://kainblue100.github.io/morphgen-lung-3d/viewer/'
REPRESENTATIVES = [
    ('reanimate', 'reanimate_oxi4503'),
    ('physispatial', 'physispatial_generic'),
    ('dhcd', 'dhcd_normalized'),
    ('mri_twin', 'mri_standard'),
    ('spac', 'spac_cd44'),
    ('qsp', 'qsp_immune_high'),
]
report = {'base': BASE, 'checks': [], 'screenshots': [], 'console_errors': [], 'page_errors': [], 'http_404': []}


def check(name, condition, details=None):
    row = {'name': name, 'pass': bool(condition)}
    if details is not None:
        row['details'] = details
    report['checks'].append(row)
    print(('PASS ' if condition else 'FAIL ') + name + ((' · ' + str(details)) if details is not None and not condition else ''), flush=True)


async def state(page):
    return await page.evaluate('window.__drugModels.getState()')


async def transcript(page):
    return await page.evaluate('window.__drugModels.transcriptState()')


async def select(page, mode, vid):
    await page.evaluate('async mode=>await window.__drugModels.selectMode(mode)', mode)
    if (await state(page))['variant'] != vid:
        await page.evaluate('async vid=>await window.__drugModels.loadVariant(vid)', vid)
    await page.wait_for_function("vid=>window.__drugModels.getState().variant===vid&&document.getElementById('loading').hidden", arg=vid, timeout=90000)


async def delivery_probe(page):
    latest = None
    for sample in (.65, .8, .9, .95, .5, .35, .2, .12, .02, 1.0):
        await page.evaluate('sample=>window.__drugModels.seek(sample)', sample)
        latest = await transcript(page)
        if latest['localTracerCount'] > 0 and max(latest['modelExposure']) > 0:
            return sample, latest
    return .65, latest


async def main():
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox', '--disable-dev-shm-usage'])
        context = await browser.new_context(viewport={'width': 1600, 'height': 1050}, ignore_https_errors=True, device_scale_factor=1)
        page = await context.new_page()
        page.set_default_timeout(90000)
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda error: report['page_errors'].append(str(error)))
        page.on('response', lambda response: report['http_404'].append(response.url) if response.status == 404 else None)
        await page.goto(BASE + 'drug_models.html', wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels&&window.__drugModels.getState().cellCount===654&&document.getElementById('loading').hidden", timeout=90000)
        initial = await state(page)
        check('online_cold_start_measured', initial['evidenceMode'] == 'measured' and initial['viewMode'] == 'cells' and not initial['started'])
        asset_urls = {
            'cells': BASE + 'data/hybrid/spatial_cell_response/manifest.json',
            'mapping': BASE + 'data/hybrid/spatial_cell_response/intratumoral_mapping.json',
            'demo': BASE + 'data/hybrid/dynamics/mda_demo.json',
        }
        asset_responses = {name: await context.request.get(url) for name, url in asset_urls.items()}
        assets = {name: await response.json() if response.ok else {} for name, response in asset_responses.items()}
        check('online_v2_intratumoral_assets', all(response.ok for response in asset_responses.values()) and assets['cells'].get('schema') == 'morphgen.spatial-cell-response.v2' and abs(assets['mapping'].get('uniform_target_um_per_source_um', 0) - .22) < 1e-12 and assets['demo'].get('schema') == 'kimi-drug-demo-roi-v2-intratumoral-cell-targets' and len(assets['demo'].get('diffusion_path_targets', [])) == 240 and assets['demo'].get('intratumoral_vessel', {}).get('n_mask_voxels') == 2656 and assets['demo'].get('intratumoral_vessel', {}).get('display_smoothing', {}).get('iterations') == 12, {name: response.status for name, response in asset_responses.items()})
        for mode, vid in REPRESENTATIVES:
            try:
                await select(page, mode, vid)
                await page.locator('#playBtn').click()
                await page.wait_for_function("vid=>window.__drugModels.getState().viewMode==='transcriptResponse'&&window.__drugModels.transcriptState().modelVariant===vid&&document.getElementById('loading').hidden", arg=vid, timeout=90000)
                entered = await state(page)
                check(vid + '_online_intratumoral_c3_cast', entered['microvesselVisible'] and entered['microvesselVertices'] > 0 and entered['microvesselMaskVoxels'] == 2656 and abs(entered['lesionOpacity'] - .12) < 1e-9)
                if mode == 'spac':
                    sample = .65
                    await page.evaluate('sample=>window.__drugModels.seek(sample)', sample)
                    probe = await transcript(page)
                else:
                    probe_sample, probe = await delivery_probe(page)
                    sample = 1.0 if vid == 'reanimate_oxi4503' else .65
                    await page.evaluate('sample=>window.__drugModels.seek(sample)', sample)
                ts = await transcript(page)
                check(vid + '_online_real_xyz_response', ts['active'] and ts['modelActive'] and ts['pointCount'] == 100163 and ts['outlineCellCount'] == 654 and max(ts['modelResponses']) > 0 and ts['modelResponseColorScale'] > 0)
                if mode == 'spac':
                    check(vid + '_online_no_drug_signal', ts['localTracerCount'] == 0 and max(ts['modelExposure']) == 0 and max(ts['modelImmune']) > 0 and '空间 CRISPR' in ts['responseStatus'])
                else:
                    check(vid + '_online_local_tracers_and_raw_readout', probe['localTracerCount'] > 0 and max(probe['modelExposure']) > 0 and '不可跨方法比较' in ts['responseSummary'], {'deliveryProbeSample': probe_sample, 'tracersAtProbe': probe['localTracerCount'], 'responseMax': max(ts['modelResponses']), 'responseSample': sample})
                if vid in ('reanimate_oxi4503', 'qsp_immune_high'):
                    path = SHOTS / (vid + '_online.png')
                    await page.screenshot(path=str(path), full_page=False)
                    report['screenshots'].append(str(path))
                await page.locator('#resetBtn').click()
            except Exception as error:
                check(vid + '_online_workflow', False, str(error))
                await page.evaluate('window.__drugModels.reset()')
        for name in ('drug_demo_preview.html', 'methodology.html'):
            response = await context.request.get(BASE + name)
            check(name + '_online_http', response.ok, response.status)
        methods = await context.new_page()
        methods.on('pageerror', lambda error: report['page_errors'].append(str(error)))
        await methods.goto(BASE + 'methodology.html', wait_until='domcontentloaded')
        section = methods.locator('#xenium-neighborhood-response')
        body_text = await methods.locator('body').inner_text()
        check('online_methodology_neighborhood_section', await section.count() == 1 and '响应颜色按方案分别归一' in body_text and '240 条“c3 血管段 → 病灶内组织段 → 目标细胞”连续路径' in body_text and '均匀比例 0.22' in body_text and '12 次 Taubin 显示平滑' in body_text)
        check('online_no_javascript_errors', not report['page_errors'], report['page_errors'])
        check('online_no_console_errors', not report['console_errors'], report['console_errors'])
        check('online_no_404', not report['http_404'], report['http_404'])
        await browser.close()


try:
    asyncio.run(main())
finally:
    report['status'] = 'PASS' if all(row['pass'] for row in report['checks']) else 'FAIL'
    report['n_checks'] = len(report['checks'])
    report['n_passed'] = sum(row['pass'] for row in report['checks'])
    (RUN / 'neighborhood_response_online_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
    print(json.dumps({'status': report['status'], 'checks': report['n_checks'], 'passed': report['n_passed'], 'failures': [row for row in report['checks'] if not row['pass']], 'report': str(RUN / 'neighborhood_response_online_validation.json')}, ensure_ascii=False, indent=2), flush=True)
if report['status'] != 'PASS':
    raise SystemExit(1)
