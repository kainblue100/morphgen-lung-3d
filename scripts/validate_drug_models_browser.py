# -*- coding: utf-8 -*-
"""Real Chromium validation on the authorized server; no local rendering."""
import asyncio
import json
from pathlib import Path
import socket
import subprocess
import sys
import time
import urllib.request
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN = ROOT / 'runs/drug_model_literature'
SHOTS = RUN / 'validation'
SHOTS.mkdir(parents=True, exist_ok=True)
SERVER_LOG = (RUN / 'validation_http.log').open('w')

with socket.socket() as sock:
    sock.bind(('127.0.0.1', 0))
    PORT = sock.getsockname()[1]
BASE = f'http://127.0.0.1:{PORT}/viewer/'
proc = subprocess.Popen([sys.executable, '-m', 'http.server', str(PORT), '--bind', '127.0.0.1', '--directory', str(ROOT/'docs')], stdout=SERVER_LOG, stderr=subprocess.STDOUT)
report = {'base': BASE, 'checks': [], 'variants': {}, 'console_errors': [], 'page_errors': [], 'http_404': [], 'screenshots': []}

def check(condition, name, details=None):
    entry = {'pass': bool(condition), 'name': name}
    if details is not None:
        entry['details'] = details
    report['checks'].append(entry)
    print(('PASS ' if condition else 'FAIL ') + name, flush=True)

async def main():
    for _ in range(60):
        try:
            urllib.request.urlopen(BASE + 'drug_models.html', timeout=1).read(16)
            break
        except Exception:
            await asyncio.sleep(.2)
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox', '--disable-dev-shm-usage'])
        context = await browser.new_context(viewport={'width': 1440, 'height': 1000}, ignore_https_errors=True, device_scale_factor=1)
        page = await context.new_page()
        page.set_default_timeout(45000)
        page.on('console', lambda msg: report['console_errors'].append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda error: report['page_errors'].append(str(error)))
        page.on('response', lambda response: report['http_404'].append(response.url) if response.status == 404 else None)
        await page.goto(BASE + 'drug_models.html', wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels && window.__drugModels.getState().variant === 'reanimate_oxi4503' && document.getElementById('loading').hidden")
        initial_evidence = await page.evaluate('window.__drugModels.getState()')
        check(initial_evidence['evidenceMode'] == 'measured' and initial_evidence['viewMode'] == 'cells', 'full regression: initial page is measured static cell view')
        check(not initial_evidence['playing'] and not initial_evidence['started'] and not initial_evidence['particlesVisible'] and not initial_evidence['flowVisible'], 'full regression: no delivery or blood-flow animation by default')
        check(initial_evidence['measuredSourceVisible'] and not initial_evidence['modelDetailsVisible'], 'full regression: model details hidden until explicit opt-in')
        shot = SHOTS / 'default_measured_full.png'
        await page.screenshot(path=str(shot), full_page=True)
        report['screenshots'].append(str(shot))
        await page.locator('#modelModeBtn').click()
        model_entry = await page.evaluate('window.__drugModels.getState()')
        check(model_entry['evidenceMode'] == 'model' and not model_entry['playing'] and not model_entry['started'], 'full regression: model mode remains paused on entry')
        check(not model_entry['qspControlsVisible'], 'non-QSP model hides inactive QSP-only controls')
        await page.evaluate('window.__drugModels.fitOverview()')
        overview_distance = await page.evaluate('window.__drugModels.getState().cameraDistance')
        await page.locator('#playBtn').click()
        await page.wait_for_function("window.__drugModels.getState().viewMode==='transcriptResponse' && window.__drugModels.transcriptState().active && document.getElementById('loading').hidden")
        focused = await page.evaluate('window.__drugModels.getState()')
        check(focused['playing'] and focused['transcript']['pointCount'] == 100163 and focused['cameraDistance'] < overview_distance*.5, 'playback automatically zooms to the lesion-level 3D transcript response', {'before': overview_distance, 'after': focused['cameraDistance'], 'viewMode': focused['viewMode']})
        shot = SHOTS / 'auto_focus_reanimate.png'
        await page.screenshot(path=str(shot), full_page=True)
        report['screenshots'].append(str(shot))
        await page.locator('#playBtn').click()
        await page.evaluate('window.__drugModels.reset()')
        await page.evaluate('window.__drugModels.fitOverview()')
        await page.locator('#focusChangeBtn').click()
        check(await page.evaluate('window.__drugModels.getState().cameraDistance') < overview_distance*.5, 'focus-change button reframes the lesion without starting playback')
        check(not await page.evaluate('window.__drugModels.getState().playing'), 'focus-change button does not autoplay')
        # Regression suite keeps the legacy tissue/agent view; the dedicated
        # spatial-cell suite separately tests automatic arrival-driven entry.
        await page.evaluate('window.__drugModels.reset()')
        await page.locator('#autoFocusChange').uncheck()
        await page.locator('#autoCellToggle').uncheck()
        check(await page.evaluate('window.__drugModels.getState().cellCount') == 654, 'measured Xenium cell layer loads')
        check(await page.locator('.mode-btn').count() == 6, 'six literature categories render')
        check(await page.locator('#variantSelect option').count() == 1, 'initial REANIMATE variant renders')
        canvas_pixels = await page.locator('#scene').evaluate("c => { const gl=c.getContext('webgl2'); return [c.width,c.height,gl ? gl.getParameter(gl.VERSION) : '']; }")
        check(canvas_pixels[0] > 0 and canvas_pixels[1] > 0, 'WebGL canvas has actual dimensions', canvas_pixels)
        modes = await page.evaluate('window.__drugModels.manifest.modes.map(m => ({id:m.id,variants:m.variants}))')
        for mode in modes:
            mid = mode['id']
            await page.locator('#mode-' + mid).click()
            await page.wait_for_function("m => window.__drugModels.getState().mode === m && !document.getElementById('playBtn').disabled", arg=mid)
            check(await page.locator('#mode-' + mid).get_attribute('aria-pressed') == 'true', f'{mid}: selected state visible')
            check(await page.locator('#variantSelect option').count() == len(mode['variants']), f'{mid}: all declared subvariants listed')
            for variant in mode['variants']:
                await page.locator('#variantSelect').select_option(variant)
                await page.wait_for_function("v => window.__drugModels.getState().variant === v && !document.getElementById('playBtn').disabled", arg=variant)
                initial = await page.evaluate('window.__drugModels.getState()')
                check(initial['frame'] == 0 and not initial['started'], f'{variant}: clean initial state')
                await page.locator('#playBtn').click()
                await page.wait_for_timeout(240)
                playing = await page.evaluate('window.__drugModels.getState()')
                check(playing['playing'] and playing['started'] and playing['frame'] > 0, f'{variant}: play advances model time')
                await page.locator('#playBtn').click()
                await page.locator('#timeline').evaluate("e => { e.value='500'; e.dispatchEvent(new Event('input',{bubbles:true})); }")
                midstate = await page.evaluate('window.__drugModels.getState()')
                expected_frame = (await page.evaluate('(v) => window.__drugModels.manifest.variants.find(x=>x.id===v).n_frames', variant) - 1) * .5
                check(abs(midstate['frame'] - expected_frame) < 1.1, f'{variant}: timeline input reaches midpoint')
                check(not midstate['playing'] and midstate['started'], f'{variant}: scrub pauses and sets state')
                if mid == 'spac':
                    check(not midstate['particlesVisible'] and midstate['visibleParticles'] == 0 and midstate['exposureMean'] == 0, f'{variant}: no drug particles or PK field')
                    check(midstate['agentsVisible'] and midstate['visibleAgents'] > 0, f'{variant}: synthetic immune/tumor agents visible')
                if mid == 'physispatial':
                    check(midstate['agentsVisible'] and midstate['visibleAgents'] > 0, f'{variant}: cell agents visible')
                if mid == 'mri_twin':
                    notice = await page.locator('#modeNotice').inner_text()
                    check('未标定' in notice and '不输出 pCR' in notice, f'{variant}: uncalibrated/no-pCR warning visible')
                if mid == 'qsp':
                    notice = await page.locator('#modeNotice').inner_text()
                    check('NSG' in notice and '非本标本免疫实测' in notice and '任意单位' in notice,
                          f'{variant}: QSP cross-model warning visible')
                    check(await page.locator('#agentLegend span').count() == 6,
                          f'{variant}: six immune/tumour agent labels visible')
                    check(midstate['qspControlsVisible'], f'{variant}: QSP-only controls visible for QSP model')
                    check(midstate['agentsVisible'] and midstate['visibleAgents'] > 0,
                          f'{variant}: QSP agents visible after direct seek')
                    if variant == 'qsp_control':
                        check(not midstate['particlesVisible'] and midstate['visibleParticles'] == 0 and midstate['exposureMean'] == 0,
                              'QSP control: no drug, tracer or exposure after seek')
                    else:
                        check(midstate['particlesVisible'] and midstate['visibleParticles'] > 0 and midstate['exposureMean'] > 0,
                              f'{variant}: treated QSP shows tracer and arbitrary-unit exposure')
                    await page.locator('#agentToggle').uncheck()
                    check(not await page.evaluate('window.__drugModels.getState().agentsVisible'),
                          f'{variant}: agent layer can be hidden')
                    await page.locator('#agentToggle').check()
                if mid not in ('spac', 'dhcd', 'qsp') and midstate['visibleParticles'] <= 0:
                    check(False, f'{variant}: tracer cohort visible after seeking')
                if mid == 'dhcd':
                    # At 336 h the short tracer cohort is legitimately cleared.
                    # Verify transport at 4 h, within the first dose's travel window.
                    await page.evaluate('window.__drugModels.seek(4/(28*24))')
                    dose_state = await page.evaluate('window.__drugModels.getState()')
                    check(dose_state['visibleParticles'] > 0, f'{variant}: tracer visible within post-dose window')
                    check(midstate['visibleParticles'] == 0, f'{variant}: no artificial tracer replay between doses')
                await page.evaluate('window.__drugModels.reset()')
                reset = await page.evaluate('window.__drugModels.getState()')
                check(reset['frame'] == 0 and not reset['started'] and not reset['particlesVisible'], f'{variant}: reset restores initial state')
                report['variants'][variant] = {'initial': initial, 'playing': playing, 'middle': midstate, 'reset': reset}
            # Representative keyframes; inspect all three QSP scenarios.
            representatives = mode['variants'] if mid == 'qsp' else [mode['variants'][0]]
            for representative in representatives:
                await page.locator('#variantSelect').select_option(representative)
                await page.wait_for_function("v => window.__drugModels.getState().variant === v && !document.getElementById('playBtn').disabled", arg=representative)
                for label, fraction in [('0',0),('mid',.5),('end',1)]:
                    if fraction:
                        await page.evaluate('f => window.__drugModels.seek(f)', fraction)
                    else:
                        await page.evaluate('window.__drugModels.reset()')
                    await page.wait_for_timeout(160)
                    shot = SHOTS / f'{representative}_{label}.png'
                    await page.screenshot(path=str(shot), full_page=True)
                    report['screenshots'].append(str(shot))
        qsp_final = await page.evaluate("Object.fromEntries(window.__drugModels.manifest.variants.filter(v=>v.mode==='qsp').map(v=>[v.id,v.series['肿瘤相对细胞数（模型）'].at(-1)]))")
        check(qsp_final['qsp_immune_high'] < qsp_final['qsp_immune_low'],
              'QSP scenarios have distinct immune-driven tumour responses', qsp_final)
        # REANIMATE local signal is gated until after the six-minute arrival threshold.
        await page.locator('#mode-reanimate').click()
        await page.evaluate('window.__drugModels.seek(3/90)')
        before = await page.evaluate('window.__drugModels.getState()')
        await page.evaluate('window.__drugModels.seek(12/90)')
        after = await page.evaluate('window.__drugModels.getState()')
        check(before['exposureMean'] == 0 and after['exposureMean'] > 0, 'REANIMATE: no local field before tracer arrival', {'before': before['exposureMean'], 'after': after['exposureMean']})
        # Layer and camera controls.
        await page.locator('#routeToggle').uncheck()
        await page.locator('#routeToggle').check()
        await page.locator('#lungToggle').check()
        await page.locator('#overviewBtn').click()
        await page.locator('#localBtn').click()
        await page.locator('#resetViewBtn').click()
        check(True, 'layer and camera controls execute')
        performance = await page.evaluate("({resources:performance.getEntriesByType('resource').length,encodedBytes:performance.getEntriesByType('resource').reduce((s,e)=>s+(e.encodedBodySize||0),0)})")
        report['performance'] = performance
        check(not report['console_errors'], 'new page has zero console errors', report['console_errors'])
        check(not report['page_errors'], 'new page has zero uncaught page errors', report['page_errors'])
        check(not report['http_404'], 'new page has zero HTTP 404 responses', report['http_404'])

        # Existing lung page integration and original six-second demo regression.
        main_errors_before = len(report['page_errors'])
        await page.goto(BASE + 'drug_demo_preview.html', wait_until='domcontentloaded')
        await page.wait_for_function("window.__app && document.getElementById('drugModelsBtn') && !document.getElementById('demoBtn').disabled", timeout=90000)
        # The project intentionally opens on the whole-body atlas first.
        await page.locator('#enterLungBtn').click()
        await page.wait_for_function("document.body.classList.contains('lung-active')")
        await page.locator('#drugModelsBtn').click()
        await page.wait_for_function("document.getElementById('drugModelsDialog').open")
        frame = None
        for _ in range(100):
            frame = next((f for f in page.frames if 'drug_models.html' in f.url), None)
            if frame:
                try:
                    await frame.wait_for_function("window.__drugModels && !!window.__drugModels.getState().variant", timeout=1000)
                    break
                except Exception:
                    pass
            await page.wait_for_timeout(200)
        check(frame is not None, 'main page opens literature-model iframe')
        await page.locator('#drugModelsClose').click()
        check(not await page.locator('#drugModelsDialog').evaluate('e => e.open'), 'dialog close button works')
        await page.locator('#drugModelsBtn').click()
        await page.keyboard.press('Escape')
        check(not await page.locator('#drugModelsDialog').evaluate('e => e.open'), 'dialog closes with Escape')
        await page.locator('#demoBtn').click()
        await page.wait_for_function('window.__app.demoActive')
        await page.locator('#demoResetBtn').click()
        check(not await page.evaluate('window.__app.demoActive'), 'original same-specimen delivery demo remains usable')
        shot = SHOTS / 'main_page_integration.png'
        await page.screenshot(path=str(shot), full_page=True)
        report['screenshots'].append(str(shot))
        check(len(report['page_errors']) == main_errors_before, 'main page integration adds no uncaught errors', report['page_errors'][main_errors_before:])

        # Methodology QSP provenance and its direct viewer link.
        methodology_errors_before = len(report['page_errors'])
        await page.goto(BASE + 'methodology.html', wait_until='domcontentloaded')
        qsp_heading = page.locator('#dynamics h3').filter(has_text='7.4 QSP-IO')
        await qsp_heading.scroll_into_view_if_needed()
        check(await qsp_heading.count() == 1, 'methodology contains QSP implementation section')
        dynamics_text = await page.locator('#dynamics').inner_text()
        check('141 个 ODE' in dynamics_text and 'NSG' in dynamics_text and '不是本标本免疫实测' in dynamics_text,
              'methodology states full-model and NSG limitations')
        evidence_note = await page.locator('#evidence-separation').inner_text()
        check('默认进入“实测数据”' in evidence_note and '模型演示（非实测）' in evidence_note and '仍保持暂停' in evidence_note,
              'methodology documents measured-by-default and explicit paused model entry')
        check('实测模式' in dynamics_text and '只列出原始 ID' in dynamics_text and '模型演示模式' in dynamics_text,
              'methodology distinguishes measured readout from model-only inference')
        check(await page.locator('#dynamics a[href="./drug_models.html"]').count() >= 1,
              'methodology links directly to the six-method viewer')
        shot = SHOTS / 'methodology_qsp.png'
        await page.screenshot(path=str(shot), full_page=False)
        report['screenshots'].append(str(shot))
        spatial_heading = page.locator('#spatial-cell-response')
        await spatial_heading.scroll_into_view_if_needed()
        check(await spatial_heading.count() == 1, 'methodology contains spatial cell response section')
        check('654 个实测细胞' in dynamics_text and '12-NN' in dynamics_text and '0.22' in dynamics_text and '未训练、未外部验证' in dynamics_text,
              'methodology states cell data, neighbourhood method and mapping limitations')
        await page.wait_for_function("Array.from(document.querySelectorAll('img[src*=\"spatial_cell_\"]')).every(img => img.complete && img.naturalWidth > 0)")
        check(await page.locator('img[src*="spatial_cell_"]').count() == 2, 'methodology spatial cell figures load')
        shot = SHOTS / 'methodology_spatial_cell.png'
        await page.screenshot(path=str(shot), full_page=False)
        report['screenshots'].append(str(shot))
        spac_heading = page.locator('#spac-perturbation-expression')
        await spac_heading.scroll_into_view_if_needed()
        check(await spac_heading.count() == 1, 'methodology contains measured SPAC perturbation expression section')
        spac_text = await page.locator('#spac-perturbation-expression').locator('xpath=following-sibling::*[position()<=7]').all_inner_texts()
        spac_text = '\n'.join(spac_text)
        check('Lung_Metastasis_M001' in spac_text and '3,599' in spac_text and 'Day7_rep2' in spac_text and '未下降' in spac_text and 'Day10' in spac_text,
              'methodology records both measured comparisons, QC counts and Cd44 limitations')
        check('不是同一细胞' in spac_text and '不计算 P 值' in dynamics_text and '不是 MDA_lung2' in dynamics_text,
              'methodology separates independent-group readout from paired tracking and MDA_lung2')
        spac_meta = await page.evaluate("fetch('./data/hybrid/dynamics/spac_perturbation/spatial_expression.json').then(async r=>({ok:r.ok,data:await r.json()})).then(x=>({ok:x.ok,icam1:x.data.comparisons.icam1.groups.perturbed.n_total,cd44:x.data.comparisons.cd44.groups.perturbed.n_total,genes:x.data.comparisons.icam1.genes.length}))")
        check(spac_meta['ok'] and spac_meta['icam1']==3599 and spac_meta['cd44']==719 and spac_meta['genes']==16,
              'methodology measured SPAC JSON loads with expected counts and 16 genes',spac_meta)
        shot = SHOTS / 'methodology_spac_perturbation.png'
        await page.screenshot(path=str(shot), full_page=False)
        report['screenshots'].append(str(shot))
        check(len(report['page_errors']) == methodology_errors_before and not report['http_404'],
              'methodology QSP, spatial cell and SPAC sections load without errors or 404s')
        await browser.close()

try:
    asyncio.run(main())
except Exception as error:
    report['fatal'] = repr(error)
    print('FATAL', repr(error), flush=True)
finally:
    proc.terminate()
    try:
        proc.wait(timeout=5)
    except subprocess.TimeoutExpired:
        proc.kill(); proc.wait()
    SERVER_LOG.close()
    report['passed'] = not report.get('fatal') and all(c['pass'] for c in report['checks']) and not report['console_errors'] and not report['page_errors'] and not report['http_404']
    report['server_pid_stopped'] = proc.poll() is not None
    (RUN/'browser_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
    print(json.dumps({'passed':report['passed'],'checks':len(report['checks']),'failed':[c['name'] for c in report['checks'] if not c['pass']],'console_errors':len(report['console_errors']),'page_errors':len(report['page_errors']),'404':len(report['http_404']),'screenshots':len(report['screenshots']),'fatal':report.get('fatal')},ensure_ascii=False,indent=2),flush=True)
