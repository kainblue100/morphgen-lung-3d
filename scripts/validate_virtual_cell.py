# -*- coding: utf-8 -*-
"""Server-only browser acceptance for LINCS virtual-cell signatures and PK/PD linkage."""
import functools
import http.server
import json
import socketserver
import threading
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen/runs/drug_demo_preview')
OUT = ROOT / 'acceptance_virtual_cell'
OUT.mkdir(parents=True, exist_ok=True)
LOG = []

def log(message):
    line = f'[{time.strftime("%Y-%m-%d %H:%M:%S")}] {message}'
    print(line, flush=True)
    LOG.append(line)

class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, fmt, *args):
        pass

server = socketserver.ThreadingTCPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=str(ROOT)))
port = server.server_address[1]
thread = threading.Thread(target=server.serve_forever, daemon=True)
thread.start()
url = f'http://127.0.0.1:{port}/drug_demo_preview.html'
report = {'preview_url_temporary': url, 'server_root': str(ROOT), 'checks': {}, 'screenshots': {}}

def close_enough(a, b, tol=1e-9):
    return a is not None and b is not None and abs(a - b) <= tol

try:
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, args=['--no-sandbox', '--disable-dev-shm-usage', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        context = browser.new_context(viewport={'width': 1440, 'height': 1000}, device_scale_factor=1, accept_downloads=True)
        page = context.new_page()
        page.set_default_timeout(120000)
        console_errors, page_errors, failed, bad = [], [], [], []
        page.on('console', lambda msg: console_errors.append(msg.text) if msg.type == 'error' else None)
        page.on('pageerror', lambda exc: page_errors.append(str(exc)))
        page.on('requestfailed', lambda req: failed.append(f'{req.url}: {req.failure}'))
        page.on('response', lambda res: bad.append(f'{res.status} {res.url}') if res.status >= 400 else None)
        log('load complete model and all three real LINCS signatures')
        page.goto(url, wait_until='domcontentloaded', timeout=120000)
        page.wait_for_function('window.__appReadyWithAtlas && window.__demoCtl && window.__demoCtl.ready() && window.__virtualCellCtl && window.__virtualCellCtl.report().loaded', timeout=120000)
        if page.locator('#atlas').is_visible():
            page.locator('#enterLungBtn').click()
            page.wait_for_timeout(400)
        if not page.locator('#explorer').evaluate('(element) => element.open'):
            page.locator('#explorer > summary').click()
        page.locator('#vcOpenBtn').click()
        page.wait_for_function('window.__virtualCellCtl.report().panelOpen')
        validation = page.evaluate('window.__virtualCellCtl.validate()')
        report['signature_validation'] = validation
        report['checks']['three_valid_real_signatures'] = validation['pass'] and validation['signatures'] == 3
        report['checks']['different_drugs_have_distinct_responses'] = validation['distinct_responses']
        data = page.evaluate('''(()=>{const out={}; for(const d of ['doxorubicin','paclitaxel','gemcitabine']) {const s=__virtualCellModel.get(d);out[d]={id:s.id,response:s.response,pkpd_linked:s.pkpd_linked,gene_count:s.genes.length,rows:s.source.n_source_rows,hash_match:s.source.reported_sha256_matches_download,scale:__virtualCellModel.responseScale(d)};} return out;})()''')
        report['drugs'] = data
        report['checks']['each_signature_has_33_genes_and_12327_source_rows'] = all(v['gene_count'] == 33 and v['rows'] == 12327 for v in data.values())
        report['checks']['all_source_hash_mismatches_remain_visible_in_data'] = all(v['hash_match'] is False for v in data.values())
        expected = {
            'doxorubicin': (0.3107466384621544, 0.9053733192310772),
            'paclitaxel': (0.365135, 0.932568),
            'gemcitabine': (0.297725, 0.898863),
        }
        # Use exact product values for the first two and a tolerance for the rounded third expectation.
        report['checks']['doxorubicin_response_matches_server_build'] = close_enough(data['doxorubicin']['response']['response_score'], expected['doxorubicin'][0]) and close_enough(data['doxorubicin']['response']['emax_multiplier'], expected['doxorubicin'][1])
        report['checks']['paclitaxel_response_matches_server_build'] = abs(data['paclitaxel']['response']['response_score'] - expected['paclitaxel'][0]) < 1e-6 and abs(data['paclitaxel']['response']['emax_multiplier'] - expected['paclitaxel'][1]) < 1e-6
        report['checks']['gemcitabine_response_close_to_server_build'] = abs(data['gemcitabine']['response']['response_score'] - expected['gemcitabine'][0]) < 1e-6 and abs(data['gemcitabine']['response']['emax_multiplier'] - expected['gemcitabine'][1]) < 1e-6
        log('inspect unified doxorubicin table, source integrity and gene filtering')
        unified = page.evaluate('''(()=>({drug:document.getElementById('drugSel').value,report:__virtualCellCtl.report(),buttonInExplorer:document.getElementById('explorer').contains(document.getElementById('vcOpenBtn')),duplicateSelectors:document.querySelectorAll('#vcDrug').length}))()''')
        report['checks']['only_one_drug_selector_in_unified_panel'] = unified['drug'] == 'doxorubicin' and unified['report']['unifiedDrug'] == 'doxorubicin' and unified['report']['drug'] == 'doxorubicin' and unified['buttonInExplorer'] and unified['duplicateSelectors'] == 0
        source_text = page.locator('#vcSource').inner_text()
        table_text = page.locator('#vcRows').inner_text()
        report['checks']['cd_coefficient_not_mislabeled_as_log2fc'] = '给药后 CD-coefficient' in page.locator('.vc-table').inner_text() and 'CD-coefficient 不是 log₂FC' in page.locator('.vc-foot').inner_text()
        report['checks']['null_statistics_show_not_provided_not_zero'] = 'log₂FC / baseMean / padj 未提供' in table_text
        report['checks']['source_and_hash_warning_visible'] = 'SigCom LINCS' in source_text and '不一致：未通过哈希核验' in source_text and unified['report']['signature'] == data['doxorubicin']['id']
        report['checks']['no_tahoe_or_paired_dmso_claim'] = 'Tahoe' not in page.locator('#vcDialog').inner_text() and '同板 DMSO' not in page.locator('#vcDialog').inner_text()
        page.evaluate("window.__virtualCellCtl.filter('proliferation','MKI67')")
        report['checks']['gene_module_and_text_filter_work'] = page.evaluate('window.__virtualCellCtl.report().visibleGenes') == 1 and 'MKI67' in page.locator('#vcRows').inner_text()
        page.evaluate("window.__virtualCellCtl.filter('all','')")
        page.wait_for_timeout(150)
        shot = OUT / 'virtual_cell_doxorubicin.png'
        page.screenshot(path=str(shot))
        report['screenshots']['doxorubicin'] = str(shot)
        log('export the current real coefficient table')
        with page.expect_download() as download_info:
            page.locator('#vcCsvBtn').click()
        download = download_info.value
        csv_path = OUT / 'doxorubicin_CD_coefficients.csv'
        download.save_as(str(csv_path))
        csv_text = csv_path.read_text(encoding='utf-8-sig')
        report['checks']['csv_export_contains_real_cd_values'] = 'coefficient' in csv_text and 'MKI67' in csv_text and '-0.01241667' in csv_text
        for drug in ('paclitaxel', 'gemcitabine'):
            page.evaluate("drug => {const e=document.getElementById('drugSel');e.value=drug;e.dispatchEvent(new Event('change'));}", drug)
            page.wait_for_timeout(200)
            current = page.evaluate('window.__virtualCellCtl.report()')
            report['checks'][f'{drug}_main_selector_updates_signature'] = current['drug'] == drug and current['unifiedDrug'] == drug and current['signature'] == data[drug]['id']
            shot = OUT / f'virtual_cell_{drug}.png'
            page.screenshot(path=str(shot))
            report['screenshots'][drug] = str(shot)
        report['checks']['gemcitabine_expression_only_no_pkpd'] = data['gemcitabine']['pkpd_linked'] is False and data['gemcitabine']['scale'] is None and '禁止联动体积缩小' in page.locator('#vcFormula').inner_text()
        page.keyboard.press('Escape')
        report['checks']['escape_closes_and_restores_focus'] = not page.evaluate('window.__virtualCellCtl.report().panelOpen') and page.evaluate('document.activeElement.id') == 'vcOpenBtn'
        page.evaluate("document.getElementById('drugSel').value='mrtx1257';document.getElementById('drugSel').dispatchEvent(new Event('change'))")
        mrtx_panel = page.evaluate('window.__virtualCellCtl.report()')
        report['checks']['mrtx_does_not_borrow_another_drug_signature'] = mrtx_panel['drug'] is None and mrtx_panel['signature'] is None and mrtx_panel['unifiedDrug'] == 'mrtx1257' and '没有匹配的 LINCS 表达签名' in page.locator('#vcNotice').inner_text()
        page.keyboard.press('Escape')
        log('verify Emax linkage and counterfactual removal of each signature')
        linkage = page.evaluate('''(()=>{
          const result={gemOption:[...document.querySelectorAll('#drugSel option')].some(o=>o.value==='gemcitabine')};
          const original=window.__virtualCellModel;
          for(const drug of ['doxorubicin','paclitaxel']) {
            const sel=document.getElementById('drugSel'); sel.value=drug;
            document.getElementById('doseIn').value='2.5';
            const linked=__simCtl.compute();
            window.__virtualCellModel={get(){return null;},responseScale(){return null;}};
            const unlinked=__simCtl.compute();
            window.__virtualCellModel=original;
            result[drug]={linked:linked.virtual_cell,unlinked:unlinked.virtual_cell,
              linkedFinal:linked.vol[linked.vol.length-1],unlinkedFinal:unlinked.vol[unlinked.vol.length-1],
              note:linked.virtual_cell.note};
          }
          return result;
        })()''')
        report['linkage'] = linkage
        report['checks']['gemcitabine_in_unified_expression_selector'] = linkage['gemOption']
        for drug in ('doxorubicin', 'paclitaxel'):
            item = linkage[drug]
            report['checks'][f'{drug}_real_signature_linked_to_emax'] = item['linked']['status'] == 'linked' and item['linked']['signature_id'] == data[drug]['id'] and close_enough(item['linked']['emax_multiplier_applied'], data[drug]['response']['emax_multiplier']) and item['linked']['source'].startswith('https://lincs-dcic.s3.amazonaws.com/')
            report['checks'][f'{drug}_emax_effect_changes_volume_curve'] = abs(item['linkedFinal'] - item['unlinkedFinal']) > 1e-9 and item['linkedFinal'] > item['unlinkedFinal'] and item['unlinked']['status'] == 'unavailable' and item['unlinked']['emax_multiplier_applied'] == 1
        gem_demo = page.evaluate('''(()=>{const e=document.getElementById('drugSel');e.value='gemcitabine';e.dispatchEvent(new Event('change'));const r=__demoCtl.setT(6);return {volume:r.volumeRelative,hasLinkedSim:r.hasLinkedSim,linkedError:r.linkedError,controlsDisabled:['doseIn','doseBtn','simDays','playSim'].every(id=>document.getElementById(id).disabled)};})()''')
        report['checks']['gemcitabine_animation_expression_only_no_shrink'] = gem_demo['volume'] == 1 and not gem_demo['hasLinkedSim'] and gem_demo['controlsDisabled'] and '只有表达签名' in gem_demo['linkedError']
        page.evaluate("__demoCtl.reset();const e=document.getElementById('drugSel');e.value='doxorubicin';e.dispatchEvent(new Event('change'));document.getElementById('doseIn').value='2.5'")
        log('run unchanged delivery, target-local response and reset regression')
        acceptance = page.evaluate('window.__demoCtl.runAcceptance()')
        report['drug_acceptance'] = acceptance
        for key, value in acceptance.items():
            if isinstance(value, bool):
                report['checks']['drug_' + key] = value
        page.evaluate('window.__demoCtl.reset()')
        report['runtime'] = {'console_errors': console_errors, 'page_errors': page_errors, 'request_failures': failed, 'http_errors': bad,
            'resource_count': page.evaluate("performance.getEntriesByType('resource').length"),
            'resource_transfer_bytes': page.evaluate("performance.getEntriesByType('resource').reduce((a,e)=>a+(e.transferSize||0),0)")}
        report['checks']['zero_console_errors'] = not console_errors and not page_errors and not page.evaluate('window.__errs')
        report['checks']['zero_404'] = not bad
        report['checks']['zero_request_failures'] = not failed
        page.close()
        log('intercept a missing signature file and require explicit no-data behavior')
        missing = context.new_page()
        missing.set_default_timeout(120000)
        missing.route('**/data/hybrid/dynamics/virtual_cell_signatures.json', lambda route: route.fulfill(status=404, content_type='application/json', body='{"error":"missing for acceptance"}'))
        missing.goto(url, wait_until='domcontentloaded', timeout=120000)
        missing.wait_for_function('window.__virtualCellCtl && window.__virtualCellCtl.report().error && window.__demoCtl && window.__demoCtl.ready()', timeout=120000)
        if missing.locator('#atlas').is_visible():
            missing.locator('#enterLungBtn').click()
            missing.wait_for_timeout(250)
        if not missing.locator('#explorer').evaluate('(element) => element.open'):
            missing.locator('#explorer > summary').click()
        missing.locator('#vcOpenBtn').click()
        notice = missing.locator('#vcNotice').inner_text()
        missing_result = missing.evaluate('''(()=>{document.getElementById('drugSel').value='doxorubicin';const sim=__simCtl.compute();return {notice:document.getElementById('vcNotice').textContent,report:__virtualCellCtl.report(),scale:__virtualCellModel.responseScale('doxorubicin'),virtual_cell:sim.virtual_cell,controlsDisabled:['vcModule','vcSearch','vcCsvBtn'].every(id=>document.getElementById(id).disabled)};})()''')
        report['missing_data'] = missing_result
        report['checks']['missing_json_explicitly_reports_no_data'] = '无数据' in notice and 'HTTP 404' in notice and not missing_result['report']['loaded']
        report['checks']['missing_json_displays_empty_state_and_discontrols'] = missing_result['controlsDisabled']
        report['checks']['missing_json_does_not_fabricate_signature_or_emax'] = missing_result['scale'] is None and missing_result['virtual_cell']['status'] == 'unavailable' and missing_result['virtual_cell']['signature_id'] is None and missing_result['virtual_cell']['emax_multiplier_applied'] == 1 and '无签名，未使用虚拟细胞调节' in missing_result['virtual_cell']['note']
        shot = OUT / 'virtual_cell_missing_data.png'
        missing.screenshot(path=str(shot))
        report['screenshots']['missing_data'] = str(shot)
        missing.close()
        browser.close()
finally:
    server.shutdown()
    server.server_close()
    thread.join(timeout=5)
    log('temporary server stopped')

report['all_pass'] = bool(report['checks']) and all(report['checks'].values())
report['log'] = LOG
with open(OUT / 'acceptance_report.json', 'w', encoding='utf-8') as handle:
    json.dump(report, handle, ensure_ascii=False, indent=2)
with open(OUT / 'acceptance.log', 'w', encoding='utf-8') as handle:
    handle.write('\n'.join(LOG) + '\n')
log(f"ALL_PASS={report['all_pass']}")
print(json.dumps({'all_pass': report['all_pass'], 'checks': report['checks'], 'failed_checks': [k for k,v in report['checks'].items() if not v], 'runtime': report.get('runtime')}, ensure_ascii=False, indent=2), flush=True)
if not report['all_pass']:
    raise SystemExit(1)
