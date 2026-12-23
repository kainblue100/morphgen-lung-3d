# -*- coding: utf-8 -*-
"""Chromium acceptance for measured SPAC-seq spatial-expression comparisons."""
import asyncio
import json
from pathlib import Path
import socket
import subprocess
import sys
import urllib.request
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN = ROOT / 'runs/spac_perturbation'
SHOTS = RUN / 'validation'
SHOTS.mkdir(parents=True, exist_ok=True)
SERVER_LOG = (RUN / 'validation_http.log').open('w')
with socket.socket() as sock:
    sock.bind(('127.0.0.1',0)); PORT = sock.getsockname()[1]
BASE = f'http://127.0.0.1:{PORT}/viewer/'
proc = subprocess.Popen([sys.executable,'-m','http.server',str(PORT),'--bind','127.0.0.1','--directory',str(ROOT/'docs')], stdout=SERVER_LOG, stderr=subprocess.STDOUT)
report = {'base':BASE,'checks':[],'console_errors':[],'page_errors':[],'http_404':[],'screenshots':[]}
def check(condition,name,details=None):
    entry={'pass':bool(condition),'name':name}
    if details is not None: entry['details']=details
    report['checks'].append(entry);print(('PASS ' if condition else 'FAIL ')+name,flush=True)
async def pixels(page,selector):
    return await page.locator(selector).evaluate("""c=>{const d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let n=0;for(let i=0;i<d.length;i+=4){if(d[i+3]&&!(d[i]===16&&d[i+1]===27&&d[i+2]===32))n++;}return n;}""")
async def shot(page,name):
    path=SHOTS/name;await page.screenshot(path=str(path),full_page=True);report['screenshots'].append(str(path))
async def main():
    for _ in range(60):
        try: urllib.request.urlopen(BASE+'drug_models.html',timeout=1).read(16);break
        except Exception: await asyncio.sleep(.2)
    async with async_playwright() as p:
        browser=await p.chromium.launch(headless=True,args=['--no-sandbox','--disable-dev-shm-usage'])
        context=await browser.new_context(viewport={'width':1600,'height':1100},ignore_https_errors=True,device_scale_factor=1)
        page=await context.new_page();page.set_default_timeout(60000)
        page.on('console',lambda msg:report['console_errors'].append(msg.text) if msg.type=='error' else None)
        page.on('pageerror',lambda error:report['page_errors'].append(str(error)))
        page.on('response',lambda response:report['http_404'].append(response.url) if response.status==404 else None)
        await page.goto(BASE+'drug_models.html',wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels && window.__drugModels.getState().evidenceMode==='measured'")
        check(not await page.locator('#spacPanel').is_visible(),'SPAC expression panel hidden in default measured mode')
        await page.locator('#modelModeBtn').click();await page.locator('#mode-spac').click()
        await page.wait_for_function("window.__spacPerturbation && window.__spacPerturbation.getState().loaded")
        state=await page.evaluate('window.__spacPerturbation.getState()')
        check(state['visible'] and state['comparison']=='icam1' and state['gene']=='Icam1','SPAC opens real Icam1 comparison with target gene first',state)
        sample=await page.locator('#spacSampleInfo').inner_text()
        check('Lung_Metastasis_M001' in sample and '131' in sample and '3,599' in sample,'Icam1 sample identity and QC counts visible',sample)
        stats=await page.evaluate('window.__spacPerturbation.getStats()')
        check(abs(stats['Icam1']['delta']+0.2251)<0.001,'Icam1 numeric delta matches server build',stats['Icam1'])
        for selector in ['#spacControlMap','#spacPerturbedMap','#spacDeltaMap']:
            check(await pixels(page,selector)>100,f'{selector} contains rendered measured spatial points',await pixels(page,selector))
        check(await page.locator('#spacGeneSelect option').count()==16,'16 prespecified mechanism genes available')
        check(await page.locator('#spacStatsRows tr').count()==6,'selected gene and five comparison rows visible')
        await shot(page,'icam1_spatial_comparison.png')
        await page.locator('#spacExpandBtn').click()
        await page.wait_for_function("document.getElementById('spacDialog').open")
        for selector in ['#spacControlLarge','#spacPerturbedLarge','#spacDeltaLarge']:
            check(await pixels(page,selector)>100,f'{selector} renders enlarged Icam1 map',await pixels(page,selector))
        crop=await page.locator('#spacPerturbedLarge').evaluate("c=>({shown:Number(c.dataset.displayedPoints),total:Number(c.dataset.totalPoints)})")
        check(0<crop['shown']<crop['total'] and '1%–99%' in await page.locator('#spacDialogSubtitle').inner_text(),'shared robust display window clips only remote outliers, not source data',crop)
        await shot(page,'icam1_spatial_comparison_dialog.png')
        await page.keyboard.press('Escape')
        check(not await page.locator('#spacDialog').evaluate('d=>d.open'),'Escape closes enlarged Icam1 comparison')
        before=await page.locator('#spacPerturbedMap').evaluate('c=>c.toDataURL()')
        await page.locator('#spacGeneSelect').select_option('Spp1')
        after=await page.locator('#spacPerturbedMap').evaluate('c=>c.toDataURL()')
        check(before!=after,'gene selector redraws spatial expression')
        stats=await page.evaluate('window.__spacPerturbation.getStats()')
        check(abs(stats['Spp1']['delta']-0.5028)<0.001,'Spp1 positive delta matches server build',stats['Spp1'])
        await page.locator('#spacCompareSelect').select_option('cd44')
        sample=await page.locator('#spacSampleInfo').inner_text()
        check('Day7_rep2' in sample and '3,565' in sample and '719' in sample,'Cd44 uses QC-selected Day7_rep2 with visible counts',sample)
        await page.locator('#spacGeneSelect').select_option('Cd8a')
        stats=await page.evaluate('window.__spacPerturbation.getStats()')
        check(abs(stats['Cd8a']['delta']-0.0318)<0.001,'Cd44 comparison Cd8a delta matches server build',stats['Cd8a'])
        await shot(page,'cd44_day7_spatial_comparison.png')
        await page.locator('#spacExpandBtn').click()
        await page.wait_for_function("document.getElementById('spacDialog').open")
        for selector in ['#spacControlLarge','#spacPerturbedLarge','#spacDeltaLarge']:
            check(await pixels(page,selector)>100,f'{selector} renders enlarged map',await pixels(page,selector))
        await shot(page,'spatial_comparison_dialog.png')
        await page.keyboard.press('Escape')
        check(not await page.locator('#spacDialog').evaluate('d=>d.open'),'Escape closes enlarged comparison')
        await page.locator('#mode-qsp').click()
        check(not await page.locator('#spacPanel').is_visible(),'switching model hides SPAC-only panel')
        await page.locator('#mode-spac').click();await page.locator('#variantSelect').select_option('spac_cd44')
        await page.wait_for_function("window.__spacPerturbation.getState().comparison==='cd44' && window.__spacPerturbation.getState().loaded")
        check((await page.evaluate('window.__spacPerturbation.getState()'))['comparison']=='cd44','spac_cd44 variant selects matching measured comparison')
        await page.locator('#measuredModeBtn').click()
        check(not await page.locator('#spacPanel').is_visible(),'return to measured static mode hides model-only panel')
        check(not report['console_errors'],'zero console errors',report['console_errors'])
        check(not report['page_errors'],'zero page errors',report['page_errors'])
        check(not report['http_404'],'zero HTTP 404',report['http_404'])
        report['performance']=await page.evaluate("({resources:performance.getEntriesByType('resource').length,encodedBytes:performance.getEntriesByType('resource').reduce((s,e)=>s+(e.encodedBodySize||0),0)})")
        await browser.close()
    report['passed']=sum(x['pass'] for x in report['checks']);report['failed']=sum(not x['pass'] for x in report['checks'])
    (RUN/'browser_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(f"RESULT {report['passed']} passed, {report['failed']} failed",flush=True)
    if report['failed']: raise SystemExit(1)
try: asyncio.run(main())
finally:
    proc.terminate();proc.wait(timeout=10);SERVER_LOG.close()
