# -*- coding: utf-8 -*-
import asyncio,json,time,urllib.request
from pathlib import Path
from playwright.async_api import async_playwright
ROOT=Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN=ROOT/'runs/drug_model_literature'
BASE='https://kainblue100.github.io/morphgen-lung-3d/viewer/'
VERSION='788535a'
report={'version':VERSION,'checks':[],'console_errors':[],'page_errors':[],'http_errors':[],'screenshots':[]}
def check(ok,name,details=None):
    row={'pass':bool(ok),'name':name}
    if details is not None:row['details']=details
    report['checks'].append(row);print(('PASS ' if ok else 'FAIL ')+name,flush=True)
async def main():
    url=BASE+'data/hybrid/spatial_cell_response/transcript_volume/manifest.json?version='+VERSION
    for attempt in range(30):
        try:
            with urllib.request.urlopen(url,timeout=15) as response:data=json.load(response)
            if data.get('n_transcripts')==100163:break
        except Exception as error:
            if attempt==29:raise
        await asyncio.sleep(5)
    async with async_playwright() as p:
        browser=await p.chromium.launch(headless=True,args=['--no-sandbox','--disable-dev-shm-usage'])
        page=await browser.new_page(viewport={'width':1600,'height':1050},ignore_https_errors=True)
        page.on('console',lambda m:report['console_errors'].append(m.text) if m.type=='error' else None)
        page.on('pageerror',lambda e:report['page_errors'].append(str(e)))
        page.on('response',lambda r:report['http_errors'].append(f'{r.status} {r.url}') if r.status>=400 else None)
        await page.goto(BASE+'drug_models.html?version='+VERSION,wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels && window.__drugModels.getState().cellCount===654 && document.getElementById('loading').hidden",timeout=90000)
        await page.locator('#transcriptViewBtn').click()
        await page.wait_for_function("window.__drugModels.transcriptState().active && window.__drugModels.transcriptState().loaded && document.getElementById('loading').hidden",timeout=90000)
        full=await page.evaluate('window.__drugModels.transcriptState()')
        check(full['pointCount']==100163 and full['visibleCount']==100163,'online full measured XYZ volume loaded')
        check(full['geneCount']==296 and full['cellCount']==654 and full['zStretch']==4,'online genes, cells and visual Z scale correct')
        shot=RUN/'validation/xenium_transcript_online_full.png';await page.screenshot(path=str(shot),full_page=True);report['screenshots'].append(str(shot))
        await page.evaluate('window.__drugModels.seekTranscript(0)')
        check((await page.evaluate('window.__drugModels.transcriptState()'))['visibleCount']==0,'online Z origin has zero points')
        await page.evaluate('window.__drugModels.seekTranscript(0.5)')
        mid=await page.evaluate('window.__drugModels.transcriptState()')
        check(0<mid['visibleCount']<100163 and mid['planeVisible'],'online mid-Z differs from full volume',mid['visibleCount'])
        shot=RUN/'validation/xenium_transcript_online_mid.png';await page.screenshot(path=str(shot),full_page=True);report['screenshots'].append(str(shot))
        await page.evaluate('window.__drugModels.resetTranscript();window.__drugModels.playTranscript()')
        await page.wait_for_timeout(700)
        playing=await page.evaluate('window.__drugModels.transcriptState()')
        check(playing['playing'] and 0<playing['progress']<1,'online Z playback advances')
        main=await page.evaluate('window.__drugModels.getState()')
        check(not main['playing'] and not main['started'] and main['frame']==0,'online Z playback does not start drug model')
        await page.evaluate('window.__drugModels.pauseTranscript();window.__drugModels.resetTranscript()')
        check(await page.locator('#transcriptGene option').count()==297,'online gene selector complete')
        check(not report['console_errors'] and not report['page_errors'],'online zero console or page errors',report['console_errors']+report['page_errors'])
        check(not report['http_errors'],'online zero HTTP errors',report['http_errors'])
        await page.goto(BASE+'methodology.html?version='+VERSION+'#xenium-transcript-volume',wait_until='domcontentloaded')
        check(await page.locator('#xenium-transcript-volume').count()==1,'online methodology section available')
        for name in ['xenium_transcript_volume.png','xenium_transcript_mid_z.png']:
            image=page.locator(f'img[src="./methodology/{name}"]')
            await image.scroll_into_view_if_needed()
            await page.wait_for_function("name=>{const img=document.querySelector(`img[src=\"./methodology/${name}\"]`);return img.complete&&img.naturalWidth>0;}",arg=name)
            check(await image.evaluate('img=>img.complete&&img.naturalWidth>0'),f'online methodology image loaded: {name}')
        shot=RUN/'validation/xenium_transcript_online_methodology_viewport.png';await page.screenshot(path=str(shot),full_page=False);report['screenshots'].append(str(shot))
        await browser.close()
    report['status']='PASS' if all(row['pass'] for row in report['checks']) else 'FAIL'
    (RUN/'xenium_transcript_online_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
    print(json.dumps({'status':report['status'],'checks':len(report['checks'])},ensure_ascii=False),flush=True)
    if report['status']!='PASS':raise SystemExit(1)
asyncio.run(main())
