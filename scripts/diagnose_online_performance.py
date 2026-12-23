# -*- coding: utf-8 -*-
"""Server-only online performance diagnosis; no local browser or computation."""
import asyncio
import json
import os
from pathlib import Path
import time
from playwright.async_api import async_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
OUT = Path(os.environ.get('MORPHGEN_PERF_OUT', str(ROOT / 'runs/drug_model_literature/online_performance_diagnosis.json')))
BASE = os.environ.get('MORPHGEN_PERF_BASE', 'https://kainblue100.github.io/morphgen-lung-3d/viewer/drug_models.html')
READY = "window.__drugModels&&window.__drugModels.getState().cellCount===654&&document.getElementById('loading').hidden"


async def performance(page):
    return await page.evaluate('''()=>({
      navigation:performance.getEntriesByType('navigation')[0]?.toJSON()||null,
      resources:performance.getEntriesByType('resource').map(r=>({name:r.name,duration:r.duration,transferSize:r.transferSize,encodedBodySize:r.encodedBodySize,decodedBodySize:r.decodedBodySize,initiatorType:r.initiatorType})),
      longTasks:window.__perfLongTasks||[],
      paints:performance.getEntriesByType('paint').map(r=>({name:r.name,startTime:r.startTime}))
    })''')


def summarize(resources):
    return {
        'count': len(resources),
        'transfer_bytes': sum(r['transferSize'] for r in resources),
        'decoded_bytes': sum(r['decodedBodySize'] for r in resources),
        'slowest': sorted(resources, key=lambda r:r['duration'], reverse=True)[:12],
        'largest': sorted(resources, key=lambda r:r['decodedBodySize'], reverse=True)[:12],
    }


async def main():
    report = {'url': BASE, 'cold': {}, 'warm': {}, 'first_response': {}, 'errors': []}
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True, args=['--no-sandbox','--disable-dev-shm-usage'])
        context = await browser.new_context(viewport={'width':1600,'height':1050}, ignore_https_errors=True, device_scale_factor=1)
        page = await context.new_page()
        page.on('pageerror', lambda e:report['errors'].append(str(e)))
        await page.add_init_script('''window.__perfLongTasks=[];new PerformanceObserver(list=>{for(const e of list.getEntries())window.__perfLongTasks.push({startTime:e.startTime,duration:e.duration})}).observe({type:'longtask',buffered:true});''')
        start=time.perf_counter()
        await page.goto(BASE,wait_until='domcontentloaded',timeout=120000)
        report['cold']['dom_wall_s']=time.perf_counter()-start
        await page.wait_for_function(READY,timeout=120000)
        report['cold']['ready_wall_s']=time.perf_counter()-start
        cold=await performance(page)
        report['cold']['navigation']=cold['navigation'];report['cold']['paints']=cold['paints'];report['cold']['longTasks']=cold['longTasks']
        report['cold']['resources']=summarize(cold['resources'])
        report['cold']['state']=await page.evaluate('window.__drugModels.getState()')
        start=time.perf_counter()
        await page.reload(wait_until='domcontentloaded',timeout=120000)
        report['warm']['dom_wall_s']=time.perf_counter()-start
        await page.wait_for_function(READY,timeout=120000)
        report['warm']['ready_wall_s']=time.perf_counter()-start
        warm=await performance(page)
        report['warm']['navigation']=warm['navigation'];report['warm']['paints']=warm['paints'];report['warm']['longTasks']=warm['longTasks']
        report['warm']['resources']=summarize(warm['resources'])
        await page.evaluate('async()=>await window.__drugModels.selectMode("reanimate")')
        start=time.perf_counter()
        await page.locator('#playBtn').click()
        await page.wait_for_function("window.__drugModels.getState().viewMode==='transcriptResponse'&&window.__drugModels.transcriptState().loaded",timeout=120000)
        report['first_response']['ready_wall_s']=time.perf_counter()-start
        response=await performance(page)
        report['first_response']['longTasks']=response['longTasks'];report['first_response']['resources']=summarize(response['resources'])
        report['first_response']['state']=await page.evaluate('window.__drugModels.transcriptState()')
        await browser.close()
    OUT.write_text(json.dumps(report,ensure_ascii=False,indent=2))
    print(json.dumps({
        'cold_ready_s':report['cold']['ready_wall_s'],
        'warm_ready_s':report['warm']['ready_wall_s'],
        'first_response_s':report['first_response']['ready_wall_s'],
        'cold_transfer_bytes':report['cold']['resources']['transfer_bytes'],
        'cold_decoded_bytes':report['cold']['resources']['decoded_bytes'],
        'cold_long_tasks':report['cold']['longTasks'],
        'response_long_tasks':report['first_response']['longTasks'],
        'slowest':report['first_response']['resources']['slowest'][:8],
        'largest':report['first_response']['resources']['largest'][:8],
        'errors':report['errors'],
        'report':str(OUT),
    },ensure_ascii=False,indent=2),flush=True)


asyncio.run(main())
