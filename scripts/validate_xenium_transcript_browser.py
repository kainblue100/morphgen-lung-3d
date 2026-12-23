# -*- coding: utf-8 -*-
"""Server-only Chromium acceptance for measured Xenium XYZ transcript browsing."""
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
manifest = json.loads((ROOT/'docs/viewer/data/hybrid/spatial_cell_response/transcript_volume/manifest.json').read_text())
SERVER_LOG = (RUN/'xenium_transcript_browser_http.log').open('w')
with socket.socket() as sock:
    sock.bind(('127.0.0.1',0)); PORT=sock.getsockname()[1]
BASE=f'http://127.0.0.1:{PORT}/viewer/'
proc=subprocess.Popen([sys.executable,'-m','http.server',str(PORT),'--bind','127.0.0.1','--directory',str(ROOT/'docs')],stdout=SERVER_LOG,stderr=subprocess.STDOUT)
report={'base':BASE,'checks':[],'states':{},'console_errors':[],'page_errors':[],'http_404':[],'screenshots':[]}


def check(condition,name,details=None):
    entry={'pass':bool(condition),'name':name}
    if details is not None:entry['details']=details
    report['checks'].append(entry);print(('PASS ' if condition else 'FAIL ')+name,flush=True)


async def state(page):return await page.evaluate('window.__drugModels.getState()')
async def transcript(page):return await page.evaluate('window.__drugModels.transcriptState()')
async def shot(page,name):
    path=SHOTS/f'xenium_transcript_{name}.png';await page.screenshot(path=str(path),full_page=True);report['screenshots'].append(str(path))


async def main():
    for _ in range(60):
        try:urllib.request.urlopen(BASE+'drug_models.html',timeout=1).read(16);break
        except Exception:await asyncio.sleep(.2)
    async with async_playwright() as p:
        browser=await p.chromium.launch(headless=True,args=['--no-sandbox','--disable-dev-shm-usage'])
        context=await browser.new_context(viewport={'width':1600,'height':1050},ignore_https_errors=True,device_scale_factor=1)
        page=await context.new_page();page.set_default_timeout(60000)
        page.on('console',lambda msg:report['console_errors'].append(msg.text) if msg.type=='error' else None)
        page.on('pageerror',lambda error:report['page_errors'].append(str(error)))
        page.on('response',lambda response:report['http_404'].append(response.url) if response.status==404 else None)
        started=time.time()
        await page.goto(BASE+'drug_models.html',wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels && window.__drugModels.getState().cellCount === 654 && document.getElementById('loading').hidden")
        initial=await state(page)
        check(initial['viewMode']=='cells' and not initial['transcript']['active'],'original measured cell view remains the default')
        check(await page.locator('meta[name="viewport"]').count()==1,'viewport metadata retained')
        await page.locator('#transcriptViewBtn').click()
        await page.wait_for_function("window.__drugModels.transcriptState().loaded && window.__drugModels.transcriptState().active && document.getElementById('loading').hidden")
        full=await transcript(page);report['states']['full']=full
        check(full['pointCount']==manifest['n_transcripts']==100163,'all 100,163 measured transcripts loaded',full['pointCount'])
        check(full['geneCount']==296 and full['cellCount']==654,'296 genes and 654 cells available')
        check(full['visibleCount']==full['eligibleCount']==full['pointCount'] and full['progress']==1,'initial volume shows every qualifying point')
        check(abs(full['zMin']-manifest['z']['min_um'])<1e-6 and abs(full['zMax']-manifest['z']['max_um'])<1e-6,'browser uses the measured source Z range')
        check(full['zStretch']==4 and not full['playing'],'initial view is paused with labelled 4x visual Z stretch')
        check(await page.locator('#transcriptGene option').count()==297,'all 296 genes plus all-gene option selectable')
        check(await page.locator('#transcriptType option').count()==11,'all ten cell classes plus all-type option selectable')
        current=await state(page)
        check(current['viewMode']=='transcripts' and not current['cellVisible'] and not current['cellPanelVisible'],'volume replaces flat cell-outline view')
        check(not current['vesselVisible'] and not current['routeVisible'] and not current['particlesVisible'] and not current['flowVisible'],'no vessel, drug, blood-flow, or model signals in measured volume')
        check(current['playDisabled'] and not current['playing'] and not current['started'],'model clock and main play control remain disabled')
        check('非时间' in current['sceneStatus'] or 'Z 轴' in current['sceneStatus'],'scene explicitly labels Z browsing rather than biological time')
        summary=await page.locator('#transcriptDataSummary').inner_text()
        check('未抽样' in summary and '3 µm' in summary and '100,163' in summary,'provenance summary shows no sampling and physical Z step')
        check(full['outlineCellCount']==654 and full['outlineSourceVertexCount']==8502,'all 654 measured XY outlines and 8,502 source vertices loaded')
        check(full['outlineDisplayVertexCount']==32700 and full['outlineSourceHasZ'] is False and full['outlineDisplayOnlyExtrusion'] is True,'outline display guides are explicitly non-measured extrusion')
        check(full['outlinesEnabled'] and full['outlinesVisible'] and not full['section'],'measured outline reference is visible with section off by default')
        await page.evaluate('window.__drugModels.setTranscriptOutlines(false)')
        check(not (await transcript(page))['outlinesVisible'],'outline switch hides the complete reference layer')
        await page.evaluate('window.__drugModels.setTranscriptOutlines(true);window.__drugModels.sideTranscript()')
        side=await transcript(page)
        check(side['viewMode']=='side' and side['cameraPosition']!=full['cameraPosition'] and side['cameraUp']!=full['cameraUp'],'side view changes both camera direction and physical-Z up axis')
        await shot(page,'side_full_volume')
        await page.locator('#transcriptSectionBtn').click()
        section=await transcript(page)
        check(section['section'] and .64<section['progress']<.66 and section['planeVisible'],'section button opens a threshold plane at 65 percent Z')
        check(0<section['visibleCount']<100163 and section['pointZLimit']==section['outlineZLimit']==section['zCurrent'],'transcript points and outline guides share the same physical Z cut')
        await shot(page,'side_section')
        expected_type=manifest['cell_type_index'].count(0)
        await page.evaluate('window.__drugModels.selectTranscriptType(0)')
        typed_outlines=await transcript(page)
        check(typed_outlines['outlineSelectedType']==0 and typed_outlines['outlineTypeCellCount']==expected_type,'cell-type filter is applied to both transcripts and measured outlines',expected_type)
        await page.evaluate('window.__drugModels.selectTranscriptType(-1);window.__drugModels.setTranscriptSection(false);window.__drugModels.selectTranscriptPoint(50000)')
        highlighted=await transcript(page)
        check(highlighted['selectedCell'] is not None and highlighted['selectedCellId'] is not None and highlighted['highlightedOutlineVertices']>0,'transcript selection highlights exactly its source-cell outline',highlighted['selectedCellId'])
        check('cell_boundaries.parquet' in highlighted['readout'] and highlighted['section'] is False,'point readout traces the raw boundary file and full-volume state')
        await shot(page,'outline_highlight')
        await page.locator('#transcriptZStretch').evaluate("el=>{el.value='8';el.dispatchEvent(new Event('input',{bubbles:true}))}")
        outline_stretched=await transcript(page)
        check(outline_stretched['outlineVolumeSize']!=full['outlineVolumeSize'] and outline_stretched['outlineSourceHasZ'] is False,'Z stretch updates outline display positions without inventing source Z')
        await page.evaluate('window.__drugModels.resetTranscript()')
        clean=await transcript(page)
        check(not clean['section'] and clean['outlinesVisible'] and clean['selectedCell'] is None and clean['highlightedOutlineVertices']==0 and clean['viewMode']=='perspective','reset restores full volume, perspective, outlines and clears highlight')
        await shot(page,'full_volume')

        gene_index=manifest['genes'].index('MKI67');expected=manifest['gene_counts']['MKI67']
        await page.evaluate('i=>window.__drugModels.selectTranscriptGene(i)',gene_index)
        gene=await transcript(page)
        check(gene['geneIndex']==gene_index and gene['eligibleCount']==expected and gene['visibleCount']==expected,'MKI67 filter shows exactly its measured transcript count',expected)
        check(gene['pointCount']==100163,'gene filtering never modifies the underlying full dataset')
        await shot(page,'MKI67_volume')
        await page.evaluate('window.__drugModels.selectTranscriptGene(-1);window.__drugModels.selectTranscriptType(0)')
        typed=await transcript(page)
        check(typed['typeIndex']==0 and 0<typed['eligibleCount']<100163,'tumour-cell type filter is active without altering source points',typed['eligibleCount'])
        await page.evaluate('window.__drugModels.selectTranscriptType(-1)')

        await page.evaluate('window.__drugModels.seekTranscript(0)')
        low=await transcript(page)
        check(low['visibleCount']==0 and low['drawCount']==0 and low['planeVisible'],'zero progress has no premature transcript signal')
        await page.evaluate('window.__drugModels.seekTranscript(0.5)')
        mid=await transcript(page);report['states']['mid']=mid
        check(0<mid['visibleCount']<100163 and mid['drawCount']>0 and mid['planeVisible'],'mid-Z state is a genuine partial volume',mid['visibleCount'])
        check(abs(mid['zCurrent']-(manifest['z']['min_um']+manifest['z']['max_um'])/2)<1e-6,'Z slider maps linearly to physical source coordinates')
        await shot(page,'mid_z_volume')
        await page.evaluate('window.__drugModels.seekTranscript(1)')
        high=await transcript(page)
        check(high['visibleCount']==100163 and not high['planeVisible'],'full-Z state restores the complete measured volume')
        repeated=await transcript(page)
        await page.evaluate('window.__drugModels.seekTranscript(0.5);window.__drugModels.seekTranscript(1)')
        check((await transcript(page))['visibleCount']==repeated['visibleCount'],'threshold crossing is deterministic after arbitrary seeks')

        await page.locator('#transcriptZStretch').evaluate("el=>{el.value='8';el.dispatchEvent(new Event('input',{bubbles:true}))}")
        stretched=await transcript(page)
        check(stretched['zStretch']==8 and stretched['volumeSize']!=full['volumeSize'],'visual Z stretch changes display geometry only')
        check(stretched['zMin']==full['zMin'] and stretched['zMax']==full['zMax'] and stretched['visibleCount']==full['visibleCount'],'visual stretch leaves source coordinates and measurements unchanged')
        await page.evaluate('window.__drugModels.resetTranscript()')
        reset=await transcript(page)
        check(reset['zStretch']==4 and reset['progress']==1 and reset['visibleCount']==100163 and reset['geneIndex']==-1 and reset['typeIndex']==-1,'reset restores full volume, filters, and display transform')

        await page.evaluate('window.__drugModels.playTranscript()')
        await page.wait_for_timeout(800)
        playing=await transcript(page)
        check(playing['playing'] and 0<playing['progress']<1 and playing['visibleCount']<100163,'one-button playback progressively reveals real Z',playing['progress'])
        main_play=await state(page)
        check(not main_play['playing'] and not main_play['started'] and main_play['frame']==0,'Z playback never starts the drug/model clock')
        await shot(page,'playing_z')
        await page.evaluate('window.__drugModels.pauseTranscript()')
        paused=await transcript(page)
        check(not paused['playing'],'Z playback can be paused')
        await page.evaluate('window.__drugModels.resetTranscript()')

        # Actual canvas point picking and source-ID readout.
        point=await page.evaluate('window.__drugModels.transcriptScreenPosition(50000)')
        await page.mouse.click(point['x'],point['y']);await page.wait_for_timeout(200)
        picked=await transcript(page);report['states']['picked']=picked
        check(picked['selectedTranscript'] is not None and '原始 XYZ' in picked['readout'] and 'QV' in picked['readout'],'3D point click retrieves original transcript ID, XYZ and QV',{'requested_point':point,'selected':picked['selectedTranscript']})
        await shot(page,'transcript_readout')

        await page.locator('#transcriptCellBtn').click()
        returned=await state(page)
        check(returned['viewMode']=='cells' and returned['cellVisible'] and returned['cellPanelVisible'],'return restores original measured cell-outline view')
        check(not returned['transcript']['active'] and not returned['transcript']['groupVisible'],'return removes the transcript volume without deleting it')
        check(returned['cellCount']==654 and not returned['playing'] and not returned['started'],'original cell data and static measured state remain intact')
        await shot(page,'returned_cells')

        # Frame-rate counter is evidence only, not a hard-coded hardware gate.
        fps=await page.evaluate('''()=>new Promise(resolve=>{const times=[];function tick(t){times.push(t);if(times.length<45)requestAnimationFrame(tick);else{const d=(times.at(-1)-times[0])/1000;resolve((times.length-1)/d);}}requestAnimationFrame(tick);})''')
        resources=await page.evaluate("performance.getEntriesByType('resource').map(r=>({name:r.name,bytes:r.transferSize||0,duration:r.duration}))")
        report['performance']={'returned_cell_fps_headless_software':fps,'resource_count':len(resources),'transfer_bytes':sum(row['bytes'] for row in resources),'elapsed_seconds':time.time()-started}
        check(not report['console_errors'] and not report['page_errors'],'zero browser console or page errors',report['console_errors']+report['page_errors'])
        check(not report['http_404'],'zero HTTP 404 responses',report['http_404'])
        await browser.close()
    report['status']='PASS' if all(row['pass'] for row in report['checks']) else 'FAIL'
    (RUN/'xenium_transcript_browser_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
    print(json.dumps({'status':report['status'],'checks':len(report['checks']),'performance':report['performance']},ensure_ascii=False,indent=2),flush=True)
    if report['status']!='PASS':raise SystemExit(1)


try:asyncio.run(main())
finally:
    proc.terminate();proc.wait(timeout=10);SERVER_LOG.close()
