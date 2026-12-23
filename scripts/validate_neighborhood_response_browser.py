# -*- coding: utf-8 -*-
"""Server-only browser acceptance for six-method Xenium neighbourhood playback."""
import asyncio
import json
from pathlib import Path
import socket
import subprocess
import sys
import time
import urllib.request
from playwright.async_api import async_playwright

ROOT=Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
TRANSCRIPT_MANIFEST=json.loads((ROOT/'docs/viewer/data/hybrid/spatial_cell_response/transcript_volume/manifest.json').read_text())
RUN=ROOT/'runs/drug_model_literature'
SHOTS=RUN/'validation'/'neighborhood_response'
SHOTS.mkdir(parents=True,exist_ok=True)
with socket.socket() as sock:
    sock.bind(('127.0.0.1',0));PORT=sock.getsockname()[1]
BASE=f'http://127.0.0.1:{PORT}/viewer/'
log=(RUN/'neighborhood_response_browser_http.log').open('w')
proc=subprocess.Popen([sys.executable,'-m','http.server',str(PORT),'--bind','127.0.0.1','--directory',str(ROOT/'docs')],stdout=log,stderr=subprocess.STDOUT)
report={'base':BASE,'checks':[],'methods':{},'screenshots':[],'console_errors':[],'page_errors':[],'http_404':[],'performance':{}}
def check(name,condition,details=None):
    row={'name':name,'pass':bool(condition)}
    if details is not None:row['details']=details
    report['checks'].append(row);print(('PASS ' if condition else 'FAIL ')+name+((' · '+str(details)) if details is not None and not condition else ''),flush=True)
async def state(page):return await page.evaluate('window.__drugModels.getState()')
async def transcript(page):return await page.evaluate('window.__drugModels.transcriptState()')
async def wait_loaded(page,vid):
    await page.wait_for_function("vid=>window.__drugModels&&window.__drugModels.getState().variant===vid&&document.getElementById('loading').hidden",arg=vid,timeout=90000)
async def select(page,mode,vid):
    await page.evaluate('async mode=>await window.__drugModels.selectMode(mode)',mode)
    if (await state(page))['variant']!=vid:
        await page.evaluate('async vid=>await window.__drugModels.loadVariant(vid)',vid)
    await wait_loaded(page,vid)
async def play_enter(page,vid):
    await page.locator('#playBtn').click()
    await page.wait_for_function("vid=>window.__drugModels.getState().viewMode==='transcriptResponse'&&window.__drugModels.transcriptState().modelVariant===vid&&document.getElementById('loading').hidden",arg=vid,timeout=90000)
async def delivery_probe(page,require_response=True):
    # Delivery windows changed when the longer c3-plus-tissue paths replaced direct interpolation.
    # Find a real active frame instead of assuming every method is active at 65 percent.
    latest=None
    for sample in (.65,.8,.9,.95,.5,.35,.2,.12,.02,1.0):
        await page.evaluate('sample=>window.__drugModels.seek(sample)',sample)
        latest=await transcript(page)
        response_ok=max(latest['modelResponses'])>0 if require_response else True
        if latest['localTracerCount']>0 and max(latest['modelExposure'])>0 and response_ok:
            return sample,latest
    return .65,latest
async def screenshot(page,name):
    path=SHOTS/f'{name}.png';await page.screenshot(path=str(path),full_page=True);report['screenshots'].append(str(path))

REPRESENTATIVES=[('reanimate','reanimate_oxi4503'),('physispatial','physispatial_generic'),('dhcd','dhcd_normalized'),('mri_twin','mri_standard'),('spac','spac_cd44'),('qsp','qsp_immune_high')]
async def main():
    for _ in range(80):
        try:urllib.request.urlopen(BASE+'drug_models.html',timeout=1).read(16);break
        except Exception:await asyncio.sleep(.2)
    async with async_playwright() as p:
        browser=await p.chromium.launch(headless=True,args=['--no-sandbox','--disable-dev-shm-usage'])
        context=await browser.new_context(viewport={'width':1600,'height':1050},ignore_https_errors=True,device_scale_factor=1)
        page=await context.new_page();page.set_default_timeout(90000)
        page.on('console',lambda msg:report['console_errors'].append(msg.text) if msg.type=='error' else None)
        page.on('pageerror',lambda error:report['page_errors'].append(str(error)))
        page.on('response',lambda response:report['http_404'].append(response.url) if response.status==404 else None)
        await page.goto(BASE+'drug_models.html',wait_until='domcontentloaded')
        await page.wait_for_function("window.__drugModels&&window.__drugModels.getState().cellCount===654&&document.getElementById('loading').hidden")
        initial=await state(page)
        check('cold_start_measured_default',initial['evidenceMode']=='measured' and initial['viewMode']=='cells' and not initial['started'],initial['viewMode'])
        check('viewport_and_no_placeholder_links',await page.locator('meta[name="viewport"]').count()==1 and await page.locator('a[href="#"]').count()==0)
        for mode,vid in REPRESENTATIVES:
            started=time.time()
            try:
                await select(page,mode,vid)
                loaded=await state(page)
                check(vid+'_method_switch_clears_previous_view',loaded['viewMode']=='tissue' and not loaded['transcript']['active'] and not loaded['started'])
                await play_enter(page,vid)
                entered=await state(page);ts=entered['transcript']
                check(vid+'_play_enters_real_xyz_response',entered['viewMode']=='transcriptResponse' and ts['active'] and ts['modelActive'] and ts['modelStarted'] and ts['pointCount']==100163 and ts['outlineCellCount']==654)
                check(vid+'_main_clock_owns_response',entered['playing'] and ts['zPlayDisabled'] and not ts['playing'] and ts['responsePanelVisible'])
                check(vid+'_legacy_cell_symbols_and_agents_disabled',not entered['agentsVisible'] and not entered['cellVisible'] and not entered['cellPanelVisible'] and not entered['trailVisible'])
                check(vid+'_lesion_vessel_and_real_xyz_share_scene',entered['vesselVisible'] and entered['routeVisible'] and abs(entered['lesionOpacity']-.12)<1e-9 and ts['groupVisible'],{'lesionOpacity':entered['lesionOpacity']})
                check(vid+'_intratumoral_c3_cast_loaded',entered['microvesselVisible'] and entered['microvesselVertices']>0 and entered['microvesselMaskVoxels']==2656,{'visible':entered['microvesselVisible'],'vertices':entered['microvesselVertices'],'maskVoxels':entered['microvesselMaskVoxels']})
                if mode=='spac':
                    check(vid+'_spac_original_drug_particles_disabled',not entered['particlesVisible'] and entered['visibleParticles']==0)
                else:
                    check(vid+'_original_drug_particles_enabled',entered['particlesVisible'])
                # DHCD uses pulsatile delivery: frames 1–5 are active, while 12% and 65% fall in documented off phases.
                delivery_sample=.02 if vid=='dhcd_normalized' else .12
                await page.evaluate('sample=>window.__drugModels.seek(sample)',delivery_sample)
                start=await state(page)
                check(vid+'_flow_layer_matches_method',start['flowVisible']==(mode=='qsp') and (start['flowParticles']>0)==(mode=='qsp'),{'flowVisible':start['flowVisible'],'flowParticles':start['flowParticles']})
                await screenshot(page,vid+'_delivery_start')
                if mode=='spac':
                    tracer_sample=.65;tracer_probe=await transcript(page);sample=.65
                    await page.evaluate('sample=>window.__drugModels.seek(sample)',sample)
                else:
                    tracer_sample,tracer_probe=await delivery_probe(page,require_response=False)
                    await screenshot(page,vid+'_delivery_active')
                    sample=1.0 if vid=='reanimate_oxi4503' else .65
                    await page.evaluate('sample=>window.__drugModels.seek(sample)',sample)
                mid=await state(page);mt=mid['transcript'];F=mid['transcript']['modelFrame']
                if mode!='spac':
                    check(vid+'_original_path_particles_visible_during_delivery',(start['particlesVisible'] and start['visibleParticles']>0) or (mid['particlesVisible'] and mid['visibleParticles']>0),{'at12Percent':start['visibleParticles'],'atResponseSample':mid['visibleParticles']})
                arrays=[mt['modelExposure'],mt['modelResponses'],mt['modelImmune']]
                check(vid+'_all_cell_channels_loaded',all(len(a)==654 and all(x>=0 and x<=1 for x in a) for a in arrays),[len(a) for a in arrays])
                type_indices=await page.evaluate('window.__drugModels.cellManifest.type_index')
                tumour={i for i,t in enumerate(type_indices) if t==0}
                non_tumour_response=[mt['modelResponses'][i] for i in range(654) if i not in tumour]
                check(vid+'_response_tumour_only',max(non_tumour_response,default=0)==0)
                check(vid+'_real_geometry_retained',mt['pointCount']==100163 and abs(mt['zMin']-TRANSCRIPT_MANIFEST['z']['min_um'])<1e-6 and abs(mt['zMax']-TRANSCRIPT_MANIFEST['z']['max_um'])<1e-6 and mt['outlineSourceHasZ'] is False and mt['outlineDisplayOnlyExtrusion'] is True,{'zMin':mt['zMin'],'zMax':mt['zMax']})
                if mode=='spac':
                    check(vid+'_spac_no_drug_but_perturbation_visible',mt['localTracerCount']==0 and max(mt['modelExposure'])==0 and max(mt['modelResponses'])>0 and max(mt['modelImmune'])>0 and '空间 CRISPR' in mt['responseStatus'])
                else:
                    check(vid+'_local_tracers_and_neighbourhood_response',tracer_probe['localTracerCount']>0 and max(tracer_probe['modelExposure'])>0 and max(mt['modelResponses'])>0 and len(set(round(x,5) for x in mt['modelResponses']))>1 and mt['modelResponseColorScale']>0 and '不可跨方法比较' in mt['responseSummary'],{'deliveryProbeSample':tracer_sample,'tracersAtProbe':tracer_probe['localTracerCount'],'responseMax':max(mt['modelResponses']),'responseColorScale':mt['modelResponseColorScale'],'responseSample':sample})
                await page.evaluate('window.__drugModels.selectTranscriptPoint(50000)')
                selected=await transcript(page)
                check(vid+'_point_readout_has_neighbourhood_and_evidence',selected['selectedCellId'] is not None and selected['highlightedOutlineVertices']>0 and '12-NN' in selected['readout'] and '非实测' in selected['readout'])
                await screenshot(page,vid+'_response')
                signature={'responses':mt['modelResponses'],'exposure':mt['modelExposure'],'immune':mt['modelImmune'],'tracers':mt['localTracerCount']}
                await page.locator('#resetBtn').click()
                reset=await state(page)
                check(vid+'_reset_restores_tissue_and_clears_model',reset['viewMode']=='tissue' and not reset['started'] and reset['frame']==0 and not reset['transcript']['active'] and not reset['transcript']['modelActive'] and reset['transcript']['localTracerCount']==0 and not reset['particlesVisible'])
                await play_enter(page,vid);await page.evaluate('sample=>window.__drugModels.seek(sample)',sample)
                replay=(await transcript(page))
                check(vid+'_replay_deterministic',replay['localTracerCount']==signature['tracers'] and replay['modelResponses']==signature['responses'] and replay['modelExposure']==signature['exposure'] and replay['modelImmune']==signature['immune'])
                await page.locator('#resetBtn').click()
                report['methods'][vid]={'pass':True,'mid_frame':F,'tracers':mt['localTracerCount'],'arrived':mt['arrivedTracerCount'],'response_max':max(mt['modelResponses']),'exposure_max':max(mt['modelExposure']),'immune_max':max(mt['modelImmune']),'elapsed_s':time.time()-started}
            except Exception as error:
                check(vid+'_workflow_exception',False,str(error));report['methods'][vid]={'pass':False,'error':str(error)}
                await page.evaluate('window.__drugModels.reset()')
        # Dedicated no-drug control and no-invented-efficacy checks.
        for vid,expect in [('qsp_control','control'),('qsp_immune_low','no_kill')]:
            try:
                await select(page,'qsp',vid);await play_enter(page,vid)
                if expect=='control':
                    await page.evaluate('window.__drugModels.seek(.8)');ts=await transcript(page)
                    check('qsp_control_zero_delivery_response_activation',ts['localTracerCount']==0 and max(ts['modelExposure'])==0 and max(ts['modelResponses'])==0 and max(ts['modelImmune'])==0 and '无药对照' in ts['responseStatus'])
                else:
                    probe_sample,ts=await delivery_probe(page,require_response=False)
                    check('qsp_low_exposure_without_invented_tumour_kill',ts['localTracerCount']>0 and max(ts['modelExposure'])>0 and max(ts['modelResponses'])==0,{'deliveryProbeSample':probe_sample,'tracers':ts['localTracerCount'],'responseMax':max(ts['modelResponses'])})
                await page.locator('#resetBtn').click()
            except Exception as error:check(vid+'_control_workflow',False,str(error))
        # Static mode must remain independent of the response clock.
        try:
            await select(page,'reanimate','reanimate_oxi4503');await page.locator('#transcriptViewBtn').click()
            await page.wait_for_function("window.__drugModels.getState().viewMode==='transcripts'&&window.__drugModels.transcriptState().loaded")
            static=await state(page)
            check('static_transcript_mode_unchanged',static['playDisabled'] and not static['transcript']['modelActive'] and not static['transcript']['responsePanelVisible'] and not static['transcript']['zPlayDisabled'])
            await page.evaluate('window.__drugModels.setTranscriptSection(true);window.__drugModels.seekTranscript(.4)')
            section=await transcript(page)
            check('static_physical_z_section_still_works',section['section'] and 0<section['visibleCount']<100163 and section['pointZLimit']==section['outlineZLimit'])
        except Exception as error:check('static_regression_exception',False,str(error))
        # Frame-rate counter is observational in the headless software-rendered server browser.
        try:
            async def fps_probe():
                return await page.evaluate('''()=>new Promise(resolve=>{let n=0;const t=performance.now();function tick(){n++;if(performance.now()-t>=1500)resolve(n*1000/(performance.now()-t));else requestAnimationFrame(tick)}requestAnimationFrame(tick)})''')
            await select(page,'qsp','qsp_immune_high');await play_enter(page,'qsp_immune_high');await page.evaluate('window.__drugModels.seek(.65)')
            fps=await fps_probe()
            report['performance']['headless_response_fps']=fps
            if fps<=5:
                await page.locator('#routeToggle').uncheck();report['performance']['without_vessel_fps']=await fps_probe()
                await page.locator('#routeToggle').check()
                await page.evaluate('window.__drugModels.setTranscriptOutlines(false)');report['performance']['without_outlines_fps']=await fps_probe()
                await page.evaluate('window.__drugModels.setTranscriptOutlines(true)')
                await page.locator('#routeToggle').uncheck();await page.evaluate('window.__drugModels.setTranscriptOutlines(false)');report['performance']['without_vessel_and_outlines_fps']=await fps_probe()
                await page.locator('#routeToggle').check();await page.evaluate('window.__drugModels.setTranscriptOutlines(true)')
            report['performance']['resources']=await page.evaluate("({count:performance.getEntriesByType('resource').length,encodedBytes:performance.getEntriesByType('resource').reduce((s,e)=>s+(e.encodedBodySize||0),0)})")
            check('response_render_loop_alive',fps>5,report['performance'])
        except Exception as error:check('performance_probe',False,str(error))
        final=await state(page)
        check('no_javascript_errors',not report['page_errors'] and not final['errors'],{'page':report['page_errors'],'window':final['errors']})
        check('no_console_errors',not report['console_errors'],report['console_errors'])
        check('no_404',not report['http_404'],report['http_404'])
        await browser.close()

try:asyncio.run(main())
finally:
    proc.terminate()
    try:proc.wait(timeout=5)
    except Exception:proc.kill()
    log.close()
report['status']='PASS' if all(c['pass'] for c in report['checks']) else 'FAIL'
report['n_checks']=len(report['checks']);report['n_passed']=sum(c['pass'] for c in report['checks'])
(RUN/'neighborhood_response_browser_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
print(json.dumps({'status':report['status'],'checks':report['n_checks'],'passed':report['n_passed'],'failures':[c for c in report['checks'] if not c['pass']],'report':str(RUN/'neighborhood_response_browser_validation.json')},ensure_ascii=False,indent=2),flush=True)
if report['status']!='PASS':raise SystemExit(1)
