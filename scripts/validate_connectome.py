from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
import traceback
from pathlib import Path

import requests
from playwright.sync_api import sync_playwright

ROOT = Path('/mnt/storage/bzhang/morphgen-brain')
DOCS = ROOT / 'docs'
OUT = ROOT / 'runs/connectome_acceptance'
OUT.mkdir(parents=True, exist_ok=True)
PUBLIC_BASE = 'https://kainblue100.github.io/morphgen-lung-3d/viewer/'
BASE = os.environ.get('CONNECTOME_BASE', 'http://127.0.0.1:8766/viewer/')
COMMIT = os.environ.get('CONNECTOME_COMMIT', '')
LOCAL = BASE.startswith('http://127.0.0.1:8766/')
checks = []
server = None
browser = None


def record(name, ok, detail=''):
    checks.append({'name': name, 'status': 'PASS' if ok else 'FAIL', 'detail': detail})
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}", flush=True)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def suffix():
    return ('?commit=' + COMMIT) if COMMIT else ''


# Data and asset checks are always performed against the server-built artifacts.
data_dir = DOCS / 'viewer/data/connectome/malecns'
graph = json.loads((data_dir / 'visual_motor_graph.json').read_text(encoding='utf-8'))
binary = (data_dir / graph['assets']['skeletons']['file']).read_bytes()
record('graph schema', graph['schema'] == 'morphgen.connectome-graph.v1')
record('official independent dataset', graph['dataset']['id'] == 'male-cns:v1.0'
       and graph['dataset']['species'] == 'Drosophila melanogaster'
       and graph['dataset']['specimen'] == 'adult male')
record('skeleton binary length and hash', len(binary) == graph['assets']['skeletons']['bytes']
       and digest(binary) == graph['assets']['skeletons']['sha256'],
       f"bytes={len(binary)} sha256={digest(binary)}")
node_ids = {node['id'] for node in graph['nodes']}
edges = {edge['id']: edge for edge in graph['edges']}
continuous = True
for query in graph['queries']:
    for route in query['routes']:
        continuous &= len(route['edges']) == len(route['nodes']) - 1
        continuous &= all(node in node_ids for node in route['nodes'])
        for index, edge_id in enumerate(route['edges']):
            edge = edges.get(edge_id)
            continuous &= bool(edge and edge['source'] == route['nodes'][index]
                               and edge['target'] == route['nodes'][index + 1]
                               and edge['synapses'] >= query['min_type_synapses'])
record('all directed routes are continuous', continuous,
       f"queries={len(graph['queries'])} routes={sum(len(q['routes']) for q in graph['queries'])}")
record('route endpoints are official requested types', all(
    route['nodes'][0] == 'R1-R6' and route['nodes'][-1] == 'DNg13'
    for query in graph['queries'] for route in query['routes']))
record('every displayed type has a real SWC source hash', all(
    node.get('representative_body_id') is not None and node.get('skeletons')
    and len(node['skeletons'][0].get('source_sha256', '')) == 64 for node in graph['nodes']))
source_manifest = json.loads((data_dir / 'source_manifest.json').read_text(encoding='utf-8'))
record('source-table examples independently recomputed', source_manifest.get('validation', {}).get('edge_examples_match_source') is True)
record('SWC source hashes independently recomputed', source_manifest.get('validation', {}).get('skeleton_hashes_match') is True)

if not LOCAL:
    for relative in ['connectome_graph.js', 'connectome_fly.html', 'connectome_fly.css', 'connectome_fly.js',
                     'brain_organ.html', 'brain_methodology.html',
                     'data/connectome/malecns/visual_motor_graph.json',
                     'data/connectome/malecns/visual_motor_skeletons.bin',
                     'data/connectome/malecns/source_manifest.json',
                     'data/connectome/malecns/CREDITS.md']:
        try:
            response = requests.get(PUBLIC_BASE + relative + '?commit=' + COMMIT, timeout=90)
            expected = digest((DOCS / 'viewer' / relative).read_bytes())
            record('public hash ' + relative,
                   response.status_code == 200 and digest(response.content) == expected,
                   f'HTTP {response.status_code}; bytes={len(response.content)}')
        except Exception as exc:
            record('public hash ' + relative, False, str(exc))

try:
    if LOCAL:
        log = open(OUT / 'http_server.log', 'w', encoding='utf-8')
        server = subprocess.Popen([sys.executable, '-m', 'http.server', '8766', '--bind', '127.0.0.1',
                                   '--directory', str(DOCS)], stdout=log, stderr=subprocess.STDOUT)
        for _ in range(50):
            try:
                if requests.get(BASE + 'connectome_fly.html', timeout=2).status_code == 200:
                    break
            except Exception:
                time.sleep(.1)
        else:
            raise RuntimeError('Temporary HTTP server did not start')

    with sync_playwright() as p:
        executable = '/home/bzhang/.cache/ms-playwright/chromium-1259/chrome-linux64/chrome'
        browser = p.chromium.launch(executable_path=executable, headless=True,
                                    args=['--no-sandbox', '--disable-dev-shm-usage', '--enable-unsafe-swiftshader',
                                          '--use-angle=swiftshader'])
        context = browser.new_context(viewport={'width': 1440, 'height': 1000})
        page = context.new_page()
        errors, bad_responses, failed = [], [], []
        page.on('pageerror', lambda e: errors.append(str(e)))
        page.on('console', lambda m: errors.append(m.text) if m.type == 'error' else None)
        page.on('response', lambda r: bad_responses.append(f'{r.status} {r.url}') if r.status >= 400 and r.url.startswith(BASE) else None)
        page.on('requestfailed', lambda r: failed.append(f'{r.url}: {r.failure}') if r.url.startswith(BASE) else None)
        started = time.time()
        page.goto(BASE + 'connectome_fly.html' + suffix(), wait_until='networkidle', timeout=120000)
        page.wait_for_function('window.__connectomeReady === true', timeout=120000)
        page.wait_for_timeout(800)
        report = page.evaluate('window.__connectomeApp.report()')
        record('desktop cold load and all skeletons', report['ready'] and report['queries'] == 3
               and report['skeletonTypes'] == report['nodes'] and report['segmentInstances'] > 0,
               json.dumps({'seconds': round(time.time() - started, 2), 'report': report}, ensure_ascii=False))
        record('no physical unit invented', '源坐标' in page.locator('#coordinateNote').inner_text()
               and 'µm' not in page.locator('#coordinateNote').inner_text())
        record('cross-species separation visible', '不是人脑' in page.locator('.connectome-warning').inner_text()
               and '不表示神经放电' in page.locator('.connectome-warning').inner_text())
        page.screenshot(path=str(OUT / ('public_00_desktop.png' if not LOCAL else '00_desktop.png')))

        query_ids = page.locator('#thresholdSelect option').evaluate_all('opts => opts.map(o => o.value)')
        thresholds_ok = True
        for query_id in query_ids:
            page.locator('#thresholdSelect').select_option(query_id)
            page.wait_for_timeout(150)
            state = page.evaluate('window.__connectomeApp.report()')
            thresholds_ok &= state['queryId'] == query_id and state['renderedTypes'] > 0
            route = page.evaluate('window.__connectomeApp.graph.route(window.__connectomeApp.state.queryId, window.__connectomeApp.state.routeId)')
            thresholds_ok &= route['nodes'][0] == 'R1-R6' and route['nodes'][-1] == 'DNg13'
        record('all three thresholds rebuild valid routes', len(query_ids) == 3 and thresholds_ok, str(query_ids))
        page.locator('#thresholdSelect').select_option(query_ids[0])
        route_options = page.locator('#routeSelect option').count()
        if route_options > 1:
            alternate = page.locator('#routeSelect option').nth(1).get_attribute('value')
            page.locator('#routeSelect').select_option(alternate)
            record('alternate candidate route selection', page.evaluate('window.__connectomeApp.state.routeId') == alternate)
        else:
            record('alternate candidate route selection', False, 'No alternate route generated')

        page.locator('#playRoute').click()
        page.wait_for_function('window.__connectomeApp.state.activeStep >= 1', timeout=10000)
        page.locator('#playRoute').click()
        paused = page.evaluate('({playing:window.__connectomeApp.state.playing,step:window.__connectomeApp.state.activeStep,text:document.getElementById("playRoute").textContent})')
        page.wait_for_timeout(1000)
        held = page.evaluate('window.__connectomeApp.state.activeStep')
        record('playback pause holds the active route step', not paused['playing'] and paused['step'] >= 1
               and held == paused['step'] and '继续' in paused['text'], json.dumps(paused, ensure_ascii=False))
        page.screenshot(path=str(OUT / ('public_01_route_step.png' if not LOCAL else '01_route_step.png')))
        page.locator('#playRoute').click()
        page.wait_for_function('!window.__connectomeApp.state.playing && window.__connectomeApp.state.activeStep === -1', timeout=15000)
        record('playback resumes and completes deterministically', True)
        page.locator('#playRoute').click()
        page.wait_for_timeout(250)
        page.locator('#resetRoute').click()
        reset = page.evaluate('window.__connectomeApp.report()')
        record('route reset restores initial visual state', not reset['playing'] and reset['activeStep'] == -1)

        page.locator('[data-edge-metric="relative"]').click()
        relative = page.evaluate('window.__connectomeApp.state.edgeMetric')
        record('relative target-input edge metric', relative == 'relative' and '% input' in page.locator('#routeTrack').inner_text())
        page.locator('[data-edge-metric="synapses"]').click()
        record('synapse-count edge metric', page.evaluate('window.__connectomeApp.state.edgeMetric') == 'synapses'
               and 'syn.' in page.locator('#routeTrack').inner_text())
        page.locator('#showCandidates').uncheck()
        hidden = page.evaluate('window.__connectomeApp.report()')
        route_size = page.evaluate('window.__connectomeApp.graph.route(window.__connectomeApp.state.queryId,window.__connectomeApp.state.routeId).nodes.length')
        record('candidate skeleton visibility toggle', not hidden['showCandidates'] and hidden['renderedTypes'] == route_size)
        page.locator('#showCandidates').check()
        page.locator('#showConnections').uncheck()
        record('graph-connection visibility toggle', page.evaluate('window.__connectomeApp.report().showConnections') is False)
        page.locator('#showConnections').check()

        first_node = page.locator('.route-node').first.get_attribute('data-node')
        page.locator('.route-node').first.click()
        drawer = page.locator('#nodeDrawer')
        record('DOM node evidence drawer', drawer.is_visible() and page.evaluate('window.__connectomeApp.state.selectedNode') == first_node
               and '官方 SWC body' in page.locator('#drawerEvidence').inner_text())
        record('body-level edge examples visible', page.locator('#edgeEvidence tbody tr').count() > 0
               and '→' in page.locator('#edgeEvidence').inner_text())
        page.locator('#focusNode').click()
        record('focus real node morphology', page.evaluate('window.__connectomeApp.state.cameraMode') == 'node')
        page.screenshot(path=str(OUT / ('public_02_node_evidence.png' if not LOCAL else '02_node_evidence.png')))
        page.locator('#closeDrawer').click()
        record('drawer close button', drawer.is_hidden())
        page.locator('#openSelected').click()
        page.locator('#clearSelection').click()
        record('clear selection', page.evaluate('window.__connectomeApp.state.selectedNode') is None)

        # Fit a node, project a real segment midpoint with the scene camera, then click the actual canvas.
        page.evaluate('window.__connectomeApp.fitNodes([window.__connectomeApp.graph.route(window.__connectomeApp.state.queryId,window.__connectomeApp.state.routeId).nodes[0]])')
        page.wait_for_timeout(400)
        point = page.evaluate('''() => {
          const app=window.__connectomeApp, route=app.graph.route(app.state.queryId,app.state.routeId);
          const raw=app.graph.skeleton(route.nodes[0]).coordinates, c=app.report().displayCenter, s=app.report().displayScale;
          let best=null;
          for(let i=0;i<raw.length;i+=6){
            const a=[(raw[i]-c[0])*s,(raw[i+2]-c[2])*s,-(raw[i+1]-c[1])*s];
            const b=[(raw[i+3]-c[0])*s,(raw[i+5]-c[2])*s,-(raw[i+4]-c[1])*s];
            const len=Math.hypot(b[0]-a[0],b[1]-a[1],b[2]-a[2]);
            const v=app.camera.position.clone().set((a[0]+b[0])/2,(a[1]+b[1])/2,(a[2]+b[2])/2).project(app.camera);
            const rect=app.renderer.domElement.getBoundingClientRect();
            const x=rect.left+(v.x+1)*rect.width/2,y=rect.top+(1-v.y)*rect.height/2;
            if(v.z>-1&&v.z<1&&x>rect.left+5&&x<rect.right-5&&y>rect.top+5&&y<rect.bottom-5&&(!best||len>best.len))best={x,y,len};
          }
          return {point:best,node:route.nodes[0]};
        }''')
        if point['point']:
            page.mouse.click(point['point']['x'], point['point']['y'])
            page.wait_for_timeout(250)
        record('real WebGL canvas skeleton picking', bool(point['point']) and page.evaluate('window.__connectomeApp.state.selectedNode') == point['node'],
               json.dumps(point, ensure_ascii=False))
        page.keyboard.press('Escape')
        page.locator('#openSelected').click()
        page.locator('#clearSelection').click()
        page.locator('#resetCamera').click()
        record('restore all candidate coordinates', page.evaluate('window.__connectomeApp.state.cameraMode') == 'all')
        page.locator('#fitRoute').click()
        record('restore current route framing', page.evaluate('window.__connectomeApp.state.cameraMode') == 'route')

        page.goto(BASE + 'brain_methodology.html' + suffix(), wait_until='networkidle', timeout=120000)
        record('methodology connectome anchor', page.locator('#connectome').count() == 1
               and '只迁移方法，不迁移果蝇连接边' in page.locator('#connectome').inner_text())
        page.goto(BASE + 'brain_organ.html' + suffix(), wait_until='networkidle', timeout=120000)
        page.wait_for_function('window.__brainReady === true', timeout=120000)
        record('return to independent human brain module', page.evaluate('window.__brainApp.report().ready')
               and page.locator('a[href="./connectome_fly.html"]').count() >= 1)
        record('desktop zero JS errors', not errors, str(errors))
        record('desktop zero HTTP errors', not bad_responses, str(bad_responses))
        record('desktop zero failed requests', not failed, str(failed))
        context.close()

        mobile = browser.new_context(viewport={'width': 390, 'height': 844}, is_mobile=True, has_touch=True)
        mp = mobile.new_page()
        mobile_errors, mobile_bad, mobile_failed = [], [], []
        mp.on('pageerror', lambda e: mobile_errors.append(str(e)))
        mp.on('console', lambda m: mobile_errors.append(m.text) if m.type == 'error' else None)
        mp.on('response', lambda r: mobile_bad.append(f'{r.status} {r.url}') if r.status >= 400 and r.url.startswith(BASE) else None)
        mp.on('requestfailed', lambda r: mobile_failed.append(f'{r.url}: {r.failure}') if r.url.startswith(BASE) else None)
        mp.goto(BASE + 'connectome_fly.html' + suffix(), wait_until='networkidle', timeout=120000)
        mp.wait_for_function('window.__connectomeReady === true', timeout=120000)
        mp.wait_for_timeout(500)
        dimensions = mp.evaluate('({scroll:document.documentElement.scrollWidth,inner:innerWidth})')
        record('mobile no horizontal page scroll', dimensions['scroll'] <= dimensions['inner'] + 1, str(dimensions))
        record('mobile route and controls usable', mp.locator('#thresholdSelect').is_visible() and mp.locator('.route-node').first.is_visible())
        mp.locator('.route-node').first.click()
        record('mobile evidence drawer usable', mp.locator('#nodeDrawer').is_visible())
        mp.screenshot(path=str(OUT / ('public_03_mobile.png' if not LOCAL else '03_mobile.png')))
        mp.locator('#closeDrawer').click()
        mp.locator('#panelToggle').click()
        record('mobile panel toggle', mp.evaluate('document.body.classList.contains("panel-hidden")'))
        record('mobile zero JS errors', not mobile_errors, str(mobile_errors))
        record('mobile zero HTTP errors', not mobile_bad, str(mobile_bad))
        record('mobile zero failed requests', not mobile_failed, str(mobile_failed))
        mobile.close()
        browser.close()
        browser = None
except Exception as exc:
    record('validation execution', False, f'{exc}\n{traceback.format_exc()}')
finally:
    if browser is not None:
        try:
            browser.close()
        except Exception:
            pass
    if server is not None:
        server.terminate()
        try:
            server.wait(timeout=10)
        except subprocess.TimeoutExpired:
            server.kill()
        record('temporary HTTP server stopped', server.poll() is not None)

result = {
    'base': BASE,
    'commit': COMMIT,
    'timestamp': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
    'checks': checks,
    'passed': sum(x['status'] == 'PASS' for x in checks),
    'failed': sum(x['status'] == 'FAIL' for x in checks),
}
report_path = OUT / ('public_report.json' if not LOCAL else 'local_report.json')
report_path.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({'passed': result['passed'], 'failed': result['failed'], 'report': str(report_path)}, indent=2), flush=True)
raise SystemExit(1 if result['failed'] else 0)
