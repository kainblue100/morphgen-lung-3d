# -*- coding: utf-8 -*-
"""Run the performance diagnosis against the server working tree."""
import os
from pathlib import Path
import socket
import subprocess
import sys
import time
import urllib.request

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
RUN = ROOT / 'runs/drug_model_literature'
with socket.socket() as sock:
    sock.bind(('127.0.0.1', 0))
    port = sock.getsockname()[1]
base = f'http://127.0.0.1:{port}/viewer/drug_models.html'
log = (RUN / 'local_performance_http.log').open('w')
proc = subprocess.Popen(
    [sys.executable, '-m', 'http.server', str(port), '--bind', '127.0.0.1', '--directory', str(ROOT / 'docs')],
    stdout=log,
    stderr=subprocess.STDOUT,
)
try:
    for _ in range(80):
        try:
            urllib.request.urlopen(base, timeout=1).read(16)
            break
        except Exception:
            time.sleep(.1)
    env = os.environ.copy()
    env['MORPHGEN_PERF_BASE'] = base
    env['MORPHGEN_PERF_OUT'] = str(RUN / 'local_performance_diagnosis.json')
    subprocess.run([sys.executable, str(ROOT / 'scripts/diagnose_online_performance.py')], env=env, check=True)
finally:
    proc.terminate()
    try:
        proc.wait(timeout=5)
    except Exception:
        proc.kill()
    log.close()
