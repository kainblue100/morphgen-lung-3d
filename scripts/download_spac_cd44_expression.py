#!/usr/bin/env python3
"""Download the selected Day7_rep2 RNA matrix after guide-QC survey."""
from pathlib import Path
import hashlib
import json
import requests

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models/runs/spac_perturbation')
TARGET = ROOT / 'raw/Day7_rep2_expr__Day7_rep2.h5'
SHARE_ID = 'dtXcddJ4qbv'
session = requests.Session()
token = session.post('https://bj21400.api.aliyunfile.com/v2/share_link/get_share_token', json={'share_id':SHARE_ID,'ignoreError':True}, timeout=30).json()
payload = {'limit':100,'marker':'','share_id':SHARE_ID,'parent_file_id':'root','fields':'user_name,dir_size,url,content_type,upload_id,crc64_hash,revision_id,description','url_expire_sec':7200}
listing = session.post('https://bj21400.api.aliyunfile.com/v2/file/list', headers={'x-share-token':token.get('share_token','')}, json=payload, timeout=30).json()
source = listing['items'][0]
expected = int(source['size'])
if not (TARGET.exists() and TARGET.stat().st_size == expected):
    part = TARGET.with_suffix('.h5.part')
    print(f'DOWNLOAD {TARGET.name} {expected}', flush=True)
    with session.get(source['download_url'], stream=True, timeout=(30,180)) as response:
        response.raise_for_status()
        with part.open('wb') as handle:
            for chunk in response.iter_content(8*1024*1024):
                if chunk: handle.write(chunk)
    if part.stat().st_size != expected: raise RuntimeError('incomplete download')
    part.replace(TARGET)
digest = hashlib.sha256()
with TARGET.open('rb') as handle:
    for chunk in iter(lambda:handle.read(8*1024*1024),b''): digest.update(chunk)
record = {'label':'Day7_rep2_expr','sample':'Day7_rep2','file':str(TARGET),'official_name':source['name'],'bytes':expected,'sha256':digest.hexdigest(),'share_id':SHARE_ID,'official_file_id':source.get('file_id'),'official_share_download_url':source['download_url'],'paper_doi':'10.1016/j.cell.2026.04.049'}
(ROOT/'cd44_expression_manifest.json').write_text(json.dumps([record],ensure_ascii=False,indent=2)+'\n')
print(f'COMPLETE {TARGET} {digest.hexdigest()}',flush=True)
