#!/usr/bin/env python3
"""Survey all official T-cell time-series guide matrices before choosing a CD44 display sample."""
from pathlib import Path
import hashlib
import json
import requests

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models/runs/spac_perturbation')
OUT = ROOT / 'raw'
OUT.mkdir(exist_ok=True)
catalog = json.loads((ROOT / 'source_site/download_catalog.json').read_text())['3']['data']['records']
session = requests.Session()
records = []
for item in catalog:
    label = item['name'].replace('/', '_') + '_pert'
    share_id = item['perturbation']
    token = session.post('https://bj21400.api.aliyunfile.com/v2/share_link/get_share_token', json={'share_id': share_id, 'ignoreError': True}, timeout=30).json()
    payload = {'limit':100,'marker':'','share_id':share_id,'parent_file_id':'root','fields':'user_name,dir_size,url,content_type,upload_id,crc64_hash,revision_id,description','url_expire_sec':7200}
    listing = session.post('https://bj21400.api.aliyunfile.com/v2/file/list', headers={'x-share-token':token.get('share_token','')}, json=payload, timeout=30).json()
    files = listing.get('items') or []
    if len(files) != 1:
        raise RuntimeError(f'{label}: expected one file, got {len(files)}')
    source = files[0]
    target = OUT / f"{label}__{source['name']}"
    expected = int(source['size'])
    if not (target.exists() and target.stat().st_size == expected):
        part = target.with_suffix(target.suffix + '.part')
        print(f'DOWNLOAD {target.name} {expected}', flush=True)
        with session.get(source['download_url'], stream=True, timeout=(30,180)) as response:
            response.raise_for_status()
            with part.open('wb') as handle:
                for chunk in response.iter_content(8*1024*1024):
                    if chunk: handle.write(chunk)
        if part.stat().st_size != expected: raise RuntimeError(f'{target.name}: incomplete')
        part.replace(target)
    digest = hashlib.sha256()
    with target.open('rb') as handle:
        for chunk in iter(lambda:handle.read(8*1024*1024),b''): digest.update(chunk)
    print(f'COMPLETE {target.name} {digest.hexdigest()}', flush=True)
    records.append({'label':label,'sample':item['name'],'file':str(target),'bytes':expected,'sha256':digest.hexdigest(),'share_id':share_id,'official_file_id':source.get('file_id'),'paper_doi':'10.1016/j.cell.2026.04.049'})
(ROOT / 'guide_survey_manifest.json').write_text(json.dumps(records,ensure_ascii=False,indent=2)+'\n')
print('GUIDE_SURVEY_COMPLETE',flush=True)
