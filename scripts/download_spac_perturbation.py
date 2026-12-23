#!/usr/bin/env python3
"""Download selected official SPAC-seq matrices and annotations with provenance."""
from pathlib import Path
import hashlib
import json
import time

import requests

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models/runs/spac_perturbation')
SOURCE = ROOT / 'source_site'
OUT = ROOT / 'raw'
OUT.mkdir(parents=True, exist_ok=True)
WANTED = {
    'selected_share_files.json': ['M001_expr', 'M001_pert', 'Day10r2_expr', 'Day10r2_pert'],
    'annotation_share_files.json': ['M001_annotation', 'M001_niche', 'Day10r2_cellType', 'Day10r2_cluster', 'Day10r2_mapping'],
}
records = []
for catalog_name, labels in WANTED.items():
    catalog = json.loads((SOURCE / catalog_name).read_text())
    for label in labels:
        items = catalog[label].get('items') or []
        if len(items) != 1:
            raise RuntimeError(f'{label}: expected one official file, got {len(items)}')
        item = items[0]
        records.append({'label': label, 'catalog': catalog_name, **item})

session = requests.Session()
manifest = []
for record in records:
    name = f"{record['label']}__{record['name']}"
    target = OUT / name
    expected = int(record['size'])
    if target.exists() and target.stat().st_size == expected:
        print(f'REUSE {name} ({expected} bytes)', flush=True)
    else:
        part = target.with_suffix(target.suffix + '.part')
        url = record['download_url']
        print(f'DOWNLOAD {name} ({expected} bytes)', flush=True)
        start = time.time()
        with session.get(url, stream=True, timeout=(30, 180), allow_redirects=True) as response:
            response.raise_for_status()
            with part.open('wb') as handle:
                for chunk in response.iter_content(8 * 1024 * 1024):
                    if chunk:
                        handle.write(chunk)
        if part.stat().st_size != expected:
            raise RuntimeError(f'{name}: downloaded {part.stat().st_size} != {expected}')
        part.replace(target)
        print(f'COMPLETE {name} in {time.time()-start:.1f}s', flush=True)
    digest = hashlib.sha256()
    with target.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(chunk)
    manifest.append({
        'label': record['label'], 'file': str(target), 'official_name': record['name'],
        'bytes': expected, 'sha256': digest.hexdigest(), 'share_file_id': record.get('file_id'),
        'official_share_download_url': record['download_url'],
        'source': 'https://spac.pku-genomics.org/#/download',
        'paper_doi': '10.1016/j.cell.2026.04.049',
    })
    print(f'SHA256 {name} {digest.hexdigest()}', flush=True)
(ROOT / 'download_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n')
print(f'ALL_COMPLETE {len(manifest)} files', flush=True)
