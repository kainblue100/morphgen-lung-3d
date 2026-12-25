from __future__ import annotations

import hashlib
import json
import os
import random
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

ROOT = Path('/mnt/storage/bzhang/morphgen-brain')
OUT = ROOT / 'source_data/malecns_v1'
BASE = 'https://storage.googleapis.com/flyem-male-cns/v1.0/connectome-data/flat-connectome/'
FILES = [
    'body-annotations-male-cns-v1.0-minconf-0.5.feather',
    'body-neurotransmitters-male-cns-v1.0.feather',
    'connectome-weights-male-cns-v1.0-minconf-0.5-significant-only.feather',
]
CHUNK = 1024 * 1024
WORKERS = 24
OUT.mkdir(parents=True, exist_ok=True)
print_lock = threading.Lock()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        while block := handle.read(8 * 1024 * 1024):
            digest.update(block)
    return digest.hexdigest()


def save_state(path: Path, state: dict) -> None:
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(state, sort_keys=True), encoding='utf-8')
    os.replace(temp, path)


def inherited_progress(part: Path, expected: int):
    old_path = part.with_suffix(part.suffix + '.ranges.json')
    if old_path.exists():
        old = json.loads(old_path.read_text(encoding='utf-8'))
        old_chunk = int(old['chunk'])
        prefix = int(old['prefix'])
        completed = set()
        for old_index in old['completed']:
            start = old_index * old_chunk
            end = min(start + old_chunk, expected)
            completed.update(range(start // CHUNK, (end + CHUNK - 1) // CHUNK))
    else:
        prefix = min(part.stat().st_size if part.exists() else 0, expected) // CHUNK * CHUNK
        completed = set()
    completed.update(range(prefix // CHUNK))
    return prefix, completed


def download(name: str) -> dict:
    url = BASE + name
    target = OUT / name
    part = target.with_suffix(target.suffix + '.part')
    head = requests.head(url, timeout=90)
    head.raise_for_status()
    expected = int(head.headers['Content-Length'])
    if target.exists() and target.stat().st_size == expected:
        digest = sha256_file(target)
        print(f'REUSE {name} bytes={expected} sha256={digest}', flush=True)
        return {'file': name, 'url': url, 'bytes': expected, 'sha256': digest,
                'retrieved_at_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}

    state_path = part.with_suffix(part.suffix + '.ranges-v2.json')
    ranges = [(start, min(start + CHUNK, expected) - 1) for start in range(0, expected, CHUNK)]
    if state_path.exists():
        state = json.loads(state_path.read_text(encoding='utf-8'))
        if state.get('expected') != expected or state.get('chunk') != CHUNK:
            raise RuntimeError(f'Range state mismatch for {name}')
        completed = set(state['completed'])
        prefix = state['prefix']
    else:
        prefix, completed = inherited_progress(part, expected)
        state = {'expected': expected, 'chunk': CHUNK, 'prefix': prefix, 'completed': sorted(completed)}
        save_state(state_path, state)
    if not part.exists():
        part.touch()
    fd = os.open(part, os.O_RDWR)
    write_lock = threading.Lock()
    started = time.time()
    initial_count = len(completed)
    print(f'RESUME {name} preserved_chunks={initial_count}/{len(ranges)} prefix={prefix}', flush=True)

    def fetch_range(item):
        index, (start, end) = item
        if index in completed:
            return index
        block_path = OUT / f'.{name}.{start}-{end}.v2range'
        expected_length = end - start + 1
        for attempt in range(1, 11):
            try:
                with requests.get(url, headers={'Range': f'bytes={start}-{end}'},
                                  stream=True, timeout=(30, 60)) as response:
                    if response.status_code == 429:
                        raise IOError('Rate limited by official server (HTTP 429)')
                    if response.status_code != 206:
                        raise IOError(f'Range HTTP {response.status_code}')
                    content_range = response.headers.get('Content-Range', '')
                    if not content_range.endswith(f'/{expected}'):
                        raise IOError(f'Unexpected Content-Range {content_range}')
                    digest = hashlib.sha256()
                    with block_path.open('wb') as block_handle:
                        for data in response.iter_content(256 * 1024):
                            if data:
                                block_handle.write(data)
                                digest.update(data)
                if block_path.stat().st_size != expected_length:
                    raise IOError(f'Range length {block_path.stat().st_size} != {expected_length}')
                with write_lock:
                    with block_path.open('rb') as block_handle:
                        os.pwrite(fd, block_handle.read(), start)
                    block_path.unlink()
                    completed.add(index)
                    state['completed'] = sorted(completed)
                    save_state(state_path, state)
                    count = len(completed)
                    if count == len(ranges) or (count - initial_count) % 25 == 0:
                        with print_lock:
                            print(f'PROGRESS {name} chunks={count}/{len(ranges)} range={start}-{end} '
                                  f'sha256={digest.hexdigest()}', flush=True)
                return index
            except Exception as exc:
                block_path.unlink(missing_ok=True)
                if attempt == 10:
                    raise RuntimeError(f'{name} range {start}-{end} failed after 10 attempts') from exc
                delay = min(90, 3 * 2 ** min(attempt - 1, 5)) + random.random() * 3
                with print_lock:
                    print(f'RETRY {name} range={start}-{end} attempt={attempt} error={exc}', flush=True)
                time.sleep(delay)
        return index

    try:
        with ThreadPoolExecutor(max_workers=WORKERS) as pool:
            futures = [pool.submit(fetch_range, item) for item in enumerate(ranges)]
            for future in as_completed(futures):
                future.result()
        os.ftruncate(fd, expected)
        os.fsync(fd)
    finally:
        os.close(fd)
    if part.stat().st_size != expected:
        raise IOError(f'Final length {part.stat().st_size} != {expected}')
    digest = sha256_file(part)
    part.replace(target)
    state_path.unlink(missing_ok=True)
    print(f'DOWNLOADED {name} bytes={expected} seconds={time.time()-started:.1f} sha256={digest}', flush=True)
    return {'file': name, 'url': url, 'bytes': expected, 'sha256': digest,
            'retrieved_at_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}


records = [download(name) for name in FILES]
manifest = {
    'dataset': 'MaleCNS v1.0',
    'species': 'Drosophila melanogaster',
    'sex': 'male',
    'license': 'CC-BY',
    'official_project': 'https://male-cns.janelia.org/',
    'official_download': 'https://male-cns.janelia.org/download/',
    'paper_doi': '10.1016/j.cell.2026.08.015',
    'paper_title': 'Sexual dimorphism in the complete Drosophila male central nervous system connectome',
    'selection': 'Official public flat-connectome files; Range-resumed downloads; no neuPrint token required',
    'files': records,
}
(OUT / 'download_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({'files': len(records), 'bytes': sum(x['bytes'] for x in records),
                  'manifest': str(OUT / 'download_manifest.json')}, indent=2), flush=True)
