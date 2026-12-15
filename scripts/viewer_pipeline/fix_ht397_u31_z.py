"""Versioned HT397B1 U31 physical-Z correction; run only on the server.

The legacy fill assigned U31 to 310 um before the global 5-um/section
correction, leaving that plane at 155 um instead of the manifest's 150 um.
The last CODEX interval is compressed around the measured U22 anchor at
105 um. Cells and the CODEX-derived CD31-kNN mesh share the transform;
H&E-segmented meshes do not. XY, labels, radii, row order and faces are
unchanged. Original v1 assets are preserved and always used as the source,
so rerunning this script cannot apply the transform twice.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil

import numpy as np

EXPECTED = {'U2': 193193, 'U12': 171851, 'U22': 135890, 'U31': 87545}
OLD_Z = {'U2': 5.0, 'U12': 55.0, 'U22': 105.0, 'U31': 155.0}
NEW_Z = {'U2': 5.0, 'U12': 55.0, 'U22': 105.0, 'U31': 150.0}
TOLERANCE = 1.5001
ASSETS = ('cells3d_codex.bin.gz', 'cells3d_codex.json', 'mesh_microvessels.bin.gz')


def sha256(payload):
    return hashlib.sha256(payload).hexdigest()


def near(z, center):
    return np.abs(z - center) <= TOLERANCE


def transform(z):
    return 105.0 + (z - 105.0) * 0.9


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', default='/mnt/storage/bzhang/morphgen/runs/breast_integration/preview/data/breast/ht397')
    parser.add_argument('--backup', default='/mnt/storage/bzhang/morphgen/runs/breast_integration/ht397_before_u31_z_v2')
    args = parser.parse_args()
    root = Path(args.root)
    backup = Path(args.backup)
    backup.mkdir(parents=True, exist_ok=True)
    for name in ASSETS:
        source = backup / name
        if not source.exists():
            shutil.copy2(root / name, source)

    bin_path = root / ASSETS[0]
    meta_path = root / ASSETS[1]
    mesh_path = root / ASSETS[2]
    original_bin = (backup / ASSETS[0]).read_bytes()
    original_meta = (backup / ASSETS[1]).read_bytes()
    original_mesh = (backup / ASSETS[2]).read_bytes()
    meta = json.loads(original_meta)
    if meta.get('slice_map', {}).get('version') != 'slice_map_v1_2026-12-09':
        raise RuntimeError('Backup is not the expected v1 asset')

    cells = np.frombuffer(gzip.decompress(original_bin), dtype=np.float32).reshape(-1, 6).copy()
    if len(cells) != 2468182 or meta['n_cells'] != len(cells) or meta['n_real'] != sum(EXPECTED.values()):
        raise RuntimeError('Object counts do not match the audited v1 asset')
    before = {key: int(near(cells[:, 2], z).sum()) for key, z in OLD_Z.items()}
    if before != EXPECTED:
        raise RuntimeError(f'Unexpected source plane counts: {before}')

    # Empty guard band separates U22 (maximum 106.5 um) from the final
    # synthetic interval (minimum 110 um). Only that final interval and U31
    # are transformed: z' = 105 + (z - 105) * 45 / 50.
    selected = cells[:, 2] > 107.5
    if not EXPECTED['U31'] < int(selected.sum()) < len(cells):
        raise RuntimeError(f'Unexpected final-interval object count: {int(selected.sum())}')
    cells[selected, 2] = transform(cells[selected, 2])
    after = {key: int(near(cells[:, 2], z).sum()) for key, z in NEW_Z.items()}
    if after != EXPECTED:
        raise RuntimeError(f'Corrected plane counts do not close: {after}')
    real_mask = np.zeros(len(cells), dtype=bool)
    for z in NEW_Z.values():
        real_mask |= near(cells[:, 2], z)
    if int(real_mask.sum()) != meta['n_real']:
        raise RuntimeError('Measured/synthetic partition does not close after correction')

    mesh_payload = bytearray(gzip.decompress(original_mesh))
    nv, nf = np.frombuffer(mesh_payload[:8], dtype=np.uint32)
    if int(nv) != meta['meshes']['microvessels']['verts'] or int(nf) != meta['meshes']['microvessels']['faces']:
        raise RuntimeError('Microvessel mesh counts do not match the manifest')
    vertices = np.frombuffer(mesh_payload, dtype=np.float32, count=int(nv) * 3, offset=8).reshape(-1, 3).copy()
    mesh_selected = vertices[:, 2] > 107.5
    mesh_before_u31 = int(near(vertices[:, 2], 155.0).sum())
    if not mesh_selected.any() or int(mesh_selected.sum()) != mesh_before_u31:
        raise RuntimeError('Unexpected CODEX-derived microvessel U31 vertices')
    mesh_z_before = [float(vertices[:, 2].min()), float(vertices[:, 2].max())]
    vertices[mesh_selected, 2] = transform(vertices[mesh_selected, 2])
    mesh_after_u31 = int(near(vertices[:, 2], 150.0).sum())
    if mesh_after_u31 != mesh_before_u31:
        raise RuntimeError('Microvessel U31 vertex counts do not close after correction')
    mesh_payload[8:8 + int(nv) * 12] = vertices.tobytes()

    meta['slice_map']['version'] = 'slice_map_v2_2026-12-15'
    meta['slice_map']['physical_transform_v2'] = {
        'id': 'ht397_u31_z_v2_2026-12-15',
        'reason': 'Legacy codex_fill placed U31 at 310 um before the global divide-by-two correction; U31 is 150 um under the recorded 5 um section rule.',
        'targets': ['cells3d_codex.bin.gz', 'mesh_microvessels.bin.gz'],
        'he_segmented_meshes_transformed': False,
        'selection': 'z_um > 107.5 (empty guard band above measured U22)',
        'source_interval_um': [105.0, 155.0],
        'target_interval_um': [105.0, 150.0],
        'formula': 'z_corrected_um = 105 + (z_source_um - 105) * 0.9',
        'xy_type_radius_row_order_faces_changed': False,
        'independent_landmark_tre_status': 'unverified',
    }
    meta['codex_planes'] = [
        {'slice_id': key, 'z_um': NEW_Z[key], 'n_cells': EXPECTED[key],
         'display_tolerance_um': TOLERANCE,
         'note': 'Per-cell Z jitter is a display device, not measured axial position.'}
        for key in ('U2', 'U12', 'U22', 'U31')
    ]
    meta['provenance']['n_real_note'] = '588479 measured CODEX cells after mask+density QC: U2=193193, U12=171851, U22=135890, U31=87545; v2 corrects U31 display Z from 155 to 150 um.'
    meta['provenance']['z_correction_receipt'] = 'ht397_z_correction_v2.json'
    corrected_meta = (json.dumps(meta, ensure_ascii=False, indent=1) + '\n').encode('utf-8')
    corrected_bin = gzip.compress(cells.tobytes(), mtime=0)
    corrected_mesh = gzip.compress(bytes(mesh_payload), mtime=0)
    receipt = {
        'schema_version': 'morphgen-ht397-z-correction-1.0',
        'transform': meta['slice_map']['physical_transform_v2'],
        'before_plane_counts': before,
        'after_plane_counts': after,
        'n_cells': int(len(cells)),
        'n_measured': int(real_mask.sum()),
        'n_synthetic': int((~real_mask).sum()),
        'z_min_after_um': float(cells[:, 2].min()),
        'z_max_after_um': float(cells[:, 2].max()),
        'source_bin_sha256': sha256(original_bin),
        'corrected_bin_sha256': sha256(corrected_bin),
        'microvessels': {
            'vertices': int(nv), 'faces': int(nf),
            'transformed_vertices': int(mesh_selected.sum()),
            'u31_vertices_before': mesh_before_u31, 'u31_vertices_after': mesh_after_u31,
            'z_range_before_um': mesh_z_before,
            'z_range_after_um': [float(vertices[:, 2].min()), float(vertices[:, 2].max())],
            'source_sha256': sha256(original_mesh), 'corrected_sha256': sha256(corrected_mesh),
        },
        'source_manifest_sha256': sha256(original_meta),
        'corrected_manifest_sha256': sha256(corrected_meta),
        'backup_directory': str(backup),
    }
    receipt_payload = (json.dumps(receipt, ensure_ascii=False, indent=2) + '\n').encode('utf-8')

    for path, payload in (
        (bin_path, corrected_bin), (mesh_path, corrected_mesh), (meta_path, corrected_meta),
        (root / 'ht397_z_correction_v2.json', receipt_payload),
    ):
        temporary = path.with_suffix(path.suffix + '.tmp')
        temporary.write_bytes(payload)
        os.replace(temporary, path)
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
