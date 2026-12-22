#!/usr/bin/env python3
"""Numerically validate server-precomputed QSP display offsets."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DYNAMIC = ROOT / "docs/viewer/data/hybrid/dynamics"
CELL = ROOT / "docs/viewer/data/hybrid/spatial_cell_response"
OUT = ROOT / "runs/drug_model_literature/qsp_cell_motion_numeric_validation.json"
EXPECTED_CELL_SHA = "c59a942209b2d477e0906a6c71ed721c4debbdd2e2754c19c5a626cd11343aee"
checks = []


def check(name, condition, details=None):
    item = {"name": name, "pass": bool(condition)}
    if details is not None:
        item["details"] = details
    checks.append(item)
    print(("PASS" if condition else "FAIL"), name, details if details is not None else "", flush=True)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    check("measured cell manifest remains unchanged", sha256(CELL / "manifest.json") == EXPECTED_CELL_SHA)
    cells = json.loads((CELL / "manifest.json").read_text())
    model = json.loads((DYNAMIC / "drug_literature/manifest.json").read_text())
    motion_manifest = json.loads((CELL / "qsp_cell_motion.json").read_text())
    positions = np.asarray(cells["positions_um"], dtype=np.float64)
    labels = cells["type_labels"]
    types = np.asarray(cells["type_index"], dtype=np.int64)
    n_cells = len(positions)
    for variant in model["variants"]:
        if variant.get("mode") != "qsp":
            continue
        vid = variant["id"]
        entry = motion_manifest["variants"].get(vid)
        check(f"{vid}: motion manifest entry exists", entry is not None)
        path = CELL / entry["file"]
        check(f"{vid}: motion SHA-256 matches", sha256(path) == entry["sha256"])
        frames, agents_n = int(variant["n_frames"]), int(variant["n_agents"])
        motion = np.fromfile(path, dtype="<f4").reshape(frames, n_cells, 3).astype(np.float64)
        check(f"{vid}: exact frame/cell/xyz shape", list(motion.shape) == entry["shape"])
        check(f"{vid}: all offsets finite", bool(np.isfinite(motion).all()))
        check(f"{vid}: frame zero preserves measured positions", float(np.abs(motion[0]).max()) == 0.0)
        norms = np.linalg.norm(motion, axis=2)
        check(f"{vid}: display displacement capped at 12 um", float(norms.max()) <= 12.0001, float(norms.max()))
        agents = np.fromfile(DYNAMIC / variant["agent_file"], dtype="<f4").reshape(frames, agents_n, 3).astype(np.float64)
        groups = np.asarray(variant["agent_groups"], dtype=np.int64)
        for type_i, label in enumerate(labels):
            ids = np.flatnonzero(types == type_i)
            mapping = motion_manifest["type_mapping"].get(label)
            if not mapping:
                check(f"{vid}: {label} has no unsupported drug-response motion", float(np.abs(motion[:, ids, :]).max()) == 0.0)
                continue
            check(f"{vid}: {label} moves under its declared QSP counterpart", bool((norms[-1, ids] > 0.01).any()))
            cell_i = int(ids[0])
            candidates = np.flatnonzero(np.isin(groups, mapping["qsp_groups"]))
            distances = np.linalg.norm(agents[0, candidates] - positions[cell_i], axis=1)
            k = min(int(motion_manifest["nearest_agents"]), len(candidates))
            nearest_local = np.argpartition(distances, k - 1)[:k]
            nearest = candidates[nearest_local]
            weights = 1.0 / np.maximum(distances[nearest_local], float(motion_manifest["distance_floor_um"]))
            weights /= weights.sum()
            delta = agents[:, nearest, :] - agents[0, nearest][None, :, :]
            expected = np.einsum("fak,a->fk", delta, weights) * float(motion_manifest["scale"]) * float(mapping["relative_scale"])
            expected_norms = np.linalg.norm(expected, axis=1)
            expected *= np.minimum(1.0, float(motion_manifest["max_displacement_um"]) / np.maximum(expected_norms, 1e-12))[:, None]
            error = float(np.abs(expected - motion[:, cell_i, :]).max())
            check(f"{vid}: {label} independent trajectory reconstruction", error < 3e-5, error)
    passed = all(x["pass"] for x in checks)
    report = {"passed": passed, "checks": len(checks), "failed": [x["name"] for x in checks if not x["pass"]], "items": checks}
    OUT.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({"passed": passed, "checks": len(checks), "failed": report["failed"]}, ensure_ascii=False, indent=2))
    if not passed:
        sys.exit(1)


if __name__ == "__main__":
    main()
