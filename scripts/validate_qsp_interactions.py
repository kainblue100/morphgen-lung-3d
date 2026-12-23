#!/usr/bin/env python3
"""Server-side numerical checks for QSP interaction and haemodynamic-reference artifacts."""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CELL = ROOT / "docs/viewer/data/hybrid/spatial_cell_response"
DYNAMIC = ROOT / "docs/viewer/data/hybrid/dynamics"
RUN = ROOT / "runs/drug_model_literature"
RUN.mkdir(parents=True, exist_ok=True)
checks = []


def check(condition, name, details=None):
    row = {"pass": bool(condition), "name": name}
    if details is not None:
        row["details"] = details
    checks.append(row)
    print(("PASS " if condition else "FAIL ") + name, flush=True)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


cells = json.loads((CELL / "manifest.json").read_text())
motion_manifest = json.loads((CELL / "qsp_cell_motion.json").read_text())
data = json.loads((CELL / "qsp_interaction_reference.json").read_text())
model = json.loads((DYNAMIC / "drug_literature/manifest.json").read_text())
demo = json.loads((DYNAMIC / "mda_demo.json").read_text())
positions = np.asarray(cells["positions_um"], dtype=np.float64)
types = np.asarray(cells["type_index"], dtype=np.int64)
check(data["cell_manifest_sha256"] == sha256(CELL / "manifest.json"), "source cell manifest hash is pinned")
check(data["cell_motion_manifest_sha256"] == sha256(CELL / "qsp_cell_motion.json"), "source motion manifest hash is pinned")
check(len(data["pairs"]) == 14, "ten CD8 and four Treg fixed pairs", len(data["pairs"]))
check(sum(p["immune_type"] == "CD8⁺ T" for p in data["pairs"]) == 10, "all ten measured CD8 cells included")
check(sum(p["immune_type"] == "Treg" for p in data["pairs"]) == 4, "all four measured Treg cells included")
check(all(types[p["immune_cell"]] == (1 if p["immune_type"] == "CD8⁺ T" else 3) for p in data["pairs"]), "immune pair identities match cell types")
check(all(types[p["tumour_cell"]] == 0 for p in data["pairs"]), "all pair targets are tumour cells")
check(all(p["initial_nearest"] for p in data["pairs"]), "all pair definitions retain initial-nearest provenance")
for j, pair in enumerate(data["pairs"]):
    immune = pair["immune_cell"]
    tumour = pair["tumour_cell"]
    nearest = np.linalg.norm(positions[types == 0] - positions[immune], axis=1).min()
    check(abs(pair["initial_distance_um"]-nearest) < 1e-6, f"pair {j} initial distance equals measured nearest-neighbour distance")
check(data["focus_pair"] == 7 and data["pairs"][7]["immune_cell"] == 412 and data["pairs"][7]["tumour_cell"] == 411, "stable documented focus pair")
focus = data["playback_focus"]
moving_labels = set(motion_manifest["type_mapping"])
candidates = []
for cell_i in np.flatnonzero(types == 0):
    ids = [int(cell_i)] + [int(j) for j in cells["neighbourhood"]["neighbor_ids_local"][cell_i]]
    cell_types = {cells["type_labels"][int(types[j])] for j in ids}
    moving_types = sorted(cell_types & moving_labels)
    immune_count = sum(cells["type_labels"][int(types[j])] in moving_labels for j in ids)
    candidates.append((len(moving_types), immune_count, int(cell_i), ids, moving_types))
expected = max(candidates)
check(focus["tumour_cell"] == expected[2] and focus["cell_ids"] == expected[3], "playback focus reproduces the deterministic measured 12-NN selection")
check(expected[:3] == (4, 11, 224), "stable playback neighbourhood has four mapped immune types and eleven moving cells around tumour 224", expected[:3])
check(focus["moving_type_count"] == len(expected[4]) == 4 and focus["moving_types"] == expected[4], "playback focus retains the four QSP-mapped immune types")
check(len(focus["cell_ids"]) == len(set(focus["cell_ids"])) == 13 and focus["moving_cell_count"] == 11, "playback focus contains thirteen unique measured cells and eleven moving immune cells")
check(data["blood_flow"]["particle_count"] == len(data["blood_flow"]["phases"]) == 64, "64 precomputed flow phases")
phases = np.asarray(data["blood_flow"]["phases"])
check(np.all((phases >= 0) & (phases < 1)), "flow phases lie in the unit interval")
check(data["blood_flow"]["path_id"] == demo["path_id"], "flow uses the existing same-specimen path ID")
check(len(demo["path"]) == len(demo["arc"]) == 82, "path and arc arrays align")
arc = np.asarray(demo["arc"])
check(np.all(np.diff(arc) > 0) and abs(arc[-1]-demo["length_um"]) < 1e-6, "arc length is strictly increasing and matches path length")
check(data["lymphatic"]["measured_network_available"] is False and data["lymphatic"]["measured_flow_available"] is False, "lymphatic measurements are explicitly unavailable")
check("Do not draw" in data["lymphatic"]["display_policy"], "no unsupported lymphatic geometry or particles")
check(len(data["lymphatic"]["required_measurements"]) == 5, "five required lymphatic measurements listed")
check(data["pressure_references"][0]["value"] == "116 ± 1 mmHg", "mouse MAP retains units and uncertainty")
check(data["pressure_references"][1]["value"] == "approximately 15–25 mmHg", "normal microvascular pressure retains approximate range")
check(data["pressure_references"][2]["value"] == "5.5–34 mmHg", "tumour microvascular pressure retains source range")
check(all("not" in p["context"].lower() for p in data["pressure_references"]), "every pressure reference states that it is not this specimen")
check(data["blood_flow"]["reference_rbc_velocity_mm_s"] == [0.73, 0.99], "RBC reference retains source units and range")
for variant in model["variants"]:
    if variant.get("mode") != "qsp":
        continue
    vid = variant["id"]
    spec = data["variants"][vid]
    n_frames = variant["n_frames"]
    shape = spec["shape"]
    check(shape == [n_frames, 14], f"{vid} distance array shape", shape)
    distances = np.fromfile(CELL / spec["distance_file"], dtype="<f4").reshape(shape).astype(np.float64)
    check(np.isfinite(distances).all() and (distances >= 0).all(), f"{vid} distances finite and nonnegative")
    check(sha256(CELL / spec["distance_file"]) == spec["sha256"], f"{vid} distance hash matches")
    motion_spec = motion_manifest["variants"][vid]
    motion = np.fromfile(CELL / motion_spec["file"], dtype="<f4").reshape(n_frames, len(positions), 3).astype(np.float64)
    expected = np.empty_like(distances)
    for j, pair in enumerate(data["pairs"]):
        a = positions[pair["immune_cell"]] + motion[:, pair["immune_cell"]]
        b = positions[pair["tumour_cell"]] + motion[:, pair["tumour_cell"]]
        expected[:, j] = np.linalg.norm(a-b, axis=1)
    check(np.allclose(distances, expected, atol=2e-5, rtol=0), f"{vid} distances reproduce from positions and motion", float(np.abs(distances-expected).max()))
    for key in ("cd8_relative_to_initial", "treg_relative_to_initial", "ifng_relative_to_initial"):
        values = np.asarray(spec[key])
        check(len(values) == n_frames and np.isfinite(values).all() and abs(values[0]-1) < 1e-8, f"{vid} {key} starts at one and has complete frames")
    if vid == "qsp_control":
        check(np.all(np.asarray(list(variant["series"].values())[6]) == 0), "control retains zero drug exposure")
report = {
    "passed": all(c["pass"] for c in checks), "checks": checks,
    "n_checks": len(checks), "failed": [c["name"] for c in checks if not c["pass"]],
    "interaction_manifest": str(CELL / "qsp_interaction_reference.json"),
    "interaction_manifest_sha256": sha256(CELL / "qsp_interaction_reference.json"),
}
path = RUN / "qsp_interaction_numeric_validation.json"
path.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
print(json.dumps({k: report[k] for k in ("passed", "n_checks", "failed")}, ensure_ascii=False, indent=2))
raise SystemExit(0 if report["passed"] else 1)
