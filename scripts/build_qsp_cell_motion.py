#!/usr/bin/env python3
"""Precompute QSP-driven display displacements for measured Xenium cell glyphs.

The measured cell coordinates and outlines are never changed. Output arrays contain
only display offsets in the target MDA_lung2 coordinate system, in micrometres.
"""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DYNAMIC = ROOT / "docs/viewer/data/hybrid/dynamics"
CELL = ROOT / "docs/viewer/data/hybrid/spatial_cell_response"
SCALE = 0.12
MAX_DISPLACEMENT_UM = 12.0
NEAREST_AGENTS = 4
# Only classes with an explicit reduced-QSP counterpart receive display motion.
TYPE_MAP = {
    "CD8⁺ T": ([1], 1.00),
    "CD4⁺ T": ([1], 0.55),
    "其他 T／ILC": ([1], 0.45),
    "Treg": ([2], 0.80),
    "髓系细胞": ([3, 4, 5], 0.75),
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    model = json.loads((DYNAMIC / "drug_literature/manifest.json").read_text())
    cells = json.loads((CELL / "manifest.json").read_text())
    positions = np.asarray(cells["positions_um"], dtype=np.float64)
    labels = cells["type_labels"]
    type_index = np.asarray(cells["type_index"], dtype=np.int64)
    output = {
        "schema": "morphgen.qsp-cell-display-motion.v1",
        "generated_by": "scripts/build_qsp_cell_motion.py",
        "status": "MODEL_DRIVEN_DISPLAY_DISPLACEMENT_NOT_MEASURED_CELL_TRACKING",
        "units": "MDA_lung2 target display micrometres",
        "source_cells": "Xenium_LUAD_No3; measured 2D positions remain unchanged",
        "scale": SCALE,
        "max_displacement_um": MAX_DISPLACEMENT_UM,
        "nearest_agents": NEAREST_AGENTS,
        "distance_floor_um": 10.0,
        "type_mapping": {k: {"qsp_groups": v[0], "relative_scale": v[1]} for k, v in TYPE_MAP.items()},
        "warning": "Offsets are a deterministic reduced-QSP display mapping, not observed Xenium cell trajectories, recruitment, drug dose, or clinical response.",
        "variants": {},
    }
    for variant in model["variants"]:
        if variant.get("mode") != "qsp":
            continue
        n_frames, n_agents = int(variant["n_frames"]), int(variant["n_agents"])
        agent_path = DYNAMIC / variant["agent_file"]
        agents = np.fromfile(agent_path, dtype="<f4").reshape(n_frames, n_agents, 3).astype(np.float64)
        groups = np.asarray(variant["agent_groups"], dtype=np.int64)
        initial = agents[0]
        motion = np.zeros((n_frames, len(positions), 3), dtype=np.float64)
        type_stats = {}
        for type_i, label in enumerate(labels):
            cell_ids = np.flatnonzero(type_index == type_i)
            if label not in TYPE_MAP:
                type_stats[label] = {"cells": int(len(cell_ids)), "moving_cells_final": 0, "reason": "no explicit reduced-QSP counterpart"}
                continue
            qsp_groups, relative_scale = TYPE_MAP[label]
            candidates = np.flatnonzero(np.isin(groups, qsp_groups))
            if not len(candidates) or not len(cell_ids):
                type_stats[label] = {"cells": int(len(cell_ids)), "moving_cells_final": 0, "reason": "no matching agents or cells"}
                continue
            for cell_i in cell_ids:
                distances = np.linalg.norm(initial[candidates] - positions[cell_i], axis=1)
                k = min(NEAREST_AGENTS, len(candidates))
                nearest_local = np.argpartition(distances, k - 1)[:k]
                nearest = candidates[nearest_local]
                weights = 1.0 / np.maximum(distances[nearest_local], 10.0)
                weights /= weights.sum()
                delta = agents[:, nearest, :] - initial[nearest][None, :, :]
                displacement = np.einsum("fak,a->fk", delta, weights) * (SCALE * relative_scale)
                norms = np.linalg.norm(displacement, axis=1)
                factors = np.minimum(1.0, MAX_DISPLACEMENT_UM / np.maximum(norms, 1e-12))
                motion[:, cell_i, :] = displacement * factors[:, None]
            final_norms = np.linalg.norm(motion[-1, cell_ids, :], axis=1)
            all_norms = np.linalg.norm(motion[:, cell_ids, :], axis=2)
            type_stats[label] = {
                "cells": int(len(cell_ids)),
                "moving_cells_final": int((final_norms > 0.01).sum()),
                "median_final_displacement_um": float(np.median(final_norms)),
                "max_displacement_um": float(all_norms.max()),
                "qsp_groups": qsp_groups,
                "relative_scale": relative_scale,
            }
        name = f"{variant['id']}_cell_motion.bin"
        target = CELL / name
        np.ascontiguousarray(motion, dtype="<f4").tofile(target)
        norms = np.linalg.norm(motion, axis=2)
        output["variants"][variant["id"]] = {
            "file": name,
            "shape": [n_frames, len(positions), 3],
            "dtype": "float32-little-endian",
            "layout": "frame,cell,xyz-display-offset",
            "sha256": sha256(target),
            "source_agent_file": variant["agent_file"],
            "source_agent_sha256": sha256(agent_path),
            "moving_cells_final": int((norms[-1] > 0.01).sum()),
            "max_displacement_um": float(norms.max()),
            "type_stats": type_stats,
        }
        print(variant["id"], "moving final", output["variants"][variant["id"]]["moving_cells_final"],
              "max um", output["variants"][variant["id"]]["max_displacement_um"], flush=True)
    manifest_path = CELL / "qsp_cell_motion.json"
    manifest_path.write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n")
    print(manifest_path)
    print("sha256", sha256(manifest_path))


if __name__ == "__main__":
    main()
