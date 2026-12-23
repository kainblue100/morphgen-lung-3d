#!/usr/bin/env python3
"""Server-only precomputation of QSP cell neighbourhoods and haemodynamic references.

Distances use the existing measured-cell display mapping plus precomputed model-driven
offsets. They are not biological contact, synapse, killing, or measured motility.
"""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CELL = ROOT / "docs/viewer/data/hybrid/spatial_cell_response"
DYNAMIC = ROOT / "docs/viewer/data/hybrid/dynamics"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    cells = json.loads((CELL / "manifest.json").read_text())
    motion_manifest = json.loads((CELL / "qsp_cell_motion.json").read_text())
    model = json.loads((DYNAMIC / "drug_literature/manifest.json").read_text())
    positions = np.asarray(cells["positions_um"], dtype=np.float64)
    types = np.asarray(cells["type_index"], dtype=np.int64)
    tumour = np.flatnonzero(types == 0)
    pairs = []
    for group, label in ((1, "CD8⁺ T"), (3, "Treg")):
        for immune in np.flatnonzero(types == group):
            distances = np.linalg.norm(positions[tumour] - positions[immune], axis=1)
            nearest = int(np.argmin(distances))
            pairs.append({
                "immune_cell": int(immune), "tumour_cell": int(tumour[nearest]),
                "immune_type": label, "initial_nearest": True,
                "initial_distance_um": float(distances[nearest]),
            })
    moving_labels = set(motion_manifest["type_mapping"])
    neighbourhood = cells["neighbourhood"]
    candidates = []
    for cell_i in tumour:
        ids = [int(cell_i)] + [int(j) for j in neighbourhood["neighbor_ids_local"][cell_i]]
        cell_types = {cells["type_labels"][int(types[j])] for j in ids}
        moving_types = sorted(cell_types & moving_labels)
        immune_count = sum(cells["type_labels"][int(types[j])] in moving_labels for j in ids)
        candidates.append((len(moving_types), immune_count, int(cell_i), ids, moving_types))
    _, _, playback_cell, playback_ids, playback_types = max(candidates)
    playback_focus = {
        "tumour_cell": playback_cell, "cell_ids": playback_ids,
        "moving_type_count": len(playback_types), "moving_types": playback_types,
        "moving_cell_count": sum(cells["type_labels"][int(types[j])] in moving_labels for j in playback_ids),
        "selection_rule": "Among measured tumour-cell 12-NN neighbourhoods, maximise the number of QSP-mapped immune types, then mapped immune-cell count, then cell index.",
        "status": "FIXED_MEASURED_12NN_PLAYBACK_WINDOW; positions and neighbourhood are not resampled over time",
    }
    output = {
        "schema": "morphgen.qsp-cell-neighbourhood-and-haemodynamic-reference.v1",
        "generated_by": "scripts/build_qsp_interactions.py",
        "status": "DISPLAY_NEIGHBOURHOOD_AND_LITERATURE_REFERENCE_NOT_MEASURED_INTERACTION_OR_PHYSIOLOGY",
        "cell_manifest_sha256": sha256(CELL / "manifest.json"),
        "cell_motion_manifest_sha256": sha256(CELL / "qsp_cell_motion.json"),
        "pair_definition": "The measured initial nearest tumour cell for every CD8+ T and Treg cell; pair identities remain fixed over time.",
        "distance_status": "Distance between mapped display centroids after model-driven display offsets; not cell-surface contact or an immune synapse.",
        "pairs": pairs,
        "focus_pair": None,
        "playback_focus": playback_focus,
        "variants": {},
        "blood_flow": {
            "status": "SCHEMATIC_TRACER_ON_EXISTING_SPECIMEN_PATH_NOT_MEASURED_FLOW",
            "path_id": "MDA_lung2_ROI01_c3_to_561L3_route001",
            "particle_count": 64,
            "phases": ((np.arange(64, dtype=np.float64) * 0.6180339887498949) % 1.0).tolist(),
            "frame_phase_increment": 0.03,
            "display_note": "Fixed-seed golden-ratio phases; arc-length interpolation; one continuous path; cyclic display time is not physiological seconds.",
            "reference_rbc_velocity_mm_s": [0.73, 0.99],
            "reference_context": "99 normal retinal capillaries in C57BL/6J mice; not lung, tumour, MDA_lung2 or a treatment response.",
            "reference_doi": "10.1364/BOE.7.004228",
            "reference_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC5102544/",
        },
        "pressure_references": [
            {
                "parameter": "mean_arterial_pressure", "value": "116 ± 1 mmHg",
                "heart_rate": "627 ± 21 beats/min", "sample_size": 8,
                "context": "Conscious Swiss-Webster mice with chronic femoral catheters; time-control group; not NSG mice or this specimen.",
                "doi": "10.1152/ajpregu.1998.274.2.R564", "url": "https://pubmed.ncbi.nlm.nih.gov/9486319/",
            },
            {
                "parameter": "normal_tissue_microvascular_pressure", "value": "approximately 15–25 mmHg",
                "context": "Review-level normal tissue range; not a measurement in this lung specimen.",
                "doi": "10.1007/978-3-319-95294-9_6", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6986816/",
            },
            {
                "parameter": "tumour_microvascular_pressure", "value": "5.5–34 mmHg",
                "context": "Reported in MCaIV mouse mammary carcinoma and summarised by the review; not lung or MDA-MB-231 lung metastasis.",
                "doi": "10.1007/978-3-319-95294-9_6", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6986816/",
            },
        ],
        "lymphatic": {
            "status": "NO_SAME_SPECIMEN_LYMPHATIC_GEOMETRY_OR_FLOW_DATA",
            "measured_network_available": False, "measured_flow_available": False,
            "display_policy": "Do not draw a lymphatic network or lymph-flow particles. Show the data gap and mechanism reference only.",
            "mechanism_reference": "Padera, Meijer & Munn 2016: pressure gradients, collecting-lymphatic pumping and immune trafficking.",
            "doi": "10.1146/annurev-bioeng-112315-031200", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4946986/",
            "required_measurements": ["Same-specimen LYVE-1/PROX1 or equivalent lymphatic segmentation", "Vessel diameter and valve geometry", "Time-resolved lymph flow or tracer velocity", "Synchronised vascular and interstitial pressure", "Same-specimen immune-cell entry and trafficking"],
        },
    }
    for variant in model["variants"]:
        if variant.get("mode") != "qsp":
            continue
        vid = variant["id"]
        spec = motion_manifest["variants"][vid]
        n_frames, n_cells = spec["shape"][:2]
        motion = np.fromfile(CELL / spec["file"], dtype="<f4").reshape(n_frames, n_cells, 3).astype(np.float64)
        distances = np.empty((n_frames, len(pairs)), dtype=np.float64)
        for j, pair in enumerate(pairs):
            a = positions[pair["immune_cell"]] + motion[:, pair["immune_cell"], :]
            b = positions[pair["tumour_cell"]] + motion[:, pair["tumour_cell"], :]
            distances[:, j] = np.linalg.norm(a - b, axis=1)
        name = f"{vid}_interaction_distances.bin"
        np.ascontiguousarray(distances, dtype="<f4").tofile(CELL / name)
        series = list(variant["series"].values())
        cd8 = np.asarray(series[1], dtype=np.float64)
        treg = np.asarray(series[2], dtype=np.float64)
        ifng = np.asarray(series[5], dtype=np.float64)
        output["variants"][vid] = {
            "distance_file": name, "shape": [n_frames, len(pairs)],
            "dtype": "float32-little-endian", "layout": "frame,pair",
            "sha256": sha256(CELL / name),
            "minimum_distance_um": float(distances.min()),
            "maximum_distance_um": float(distances.max()),
            "cd8_relative_to_initial": (cd8 / cd8[0]).tolist(),
            "treg_relative_to_initial": (treg / treg[0]).tolist(),
            "ifng_relative_to_initial": (ifng / ifng[0]).tolist(),
            "driver_status": "QSP state values divided by their own initial value; no absolute concentration and no calibrated interaction strength.",
        }
        if vid == "qsp_immune_high":
            score = distances.mean(axis=0) + distances.std(axis=0)
            output["focus_pair"] = int(np.argmin(score))
    target = CELL / "qsp_interaction_reference.json"
    target.write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n")
    print("pairs", len(pairs), "focus", output["focus_pair"], pairs[output["focus_pair"]])
    print(target)
    print("sha256", sha256(target))


if __name__ == "__main__":
    main()
