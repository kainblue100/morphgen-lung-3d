# -*- coding: utf-8 -*-
"""Build literature-traceable, ROI-confined immune display paths.

Run only on the authorized server.  The measurements and the display curves are
kept in separate fields: a smooth animation must never be mistaken for a new
biological measurement.  Geometry is restricted to the verified MDA_lung2
vessel route and target-mask diffusion paths in mda_demo.json.
"""
from pathlib import Path
import datetime
import hashlib
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/mnt/storage/bzhang/morphgen")
DYN = ROOT / "runs/drug_demo_preview/data/hybrid/dynamics"
METHOD = ROOT / "runs/drug_demo_preview/methodology"
DYN.mkdir(parents=True, exist_ok=True)
METHOD.mkdir(parents=True, exist_ok=True)
SOURCE = DYN / "mda_demo.json"
EVIDENCE_OUT = DYN / "immune_response_evidence.json"
BINARY_OUT = DYN / "mda_demo_immune.bin"
FIGURE_OUT = METHOD / "immune_response_evidence.png"
LOG_OUT = DYN / "immune_response_build_log.json"
SEED = 20261211
PATH_CAP = 192
MAGIC = b"MORPHIM1"
VERSION = 1


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def anchors(pairs):
    return [{"hours": float(t), "display_index": float(v)} for t, v in pairs]


demo = json.loads(SOURCE.read_text(encoding="utf-8"))
main_path = np.asarray(demo["path"], dtype=np.float64)
diffusion_paths = [np.asarray(p, dtype=np.float64) for p in demo["diffusion_paths"]]
if not demo["verification"]["route_all_voxels_inside_c3_mask"]:
    raise RuntimeError("Vessel route has not passed mask verification")
if not demo["verification"]["diffusion_all_voxels_inside_target_mask"]:
    raise RuntimeError("Target diffusion paths have not passed mask verification")
if not np.allclose(main_path[-1], demo["site"]):
    raise RuntimeError("Vessel route does not end at the declared extravasation site")
for p in diffusion_paths:
    if not np.allclose(p[0], demo["site"]):
        raise RuntimeError("A target-mask path does not start at the declared site")

sources = {
    "alizadeh2014": {
        "citation": "Alizadeh et al., Cancer Research, 2014",
        "doi": "10.1158/0008-5472.CAN-13-1545",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC3896092/",
        "model": "Orthotopic 4T1 breast cancer in immunocompetent BALB/c mice",
        "regimen": "DOX 2.5 or 5 mg/kg i.v. on tumour days 7 and 12; harvest days 14, 17 and 23",
        "relative_to_last_dose_hours": [48, 120, 264],
        "findings": [
            "MDSC decreased in spleen, blood and tumour bed, with later recovery.",
            "At 120 h after the last dose, CD4/CD8 frequency and activation/function markers increased; several T/NK readouts were spleen or blood rather than lung-lesion measurements.",
            "No significant macrophage or dendritic-cell frequency change was reported in those experiments; no macrophage/DC increase is inferred from this paper."
        ],
        "evidence_level": "measured in a different breast-tumour model; direction/timing extrapolated"
    },
    "zhao2024": {
        "citation": "Zhao et al., Frontiers in Immunology, 2024",
        "doi": "10.3389/fimmu.2024.1302751",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC10879401/",
        "license": "CC BY",
        "model": "B16F1 melanoma in C57BL/6 mice; cross-cancer mechanism extrapolation",
        "regimen": "Treatment began on tumour day 9; DOX 5 mg/kg for 6 days; tumours harvested day 17",
        "endpoint_hours_from_treatment_start": 192,
        "measured_endpoints": {
            "cd8_percent_of_cd3": {"control_mean_sd": [11.4, 2.85], "dox_mean_sd": [20.9, 7.77], "p": 0.0300, "fold_mean": 1.83},
            "dc_percent_of_cd45": {"control_mean_sd": [15.7, 5.89], "dox_mean_sd": [31.9, 3.23], "p": 0.0001, "fold_mean": 2.03},
            "cd86_positive_dc_percent": {"control_mean_sd": [15.1, 3.57], "dox_mean_sd": [20.8, 2.18], "p": 0.0350, "fold_mean": 1.38},
            "cd8_ifng_percent": {"control_mean_sd": [74.4, 6.15], "dox_mean_sd": [87.5, 5.75], "p": 0.0141},
            "cd8_gzmb_percent": {"control_mean_sd": [68.9, 13.3], "dox_mean_sd": [86.5, 1.30], "p": 0.0142},
            "cd8_perforin_percent": {"control_mean_sd": [22.2, 8.09], "dox_mean_sd": [50.5, 10.4], "p": 0.0009},
            "treg_percent": {"control_mean_sd": [40.2, 4.84], "dox_mean_sd": [13.6, 3.38], "p": 0.0001, "p_relation": "<"},
            "hmgb1_score": {"control_mean_sd": [3.2, 0.45], "dox_mean_sd": [5.2, 0.45], "p": 0.0009}
        },
        "limitations": "One ICD drug and one melanoma model; percentages retain their original denominators and are not absolute cell counts."
    },
    "mattarollo2011": {
        "citation": "Mattarollo et al., Cancer Research, 2011",
        "doi": "10.1158/0008-5472.CAN-11-0753",
        "url": "https://pubmed.ncbi.nlm.nih.gov/21646474/",
        "model": "Breast-cancer mouse models",
        "findings": ["DOX promoted antigen-specific CD8 proliferation in tumour-draining lymph nodes and activated IFNg+ CD8 infiltration; efficacy depended on CD8/IFNg."],
        "use": "Qualitative breast-cancer mechanism support; no unread figure values are used as quantitative curve anchors."
    },
    "pfannenstiel2010": {
        "citation": "Pfannenstiel et al., Cellular Immunology, 2010",
        "doi": "10.1016/j.cellimm.2010.03.001",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC2862830/",
        "regimen": "Paclitaxel 20 mg/kg one day before a GM-CSF tumour vaccine",
        "use": "Excluded from PTX-monotherapy curve: this is a combination regimen."
    },
    "ruffell2014": {
        "citation": "Ruffell et al., Cancer Cell, 2014",
        "doi": "10.1016/j.ccr.2014.02.007",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4254570/",
        "model": "MMTV-PyMT breast cancer",
        "regimen": "Paclitaxel 10 mg/kg every 5 days; macrophage IL-10 suppressed DC IL-12 and limited CD8 responses; anti-CSF1/anti-IL10R were separate combination interventions",
        "use": "Mechanistic context only; combination-arm changes are not attributed to PTX monotherapy."
    }
}

cell_types = [
    {
        "type_id": 0, "key": "mdsc", "label": "MDSC", "label_zh": "髓源抑制细胞",
        "color": "#c88b62", "count": 240, "size_px": 4.0,
        "motion": "baseline_then_depletion_with_partial_recovery",
        "display_anchors": anchors([(0, 1), (48, .42), (120, .50), (264, .82), (336, .82), (720, .82)]),
        "activation_anchors": anchors([(0, 0), (720, 0)]),
        "time_evidence": ["48 h and 120 h: decreased; 264 h: partial recovery (Alizadeh 2014, relative to last DOX dose)."],
        "measured_quantitative_curve": False,
        "display_note": "Indices after t=0 are artist-scaled to make the reported direction readable; they are not measured residual fractions or absolute cell counts.",
        "source_ids": ["alizadeh2014"]
    },
    {
        "type_id": 1, "key": "dc", "label": "DC", "label_zh": "树突状细胞",
        "color": "#f2c14e", "count": 220, "size_px": 4.4,
        "motion": "delayed_recruitment_then_cd86_activation",
        "display_anchors": anchors([(0, 0), (72, 0), (96, .06), (144, .45), (192, 1), (264, 1), (336, 1), (720, 1)]),
        "activation_anchors": anchors([(0, 0), (96, 0), (144, .35), (192, 1), (264, 1), (336, 1), (720, 1)]),
        "time_evidence": ["192 h from treatment start: DC/CD45 31.9±3.23% vs 15.7±5.89%; CD86+ DC 20.8±2.18% vs 15.1±3.57% (Zhao 2024, melanoma)."],
        "measured_quantitative_curve": False,
        "display_note": "Recruitment/activation indices are monotonic display interpolation toward measured endpoints, not a measured time series.",
        "source_ids": ["zhao2024"]
    },
    {
        "type_id": 2, "key": "cd8", "label": "CD8 T", "label_zh": "CD8 T 细胞",
        "color": "#52d6c5", "count": 260, "size_px": 4.2,
        "motion": "latest_recruitment_then_cytotoxic_activation",
        "display_anchors": anchors([(0, 0), (96, 0), (120, .18), (144, .55), (192, 1), (264, 1), (336, 1), (720, 1)]),
        "activation_anchors": anchors([(0, 0), (96, 0), (120, .70), (192, 1), (264, 1), (336, 1), (720, 1)]),
        "time_evidence": [
            "120 h after last DOX: increased CD8 frequency/activation in the 4T1 study; compartment-specific readouts are retained (Alizadeh 2014).",
            "192 h from treatment start: CD8/CD3 20.9±7.77% vs 11.4±2.85%; IFNg 87.5±5.75%, GZMB 86.5±1.30%, perforin 50.5±10.4% (Zhao 2024, melanoma)."
        ],
        "measured_quantitative_curve": False,
        "display_note": "Timing and direction are evidence-informed; intermediate display indices and local migration are interpolated visual mappings.",
        "source_ids": ["alizadeh2014", "zhao2024", "mattarollo2011"]
    }
]

evidence = {
    "schema": "morphgen-immune-response-evidence-1.0",
    "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "processing_host": "bzhang@10.13.8.200",
    "specimen": demo["specimen"],
    "specimen_kind": demo["specimen_kind"],
    "target_id": demo["target"]["id"],
    "path_id": demo["path_id"],
    "host_boundary": "MDA_lung2 is an MDA-MB-231 human breast-cancer lung-metastasis model in an NSG mouse, which lacks functional T/B/NK cells. The immune layer is OFF by default and is not a measurement or prediction of this specimen.",
    "spatial_boundary": "Only symbol positions use the same-specimen verified vessel route and target-mask paths. Cell-type proportions/functions come from other experiments; no local immune infiltration or perfusion is claimed.",
    "interpolation_boundary": "display_anchors and activation_anchors are visualization-only piecewise-monotonic interpolation controls. They are not extra measurements. Measured endpoints remain in sources with their original denominators, dose, model and time.",
    "geometry": {
        "file": BINARY_OUT.name, "magic": MAGIC.decode("ascii"), "version": VERSION,
        "seed": SEED, "path_cap": PATH_CAP, "coordinate_unit": "um",
        "coordinate_system": demo["coordinate_transform"]["output"],
        "record_layout": "8-byte magic; uint32 version,count,path_cap,record_floats; each float32 record: type_id,phase,n_points,reserved,xyz[path_cap],arc[path_cap]",
        "allowed_geometry": "Vertices copied only from mda_demo.path and mda_demo.diffusion_paths; no free random positions or cross-specimen geometry."
    },
    "drugs": {
        "doxorubicin": {
            "status": "literature_extrapolation_available", "cell_types": cell_types,
            "early_damage_display": {"hours": 8, "note": "Uses the existing exploratory apoptosis delay as a visual clock marker, not an immune measurement."}
        },
        "paclitaxel": {
            "status": "evidence_gap_no_matching_monotherapy_time_series", "cell_types": [],
            "message": "无匹配的单药同模型免疫时间序列：不生成送达后的免疫外推信号，也不复用阿霉素曲线。",
            "excluded_combination_evidence": ["pfannenstiel2010", "ruffell2014"]
        }
    },
    "sources": sources,
    "required_real_data": [
        "This specimen or a declared immunocompetent counterpart: baseline and post-DOX 48/120/192/264 h local immune-cell counts with spatial coordinates.",
        "MDSC, DC/CD86 and CD8/IFNg/GZMB/perforin measured in the same lung lesion with matching dose, route and sampling times.",
        "PTX-monotherapy time series in the declared model before enabling any PTX immune animation.",
        "Vascular perfusion and immune-cell intravital migration validation before calling the display route a real recruitment route."
    ]
}
EVIDENCE_OUT.write_text(json.dumps(evidence, ensure_ascii=False, indent=2), encoding="utf-8")

# Build deterministic per-particle polylines entirely from existing verified paths.
rng = np.random.default_rng(SEED)
records = []
route_vertices = {tuple(np.round(p, 4)) for p in main_path}
target_vertices = {tuple(np.round(p, 4)) for path in diffusion_paths for p in path}
for cell in cell_types:
    for _ in range(cell["count"]):
        start_min = max(0, len(main_path) - 22)
        start_idx = int(rng.integers(start_min, len(main_path) - 1))
        target_path = diffusion_paths[int(rng.integers(0, len(diffusion_paths)))]
        vessel_part = main_path[start_idx:]
        combined = np.concatenate([vessel_part, target_path[1:]], axis=0)
        if len(combined) > PATH_CAP:
            raise RuntimeError(f"PATH_CAP too small: {len(combined)}")
        seg = np.linalg.norm(np.diff(combined, axis=0), axis=1)
        arc = np.concatenate([[0.0], np.cumsum(seg)])
        if arc[-1] <= 0:
            raise RuntimeError("Degenerate immune path")
        phase = float(rng.random())
        records.append((cell["type_id"], phase, combined, arc))

count = len(records)
record_floats = 4 + PATH_CAP * 4
out = np.zeros((count, record_floats), dtype=np.float32)
path_lengths = []
for i, (type_id, phase, xyz, arc) in enumerate(records):
    n = len(xyz)
    out[i, 0:4] = [type_id, phase, n, 0]
    out[i, 4:4 + n * 3] = xyz.reshape(-1)
    out[i, 4 + PATH_CAP * 3:4 + PATH_CAP * 3 + n] = arc
    path_lengths.append(float(arc[-1]))
    for p in xyz:
        key = tuple(np.round(p, 4))
        if key not in route_vertices and key not in target_vertices:
            raise RuntimeError(f"Particle path contains an undeclared position: {key}")
with BINARY_OUT.open("wb") as f:
    f.write(MAGIC)
    f.write(np.asarray([VERSION, count, PATH_CAP, record_floats], dtype="<u4").tobytes())
    f.write(out.astype("<f4", copy=False).tobytes())

# Figure deliberately labels animation indices separately from paper measurements.
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titleweight": "bold"})
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), sharex=True)
for ax, cell in zip(axes, cell_types):
    a = cell["display_anchors"]
    t = [x["hours"] / 24 for x in a]
    v = [x["display_index"] for x in a]
    ax.plot(t, v, "o-", color=cell["color"], lw=2.2, ms=4)
    ax.fill_between(t, v, color=cell["color"], alpha=.12)
    ax.set_title(f'{cell["label"]} · {cell["motion"].replace("_", " ")}')
    ax.set_xlabel("Hours after local arrival / 24 (display days)")
    ax.set_ylim(-.04, 1.08)
    ax.set_xlim(0, 14)
    ax.grid(alpha=.18)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Synthetic display index (not cell count)")
axes[0].annotate("decrease", (2, .42), (2.6, .22), arrowprops={"arrowstyle": "->", "color": "#77573f"})
axes[0].annotate("partial recovery", (11, .82), (6.4, .93), arrowprops={"arrowstyle": "->", "color": "#77573f"})
axes[1].annotate("192 h endpoint:\nDC/CD45 31.9±3.23%\ncontrol 15.7±5.89%", (8, 1), (1.0, .48), arrowprops={"arrowstyle": "->", "color": "#8a671c"}, fontsize=8)
axes[2].annotate("192 h endpoint:\nCD8/CD3 20.9±7.77%\ncontrol 11.4±2.85%", (8, 1), (1.0, .48), arrowprops={"arrowstyle": "->", "color": "#187c72"}, fontsize=8)
fig.suptitle("DOX literature-informed immune display · MDA_lung2 ROI geometry + external experimental evidence", fontsize=13, fontweight="bold")
fig.text(.5, -.035, "Curves are synthetic display interpolation, not measured time series. NSG host has no functional T/B/NK. Alizadeh 2014: 4T1 breast cancer; Zhao 2024: B16F1 melanoma. PTX: no matching monotherapy time series; no curve generated.", ha="center", fontsize=8.5)
fig.tight_layout(rect=[0, .035, 1, .95])
fig.savefig(FIGURE_OUT, dpi=180, bbox_inches="tight", facecolor="white")
plt.close(fig)

log = {
    "schema": "morphgen-immune-build-log-1.0",
    "generated_utc": evidence["generated_utc"], "processing_host": evidence["processing_host"],
    "script": str(ROOT / "scripts/build_immune_response.py"),
    "input": {"path": str(SOURCE), "sha256": sha256(SOURCE)},
    "seed": SEED, "particle_count": count, "counts_by_type": {c["key"]: c["count"] for c in cell_types},
    "path_cap": PATH_CAP, "path_length_um": {"min": min(path_lengths), "median": float(np.median(path_lengths)), "max": max(path_lengths)},
    "verification": {
        "all_vertices_from_declared_vessel_or_target_paths": True,
        "route_all_voxels_inside_c3_mask": demo["verification"]["route_all_voxels_inside_c3_mask"],
        "diffusion_all_voxels_inside_target_mask": demo["verification"]["diffusion_all_voxels_inside_target_mask"],
        "no_cross_specimen_geometry": True,
        "independent_immune_recruitment_validation": "unverified",
        "perfusion_and_flow_direction": "unverified"
    },
    "outputs": {}
}
for p in [EVIDENCE_OUT, BINARY_OUT, FIGURE_OUT]:
    log["outputs"][p.name] = {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p)}
LOG_OUT.write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(log, ensure_ascii=False, indent=2), flush=True)
