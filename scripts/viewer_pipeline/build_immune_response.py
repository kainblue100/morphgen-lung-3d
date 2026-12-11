# -*- coding: utf-8 -*-
"""Build lung-cancer IMC evidence and ROI-confined immune display paths.

Run only on the authorized server. Mouse-level measurements, display indices,
and cross-specimen symbol positions are separate. Geometry comes only from the
verified MDA_lung2 route and target-mask paths in mda_demo.json; the 3LL IMC
study supplies measurements, not coordinates in the MDA specimen.
"""
from pathlib import Path
import datetime
import hashlib
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/mnt/storage/bzhang/morphgen")
DYN = ROOT / "runs/drug_demo_preview/data/hybrid/dynamics"
METHOD = ROOT / "runs/drug_demo_preview/methodology"
DATA = ROOT / "data/lung_imc_cole2024/raw"
STATS = DATA / "stats_input/Stats_input"
DYN.mkdir(parents=True, exist_ok=True)
METHOD.mkdir(parents=True, exist_ok=True)
SOURCE = DYN / "mda_demo.json"
COUNTS = STATS / "counts_table.csv"
MEANS = STATS / "means_table.csv"
EVIDENCE_OUT = DYN / "immune_response_evidence.json"
BINARY_OUT = DYN / "mda_demo_immune.bin"
FIGURE_OUT = METHOD / "immune_response_evidence.png"
MOUSE_CSV = DYN / "lung_imc_mouse_proportions.csv"
ROI_CSV = DYN / "lung_imc_roi_counts.csv"
SUMMARY_CSV = DYN / "lung_imc_group_summary.csv"
LOG_OUT = DYN / "immune_response_build_log.json"
SEED = 20261211
PATH_CAP = 192
MAGIC = b"MORPHIM1"
VERSION = 2
ENDPOINT_H = 168.0


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def anchors(pairs):
    return [{"hours": float(t), "display_index": float(v)} for t, v in pairs]


def mean_sd(values):
    a = np.asarray(values, dtype=float)
    return [float(a.mean()), float(a.std(ddof=1))]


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

# Map numeric IDs in counts_table to the original specimen IDs in means_table.
counts = pd.read_csv(COUNTS)
meta = pd.read_csv(MEANS)[["ROI_name3", "MouseID", "treatment"]].drop_duplicates()
if len(meta) != 12 or meta["ROI_name3"].nunique() != 12:
    raise RuntimeError("Expected exactly 12 unique ROI/specimen mappings")
counts = counts.merge(meta, left_on="ROI_name", right_on="ROI_name3", how="left", validate="many_to_one")
if counts[["MouseID_meta", "treatment"]].isna().any().any() if "MouseID_meta" in counts else counts[["MouseID_y", "treatment"]].isna().any().any():
    raise RuntimeError("Unmapped ROI")
# Pandas names these columns MouseID_x/MouseID_y because both tables contain MouseID.
counts = counts.rename(columns={"MouseID_x": "roi_numeric_id", "MouseID_y": "specimen_id"})
if "specimen_id" not in counts:
    counts = counts.rename(columns={"MouseID": "specimen_id"})
expected_rois = {f"{i:02d}_{g}" for i, g in [(1, "Vehicle"), (2, "Vehicle"), (3, "Vehicle"), (4, "Vehicle"), (5, "Vehicle"), (6, "Vehicle"), (7, "MRTX"), (8, "MRTX"), (9, "MRTX"), (10, "MRTX"), (11, "MRTX"), (12, "MRTX")]}
if set(counts["ROI_name"]) != expected_rois:
    raise RuntimeError("ROI IDs or treatment labels differ from the declared cohort")
roi_den = counts.groupby(["specimen_id", "treatment", "ROI_name", "domain2"], as_index=False)["count"].sum().rename(columns={"count": "domain_classified_cells"})
counts = counts.merge(roi_den, on=["specimen_id", "treatment", "ROI_name", "domain2"], how="left", validate="many_to_one")
counts["roi_proportion"] = counts["count"] / counts["domain_classified_cells"].replace(0, np.nan)
roi_export = counts[["specimen_id", "treatment", "ROI_name", "domain2", "clustername2", "count", "domain_classified_cells", "roi_proportion"]].copy()
roi_export.columns = ["specimen_id", "treatment", "roi_id", "domain", "cell_type", "count", "domain_classified_cells", "roi_proportion"]
roi_export.to_csv(ROI_CSV, index=False)

# First aggregate ROIs within each animal, then compute group statistics.
mouse_counts = counts.groupby(["specimen_id", "treatment", "domain2", "clustername2"], as_index=False)["count"].sum()
mouse_den = roi_den.groupby(["specimen_id", "treatment", "domain2"], as_index=False)["domain_classified_cells"].sum()
mouse = mouse_counts.merge(mouse_den, on=["specimen_id", "treatment", "domain2"], how="left", validate="many_to_one")
mouse["proportion"] = mouse["count"] / mouse["domain_classified_cells"].replace(0, np.nan)
mouse["percent"] = mouse["proportion"] * 100
mouse.to_csv(MOUSE_CSV, index=False)
if mouse["specimen_id"].nunique() != 6:
    raise RuntimeError("Mouse-level table must contain six animals")
if int(counts["count"].sum()) != 266530:
    raise RuntimeError("Classified-cell total changed unexpectedly")

summary = mouse.groupby(["treatment", "domain2", "clustername2"])["proportion"].agg(["mean", "std", "count"]).reset_index()
summary["n_mice"] = summary["count"]
summary["mean_percent"] = summary["mean"] * 100
summary["sd_percent"] = summary["std"] * 100
summary = summary.drop(columns=["count"])
summary.to_csv(SUMMARY_CSV, index=False)

sources = {
    "vanmaldegem2021": {
        "citation": "van Maldegem, Valand, Cole et al., Nature Communications, 2021",
        "doi": "10.1038/s41467-021-26214-x",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC8501076/",
        "license": "CC BY 4.0",
        "model": "Orthotopic 3LL ΔNRAS Lewis lung carcinoma in immunocompetent mice; not human LUAD",
        "regimen": "MRTX1257 KRAS-G12C inhibitor or vehicle for 7 days; independent animals at the endpoint",
        "design": "8 mice in the experiment (MRTX n=3, vehicle n=5); lungs from 3 mice per group underwent IMC; 6 ROIs per group, 12 ROIs total",
        "dataset": "Crick Figshare collection 5270621; Stats_input file 28827801; Figures_input file 28828065",
        "dataset_url": "https://hdl.handle.net/10779/crick.c.5270621.v2",
        "use": "Measured cell-type counts, tumour/interface/normal/structural domains and spatial neighbourhood evidence. The animation uses mouse-level tumour-domain proportions only."
    },
    "cole2024": {
        "citation": "Cole et al., Science Advances, 2024",
        "doi": "10.1126/sciadv.adl6464",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11529713/",
        "license": "CC BY 4.0",
        "model": "Further spatial-community analysis of the same 3LL MRTX1257 IMC experiment",
        "use": "Context for T-cell/APC communities and PD-1 as an activation/exhaustion-associated phenotype; no MRTX849 combination data are substituted for MRTX1257 monotherapy."
    }
}

spec = [
    ("cd8", "CD8 T cells", "CD8 T", "CD8 T 细胞", "#52d6c5", 120, "PD1_qualitative"),
    ("cd4", "CD4 T cells", "CD4 T", "CD4 T 细胞", "#ef8ea7", 110, "PD1_qualitative"),
    ("treg", "Regulatory T cells", "Treg", "调节性 T 细胞", "#c77daa", 100, "PD1_qualitative"),
    ("dc_cdc1", "Dendritic cells cDC1", "cDC1", "1 型常规树突状细胞", "#f2c14e", 90, None),
    ("dc_other", "Dendritic cells other", "DC other", "其他树突状细胞", "#dba85e", 100, None),
    ("macrophages", "Macrophages", "Macrophages", "巨噬细胞", "#75aadb", 180, "APC_maturation_qualitative"),
    ("neutrophils", "Neutrophils", "Neutrophils", "中性粒细胞", "#a8b5c4", 120, None),
    ("b_cells", "B cells", "B cells", "B 细胞", "#b08b62", 70, None),
]
cell_types = []
for type_id, (key, source_label, label, label_zh, color, count, activation_kind) in enumerate(spec):
    rows = mouse[(mouse["domain2"] == "Tumour") & (mouse["clustername2"] == source_label)].copy()
    vals = {g: rows.loc[rows["treatment"] == g].set_index("specimen_id")["proportion"] for g in ["Vehicle", "MRTX"]}
    if any(len(v) != 3 for v in vals.values()):
        raise RuntimeError(f"{source_label}: expected three mice per group")
    means = {g: float(v.mean()) for g, v in vals.items()}
    scale = max(means.values())
    if scale <= 0:
        raise RuntimeError(f"Unexpected all-zero display type: {source_label}")
    v = means["Vehicle"] / scale
    m = means["MRTX"] / scale
    measurements = {
        "domain": "Tumour",
        "denominator": "All cells assigned to the 13 classes in counts_table within the tumour domain; unclassified cells are not present in this published table",
        "aggregation": "ROIs summed within each mouse first; then mean and sample SD across three independent mice per condition",
        "vehicle_percent_mean_sd": [x * 100 for x in mean_sd(vals["Vehicle"].values)],
        "mrtx1257_day7_percent_mean_sd": [x * 100 for x in mean_sd(vals["MRTX"].values)],
        "vehicle_mouse_percent": {k: float(x * 100) for k, x in vals["Vehicle"].items()},
        "mrtx1257_mouse_percent": {k: float(x * 100) for k, x in vals["MRTX"].items()},
        "vehicle_raw_counts": {k: int(rows[(rows["treatment"] == "Vehicle") & (rows["specimen_id"] == k)]["count"].iloc[0]) for k in vals["Vehicle"].index},
        "mrtx1257_raw_counts": {k: int(rows[(rows["treatment"] == "MRTX") & (rows["specimen_id"] == k)]["count"].iloc[0]) for k in vals["MRTX"].index},
        "significance": "No new significance test is claimed; descriptive mouse-level statistics only"
    }
    cell_types.append({
        "type_id": type_id, "key": key, "source_label": source_label,
        "label": label, "label_zh": label_zh, "color": color,
        "count": count, "size_px": 4.2 if key != "macrophages" else 4.8,
        "display_anchors": anchors([(0, v), (ENDPOINT_H, m)]),
        "activation_anchors": anchors([(0, .15 if activation_kind else 0), (ENDPOINT_H, 1 if activation_kind else 0)]),
        "activation_kind": activation_kind,
        "activation_note": "Qualitative literature-informed halo only. PD-1 is activation/exhaustion-associated, not a cytotoxicity measurement. Macrophage maturation refers to reported CD86/MHC-II/F4/80/CD206 patterns; no numeric intensity curve is claimed." if activation_kind else "No activation interpolation is assigned.",
        "measured": measurements,
        "measured_quantitative_curve": False,
        "display_note": "Each cell type is independently divided by its larger endpoint mean for symbol visibility. Counts cannot be compared across types; intermediate states are linear display interpolation between independent-animal endpoints, not measured time series.",
        "source_ids": ["vanmaldegem2021", "cole2024"]
    })

no_matching = {
    "status": "evidence_gap_no_matching_lung_imc",
    "cell_types": [],
    "message": "无匹配的肺癌免疫完整模型空间数据：不生成免疫信号，也不复用 MRTX1257、乳腺癌或黑色素瘤曲线。"
}
evidence = {
    "schema": "morphgen-immune-response-evidence-2.0",
    "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "processing_host": "bzhang@10.13.8.200",
    "specimen": demo["specimen"], "specimen_kind": demo["specimen_kind"],
    "target_id": demo["target"]["id"], "path_id": demo["path_id"],
    "evidence_cohort": {
        "name": "3LL ΔNRAS orthotopic lung-cancer IMC / MRTX1257",
        "animal_pairing": "Independent vehicle and treated animals, not longitudinal pre/post measurement of the same animal",
        "measured_states": [{"condition": "Vehicle", "hours": 0, "note": "Comparator group, not a baseline measurement of the treated animals"}, {"condition": "MRTX1257", "hours": ENDPOINT_H}],
        "imc_mice": 6, "roi_count": 12, "segmented_cells_reported": 282837,
        "classified_cells_in_counts_table": int(counts["count"].sum()),
        "mice": meta.to_dict(orient="records"),
        "pixel_unit": "Coordinates in the source cell table are pixels. No px-to-µm conversion is asserted without a verified image resolution.",
        "density_policy": "No absolute cell density is calculated because a verified effective tissue area is not present in Stats_input."
    },
    "host_boundary": "MDA_lung2 is an MDA-MB-231 human breast-cancer lung-metastasis model in an NSG mouse lacking functional T/B/NK. The 3LL measurements are from a different immunocompetent lung-cancer model and are not measurements of MDA_lung2.",
    "spatial_boundary": "Measured 3LL tumour-domain proportions drive symbol states. Symbol positions are a cross-specimen display mapping onto the same-specimen verified MDA vessel/target-mask paths; they are not measured 3LL coordinates or local immune recruitment in MDA_lung2.",
    "interpolation_boundary": "Only vehicle and day-7 MRTX1257 endpoints are measured. Intermediate display indices and qualitative halos are visualization interpolation, not extra measurements. No recovery phase or later time point is invented.",
    "removed_cross_cancer_drivers": ["Alizadeh 2014 4T1 breast cancer", "Zhao 2024 B16F1 melanoma", "Mattarollo 2011 breast cancer", "legacy generic immune_spawn curve"],
    "geometry": {
        "file": BINARY_OUT.name, "magic": MAGIC.decode("ascii"), "version": VERSION,
        "seed": SEED, "path_cap": PATH_CAP, "coordinate_unit": "um",
        "coordinate_system": demo["coordinate_transform"]["output"],
        "record_layout": "8-byte magic; uint32 version,count,path_cap,record_floats; each float32 record: type_id,phase,n_points,reserved,xyz[path_cap],arc[path_cap]",
        "allowed_geometry": "Vertices copied only from mda_demo.path and mda_demo.diffusion_paths; no free random positions or cross-specimen geometry."
    },
    "drugs": {
        "mrtx1257": {
            "status": "measured_lung_imc_cross_specimen_display_available", "cell_types": cell_types,
            "label": "MRTX1257 · KRAS G12C inhibitor", "endpoint_hours": ENDPOINT_H,
            "pk_tissue_exposure_status": "no_matching_mda_exposure_or_mrtx_pkpd",
            "efficacy_boundary": "The source study reports growth inhibition without significant tumour regression. This layer does not generate MRTX shrinkage, dose response, or clinical efficacy."
        },
        "doxorubicin": no_matching,
        "paclitaxel": dict(no_matching)
    },
    "sources": sources,
    "data_tables": {"mouse_proportions": MOUSE_CSV.name, "roi_counts": ROI_CSV.name, "group_summary": SUMMARY_CSV.name},
    "required_real_data": [
        "The same immunocompetent lung-cancer animal followed longitudinally, or explicitly independent baseline and treatment cohorts with matching preparation, at additional time points.",
        "Same-specimen vascular perfusion, immune-cell migration and local tissue drug concentrations before claiming real delivery or recruitment routes.",
        "MRTX1257 PK/tissue exposure and tumour-volume measurements in the display specimen before enabling shrinkage or dose response.",
        "Verified image pixel size and effective tissue area before converting IMC pixel distances to micrometres or reporting absolute cell densities.",
        "Matching DOX or PTX lung-cancer spatial immune datasets before enabling those drugs' immune layers."
    ]
}
EVIDENCE_OUT.write_text(json.dumps(evidence, ensure_ascii=False, indent=2), encoding="utf-8")

# Deterministic per-symbol polylines entirely from existing verified MDA paths.
rng = np.random.default_rng(SEED)
records = []
route_vertices = {tuple(np.round(p, 4)) for p in main_path}
target_vertices = {tuple(np.round(p, 4)) for path in diffusion_paths for p in path}
for cell in cell_types:
    for _ in range(cell["count"]):
        start_min = max(0, len(main_path) - 22)
        start_idx = int(rng.integers(start_min, len(main_path) - 1))
        target_path = diffusion_paths[int(rng.integers(0, len(diffusion_paths)))]
        combined = np.concatenate([main_path[start_idx:], target_path[1:]], axis=0)
        if len(combined) > PATH_CAP:
            raise RuntimeError(f"PATH_CAP too small: {len(combined)}")
        arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(combined, axis=0), axis=1))])
        if arc[-1] <= 0:
            raise RuntimeError("Degenerate immune path")
        records.append((cell["type_id"], float(rng.random()), combined, arc))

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

# Mouse-level dot plots: no ROI pseudoreplication and no invented significance.
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titleweight": "bold"})
fig, axes = plt.subplots(2, 4, figsize=(14.2, 6.8))
for ax, cell in zip(axes.flat, cell_types):
    label = cell["source_label"]
    for x, group, color in [(0, "Vehicle", "#8796a5"), (1, "MRTX", "#148b91")]:
        rows = mouse[(mouse["domain2"] == "Tumour") & (mouse["clustername2"] == label) & (mouse["treatment"] == group)]
        values = rows["percent"].to_numpy()
        jitter = np.linspace(-.07, .07, len(values))
        ax.scatter(np.full(len(values), x) + jitter, values, s=30, color=color, edgecolor="white", linewidth=.5, zorder=3)
        mean = values.mean(); sd = values.std(ddof=1)
        ax.errorbar(x, mean, yerr=sd, fmt="_", ms=15, capsize=4, elinewidth=1.5, color="#24333b", zorder=4)
        ax.text(x + .13, mean, f"{mean:.2f}%", va="center", fontsize=7.5, color="#24333b")
    ax.set_title(cell["label"])
    ax.set_xticks([0, 1], ["Vehicle", "MRTX1257\n day 7"])
    ax.set_xlim(-.4, 1.55)
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", alpha=.18)
    ax.spines[["top", "right"]].set_visible(False)
    if ax in axes[:, 0]: ax.set_ylabel("Classified cells in tumour domain (%)")
fig.suptitle("3LL ΔNRAS orthotopic lung cancer IMC · mouse-level spatial evidence", fontsize=14, fontweight="bold")
fig.text(.5, .015, "Dots are independent mice (n=3/group); ROIs were summed within each mouse. Mean ± sample SD. Vehicle is a separate comparator group, not a paired pre-treatment baseline. Symbol positions in MorphGen remain a cross-specimen display mapping.", ha="center", fontsize=8.5)
fig.tight_layout(rect=[0, .055, 1, .94])
fig.savefig(FIGURE_OUT, dpi=180, bbox_inches="tight", facecolor="white")
plt.close(fig)

log = {
    "schema": "morphgen-immune-build-log-2.0", "generated_utc": evidence["generated_utc"],
    "processing_host": evidence["processing_host"], "script": str(ROOT / "scripts/viewer_pipeline/build_immune_response.py"),
    "inputs": {p.name: {"path": str(p), "sha256": sha256(p)} for p in [SOURCE, COUNTS, MEANS]},
    "source_archive": {"path": str(DATA / "stats_input.zip"), "md5_verified": "23077e63c8f0f5a4e62535bfb669a4ea", "sha256": sha256(DATA / "stats_input.zip")},
    "seed": SEED, "particle_count": count, "counts_by_type": {c["key"]: c["count"] for c in cell_types},
    "path_cap": PATH_CAP, "path_length_um": {"min": min(path_lengths), "median": float(np.median(path_lengths)), "max": max(path_lengths)},
    "verification": {
        "six_mice_twelve_rois": mouse["specimen_id"].nunique() == 6 and counts["ROI_name"].nunique() == 12,
        "three_mice_per_condition": all(len(v) == 3 for v in [mouse[mouse["treatment"] == g]["specimen_id"].unique() for g in ["Vehicle", "MRTX"]]),
        "classified_cells_266530": int(counts["count"].sum()) == 266530,
        "mouse_level_not_roi_pseudoreplication": True,
        "all_vertices_from_declared_vessel_or_target_paths": True,
        "route_all_voxels_inside_c3_mask": demo["verification"]["route_all_voxels_inside_c3_mask"],
        "diffusion_all_voxels_inside_target_mask": demo["verification"]["diffusion_all_voxels_inside_target_mask"],
        "no_cross_specimen_geometry": True,
        "imc_statistics_to_mda_positions": "cross-specimen display mapping, not measured coregistration",
        "independent_immune_recruitment_validation": "unverified", "perfusion_and_flow_direction": "unverified",
        "breast_and_melanoma_drivers_removed": True
    },
    "outputs": {}
}
for p in [EVIDENCE_OUT, BINARY_OUT, FIGURE_OUT, MOUSE_CSV, ROI_CSV, SUMMARY_CSV]:
    log["outputs"][p.name] = {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p)}
LOG_OUT.write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(log, ensure_ascii=False, indent=2), flush=True)
