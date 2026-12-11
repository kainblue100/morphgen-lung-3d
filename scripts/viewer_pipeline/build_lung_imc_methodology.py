#!/usr/bin/env python3
"""Build auditable Cole 2024 lung-IMC source figures on the server.

The raw spatial plots use the first ROI in each treatment group, without
outcome-based selection. Coordinates remain source pixels; no micrometre
conversion or density estimate is invented.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import requests
from bs4 import BeautifulSoup
from PIL import Image

ROOT = Path("/mnt/storage/bzhang/morphgen")
RAW = ROOT / "data/lung_imc_cole2024/raw"
OUT = ROOT / "runs/drug_demo_preview/methodology"
OUT.mkdir(parents=True, exist_ok=True)
CELLS = RAW / "figures_input/Figures_input/input_celldata_complete.csv"
ARCHIVE = RAW / "figures_input.zip"
ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC11529713/"
CITATION = (
    "Cole et al. Spatial multiplex analysis of lung cancer reveals that "
    "regulatory T cells attenuate KRAS-G12C inhibitor-induced immune responses. "
    "Science Advances (2024). DOI: 10.1126/sciadv.adl6464."
)

TYPES = {
    "CD8 T cells": "#168aad",
    "CD4 T cells": "#457b9d",
    "Regulatory T cells": "#7b2cbf",
    "Dendritic cells cDC1": "#e09f3e",
    "Dendritic cells other": "#f4a261",
    "Macrophages": "#d1495b",
    "Neutrophils": "#6c757d",
    "B cells": "#2a9d8f",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def display_class(value: object) -> str:
    value = str(value)
    if value.startswith("Macrophages"):
        return "Macrophages"
    return value if value in TYPES else "Other / unclassified"


cols = [
    "ROI_name3", "MouseID", "treatment", "domain2", "clustername3",
    "Location_Center_X", "Location_Center_Y",
]
df = pd.read_csv(CELLS, usecols=cols)
assert len(df) == 282837, len(df)
assert set(df.treatment) == {"Vehicle", "MRTX"}
assert df.ROI_name3.nunique() == 12
assert df.MouseID.nunique() == 6

fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.4), facecolor="#f5f2ed")
selected = []
for ax, treatment in zip(axes, ["Vehicle", "MRTX"]):
    roi = sorted(df.loc[df.treatment == treatment, "ROI_name3"].unique())[0]
    sub = df.loc[df.ROI_name3 == roi].copy()
    sub["display_class"] = sub.clustername3.map(display_class)
    other = sub.display_class == "Other / unclassified"
    ax.scatter(
        sub.loc[other, "Location_Center_X"], sub.loc[other, "Location_Center_Y"],
        s=1.0, c="#d5d0c8", alpha=0.45, linewidths=0, rasterized=True,
    )
    for label, color in TYPES.items():
        pts = sub[sub.display_class == label]
        ax.scatter(
            pts.Location_Center_X, pts.Location_Center_Y, s=2.2, c=color,
            alpha=0.85, linewidths=0, rasterized=True, label=label,
        )
    mouse = sub.MouseID.iloc[0]
    ax.set_title(f"{treatment} · {roi}\n{mouse} · {len(sub):,} segmented cells", fontsize=11)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xlabel("Source CellProfiler X (pixels)")
    ax.set_ylabel("Source CellProfiler Y (pixels)")
    ax.set_facecolor("#ffffff")
    for spine in ax.spines.values():
        spine.set_color("#c9c3ba")
    selected.append({
        "treatment": treatment,
        "roi_id": roi,
        "mouse_id": mouse,
        "segmented_cells": int(len(sub)),
        "selection_rule": "lexicographically first ROI in treatment group",
        "counts_by_original_class": {str(k): int(v) for k, v in sub.clustername3.value_counts().items()},
        "counts_by_domain": {str(k): int(v) for k, v in sub.domain2.value_counts(dropna=False).items()},
    })
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(
    handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.05),
    ncol=4, frameon=False, fontsize=9, markerscale=3,
)
fig.suptitle("Cole 2024 lung IMC · raw segmented-cell coordinates", fontsize=15, y=0.99)
fig.text(
    0.5, 0.015,
    "Independent animals and ROIs; not paired pre/post imaging. Pixel coordinates only; no density or µm conversion.",
    ha="center", fontsize=9, color="#5f5a54",
)
fig.tight_layout(rect=[0, 0.17, 1, 0.95])
fig.savefig(OUT / "lung_imc_raw_spatial.png", dpi=180)
plt.close(fig)

metadata = {
    "source_article": ARTICLE,
    "source_collection": "https://doi.org/10.25418/crick.5270621",
    "source_file": str(CELLS),
    "source_archive": str(ARCHIVE),
    "source_archive_md5": "ab4e7de71590989ef8a370d3e649f1b5",
    "source_archive_sha256": sha256(ARCHIVE),
    "segmented_cells_total": int(len(df)),
    "roi_total": int(df.ROI_name3.nunique()),
    "mouse_total": int(df.MouseID.nunique()),
    "coordinate_unit": "source CellProfiler pixels (Location_Center_X/Y); no micrometre conversion claimed",
    "density_calculated": False,
    "paired_longitudinal_animals": False,
    "macrophage_display_rule": "Macrophages + Macrophages type 1 + Macrophages type 2",
    "selected_rois": selected,
    "outputs": ["lung_imc_raw_spatial.png"],
}
(OUT / "lung_imc_raw_spatial.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n")

response = requests.get(ARTICLE, timeout=60)
response.raise_for_status()
soup = BeautifulSoup(response.text, "html.parser")
credits_path = OUT / "credits.json"
credits = json.loads(credits_path.read_text()) if credits_path.exists() else []
credits = [c for c in credits if c.get("article") != "Cole 2024 lung IMC"]
for number, filename in [(1, "cole2024_fig1.jpg"), (3, "cole2024_fig3.jpg")]:
    figure = None
    for candidate in soup.select("figure"):
        caption = candidate.get_text(" ", strip=True)
        if caption.startswith(f"Fig. {number}.") or caption.startswith(f"Figure {number}."):
            figure = candidate
            break
    if figure is None:
        raise RuntimeError(f"Figure {number} not found")
    image = figure.select_one("img")
    url = image.get("src") or image.get("data-src")
    payload = requests.get(url, timeout=90)
    payload.raise_for_status()
    target = OUT / filename
    target.write_bytes(payload.content)
    with Image.open(target) as im:
        size = list(im.size)
    credits.append({
        "file": filename,
        "article": "Cole 2024 lung IMC",
        "citation": CITATION,
        "article_url": ARTICLE,
        "figure_id": f"Fig{number}",
        "image_url": url,
        "caption": figure.get_text(" ", strip=True).replace(" Open in a new tab ", " "),
        "license": "CC BY 4.0",
        "display": "unchanged original figure; browser scaling only",
        "pixel_size": size,
        "sha256": sha256(target),
    })
credits_path.write_text(json.dumps(credits, indent=2, ensure_ascii=False) + "\n")

log = {
    "status": "ok",
    "server": "bzhang@10.13.8.200",
    "input_rows": len(df),
    "raw_spatial_png": str(OUT / "lung_imc_raw_spatial.png"),
    "raw_spatial_metadata": str(OUT / "lung_imc_raw_spatial.json"),
    "paper_figures": ["cole2024_fig1.jpg", "cole2024_fig3.jpg"],
    "credits": str(credits_path),
}
(OUT / "lung_imc_methodology_log.json").write_text(json.dumps(log, indent=2) + "\n")
print(json.dumps(log, indent=2))
