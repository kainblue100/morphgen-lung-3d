# -*- coding: utf-8 -*-
"""Cluster-based state labels: each Leiden cluster labeled by its most distinctive
module (highest standardized cluster mean vs global). Updates scrna_cells.json etc.
"""
import json, os
import numpy as np

OUT = "/mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/scrna"
meta = json.load(open(os.path.join(OUT, "scrna_cells.json")))
MODULES = ["proliferation","hypoxia","emt","metabolism","angiogenesis","stress_apoptosis","immune_signal"]
S = np.array(meta["module_scores"], dtype=np.float32)   # cells x 7
leiden = np.array(meta["leiden"])
glob_mu = S.mean(0); glob_sd = S.std(0) + 1e-9

clus_label = {}
for cl in sorted(set(leiden.tolist())):
    sel = leiden == cl
    if sel.sum() < 30:
        clus_label[cl] = f"C{cl}-mixed"
        continue
    cm = S[sel].mean(0)
    z = (cm - glob_mu) / glob_sd
    best = MODULES[int(np.argmax(z))]
    clus_label[cl] = f"C{cl}-{best}"

labels = sorted(set(clus_label.values()))
lab_id = {l: i for i, l in enumerate(labels)}
meta["states"] = labels
meta["state_id"] = [lab_id[clus_label[c]] for c in leiden]
meta["state_note"] = ("state = Leiden cluster labeled by its most distinctive literature module "
                      "(cluster mean vs global, standardized); cluster-tagged, not an absolute classification")
with open(os.path.join(OUT, "scrna_cells.json"), "w") as f:
    json.dump(meta, f)

# summary counts by label (subsample-based, note it)
counts = {}
for c in leiden:
    l = clus_label[int(c)]
    counts[l] = counts.get(l, 0) + 1
summ = json.load(open(os.path.join(OUT, "scrna_summary.json")))
summ["tumor_state_counts_subsample"] = counts
summ["state_method"] = meta["state_note"]
summ["state_counts_note"] = "counts from 60k stratified subsample (cluster labels); full-data per-cell argmax retained as tumor_state_counts"
with open(os.path.join(OUT, "scrna_summary.json"), "w") as f:
    json.dump(summ, f, indent=1, default=str)

# marker matrix by cluster label
panel = meta["genes"]
q = np.fromfile(os.path.join(OUT, "gene_panel.bin"), dtype=np.uint8).reshape(-1, len(panel)).astype(np.float32)
gmax = np.array(meta["gene_max"], dtype=np.float32)
expr = q / 255.0 * gmax
sid = np.array(meta["state_id"])
mat = np.zeros((len(labels), len(panel)), dtype=np.float32)
cnt = np.zeros(len(labels))
for i, l in enumerate(labels):
    sel = sid == i
    if sel.sum():
        mat[i] = expr[sel].mean(0); cnt[i] = sel.sum()
with open(os.path.join(OUT, "scrna_marker_matrix.json"), "w") as f:
    json.dump({"states": labels, "genes": panel, "mean_expr": np.round(mat, 4).tolist(),
               "counts": cnt.astype(int).tolist()}, f)
print("labels:", counts)
print("DONE")
