# -*- coding: utf-8 -*-
"""GSE299393 scRNA: tumor cell-state annotation + viewer export.
NOTE: dataset aligned to GRCh38 only -> all captured cells are human MDA-MB-231
tumor cells. Mouse host cells are NOT identifiable from this matrix (data gap).
Outputs to /mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/scrna/
"""
import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp
import json, os, time

t0 = time.time()
def log(m):
    print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)

OUT = "/mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/scrna"
os.makedirs(OUT, exist_ok=True)

log("loading h5ad ...")
a = ad.read_h5ad("/home/bzhang/Kludt/spatial_dyn/GSE299393_processed_scRNA_GEO.h5ad")
log(f"loaded {a.shape}")

org = a.var["Organism"].astype(str).str.lower()
alignment_note = f"reference organisms in matrix: {org.value_counts().to_dict()} -> all captured cells are human MDA-MB-231; mouse host cells not identifiable (raw FASTQ realignment to mixed reference needed)"
log(alignment_note)

X = a.X
X = sp.csr_matrix(X)  # force csr_matrix (csr_array breaks scanpy neighbors)
a.X = X
a.layers["counts"] = X.copy()
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)

def gidx(name):
    m = a.var.index.get_indexer([name])
    return int(m[0]) if m[0] >= 0 else None

def pick(names):
    out = []
    for n in names:
        if gidx(n) is not None:
            out.append(n)
    return out

MODULES = {
 "proliferation": ["MKI67","TOP2A","PCNA","MCM6","CDK1"],
 "hypoxia": ["VEGFA","CA9","LDHA","SLC2A1","BNIP3","PGK1"],
 "emt": ["VIM","SNAI2","ZEB1","FN1","CDH2"],
 "metabolism": ["GAPDH","PKM","ENO1","HK2","PFKP"],
 "angiogenesis": ["VEGFA","KDR","ANGPT2","ESM1"],
 "stress_apoptosis": ["BAX","CASP3","DDIT3","ATF4","BBC3"],
 "immune_signal": ["CD274","CXCL10","CXCL8","HLA-A","B2M"],
}
for name, genes in MODULES.items():
    gg = pick(genes)
    sc.tl.score_genes(a, gg, score_name=f"mod_{name}", use_raw=False)
    log(f"scored {name} with {gg}")

tmod_cols = [f"mod_{k}" for k in MODULES]
tscores = a.obs[tmod_cols].values
tstate = np.array([c.replace("mod_", "") for c in tmod_cols])[np.argmax(tscores, axis=1)]
a.obs["tumor_state"] = tstate

# ---- UMAP on stratified subsample ----
rng = np.random.default_rng(0)
SUB_N = 60000
key = a.obs["Tissue"].astype(str)
sub_idx = []
for k, grp in a.obs.groupby(key):
    n = max(400, int(SUB_N * len(grp) / a.n_obs))
    sub_idx.append(rng.choice(grp.index.values, size=min(n, len(grp)), replace=False))
sub_idx = np.concatenate(sub_idx)
log(f"subsample {len(sub_idx)} for UMAP")
b = a[sub_idx].copy()
sc.pp.highly_variable_genes(b, n_top_genes=3000, flavor="cell_ranger")
from sklearn.decomposition import PCA
hv = b.var["highly_variable"].values
Xh = b[:, hv].X
if sp.issparse(Xh):
    Xh = Xh.toarray()
b.obsm["X_pca"] = PCA(n_components=40, random_state=0).fit_transform(np.asarray(Xh, dtype=np.float32))
log("pca done")
# 绕过 scanpy neighbors（scipy 1.15 csr_array 不兼容），直接用 umap-learn + sklearn 图 + leidenalg
import umap as umap_lib
from sklearn.neighbors import kneighbors_graph
import igraph as ig
import leidenalg
b.obsm["X_umap"] = umap_lib.UMAP(n_neighbors=15, random_state=0).fit_transform(b.obsm["X_pca"])
log("umap done")
G = kneighbors_graph(b.obsm["X_pca"], n_neighbors=15, mode="distance", include_self=False)
G = sp.csr_matrix(G)
G = G.maximum(G.T)
src, dst = G.nonzero()
g_ig = ig.Graph(n=b.n_obs, edges=list(zip(src.tolist(), dst.tolist())), directed=False)
part = leidenalg.find_partition(g_ig, leidenalg.RBConfigurationVertexPartition, resolution_parameter=0.8, seed=0)
b.obs["leiden"] = [str(x) for x in part.membership]
log("leiden done")

# cluster-level dominant state for readable labels
clus_state = {}
for cl in b.obs["leiden"].unique():
    sel = b.obs["leiden"] == cl
    ms = b.obs.loc[sel, tmod_cols].mean()
    clus_state[str(cl)] = str(ms.idxmax().replace("mod_", ""))
b.obs["state"] = b.obs["leiden"].astype(str).map(clus_state)

# ---- gene panel ----
GENE_PANEL = ["MKI67","TOP2A","PCNA","MCM6","CDK1","VEGFA","CA9","LDHA","SLC2A1","BNIP3",
 "HIF1A","VIM","SNAI2","ZEB1","CDH1","CDH2","FN1","GAPDH","PKM","ENO1","MYC","CD274",
 "CXCL10","CXCL8","KRT19","KRT18","EPCAM","MMP2","MMP9","TGFB1","IL6","TNF","BAX","BCL2",
 "CASP3","DDIT3","ATF4","BBC3","HLA-A","B2M","KDR","ANGPT2","ESM1","PGK1","HK2","PFKP",
 "TJP1","CTNNB1","ITGA5","ITGB1"]
panel_ok = [g for g in GENE_PANEL if gidx(g) is not None]
panel_missing = [g for g in GENE_PANEL if gidx(g) is None]
log(f"panel: {len(panel_ok)} ok, missing: {panel_missing}")

Xsub = a[sub_idx, panel_ok].X
if sp.issparse(Xsub):
    Xsub = Xsub.toarray()
mx = Xsub.max(0); mx[mx == 0] = 1
q = np.clip(np.round(Xsub / mx * 255), 0, 255).astype(np.uint8)
q.tofile(os.path.join(OUT, "gene_panel.bin"))
log(f"gene_panel.bin {q.shape}")

state_list = sorted(MODULES.keys())
state_id = {s: i for i, s in enumerate(state_list)}
tissue_list = sorted(a.obs["Tissue"].unique().tolist())
tis_id = {t: i for i, t in enumerate(tissue_list)}
obs_sub = a.obs.loc[sub_idx]
meta = {
 "states": state_list,
 "tissues": tissue_list,
 "genes": panel_ok,
 "genes_missing": panel_missing,
 "gene_max": [float(x) for x in mx],
 "n_cells_total": int(a.n_obs),
 "n_cells_exported": int(len(sub_idx)),
 "alignment_note": alignment_note,
 "umap": np.round(b.obsm["X_umap"].astype(np.float32), 3).tolist(),
 "state_id": [state_id[s] for s in b.obs["state"]],
 "tissue_id": [tis_id[t] for t in obs_sub["Tissue"]],
 "leiden": [int(x) for x in b.obs["leiden"]],
 "module_scores": np.round(b.obs[tmod_cols].values.astype(np.float32), 4).tolist(),
 "sample": [str(s) for s in obs_sub["Sample"]],
}
log("writing meta json ...")
with open(os.path.join(OUT, "scrna_cells.json"), "w") as f:
    json.dump(meta, f)
log("meta json done")

# state x gene mean expression matrix
Xall = a[:, panel_ok].X
if sp.issparse(Xall):
    Xall = Xall.toarray()
states_full = a.obs["tumor_state"].values
mat = np.zeros((len(state_list), len(panel_ok)), dtype=np.float32)
cnt = np.zeros(len(state_list))
for i, s in enumerate(state_list):
    sel = states_full == s
    if sel.sum():
        mat[i] = Xall[sel].mean(0)
        cnt[i] = sel.sum()
with open(os.path.join(OUT, "scrna_marker_matrix.json"), "w") as f:
    json.dump({"states": state_list, "genes": panel_ok,
               "mean_expr": np.round(mat, 4).tolist(),
               "counts": cnt.astype(int).tolist()}, f)

summ = {
 "n_cells": int(a.n_obs), "n_genes": int(a.n_vars),
 "alignment_note": alignment_note,
 "tissue_counts": a.obs["Tissue"].value_counts().to_dict(),
 "sample_counts": a.obs["Sample"].value_counts().to_dict(),
 "tumor_state_counts": a.obs["tumor_state"].value_counts().to_dict(),
 "state_by_tissue": {t: a.obs.loc[a.obs["Tissue"] == t, "tumor_state"].value_counts().to_dict() for t in tissue_list},
 "data_gaps": [
   "mouse host stromal/immune cells absent (human-only GRCh38 alignment; NSG host has only myeloid anyway)",
   "no treatment arms in this dataset (drug response must use literature PK/PD parameters)",
 ],
}
with open(os.path.join(OUT, "scrna_summary.json"), "w") as f:
    json.dump(summ, f, indent=1, default=str)
log("ALL DONE")
print(json.dumps(summ, indent=1, default=str))
