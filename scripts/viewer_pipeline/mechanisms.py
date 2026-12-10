# -*- coding: utf-8 -*-
"""Virtual-lung mechanism modules: ligand-receptor interactions (CellTalkDB),
inter-individual heterogeneity, mechanism completeness dashboard data.
Runs on server. Outputs to /mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/
"""
import anndata as ad
import numpy as np
import scipy.sparse as sp
import rdata
import json, os, time

t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)

OUT = "/mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics"
log("loading h5ad ...")
a = ad.read_h5ad("/home/bzhang/Kludt/spatial_dyn/GSE299393_processed_scRNA_GEO.h5ad")
a.X = sp.csr_matrix(a.X)
sc_norm_total = 1e4
sums = np.asarray(a.X.sum(1)).ravel()
sums[sums == 0] = 1
a.X = a.X.multiply((sc_norm_total / sums)[:, None])
a.X = a.X.tocsr()
log("normalized (CPM10k, no log)")

# reproduce subsample (seed 0, stratified by Tissue) -> align with exported state_id
rng = np.random.default_rng(0)
SUB_N = 60000
sub_idx = []
for k, grp in a.obs.groupby(a.obs["Tissue"].astype(str)):
    n = max(400, int(SUB_N * len(grp) / a.n_obs))
    sub_idx.append(rng.choice(grp.index.values, size=min(n, len(grp)), replace=False))
sub_idx = np.concatenate(sub_idx)
meta = json.load(open(os.path.join(OUT, "scrna/scrna_cells.json")))
states = meta["states"]
sid = np.array(meta["state_id"])          # 13 cluster labels, order aligned to sub_idx
assert len(sid) == len(sub_idx)
leiden = np.array(meta["leiden"])
assert (np.array(meta["umap"]).shape[0] == len(sub_idx))
log(f"subsample {len(sub_idx)}, {len(states)} cluster states")

# ---- ligand-receptor from CellTalkDB ----
lr = rdata.read_rda("/home/bzhang/Kludt/spatial_dyn/human_lr_pair.rds")
geneset = set(a.var.index)
pairs = []
for _, row in lr.iterrows():
    L, R = str(row["ligand_gene_symbol"]), str(row["receptor_gene_symbol"])
    if L in geneset and R in geneset:
        pairs.append((L, R))
log(f"CellTalkDB pairs usable: {len(pairs)} / 3398")

Lg = sorted(set(p[0] for p in pairs)); Rg = sorted(set(p[1] for p in pairs))
allg = sorted(set(Lg) | set(Rg))
gidx = {g: a.var.index.get_loc(g) for g in allg}
# subsample expression matrix (CPM, log1p for interpretability)
Xs = a[sub_idx, allg].X
Xs = sp.csr_matrix(Xs).toarray()
Xs = np.log1p(Xs).astype(np.float32)
# cluster-mean expression (13 clusters)
nc = len(states)
cm = np.zeros((nc, len(allg)), dtype=np.float32)
for c in range(nc):
    sel = sid == c
    if sel.sum(): cm[c] = Xs[sel].mean(0)
gi = {g: i for i, g in enumerate(allg)}
# activity per pair per cluster-pair: mean(L in A) * mean(R in B)
top_pairs = []
pair_act = {}
for L, R in pairs:
    lv = cm[:, gi[L]]; rv = cm[:, gi[R]]
    act = np.outer(lv, rv)   # 13x13
    mx = act.max()
    if mx > 0:
        pair_act[f"{L}_{R}"] = act
        top_pairs.append((f"{L}_{R}", L, R, float(mx)))
top_pairs.sort(key=lambda x: -x[3])
TOPN = 30
out_pairs = []
for name, L, R, mx in top_pairs[:TOPN]:
    act = pair_act[name]
    best = np.unravel_index(np.argmax(act), act.shape)
    out_pairs.append({
        "pair": name, "ligand": L, "receptor": R, "max_activity": round(float(mx), 4),
        "best_ligand_cluster": states[best[0]], "best_receptor_cluster": states[best[1]],
        "activity": np.round(act, 4).tolist(),
    })
with open(os.path.join(OUT, "lr_interactions.json"), "w") as f:
    json.dump({"db": "CellTalkDB human (ZJUFanLab, manually curated, 3398 pairs)",
               "method": "mean(ligand expr in cluster A) x mean(receptor expr in cluster B), log1p CPM10k; cluster labels = Leiden clusters from 60k stratified subsample; NOTE: simplified CellPhoneDB-style heuristic, no permutation test",
               "states": states, "pairs": out_pairs}, f)
log(f"lr_interactions.json, top pair {out_pairs[0]['pair']}")

# ---- inter-individual heterogeneity ----
def mouse_of(sample):
    s = str(sample)
    for tok in ["43973", "43975", "43978", "43979"]:
        if tok in s: return tok
    return "unknown"
samples_sub = [str(s) for s in a.obs.loc[sub_idx, "Sample"]]
tissues_sub = [str(t) for t in a.obs.loc[sub_idx, "Tissue"]]
mice = sorted(set(mouse_of(s) for s in samples_sub))
het = {}
for m in mice:
    sel = [i for i, s in enumerate(samples_sub) if mouse_of(s) == m]
    cnt = {}
    for i in sel:
        st = states[sid[i]]
        cnt[st] = cnt.get(st, 0) + 1
    het[m] = {"n_cells": len(sel), "state_counts": cnt,
              "tissues": sorted(set(tissues_sub[i] for i in sel))}
with open(os.path.join(OUT, "heterogeneity.json"), "w") as f:
    json.dump({"method": "state fractions per mouse from 60k stratified subsample; cluster labels; 4 NSG mice (43973/43975/43978/43979), M-prefixed samples are primary tumors of same mice",
               "states": states, "mice": het}, f)
log("heterogeneity.json")

# ---- ventilation constants appended to physiology_constants.json ----
phys = json.load(open(os.path.join(OUT, "physiology_constants.json")))
phys["tidal_volume_uL"] = {"value": 200, "range": [150, 250], "src": "小鼠潮气量文献典型值 150-250uL", "note": "literature, not measured"}
phys["lung_compliance_mL_cmH2O"] = {"value": 0.1, "range": [0.05, 0.2], "src": "小鼠肺顺应性文献典型值", "note": "literature, not measured"}
phys["alveolar_ventilation_uL_min"] = {"value": 200 * 180 * 0.8, "range": [20000, 45000], "src": "= 潮气量 x 呼吸频率 x 肺泡通气比例(估0.8)", "note": "derived from literature constants"}
with open(os.path.join(OUT, "physiology_constants.json"), "w") as f:
    json.dump(phys, f, indent=1, ensure_ascii=False)
log("physiology_constants.json updated")

# ---- mechanism dashboard metadata ----
mech = {"modules": [
 {"id": "anatomy", "name": "解剖结构", "completeness": 0.75,
  "status": "measured", "feature": "3D organ meshes",
  "data": "LeGO-3D MDA_lung2 光片实测(肺叶/转移灶/血管铸型) + CODA 150层连续切片架构(变形嵌入)",
  "gaps": "L3 32.93um xy 分辨率下细微肺泡结构缺失; 肺叶间桥接结构可能含固定伪影"},
 {"id": "hemodynamics", "name": "血流动力学", "completeness": 0.45,
  "status": "inferred", "feature": "blood flow animation",
  "data": "CODA 实测骨架 264 条路径; 小鼠肺循环文献常数(心率550bpm/RBC速度0.7mm/s/肺动脉压18mmHg)",
  "gaps": "瘤内微血管实测流速/压力缺失(需活体成像); 层间血管未实测"},
 {"id": "ventilation", "name": "通气/生物力学", "completeness": 0.3,
  "status": "literature", "feature": "breathing animation",
  "data": "呼吸频率180/min/潮气量200uL/顺应性0.1mL/cmH2O 均为小鼠文献值",
  "gaps": "个体实测呼吸波形与局部顺应性缺失; 变形为整体缩放非肺叶差动"},
 {"id": "signaling", "name": "分子机制/QSP", "completeness": 0.55,
  "status": "measured", "feature": "Visium module heatmaps",
  "data": "GSE300613 Visium 2片 + GSE299393 scRNA 131062细胞, 7 个文献模块评分",
  "gaps": "无通路动力学 ODE 参数; 缺氧-血管生成实测相关弱(r=-0.038/0.122)"},
 {"id": "cellfate", "name": "细胞命运", "completeness": 0.5,
  "status": "measured", "feature": "scRNA states + drug kill model",
  "data": "13 个 Leiden 簇(增殖/免疫信号/代谢/EMT/缺氧); 生长/凋亡参数文献锚定",
  "gaps": "衰老/自噬/干细胞耗竭未建模; 凋亡延迟为文献示意值"},
 {"id": "immune", "name": "免疫炎症", "completeness": 0.15,
  "status": "missing", "feature": "myeloid clearance only",
  "data": "NSG 宿主无 T/B/NK; 仅弱髓系清除(定性)",
  "gaps": "需要免疫健全模型或人源化小鼠数据; scRNA 单比对 GRCh38 宿主细胞缺失"},
 {"id": "communication", "name": "多细胞通讯(L-R)", "completeness": 0.4,
  "status": "inferred", "feature": "ligand-receptor panel",
  "data": "CellTalkDB 人工整理 3398 对 -> 簇间活性 top30 (见 lr_interactions.json)",
  "gaps": "简化启发式无置换检验; 旁分泌/外泌体时空动态未建模"},
 {"id": "transport", "name": "转运/PK", "completeness": 0.35,
  "status": "literature", "feature": "drug PK curves",
  "data": "双房室小鼠文献 PK + 逐顶点血管距离递送梯度 exp(-d/150um)",
  "gaps": "OATP/P-gp 转运体机制未建模; 实测药时曲线缺失"},
 {"id": "drugval", "name": "给药模拟与验证", "completeness": 0.3,
  "status": "literature", "feature": "drug simulation panel",
  "data": "阿霉素 IC50 0.42uM(PMC11683345)/紫杉醇类典型值; 已上市药对照验证思路(作者参考框架)",
  "gaps": "本模型实测给药生长曲线缺失 -> 无法定量验证, 只能定性符合常识"},
 {"id": "heterogeneity", "name": "群体/个体异质性", "completeness": 0.5,
  "status": "measured", "feature": "per-mouse state bars",
  "data": "4 只 NSG 小鼠(43973/43975/43978/43979) x 4 部位 的簇状态构成",
  "gaps": "仅 4 个体; 无基因型/性别/年龄分层"},
]}
with open(os.path.join(OUT, "mechanisms.json"), "w") as f:
    json.dump(mech, f, indent=1, ensure_ascii=False)
log("mechanisms.json")
print("ALL DONE")
