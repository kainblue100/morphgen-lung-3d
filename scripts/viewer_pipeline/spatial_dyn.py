# -*- coding: utf-8 -*-
'''混合器官分子/动态参数提取 (2026-12-09)
1. GSE300613 MDA-MB-231 异种移植 Visium 两片 -> 功能模块分数 (缺氧/增殖/EMT/血管生成/免疫)
2. CODA 血管骨架 -> 血流路径 (供查看器粒子动画)
3. 文献血流动力学常数 (带来源标注)
输出: /mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/
'''
import json, os, numpy as np, gzip
import anndata as ad
from scipy import ndimage as ndi
import scipy.io as sio

DYN = '/mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/'
os.makedirs(DYN, exist_ok=True)
SD = '/home/bzhang/Kludt/spatial_dyn/'

# ══ 1. Visium 模块分数 ══════════════════════════════════════
MODULES = {
  'hypoxia': ['HIF1A', 'VEGFA', 'CA9', 'LDHA', 'SLC2A1', 'BNIP3'],          # 缺氧
  'proliferation': ['MKI67', 'TOP2A', 'PCNA', 'MCM2'],                      # 增殖
  'emt': ['VIM', 'FN1', 'SNAI2', 'ZEB1'],                                   # EMT
  'angiogenesis': ['VEGFA', 'KDR', 'PECAM1', 'VWF', 'ENG'],                 # 血管生成
  'immune_myeloid': ['PTPRC', 'CD68', 'CD14', 'CSF1R', 'LYZ2'],             # 免疫(NSG 仅髓系)
}
out = {'dataset': 'GSE300613 MDA-MB-231 xenograft Visium (10x, 公开)',
       'slices': [], 'module_summary': {}, 'honest_notes': []}
for tag, f in [('S5', 'GSM9065344_processed_spatial_1_GEO.h5ad'),
                ('S7', 'GSM9065345_processed_spatial_2_GEO.h5ad')]:
    a = ad.read_h5ad(SD + f)
    genes = [str(g).upper() for g in a.var_names]
    g2i = {g: i for i, g in enumerate(genes)}
    X = a.X
    try:
        X = X.toarray()
    except Exception:
        pass
    X = np.asarray(X, dtype=np.float32)
    n_tot = X.sum(1, keepdims=True); n_tot[n_tot == 0] = 1
    Xn = X / n_tot * 1e4   # 归一化 CPM10k
    spatial = a.obsm['spatial'] if 'spatial' in a.obsm else (a.obsm['X_spatial'] if 'X_spatial' in a.obsm else None)
    scores = {}
    for mod, gs in MODULES.items():
        idx = [g2i[g] for g in gs if g in g2i]
        if idx:
            scores[mod] = Xn[:, idx].mean(1)
    res = {'n_spots': int(X.shape[0]), 'n_genes': int(X.shape[1]),
           'modules_present': {m: [g for g in gs if g in g2i] for m, gs in MODULES.items()}}
    for mod, sc in scores.items():
        res[mod] = {'median': round(float(np.median(sc)), 3), 'p90': round(float(np.percentile(sc, 90)), 3),
                    'frac_spots_gt_p90': round(float((sc > np.percentile(sc, 90)).mean()), 3)}
    # 缺氧-血管生成空间相关 (spot 级)
    if 'hypoxia' in scores and 'angiogenesis' in scores:
        r = float(np.corrcoef(scores['hypoxia'], scores['angiogenesis'])[0, 1])
        res['corr_hypoxia_angiogenesis'] = round(r, 3)
    # 导出 spot 分数 (供查看器面板)
    exp = {'slice': tag, 'spots': int(X.shape[0])}
    if spatial is not None:
        exp['xy'] = np.round(spatial, 1).tolist()
    for mod, sc in scores.items():
        exp[mod] = np.round(sc, 2).tolist()
    json.dump(exp, open(DYN + 'visium_%s_scores.json' % tag, 'w'))
    out['slices'].append(res)
    print('slice', tag, res['n_spots'], 'spots, corr', res.get('corr_hypoxia_angiogenesis'), flush=True)

out['honest_notes'] = [
  '宿主为 NSG 重度免疫缺陷小鼠: 无功能性 T/B/NK 细胞, 免疫模块仅反映髓系(单核/巨噬), 不代表完整免疫动态',
  'Visium 为原发移植瘤切片(S5/S7), 非肺转移灶切片; 用于分子参数标定, 不声称空间位置对应',
  '模块分数为 CPM10k 归一化的标记基因均值, 是相对指标']
json.dump(out, open(DYN + 'molecular_summary.json', 'w'), ensure_ascii=False, indent=1)

# ══ 2. CODA 血管骨架 -> 血流路径 ═════════════════════════════
print('vessel skeleton paths ...', flush=True)
vol = sio.loadmat('/home/bzhang/Kludt/coda3d_run/lung_data/volume.mat', squeeze_me=True)['vol']
def mp4(m):
    h, w, d = m.shape
    m = m[:h // 4 * 4, :w // 4 * 4, :]
    return m.reshape(h // 4, 4, w // 4, 4, d).max((1, 3))
cvas = mp4(vol == 3)   # 16µm xy, 10µm z
del vol
from skimage.morphology import skeletonize
sk = skeletonize(cvas)
del cvas
ker = np.ones((3, 3, 3), np.uint8); ker[1, 1, 1] = 0
nbr = ndi.convolve(sk.astype(np.uint8), ker, mode='constant')
ends = np.argwhere(sk & (nbr == 1))
# 从端点沿骨架追踪路径
skset = set(map(tuple, np.argwhere(sk)))
paths = []
NB = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)]
rng = np.random.default_rng(11)
# vol 轴 (row,col,z)=(y,x,z); skeleton path 元素 (row,col,z) -> µm (x=col*16, y=row*16, z=z*10)
for e in ends[rng.choice(len(ends), min(2000, len(ends)), replace=False)]:
    path = [tuple(e)]; prev = None; cur = tuple(e)
    for _ in range(4000):
        nxt = None
        for d in NB:
            p = (cur[0] + d[0], cur[1] + d[1], cur[2] + d[2])
            if p in skset and p != prev and (len(path) < 2 or p != path[-2]):
                nxt = p; break
        if nxt is None or nxt in set(path[-4:]):
            break
        path.append(nxt); prev, cur = cur, nxt
    if len(path) >= 8:
        pa = np.array(path)[::3].astype(float)
        xyz = np.stack([pa[:, 1] * 16.0, pa[:, 0] * 16.0, pa[:, 2] * 10.0], -1)
        paths.append(np.round(xyz, 1).tolist())
json.dump({'voxel_um': [16, 16, 10], 'coord': 'CODA 原始坐标 (x,y,z) µm, 未变形; 查看器端施加与 coda mesh 相同的仿射',
           'n_paths': len(paths), 'paths': paths},
          open(DYN + 'flow_paths.json', 'w'))
print('paths', len(paths), flush=True)

# ══ 3. 文献血流动力学常数 ═══════════════════════════════════
physio = {
  'note': '小鼠肺循环文献常数, 用于动画时间/速度标定; 均为测量文献值, 非本数据测量',
  'heart_rate_bpm': {'value': 550, 'range': [450, 700], 'src': '小鼠静息心率文献范围'},
  'breathing_per_min': {'value': 180, 'range': [150, 250], 'src': '小鼠呼吸频率文献范围'},
  'pulmonary_artery_pressure_mmHg': {'value': 18, 'range': [14, 25], 'src': '小鼠肺动脉压文献范围'},
  'capillary_rbc_velocity_mm_s': {'value': 0.7, 'range': [0.3, 1.5], 'src': '肺毛细血管红细胞速度文献范围'},
  'cardiac_output_ml_min': {'value': 15, 'range': [10, 25], 'src': '小鼠心输出量文献范围'},
  'time_scale_note': '查看器动画默认 1/50 慢放 (550bpm ≈ 9.2Hz 人眼不可辨)'}
json.dump(physio, open(DYN + 'physiology_constants.json', 'w'), ensure_ascii=False, indent=1)
print('DONE', DYN, flush=True)
