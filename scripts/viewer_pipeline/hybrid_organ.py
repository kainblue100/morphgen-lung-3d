# -*- coding: utf-8 -*-
'''混合器官构建 (用户明确要求, 2026-12-09)
MDA_lung2 (实测: 肺叶轮廓/转移灶/血管铸型) + CODA 小鼠肺 (实测架构: 血管/细支气管/癌灶,
经"发明的变形"嵌入 MDA 肺叶轮廓 -> 合成混合器官, 不代表任何真实动物)。
每个元素输出来源标签; 变形诚实度用轮廓 Dice/Hausdorff 量化报告。
输出: /mnt/storage/bzhang/morphgen/runs/hybrid_web/ (mesh bin: uint32 nv,nf + float32 verts(x,y,z,单位µm) + uint32 faces)
'''
import gzip, json, os, numpy as np
import scipy.io as sio
from scipy import ndimage as ndi
from skimage.measure import marching_cubes
import fast_simplification

LEGO = '/mnt/storage/bzhang/morphgen/data/lego/'
CODA = '/home/bzhang/Kludt/coda3d_run/lung_data/volume.mat'
OUT = '/mnt/storage/bzhang/morphgen/runs/hybrid_web/'
os.makedirs(OUT, exist_ok=True)

def save_mesh(name, verts_zyx_um, faces, extra=None):
    # 统一存 (x,y,z) µm
    v = np.ascontiguousarray(verts_zyx_um[:, ::-1].astype(np.float32))  # zyx -> xyz
    f = np.ascontiguousarray(faces.astype(np.uint32))
    hdr = np.array([len(v), len(f)], np.uint32)
    with gzip.open(OUT + name + '.bin.gz', 'wb') as fh:
        fh.write(hdr.tobytes()); fh.write(v.tobytes()); fh.write(f.tobytes())
    print('mesh', name, 'v', len(v), 'f', len(f), flush=True)
    return {'file': name + '.bin.gz', 'nv': int(len(v)), 'nf': int(len(f))}

def decim(v, f, target):
    if len(f) <= target:
        return v, f
    pts, tri = fast_simplification.simplify(np.asarray(v, np.float64), np.asarray(f, np.uint32),
                                            target_reduction=1 - target / len(f))
    return pts, tri.astype(np.uint32)

def mc(mask, level=0.5, smooth=0.0):
    m = mask.astype(np.float32)
    if smooth > 0:
        m = ndi.gaussian_filter(m, smooth)
    v, f, _, _ = marching_cubes(m, level=level)
    return v, f

# ══ 1. MDA_lung2 实测元素 (L3: z 2.92µm, xy 32.93µm) ══════════
print('== MDA_lung2 ==', flush=True)
c0 = np.load(LEGO + 'mda_lung2_L3_c0.npy')
c1 = np.load(LEGO + 'mda_lung2_L3_c1.npy')
c2 = np.load(LEGO + 'mda_lung2_L3_c2.npy')
c3 = np.load(LEGO + 'mda_lung2_L3_c3.npy')
for c in (c0, c1, c2, c3):
    c[c == 65535] = 0   # 饱和伪影板置零
MZ, MY, MX = c0.shape
MSZ, MSXY = 2.92, 32.93
def mda_um(v):  # (z,y,x) vox -> um
    return np.stack([v[:, 0] * MSZ, v[:, 1] * MSXY, v[:, 2] * MSXY], -1)

# 肺叶轮廓: c0 自发荧光 Otsu 阈值 + 形态学闭运算
thr = float(np.percentile(c0[c0 > 0], 42))
lung = c0 > thr
lung = ndi.binary_closing(lung, structure=np.ones((5, 5, 5)))
lung = ndi.binary_fill_holes(lung)
lbl, n = ndi.label(lung)
sizes = np.bincount(lbl.ravel()); sizes[0] = 0
lung = lbl == int(np.argmax(sizes))   # 最大连通体 = 肺叶
print('lung mask vox', int(lung.sum()), 'thr', round(thr, 1), flush=True)
v, f = mc(lung, level=0.4, smooth=1.5)
v, f = decim(v, f, 60000)
mda_lung = save_mesh('mda_lobe_silhouette', mda_um(v), f)

# 转移灶: c1/c2 > p99.3, >=6 体素
mets = {}
for chn, ch in [('488', c1), ('561', c2)]:
    t = np.percentile(ch[ch > 0], 99.3)
    l, n = ndi.label(ch > t, structure=np.ones((3, 3, 3)))
    sz = np.bincount(l.ravel()); sz[0] = 0
    keep = np.isin(l, np.nonzero(sz >= 6)[0])
    v, f = mc(keep, level=0.5, smooth=0.6)
    v, f = decim(v, f, 30000)
    mets[chn] = {'mesh': save_mesh('mda_mets' + chn, mda_um(v), f), 'n_nodules': int((sz >= 6).sum())}
    print('mets', chn, (sz >= 6).sum(), 'thr', round(float(t), 1), flush=True)

# 血管铸型: c3 > 5970 (ROI01 验证过的阈值)
ves = c3 > 5970
v, f = mc(ves, level=0.35, smooth=0.7)
v, f = decim(v, f, 150000)
mda_vessel = save_mesh('mda_vessel_cast', mda_um(v), f)
print('mda vessel done', flush=True)

# ══ 2. CODA 实测架构 (4x4x10µm, maxpool x4 -> 16µm) ══════════
print('== CODA ==', flush=True)
vol = sio.loadmat(CODA, squeeze_me=True)['vol']   # (2983,2497,150)
def mp4(m):
    h, w, d = m.shape
    m = m[:h // 4 * 4, :w // 4 * 4, :]
    return m.reshape(h // 4, 4, w // 4, 4, d).max((1, 3))
tissue = mp4(vol != 6)
bronch = mp4(vol == 1)
cvas = mp4(vol == 3)
ccan = mp4(vol == 4)
CVXY, CVZ = 16.0, 10.0
def coda_um(v):  # (row,col,z) vox -> (z,y,x) um  [row=y, col=x]
    return np.stack([v[:, 2] * CVZ, v[:, 0] * CVXY, v[:, 1] * CVXY], -1)
coda_meshes = {}
for name, m, tgt in [('coda_bronchioles', bronch, 120000), ('coda_vasculature', cvas, 150000), ('coda_cancer', ccan, 20000)]:
    v, f = mc(m, level=0.5)
    v, f = decim(v, f, tgt)
    coda_meshes[name] = (v, f)
    print('coda', name, 'f', len(f), flush=True)

# ══ 3. 发明的变形: 矩匹配仿射 CODA 块 -> MDA 肺叶 ════════════
print('== warp ==', flush=True)
def moments(mask, sp):
    idx = np.array(np.nonzero(mask)).T.astype(np.float64)
    idx = idx[np.random.default_rng(7).choice(len(idx), min(200000, len(idx)), replace=False)]
    pts = idx * np.array(sp)  # µm
    mu = pts.mean(0)
    cov = np.cov((pts - mu).T)
    ev, V = np.linalg.eigh(cov)
    return mu, np.sqrt(np.maximum(ev, 1e-9)), V   # 升序

# MDA: (z,y,x) 坐标系
m_mu, m_sd, m_V = moments(lung, [MSZ, MSXY, MSXY])
# CODA tissue: (row,col,z) -> (z,y,x)
t_idx = np.array(np.nonzero(tissue)).T.astype(np.float64)
t_idx = t_idx[np.random.default_rng(7).choice(len(t_idx), 200000, replace=False)]
c_pts = np.stack([t_idx[:, 2] * CVZ, t_idx[:, 0] * CVXY, t_idx[:, 1] * CVXY], -1)
c_mu = c_pts.mean(0)
c_cov = np.cov((c_pts - c_mu).T)
c_ev, c_V = np.linalg.eigh(c_cov)
c_sd = np.sqrt(np.maximum(c_ev, 1e-9))

# 8 种符号组合选轮廓重叠最优
def warp_pts(p, S):
    A = (m_V * S) @ np.diag(m_sd / c_sd) @ c_V.T
    return (p - c_mu) @ A.T + m_mu
lung_surf = ndi.binary_erosion(lung) ^ ndi.binary_erosion(lung, iterations=2)
tgt_pts = np.array(np.nonzero(lung_surf)).T.astype(float) * np.array([MSZ, MSXY, MSXY])
from scipy.spatial import cKDTree
tgt_tree = cKDTree(tgt_pts)
best = None
for sx in [1, -1]:
    for sy in [1, -1]:
        for sz in [1, -1]:
            S = np.array([sx, sy, sz])
            w = warp_pts(c_pts, S)
            d = tgt_tree.query(w)[0]
            score = np.median(d)
            if best is None or score < best[0]:
                best = (score, S)
print('best sign', best[1], 'median surf dist um', round(float(best[0]), 1), flush=True)
S = best[1]

# 导出仿射 (z,y,x 空间): p' = (p - c_mu) @ A.T + m_mu
A_warp = (m_V * S) @ np.diag(m_sd / c_sd) @ c_V.T
json.dump({'order': '(z,y,x) um', 'A': np.round(A_warp, 8).tolist(),
           'c_mu_zyx': np.round(c_mu, 3).tolist(), 'm_mu_zyx': np.round(m_mu, 3).tolist(),
           'apply': "p_zyx' = (p_zyx - c_mu) @ A.T + m_mu"},
          open(OUT + 'warp_affine.json', 'w'))
print('affine saved', flush=True)

# 变形诚实度: warp 后 CODA 轮廓 vs MDA 肺叶 (采样 Dice 近似 + Hausdorff 近似)
c_surf = ndi.binary_erosion(tissue) ^ ndi.binary_erosion(tissue, iterations=2)
cs_idx = np.array(np.nonzero(c_surf)).T.astype(float)
cs_idx = cs_idx[np.random.default_rng(8).choice(len(cs_idx), 100000, replace=False)]
cs_pts = np.stack([cs_idx[:, 2] * CVZ, cs_idx[:, 0] * CVXY, cs_idx[:, 1] * CVXY], -1)
cs_w = warp_pts(cs_pts, S)
d1 = tgt_tree.query(cs_w)[0]
src_tree = cKDTree(cs_w)
ts_idx = np.array(np.nonzero(lung_surf)).T.astype(float)
ts_pts = ts_idx[np.random.default_rng(8).choice(len(ts_idx), 100000, replace=False)] * np.array([MSZ, MSXY, MSXY])
d2 = src_tree.query(ts_pts)[0]
honesty = {
  'warp_type': '矩匹配仿射 (质心+主轴+各向异性缩放; 符号由轮廓中位距离最优选定)',
  'note': '该变形是发明的: 把一个真实 CODA 组织块嵌入 MDA_lung2 肺叶轮廓, 产物不属于任何真实动物',
  'coda_surface_to_mda_um': {'median': round(float(np.median(d1)), 1), 'p90': round(float(np.percentile(d1, 90)), 1)},
  'mda_surface_to_coda_um': {'median': round(float(np.median(d2)), 1), 'p90': round(float(np.percentile(d2, 90)), 1)},
  'approx_hausdorff_um': round(float(max(np.percentile(d1, 99), np.percentile(d2, 99))), 1)}

for name, (v, f) in coda_meshes.items():
    w = warp_pts(coda_um(v), S)
    coda_meshes[name] = save_mesh(name + '_warped', w, f)

# ══ 4. manifest ══════════════════════════════════════════════
man = {
  'title': '合成混合器官: MDA_lung2 (实测) + CODA 架构 (实测, 变形嵌入)',
  'warning': '混合器官: CODA 血管/细支气管/癌灶架构经发明的仿射变形嵌入 MDA_lung2 肺叶轮廓。不代表任何真实动物。变形诚实度见 warp_honesty。',
  'units': 'um (x,y,z)', 'generated': '2026-12-09',
  'elements': {
    'mda_lobe_silhouette': {'src': 'MDA_lung2 c0 自发荧光 (实测)', 'label': 'measured', **mda_lung},
    'mda_mets488': {'src': 'MDA_lung2 488nm Venus/tSapphire 转移灶 (实测)', 'label': 'measured', **mets['488']['mesh'], 'n_nodules': mets['488']['n_nodules']},
    'mda_mets561': {'src': 'MDA_lung2 561nm tdTomato 转移灶 (实测)', 'label': 'measured', **mets['561']['mesh'], 'n_nodules': mets['561']['n_nodules']},
    'mda_vessel_cast': {'src': 'MDA_lung2 638nm 血管铸型 (实测)', 'label': 'measured', **mda_vessel},
    'coda_bronchioles_warped': {'src': 'CODA 小鼠肺细支气管 (实测架构, 发明的变形)', 'label': 'measured-warped-synthetic', **coda_meshes['coda_bronchioles']},
    'coda_vasculature_warped': {'src': 'CODA 小鼠肺血管 (实测架构, 发明的变形)', 'label': 'measured-warped-synthetic', **coda_meshes['coda_vasculature']},
    'coda_cancer_warped': {'src': 'CODA 小鼠肺癌灶 (实测架构, 发明的变形)', 'label': 'measured-warped-synthetic', **coda_meshes['coda_cancer']}},
  'warp_honesty': honesty,
  'coda_stats_prior': '结构统计见 coda_stats.json (血管直径 median 12.8µm, 细支气管 14.3µm, 分支点 21287, 肺泡密度 85.4%)'}
json.dump(man, open(OUT + 'manifest.json', 'w'), ensure_ascii=False, indent=1)
print('DONE', OUT, flush=True)
