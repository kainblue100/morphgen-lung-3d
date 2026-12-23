# -*- coding: utf-8 -*-
"""Build deterministic, reduced-order literature-method demonstrations.

All numerical work is intended to run on the authorized server. Geometry is the
existing MDA_lung2 ROI01 segmented lesion and same-specimen c3 route. These are
not executions of REANIMATE, PhysiBoSS, DHCD, a patient-calibrated digital twin,
or SPAC-seq/TARDIS. Every output is labelled as a reduced-order visual surrogate.
"""
from pathlib import Path
import gzip, json, math, hashlib
import numpy as np
from scipy.special import erfc
from scipy.spatial import cKDTree

ROOT = Path('/mnt/storage/bzhang/morphgen-lung-3d-drug-models')
DYN = ROOT / 'docs/viewer/data/hybrid/dynamics'
HYB = ROOT / 'docs/viewer/data/hybrid'
OUT = DYN / 'drug_literature'
OUT.mkdir(parents=True, exist_ok=True)
RUN = ROOT / 'runs/drug_model_literature'
RUN.mkdir(parents=True, exist_ok=True)
SEED = 20261222
rng = np.random.default_rng(SEED)

def log(s):
    print(s, flush=True)

def read_gz(path):
    with gzip.open(path, 'rb') as f:
        return f.read()

def read_mesh(path):
    b = read_gz(path)
    nv, nf = np.frombuffer(b[:8], dtype=np.uint32)
    v = np.frombuffer(b, dtype=np.float32, count=int(nv)*3, offset=8).reshape(-1, 3).copy()
    return v

def write_u8(path, a):
    np.asarray(np.clip(a, 0, 1)*255, dtype=np.uint8).tofile(path)

def write_f32(path, a):
    np.asarray(a, dtype='<f4').tofile(path)

def smooth(a, b, x):
    u = np.clip((np.asarray(x)-a)/(b-a), 0, 1)
    return u*u*(3-2*u)

def arc_table(points):
    p = np.asarray(points, float)
    d = np.linalg.norm(np.diff(p, axis=0), axis=1)
    return p, np.r_[0, np.cumsum(d)]

def sample_arc(p, arc, s):
    s = np.clip(s, 0, arc[-1])
    i = np.minimum(np.searchsorted(arc, s, side='right')-1, len(p)-2)
    i = np.maximum(i, 0)
    u = (s-arc[i])/np.maximum(arc[i+1]-arc[i], 1e-9)
    return p[i] + (p[i+1]-p[i])*u[..., None]

demo = json.loads((DYN/'mda_demo.json').read_text())
V = read_mesh(HYB/'mda_demo_lesion.bin.gz')
route, route_arc = arc_table(demo['path'])
site = np.asarray(demo['site'], float)
dist = np.linalg.norm(V-site, axis=1)
center = V.mean(axis=0)
diffs = [arc_table(p) for p in demo['diffusion_paths']]
L = float(route_arc[-1])
log(f'geometry: vertices={len(V)}, route={L:.2f}um, diffusion={len(diffs)}')

P = 240
particle_offsets = np.linspace(-0.22, 0.12, P)
particle_diff_index = np.arange(P) % len(diffs)

def delivery_particles(times, dose_times, dose_amplitudes, travel, spread, continuous=False):
    """One fixed tracer cohort per dose; arc-length route then declared lesion paths."""
    F = len(times)
    pos = np.zeros((F, P, 3), float)
    state = np.full((F, P), 3, dtype=np.uint8)  # 3 = hidden / cleared
    for fi, t in enumerate(times):
        if continuous:
            ages = (t + np.arange(P)/P*(travel+spread)) % (travel+spread)
            active = np.ones(P, bool)
        else:
            past = np.flatnonzero(np.asarray(dose_times) <= t+1e-9)
            if not len(past):
                continue
            di = past[-1]
            ages = t - dose_times[di] - particle_offsets*travel
            active = (ages >= 0) & (ages <= travel+spread) & (dose_amplitudes[di] > 0)
        for j in np.flatnonzero(active):
            age = ages[j]
            if age <= travel:
                s = L*np.clip(age/travel, 0, 1)
                pos[fi, j] = sample_arc(route, route_arc, np.asarray(s))
                state[fi, j] = 0
            else:
                dp, da = diffs[particle_diff_index[j]]
                # Reserve the final 2% of the diffusion window at the exact cell
                # target. Arrival is therefore a position/state coincidence, not
                # a signal emitted before the tracer reaches the target.
                f = np.clip((age-travel)/(spread*.98), 0, 1)
                pos[fi, j] = sample_arc(dp, da, np.asarray(f*da[-1]))
                state[fi, j] = 1 if f < 1 else 2
        if fi > 0:
            # Cross-threshold event detection for coarse method time grids. If a
            # cohort crossed the exact-target threshold between two frames, retain
            # one arrival state at the first sampled frame after that crossing.
            arrival_age = travel+spread*.98
            if continuous:
                total = travel+spread
                phases = np.arange(P)/P*total
                current_age = (t+phases)%total
                previous_age = (times[fi-1]+phases)%total
                crossed = (previous_age < arrival_age) & ((current_age >= arrival_age) | (current_age < previous_age))
            elif len(past):
                di = past[-1]
                if dose_amplitudes[di] <= 0:
                    continue
                current_age = t-dose_times[di]-particle_offsets*travel
                previous_age = times[fi-1]-dose_times[di]-particle_offsets*travel
                crossed = (state[fi] == 3) & (current_age > travel+spread) & (previous_age <= travel+spread)
            else:
                continue
            for j in np.flatnonzero(crossed):
                dp, da = diffs[particle_diff_index[j]]
                pos[fi, j] = dp[-1]
                state[fi, j] = 2
    return pos, state

def base_record(variant_id, mode, label, times, unit, exposure, viability,
                particles=None, particle_states=None, agents=None, agent_states=None,
                agent_groups=None, series=None, parameters=None, note=''):
    series = {
        k: np.asarray(v, dtype=float).round(6).tolist()
        for k, v in (series or {}).items()
    }
    F, NV = len(times), len(V)
    field_path = OUT/f'{variant_id}_field.bin'
    write_u8(field_path, np.vstack([exposure, viability]))
    rec = {
        'id': variant_id, 'mode': mode, 'label': label,
        'times': np.asarray(times, float).round(5).tolist(), 'time_unit': unit,
        'n_frames': F, 'n_vertices': NV,
        'field_file': f'drug_literature/{variant_id}_field.bin',
        'field_layout': 'uint8; exposure[F,V] then viability[F,V]; row-major',
        'n_particles': 0, 'n_agents': 0,
        'series': series or {}, 'parameters': parameters or [], 'note': note,
        'evidence': '降阶方程／规则驱动的显示代理；不是原软件运行结果，不是本标本身效实测',
    }
    if particles is not None:
        write_f32(OUT/f'{variant_id}_particles.bin', particles)
        np.asarray(particle_states, dtype=np.uint8).tofile(OUT/f'{variant_id}_particle_states.bin')
        rec.update(n_particles=P,
                   particle_file=f'drug_literature/{variant_id}_particles.bin',
                   particle_state_file=f'drug_literature/{variant_id}_particle_states.bin')
    if agents is not None:
        write_f32(OUT/f'{variant_id}_agents.bin', agents)
        np.asarray(agent_states, dtype=np.uint8).tofile(OUT/f'{variant_id}_agent_states.bin')
        rec.update(n_agents=agents.shape[1], agent_groups=agent_groups,
                   agent_file=f'drug_literature/{variant_id}_agents.bin',
                   agent_state_file=f'drug_literature/{variant_id}_agent_states.bin')
    return rec

variants = []

# 1. REANIMATE-inspired: vascular input + propagating front + transvascular /
# interstitial diffusion. Oxi4503 parameters are literature values; the response
# mapping is deliberately qualitative because this MDA specimen was not treated.
t = np.linspace(0, 90, 91)
D_um2_s = 7.37e-5*1e6
P_um_s = 1e-6*1e4
cp = np.exp(-t/25.0)  # display rate, not fitted to this specimen
ex = np.zeros((len(t), len(V)))
vi = np.ones_like(ex)
for i, ti in enumerate(t):
    if ti <= 0:
        continue
    sec = ti*60
    spatial = erfc(dist/(2*math.sqrt(D_um2_s*sec)))
    exchange = 1-np.exp(-P_um_s*sec/np.maximum(dist, 20))
    ex[i] = cp[i]*spatial*exchange
ex /= max(float(ex.max()), 1e-12)
# The first tracer head reaches the target at 6 min; suppress local signal
# before that threshold rather than illuminating tissue ahead of delivery.
ex *= smooth(6, 12, t)[:, None]
vascular_response = smooth(55, 90, t)
vi = 1-0.52*ex*vascular_response[:, None]
pp, ps = delivery_particles(t, [0], [1], travel=6, spread=42)
variants.append(base_record(
    'reanimate_oxi4503', 'reanimate', 'Oxi4503 · 血管破坏剂（文献参数）', t, 'min', ex, vi,
    pp, ps,
    series={'血浆输入（各自归一化）': cp, '病灶暴露（各自归一化）': ex.mean(axis=1),
            '相对灌注（显示代理）': 1-0.62*ex.mean(axis=1)*vascular_response,
            '相对活性（显示代理）': vi.mean(axis=1)},
    parameters=[['Oxi4503 文献剂量', '40 mg/kg', 'd’Esposito et al.; 非本标本给药'],
                ['扩散系数 D', '7.37×10⁻⁵ mm²/s', '原文 Oxi4503 参数'],
                ['初始血管渗透率', '1×10⁻⁶ cm/s', '原文 Gd-DTPA 初始参数'],
                ['模拟时长', '90 min', '原文 Oxi4503 时长；本页为显示回放']],
    note='复用 Poiseuille／Fick 思想的降阶传播前缘与扩散场；未求完整血管网络 CFD。Oxi4503 原文为结直肠癌移植瘤，不是肺癌或 MDA_lung2 实测。'))

# 2. PhysiSpatial-inspired: steady source, reaction-diffusion length, Hill input,
# agent-level stochastic apoptosis and a fixed 516-minute apoptotic phase.
t = np.linspace(0, 6000, 121)
D = 1000.0
lam = 0.1
ell = math.sqrt(D/lam)
C0 = 30.0
C = C0*np.exp(-dist/ell)
hill = C*C/(10.0**2+C*C)
ex = np.repeat((C/C0)[None, :], len(t), axis=0)*smooth(0, 240, t)[:, None]
vi = 1-0.86*hill[None, :]*(1-np.exp(-t[:, None]/516.0))
pp, ps = delivery_particles(t, [], [], travel=360, spread=1200, continuous=True)
A = 240
agent_idx = np.sort(rng.choice(len(V), A, replace=False))
agent_pos0 = V[agent_idx]
agent_pos = np.repeat(agent_pos0[None, :, :], len(t), axis=0)
groups = (np.arange(A)%3).tolist()
agent_hill = hill[agent_idx]
death_rate = 0.000025 + 0.0012*agent_hill
# Three deterministic model-variant display weights, not PROFILE calibration.
variant_weight = np.array([0.85, 1.0, 1.15])[np.arange(A)%3]
death_t = -np.log(np.maximum(rng.random(A), 1e-9))/(death_rate*variant_weight)
ast = np.zeros((len(t), A), dtype=np.uint8)
ast[(t[:, None] >= death_t[None, :])] = 1
ast[(t[:, None] >= death_t[None, :]+516)] = 3
variants.append(base_record(
    'physispatial_generic', 'physispatial', '通用促凋亡小分子 · BM0／BM1／BM2', t, 'min', ex, vi,
    pp, ps, agent_pos, ast, groups,
    series={'源浓度（恒定）': np.ones_like(t), '病灶暴露（各自归一化）': ex.mean(axis=1),
            '相对活性（显示代理）': vi.mean(axis=1),
            '移除细胞比例（合成代理）': (ast == 3).mean(axis=1)},
    parameters=[['扩散系数 D', '1000 µm²/min（可选范围 500–3000）', 'PhysiSpatial 原文范围'],
                ['一级衰减 λ', '0.1 min⁻¹', '原文'], ['特征长度 √(D/λ)', '100 µm', '由原文参数计算'],
                ['Hill 参数', 'K=10，n=2', '原文'], ['凋亡阶段', '516 min', '原文'],
                ['BM0／1／2 权重', '0.85／1.00／1.15', '仅为界面显示等级；未运行 PROFILE／MaBoSS']],
    note='原研究为准二维 ST 组织结构；本页三维细胞位置是从病灶网格抽取的合成显示代理，不是实测细胞，也不是 PhysiBoSS 仿真输出。'))

# 3. DHCD-inspired schedules: convection/diffusion field, energy-like killing and
# optional vascular normalization. Time and response parameters are illustrative.
t = np.arange(0, 28*24+0.1, 6.0)
schedules = [
    ('dhcd_mtd', 'MTD · 单次高剂量', [0], [3.0], False),
    ('dhcd_metronomic', '节拍式 · 7 次低剂量', list(np.arange(0, 28*24, 96.0)), [3.0/7]*7, False),
    ('dhcd_normalized', '节拍式 + 血管正常化', list(np.arange(0, 28*24, 96.0)), [3.0/7]*7, True),
]
for vid, label, dose_t, dose_a, normalize in schedules:
    cp = np.zeros(len(t))
    for tau, amp in zip(dose_t, dose_a):
        cp += amp*np.exp(-0.09*np.maximum(t-tau, 0))*(t >= tau)
    norm = 1-np.exp(-t/96.0) if normalize else np.zeros_like(t)
    uptake = np.zeros((len(t), len(V)))
    N = np.ones((len(t), len(V)))
    spatial = np.exp(-dist/120.0)
    for i in range(1, len(t)):
        dt = t[i]-t[i-1]
        source = cp[i-1]*(1+0.65*norm[i-1])*spatial
        uptake[i] = np.maximum(0, uptake[i-1]+dt*(0.08*source-0.03*uptake[i-1]))
        kill = 0.018*uptake[i-1]/(0.45+uptake[i-1])
        growth = 0.0015*N[i-1]*(1-N[i-1]/1.2)
        N[i] = np.clip(N[i-1]+dt*(growth-kill*N[i-1]), 0, 1.2)
    ex = uptake/max(float(uptake.max()), 1e-12)
    vi = np.clip(N, 0, 1)
    pp, ps = delivery_particles(t, dose_t, dose_a, travel=2.0, spread=30.0)
    variants.append(base_record(
        vid, 'dhcd', label, t, 'h', ex, vi, pp, ps,
        series={'血浆输入（各自归一化）': cp/max(cp.max(), 1e-12),
                '组织暴露（各自归一化）': uptake.mean(axis=1)/max(uptake.mean(axis=1).max(), 1e-12),
                '血管正常化（规则）': norm, '模型内相对细胞数': N.mean(axis=1)},
        parameters=[['分子输运', '∂c/∂t + 对流 = D∇²c + R + S', 'Nikmaneshi et al. Eq.1 的结构'],
                    ['给药方案', label, '按原文 MTD／节拍式／联合正常化思想设置'],
                    ['血管正常化时间尺度', '96 h', '界面显示值；非本标本标定'],
                    [' uptake／清除率', '0.08／0.03 h⁻¹', '界面显示值；非原文拟合值']],
        note='仅复现连续场—离散响应和给药节律的可视化逻辑，未运行原文 DHCD、血管生成或代谢全模型；方案比较不构成治疗建议。'))

# 4. MRI-digital-twin-inspired reaction-diffusion. There is no longitudinal MRI
# for MDA_lung2: no pCR or patient-specific prediction is emitted.
t = np.arange(0, 169, 1.0)
tree = cKDTree(V)
dd, nn = tree.query(V, k=9)
h2 = np.median(dd[:, 1:]**2)
lap_factor = np.zeros((len(V), 9))
for i in range(1, len(t)):
    pass
mri_schedules = [
    ('mri_standard', '标准节律示例 · A/C 21 天 + T 每周', [0, 21, 42, 63], list(70+7*np.arange(12))),
    ('mri_dense', '密集节律示例 · A/C 14 天 + T 每周', [0, 14, 28, 42], list(49+7*np.arange(12))),
]
for vid, label, ac_times, tax_times in mri_schedules:
    N = np.ones((len(t), len(V)))*0.82
    C = np.exp(-dist/180.0)  # vessel-distance proxy, not DCE-MRI
    lam_total = np.zeros((len(t), len(V)))
    cp = np.zeros(len(t))
    for i, ti in enumerate(t):
        lam_ac = np.zeros(len(V))
        for tau in ac_times:
            if ti >= tau:
                lam_ac += 0.06*np.exp(-0.12*(ti-tau))*C
                cp[i] += math.exp(-0.12*(ti-tau))
        lam_t = np.zeros(len(V))
        for tau in tax_times:
            if ti >= tau:
                lam_t += 0.3*np.exp(-0.12*(ti-tau))*C
                cp[i] += math.exp(-0.12*(ti-tau))
        lam_total[i] = lam_ac+lam_t
        if i == 0:
            continue
        lap = (N[i-1, nn[:, 1:]].mean(axis=1)-N[i-1])/h2
        # h2-normalized numerical diffusion keeps the irregular display mesh stable.
        diffusion = 0.015*h2*lap
        growth = 0.018*N[i-1]*(1-N[i-1])
        N[i] = np.clip(N[i-1]+diffusion+growth-lam_total[i]*N[i-1], 0, 1.2)
    ex = lam_total/max(float(lam_total.max()), 1e-12)
    vi = np.clip(N/N[0], 0, 1)
    dose_t = sorted(ac_times+tax_times)
    pp, ps = delivery_particles(t, dose_t, [1]*len(dose_t), travel=0.08, spread=1.2)
    variants.append(base_record(
        vid, 'mri_twin', label, t, 'day', ex, vi, pp, ps,
        series={'给药脉冲（各自归一化）': cp/max(cp.max(), 1e-12),
                '药物作用率（各自归一化）': lam_total.mean(axis=1)/max(lam_total.mean(axis=1).max(), 1e-12),
                '模型内相对细胞密度': N.mean(axis=1)/N[0].mean()},
        parameters=[['控制方程', '∂N/∂t = ∇·(D∇N) + kN(1−N/θ) − NΣλᵢ', 'Wu et al. Eq.1'],
                    ['药物作用', 'λᵢ = αᵢ Σ exp(−βᵢ(t−τᵢⱼ)) C(x)', 'Wu et al. Eq.3'],
                    ['Taxol α₃', '0.3 day⁻¹', '原文文献赋值；不是本标本标定'],
                    ['C(x)', 'exp(−血管距离／180 µm)', '替代显示代理；不是 DCE-MRI'],
                    ['其余 k／D／α／β', '界面稳定性示例值', '无 MRI1–3，未进行个体化标定']],
        note='缺少 MDA_lung2 的 DW-MRI、DCE-MRI、MRI1–3 与真实给药记录，因此仅展示反应—扩散与给药项，不输出 pCR、最优方案或患者预测。'))

# 5. SPAC-seq/TARDIS-inspired spatial perturbation: no drug delivery claim.
t = np.arange(0, 10.01, 0.25)
A = 240
agent_idx = np.sort(rng.choice(len(V), 120, replace=False))
tumor = V[agent_idx]
directions = rng.normal(size=(120, 3))
directions /= np.linalg.norm(directions, axis=1)[:, None]
radius = np.percentile(np.linalg.norm(V-center, axis=1), 70)
t0 = center+directions[:60]*radius*1.45
m0 = center+directions[60:]*radius*1.35
base_agents = np.vstack([tumor, t0, m0])
groups = [0]*120+[3]*60+[4]*60
for vid, label, kind in [
    ('spac_control', 'sgNon-targeting · 对照', 'control'),
    ('spac_icam1', 'sgIcam1 · 肿瘤细胞扰动', 'icam1'),
    ('spac_cd44', 'sgCd44 · CD8⁺ T 细胞扰动', 'cd44'),
]:
    pos = np.repeat(base_agents[None, :, :], len(t), axis=0)
    st = np.zeros((len(t), A), dtype=np.uint8)
    u = smooth(0, 10, t)
    for i, ti in enumerate(t):
        if kind == 'icam1':
            pos[i, 120:180] = center+(t0-center)*(1+0.35*u[i])
            pos[i, 180:] = center+(m0-center)*(1-0.45*u[i])
            st[i, 120:180] = 2
            st[i, 180:] = 1
        elif kind == 'cd44':
            pos[i, 120:180] = center+(t0-center)*(1-0.68*u[i])
            st[i, 120:180] = 1
            apopt = (np.arange(120)/120) < 0.48*u[i]
            st[i, :120][apopt] = 1
        else:
            pos[i, 120:180] = center+(t0-center)*(1-0.28*u[i])
            pos[i, 180:] = center+(m0-center)*(1-0.12*u[i])
    tumor_index = np.ones(len(t))
    if kind == 'icam1':
        tumor_index = 1+0.18*u  # qualitative direction only
    if kind == 'cd44':
        tumor_index = 1-0.38*u  # qualitative direction only
    # Reserve 0.82 as the display baseline so both increase and decrease remain
    # representable in the shared uint8 field; this is a qualitative index only.
    vi = np.repeat(np.clip(0.82*tumor_index, 0, 1)[:, None], len(V), axis=1)
    ex = np.zeros_like(vi)
    variants.append(base_record(
        vid, 'spac', label, t, 'day', ex, vi,
        agents=pos, agent_states=st, agent_groups=groups,
        series={'肿瘤趋势（定性归一化）': tumor_index,
                'CD8⁺ T 浸润（显示代理）': (0.45-0.30*u) if kind == 'icam1' else ((0.45+0.50*u) if kind == 'cd44' else 0.45+0.10*u),
                '巨噬细胞富集（显示代理）': (0.35+0.45*u) if kind == 'icam1' else 0.35+0.05*u},
        parameters=[['实验方法', 'SPAC-seq + TARDIS', 'Zhang et al., Cell 2026'],
                    ['时间点', '4／7／10 天', '原文时序筛选；非同一个体纵向成像'],
                    ['Icam1 缺失', 'T 细胞排斥、巨噬细胞富集、肿瘤面积增加', '原文定性结果'],
                    ['CD44 缺失', 'CD8⁺ T 浸润及杀伤增强；IFN-γ gMFI 约 2×', '原文体外及体内实验']],
        note='这是空间 CRISPR 扰动，不是药物递送模型。所有三维细胞位置均为合成显示符号；原文 MC38／OT1 体系不等于 MDA-MB-231／NSG 标本。'))

# 6. NSCLC QSP-IO-inspired reduced tumour--immune dynamics. The full published
# model (141 ODEs, 40 algebraic rules) requires MATLAB/SimBiology and is not run
# here. This eight-state reduction preserves several documented mechanisms while
# keeping every display-only assumption explicit in the manifest.
from scipy.integrate import solve_ivp

qsp_t = np.linspace(0, 112, 113)
qsp_doses = np.arange(0, 112, 14)
QSP_REF = {'C': 2.06e8, 'T': 2.6e7, 'R': 5.4e6, 'M': 3.7e6, 'S': 4.2e4}
QSP_PDL1_BASE = 250.0/1770.0
QSP_IFN0 = 1.0  # pM display state; not a measurement from MDA_lung2

def qsp_checkpoint(ifng, exposure):
    # Dynamic PD-L1 induction by IFNg, normalised to the published baseline at
    # IFNg=1 pM. Exposure is an arbitrary-unit display state, not a serum dose.
    induction = (1+5*ifng/2.96)/(1+5*QSP_IFN0/2.96)
    pdl1 = np.clip(QSP_PDL1_BASE*induction, 0, 1)
    blockade = exposure/(2.0+exposure) if exposure > 0 else 0.0
    free = pdl1*(1-blockade)
    # The reduced Hill gate is display-calibrated to H=0.94 at the published
    # baseline, preserving positive untreated reference growth. It is not a
    # patient-fitted checkpoint parameter or a reproduction of synapse geometry.
    h50 = QSP_PDL1_BASE*math.sqrt(0.06/0.94)
    h_pd1 = free*free/(h50*h50+free*free)
    return pdl1, h_pd1

def qsp_rhs(time, y, initial, treated):
    C, T, R, M1, M2, S, I, A = np.maximum(np.asarray(y), 0)
    C0, T0, R0, M10, M20 = initial[:5]
    _, H0 = qsp_checkpoint(QSP_IFN0, 0)
    pdl1, H = qsp_checkpoint(I, A if treated else 0)
    # Published saturating Teff killing and Treg dependence. MDSC modulation is
    # a disclosed reduction of the original NO/Arg-I submodule.
    kill = (0.9*T/(1.2*C+T+1)*T/(T+11*R+1)*(1-H)
            /(1+0.10*S/QSP_REF['S']))
    cmax_density = 1.5e11/(4*math.pi*5**3/3)  # cells/mL at 10 cm diameter
    dC = C*(0.007*(1-C/cmax_density)-0.0001-kill)
    # Recruitment is initialised to balance the documented death/exhaustion
    # terms, then follows antigen burden. This is an interface assumption.
    rec0 = (0.01*T0 + 0.1*T0*R0/(T0+R0)
            + 0.1*T0*C0/(C0+T0)*H0)
    recruitment = rec0*C/C0
    dT = (recruitment - 0.01*T - 0.1*T*R/(T+R+1)
          - 0.1*T*C/(C+T+1)*H)
    dR = 0.01*R0*(C/C0)*(1+0.10*(S/QSP_REF['S']-1)) - 0.01*R
    tgfb = 0.07*0.5*(R/R0+M2/M20)  # quasi-steady display surrogate
    pol21 = 0.02*M2*I/(2.9+I)
    pol12 = 0.25*M1*tgfb/(0.07+tgfb)
    mac_rec = 2.0e5*C/C0
    dM1 = mac_rec*M10/(M10+M20)+pol21-pol12-0.02*M1
    dM2 = mac_rec*M20/(M10+M20)+pol12-pol21-0.02*M2
    dS = 2000*(C/C0)*(1+0.10*(R/R0-1))-0.015*S
    # IFNg production is scaled to a 1 pM initial display state; degradation is
    # the published 7.68/day. No absolute cytokine prediction is claimed.
    dI = 7.68*QSP_IFN0*(T/T0)*(1-H)/(1-H0)-7.68*I
    dA = -math.log(2)/18*A  # display PK clearance; no patient dose is assigned
    return [dC, dT, dR, dM1, dM2, dS, dI, dA]

def simulate_qsp(initial, treated):
    y = np.asarray(initial, float).copy()
    records = [y.copy()]
    for start in qsp_doses:
        if treated:
            y[7] += 3.0  # arbitrary-unit input; Q2W time structure only
        end = start+14
        teval = qsp_t[(qsp_t > start) & (qsp_t <= end)]
        sol = solve_ivp(lambda tt, yy: qsp_rhs(tt, yy, initial, treated),
                        (start, end), y, t_eval=teval, method='LSODA',
                        rtol=1e-8, atol=1e-9)
        if not sol.success or len(sol.t) != len(teval):
            raise RuntimeError('QSP integration failed: '+sol.message)
        records.extend(sol.y.T)
        y = sol.y[:, -1]
    result = np.asarray(records)
    if result.shape != (len(qsp_t), 8) or not np.isfinite(result).all() or (result < -1e-6).any():
        raise RuntimeError('QSP output is non-finite, negative, or misaligned')
    return np.maximum(result, 0)

qsp_agent_n = [96, 40, 24, 24, 24, 32]
qsp_agent_labels = ['肿瘤细胞', '效应 CD8⁺ T', '调节性 Treg', 'M1 巨噬细胞', 'M2 巨噬细胞', 'MDSC']
qsp_groups = np.concatenate([np.full(n, i, dtype=int) for i, n in enumerate(qsp_agent_n)]).tolist()
qsp_tumor = V[np.sort(rng.choice(len(V), qsp_agent_n[0], replace=False))]
qsp_targets = V[rng.choice(len(V), sum(qsp_agent_n[1:]), replace=True)]
qsp_dirs = rng.normal(size=(sum(qsp_agent_n[1:]), 3))
qsp_dirs /= np.linalg.norm(qsp_dirs, axis=1)[:, None]
qsp_periphery = center+qsp_dirs*radius*1.55
qsp_base = np.vstack([qsp_tumor, qsp_periphery])

def qsp_spatial_agents(y, treated):
    F = len(qsp_t)
    A = len(qsp_groups)
    pos = np.repeat(qsp_base[None, :, :], F, axis=0)
    states = np.zeros((F, A), dtype=np.uint8)
    states[:, qsp_agent_n[0]:] = 3
    group_values = [y[:, 0]/QSP_REF['C'], y[:, 1]/QSP_REF['T'],
                    y[:, 2]/QSP_REF['R'], y[:, 3]/(QSP_REF['M']/2),
                    y[:, 4]/(QSP_REF['M']/2), y[:, 5]/QSP_REF['S']]
    start = qsp_agent_n[0]
    for group, n in enumerate(qsp_agent_n[1:], 1):
        density = group_values[group]
        if group == 1:
            infiltration = np.clip(0.12+0.30*density+0.22*y[:, 7]/(0.5+y[:, 7]), 0, 1)
        else:
            infiltration = np.clip(0.18+0.24*density, 0, 0.96)
        target = qsp_targets[start-qsp_agent_n[0]:start-qsp_agent_n[0]+n]
        origin = qsp_periphery[start-qsp_agent_n[0]:start-qsp_agent_n[0]+n]
        pos[:, start:start+n] = origin[None]+(target-origin)[None]*infiltration[:, None, None]
        for fi in range(F):
            visible = int(np.clip(round(n*np.clip(density[fi]/2.5, 0.12, 1)), 1, n))
            states[fi, start:start+visible] = 1 if group == 1 and treated and y[fi, 7] > 0.2 else 0
        start += n
    # Fixed measured mesh: only agent state/colour changes, never mesh shrinkage.
    response = np.clip(1-y[:, 0]/y[0, 0], 0, 1)
    for fi in range(F):
        dying = int(round(qsp_agent_n[0]*0.55*response[fi]))
        states[fi, :dying] = 1
    return pos, states

qsp_scenarios = [
    ('qsp_control', '未治疗参考 · 队列中位免疫基线', False,
     [2.06e8, 2.6e7, 5.4e6, 1.85e6, 1.85e6, 4.2e4, QSP_IFN0, 0],
     '使用论文报告的队列中位 CD8、Treg、TAM、MDSC 密度作为参考初值；未给药。'),
    ('qsp_immune_low', 'PD-L1 阻断 · 低免疫基线虚拟情景', True,
     [2.06e8, 1.3e7, 1.08e7, 0.8e6, 2.9e6, 8.4e4, QSP_IFN0, 0],
     'CD8 为参考中位的 0.5×，Treg／MDSC 为 2×；仅作免疫冷环境敏感性分析。'),
    ('qsp_immune_high', 'PD-L1 阻断 · 高免疫基线虚拟情景', True,
     [2.06e8, 5.2e7, 2.7e6, 2.4e6, 1.3e6, 2.1e4, QSP_IFN0, 0],
     'CD8 为参考中位的 2×，Treg／MDSC 为 0.5×，M1/M2 初始比例较高；不代表应答者分类。'),
]
for vid, label, treated, initial, scenario_note in qsp_scenarios:
    y = simulate_qsp(initial, treated)
    C, T, R, M1, M2, S, I, A = y.T
    exposure_scale = float(A.max()) if treated else 1.0
    exposure = np.repeat((A/exposure_scale)[:, None], len(V), axis=1)
    viability = np.repeat(np.clip(0.82*C/C[0], 0, 1)[:, None], len(V), axis=1)
    if treated:
        particles, particle_states = delivery_particles(qsp_t, qsp_doses, np.ones(len(qsp_doses)), 0.12, 0.35)
    else:
        particles, particle_states = None, None
    agents, agent_states = qsp_spatial_agents(y, treated)
    pdl1_series = np.array([qsp_checkpoint(I[i], A[i] if treated else 0)[0] for i in range(len(qsp_t))])
    rec = base_record(
        vid, 'qsp', label, qsp_t, 'day', exposure, viability,
        particles=particles, particle_states=particle_states,
        agents=agents, agent_states=agent_states, agent_groups=qsp_groups,
        series={'肿瘤相对细胞数（模型）': C/C[0], 'CD8⁺ Teff（各自归一化）': T,
                'Treg（各自归一化）': R, 'M1／M2（模型比值）': M1/np.maximum(M2, 1),
                'MDSC（各自归一化）': S, 'IFNγ（各自归一化）': I,
                '药物暴露（任意单位）': A/3.0, 'PD-L1 显示状态': pdl1_series},
        parameters=[
            ['原模型范围', '4 区室；255 参数／141 ODE／40 代数规则', 'Wang et al. 2023；本页未运行完整 QSP-IO'],
            ['肿瘤细胞增长', '0.007 day⁻¹；logistic', '原文 Table 1／cancer_module.m'],
            ['T 细胞杀伤', '0.9 day⁻¹；K_T_C=1.2；K_T_Treg=11', '官方 parameters_NSCLC.m／Teff_module.m'],
            ['CD8／Treg 清除', '0.01 day⁻¹；Treg 介导 0.1 day⁻¹', '官方 NSCLC 参数文件'],
            ['PD-1／基线 PD-L1', '176／250 molecule/µm²；PD-L1 最大参考 1770', '原文 Table 1 与正文'],
            ['降阶检查点门控', '基线 H=0.94；暴露半饱和常数 2（任意单位）', '界面显示标定；不是患者拟合或原模型突触参数'],
            ['IFNγ → PD-L1', '最高 6 倍；2.96 pM 半最大诱导', '官方参数文件；本页用归一化反馈'],
            ['巨噬细胞招募／极化', '200000 cell/(mL·day)；M2→M1 0.02 day⁻¹', '原文 Table 1／官方参数文件'],
            ['MDSC 招募／清除', '2000 cell/(mL·day)；0.015 day⁻¹', '官方 parameters_NSCLC.m'],
            ['Q2W 与清除', '14 天节律；18 天显示半衰期', 'Q2W 来自原文；半衰期与输入幅度是界面假设，非本标本 PK'],
            ['免疫初值', scenario_note, '论文队列中位数的明确倍数；不是 MDA_lung2 测量'],
            ['空间耦合', 'ODE 输出驱动 240 个固定种子代理的位置／显隐', 'spQSP 方法启发；不是 ABM 原软件运行'],
            ['暴露场', '同一区室标量按完整周期峰值归一后复制到病灶顶点', '均匀区室与峰值归一均为显示假设；不是实测空间剂量'],
        ],
        note='NSG 宿主缺乏完整人免疫系统；这里把 NSCLC 文献 QSP 机制叠加到 MDA-MB-231 肺转移 ROI，仅为跨模型机制外推，不是本标本免疫实测。不是完整 QSP-IO／spQSP 运行，不输出 ORR、pCR、最佳剂量或临床疗效。')
    rec['agent_group_labels'] = qsp_agent_labels
    rec['spatial_evidence'] = 'synthetic agents coupled to reduced ODE outputs; fixed measured lesion mesh'
    variants.append(rec)
    log(f'qsp {vid}: final C/C0={C[-1]/C[0]:.4f}, Teff={T[-1]:.3e}, MDSC={S[-1]:.3e}')

modes = [
    {
        'id': 'reanimate', 'order': 1, 'category': '影像驱动血流与组织输运',
        'title': 'REANIMATE · 血管 CFD／传播前缘',
        'paper': 'd’Esposito et al. Combining optical imaging of cleared tissue with mathematical modelling to predict drug delivery and therapeutic response. bioRxiv 2017.',
        'doi': 'https://doi.org/10.1101/219865', 'status': '预印本；原文含结直肠癌移植瘤与 MRI 对照',
        'equation': '血管流／间质交换 → 时间依赖传播前缘与扩散',
        'mapping': 'MDA_lung2 实测 c3 分割路线 + label-4 病灶；Oxi4503 文献参数',
        'limits': '未运行完整 REANIMATE；无本标本血压、边界入口、渗透率和疗效实测。',
        'action': '播放输运与血管响应', 'accent': '#4fa7c7'
    },
    {
        'id': 'physispatial', 'order': 2, 'category': '空间组学驱动细胞代理与胞内网络',
        'title': 'PhysiSpatial · PhysiBoSS／Boolean',
        'paper': 'Madrid-Valiente et al. PhysiSpatial: simulating drug response on spatial transcriptomics-derived tumour architecture with controlled geometric references. bioRxiv 2026.',
        'doi': 'https://doi.org/10.64898/2026.12.04.769117', 'status': '2026 预印本；尚非同行评审定稿',
        'equation': 'C(r)=C₀exp(−r/√(D/λ))；Hill(C)=C²/(10²+C²)',
        'mapping': '同标本病灶／血管几何 + 通用促凋亡输入 + 合成 BM 显示代理',
        'limits': '未运行 PROFILE／MaBoSS／PhysiBoSS；三维代理细胞不是实测，也非原论文准二维组织。',
        'action': '播放细胞状态响应', 'accent': '#c8925f'
    },
    {
        'id': 'dhcd', 'order': 3, 'category': '肿瘤—血管—代谢多尺度与给药节律',
        'title': 'DHCD · 节拍式给药／血管正常化',
        'paper': 'Nikmaneshi MR, Jain RK, Munn LL. Computational simulations of tumor growth and treatment response. PLoS Computational Biology 2023;19:e1011131.',
        'doi': 'https://doi.org/10.1371/journal.pcbi.1011131', 'status': '同行评审论文；原研究为计算模型',
        'equation': '∂cᵢ/∂t + 对流 = Dᵢ∇²cᵢ + Rᵢ + Sᵢ；离散细胞状态响应',
        'mapping': '同标本几何 + 三种固定给药节律；比较 MTD／节拍式／联合正常化',
        'limits': '未运行原文血管生成和代谢全模型；时间常数与杀伤映射为显示参数，不推荐治疗方案。',
        'action': '播放所选给药方案', 'accent': '#69ae96'
    },
    {
        'id': 'mri_twin', 'order': 4, 'category': '纵向影像标定的个体数字孪生',
        'title': 'MRI Digital Twin · 反应—扩散／疗效',
        'paper': 'Wu et al. MRI-based digital twins to improve treatment response of breast cancer by optimizing neoadjuvant chemotherapy regimens. npj Digital Medicine 2025;8:195.',
        'doi': 'https://doi.org/10.1038/s41746-025-01579-1', 'status': '同行评审论文；ARTEMIS 105 例，原文 pCR AUC 0.82',
        'equation': '∂N/∂t = ∇·(D∇N) + kN(1−N/θ) − NΣλᵢ',
        'mapping': '同标本病灶网格 + 血管距离代理 C(x) + A/C—Taxol 节律示例',
        'limits': '无该标本 MRI1–3、DW／DCE-MRI 与真实治疗记录；未标定，不输出 pCR 或最优方案。',
        'action': '播放未标定反应—扩散', 'accent': '#9b8fc4'
    },
    {
        'id': 'spac', 'order': 5, 'category': '空间功能基因组与免疫扰动',
        'title': 'SPAC-seq／TARDIS · 空间 CRISPR',
        'paper': 'Zhang et al. Uncovering spatially resolved functional genomics with CRISPR screen sequencing. Cell 2026;189:4594–4618.',
        'doi': 'https://doi.org/10.1016/j.cell.2026.04.049', 'status': '同行评审论文；空间 CRISPR，不是药物递送研究',
        'equation': 'sgRNA 空间定位 → niche 富集 → 免疫组成与功能表型',
        'mapping': '仅借用同标本病灶作为显示背景；Icam1／Cd44 扰动方向来自原文 MC38／OT1 体系',
        'limits': '无药物粒子、无 PK；所有细胞位置为合成显示符号，不能外推为 MDA_lung2 免疫实测。',
        'action': '播放空间扰动', 'accent': '#c67984'
    },
    {
        'id': 'qsp', 'order': 6, 'category': '定量系统药理学与肿瘤—免疫动力学',
        'title': 'QSP-IO · 免疫检查点／免疫响应',
        'paper': 'Wang et al. Generating immunogenomic data-guided virtual patients using a QSP model to predict response of advanced NSCLC to PD-L1 inhibition. npj Precision Oncology 2023;7:55. 空间耦合参考 Ruiz-Martinez et al., PLoS Computational Biology 2022;18:e1010254.',
        'doi': 'https://doi.org/10.1038/s41698-023-00405-9',
        'secondary_doi': 'https://doi.org/10.1371/journal.pcbi.1010254',
        'status': '同行评审论文；官方 QSP-IO 源码 MIT；本页为八状态降阶模型，不是完整原模型运行',
        'equation': 'dC/dt = 0.007C(1−C/Cmax) − kkill(C,Teff,Treg,PD-1/PD-L1,MDSC)；Teff／Treg／M1／M2／MDSC／IFNγ／暴露联立求解',
        'mapping': 'MDA_lung2 仅提供病灶与血管空间背景；NSCLC QSP 文献机制驱动固定种子细胞代理',
        'limits': 'NSG 标本不支持完整人免疫机制；跨模型外推，非本标本免疫实测。未运行 141-ODE 原模型或 spQSP ABM，不输出 ORR、pCR、最佳剂量或患者疗效。',
        'action': '播放免疫机制与肿瘤响应', 'accent': '#76b6a4'
    },
]
for mode in modes:
    mode['variants'] = [v['id'] for v in variants if v['mode'] == mode['id']]

manifest = {
    'schema': 'morphgen-drug-literature-models-v1',
    'generated_by': '/mnt/storage/bzhang/morphgen-lung-3d-drug-models/scripts/build_drug_literature_models.py',
    'geometry': {
        'specimen': demo['specimen'], 'dataset': demo['dataset'], 'specimen_kind': demo['specimen_kind'],
        'target': demo['target']['id'], 'path': demo['path_id'],
        'route_status': demo['route_status'], 'length_um': demo['length_um'],
        'mesh': 'mda_demo_lesion.bin.gz', 'n_vertices': len(V),
        'coordinate': 'full MDA physical xyz, micrometres',
    },
    'global_warning': '六类均为文献方法启发的降阶交互演示，不是原软件复现、本标本实测药效、患者预测或临床建议。曲线按各自最大值归一化时不可跨模式比较绝对浓度。',
    'seed': SEED, 'modes': modes, 'variants': variants,
}
(OUT/'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2))
def final_relative_activity(variant):
    for key in ['模型内相对细胞数', '模型内相对细胞密度', '相对活性（显示代理）', '肿瘤趋势（定性归一化）', '肿瘤相对细胞数（模型）']:
        if key in variant['series']:
            return float(variant['series'][key][-1])
    return 1.0

summary = {
    'all_variants_built': True, 'n_modes': len(modes), 'n_variants': len(variants),
    'variant_sizes': {v['id']: {'frames': v['n_frames'], 'vertices': v['n_vertices'],
                                'particles': v['n_particles'], 'agents': v['n_agents'],
                                'final_relative_activity': final_relative_activity(v)}
                      for v in variants},
    'files': sorted(p.name for p in OUT.iterdir()),
}
(RUN/'build_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2))
sha = hashlib.sha256((OUT/'manifest.json').read_bytes()).hexdigest()
log(json.dumps({'manifest_sha256': sha, 'n_variants': len(variants), 'output': str(OUT)}, ensure_ascii=False))
