# 肺项目数据清单（P0 审查回传 · 之二）

日期：2026-12-08　盘点范围：服务器 `/mnt/storage/bzhang/morphgen/`（含 Pages 站点数据 `docs/data/`）
分级：**measured**（实测）/ **segmented**（实测数据的分割产物）/ **inferred**（算法推断）/ **synthetic**（生成合成）

## 1. 结论（TL;DR）

审查意见全部属实：

- 首页主查看器（index.html）里**唯一来自真实测量的资产全部属于 LeGO-3D
  MDA_lung2 光片标本**（小鼠 MDA-MB-231 乳腺癌肺转移模型，非人原发 LUAD）；
- 128 层 H&E 体积、27,895 个 PSO 细胞、53 个腺腔、程序血管树均为**合成资产**；
- 合成细胞经仿射"裁进"了 LeGO 真实肺叶轮廓——两套数据**不是同标本、
  不存在已验证的配准**，当前页面把它们共同展示，构成跨样本拼叠；
- 细胞计数不一致：`cells3d_lobe.json` 头部 `n=9124`（裁后），
  `counts=[17945,2852,3261,2672,1165]`（合计 27,895，裁前），前端显示的是裁前数；
- cleared.html 光片页是诚实单标本（MDA_lung2）展示，但页面文案未声明
  "小鼠转移模型、非人 LUAD"。

## 2. 逐资产清单

### 2.1 唯一实测数据源

| 资产 | 来源 | 分级 | 说明 |
|---|---|---|---|
| `data/lego/mda_lung2_L2_c3.npy`、`mda_lung2_L3_c0..c3.npy` | LeGO-3D 论文（Nature 2025, s44303-025-00111-0），BioImage Archive S-BIAD2145，标本 **MDA_lung2** | **measured** | 光片荧光体数据：ch0 血管铸型(638nm)、ch1/ch2 转移灶(488/561nm)、ch3 背景。MDA-MB-231 人乳腺癌细胞系小鼠肺转移模型 |
| TCGA-05-4244-01Z-00-DX1 切片 patch（`data/conditions/`） | TCGA-LUAD，人原发肺腺癌，单张 2D WSI | **measured（仅 2D）** | 仅作扩散模型条件/风格种子，无任何 3D 信息 |

### 2.2 LeGO 实测数据的分割产物（segmented）

| 资产 | 分级 | 说明 |
|---|---|---|
| `mesh_lobes3d`（肺叶壳 30 万面） | segmented | LeGO ch3 表面重建，元数据自述 `LeGO-3D S-BIAD2145 real lobe surface` |
| `mesh_vessels_real3d`（血管树 60 万面） | segmented | LeGO ch0 血管铸型分割 |
| `mesh_capillaries3d`（毛细网 50 万面） | segmented | LeGO L3 精细血管 |
| `mesh_tumor488_3d`（590 结节）/ `mesh_tumor561_3d`（59 结节） | segmented | LeGO ch1/ch2 转移灶分割 |
| cleared.html 全部体渲染内容 | measured + segmented | 单标本 MDA_lung2，本身自洽 ✅ |

### 2.3 合成资产（synthetic）

| 资产 | 分级 | 说明 |
|---|---|---|
| `volume3d_256.rgb.gz`（128×256×256 H&E 体） | **synthetic** | 条件扩散模型生成（PanNuke/HoverNet 条件 + TCGA patch 风格），README 已自述"生成模型产物" |
| `cells3d.bin`（27,895 细胞）/ `cells3d_lobe.bin`（9,124 细胞） | **synthetic** | 光密度驱动撒点 + CellSqueeze3D 式 PSO；`cells3d_lobe.json` 里 `z_final_loss≈5.4e11` 表明 PSO 未收敛 |
| `mesh_ducts3d`（53 腺腔） | synthetic（合成体上的分割） | 分割的是合成 H&E 体 |
| `mesh_vessels3d`（63k 面血管） | synthetic | 元数据自述 `procedural space-colonization scaffold (placeholder)` |

### 2.4 跨样本拼叠问题点

| 问题 | 现状 |
|---|---|
| 合成细胞 × LeGO 肺叶轮廓 | 经一次手调仿射把合成细胞"裁进"真实肺叶壳；两者无共同坐标系、无双侧地标、无 TRE 记录——**不可宣称配准** |
| 计数不一致 | `cells3d_lobe.json`: `n=9124` vs `counts` 合计 27,895；前端标签显示裁前数 |
| 物种/疾病错位 | LeGO = 小鼠肺 + 人乳腺癌细胞系转移灶；页面语境是"肺癌"，用户易误解为人 LUAD |
| 程序血管树 vs 真实血管树并存 | 两套血管网格同页，`placeholder` 注释只在元数据里，UI 不可见 |

## 3. 目前页面上的"真实/合成"标注缺口

- index.html UI 无任何 measured/segmented/inferred/synthetic 标注；
- cleared.html 未标注标本身份（MDA_lung2、小鼠、转移模型）；
- 教程页 tutorial.html 声明了扩散生成，但未声明 LeGO 资产与合成体的拼叠关系。

## 4. 下一步候选肺标本（可追溯实测数据，供选定）

| 候选 | 实测内容 | 物理坐标 | 可得性 |
|---|---|---|---|
| **LeGO-3D MDA_lung2**（已在手） | 光片 3 通道真实体积 + 血管铸型 | 体素物理尺寸已知（CZI 元数据） | ✅ 已下载，单标本自洽，可直接做 TRE/拓扑误差报告 |
| VORTEX 肺癌 2.5D 队列（arXiv 2502.17761 引用的 8 例连续切片） | 16 µm 厚、32 µm 间距连续 H&E + Visium | 切片级物理间距明确 | 需申请/下载原文数据 |
| HTAN LUAD 连续切片（如有） | 待查 | — | 需检索 |
| 光片人肺标本（Wirtz 实验室风格） | 无公开体积数据 | — | ❌ 仅视频 |

建议：**先把 MDA_lung2 按"单标本数字孪生"做扎实**（血管/转移灶分割误差、
留出 z 层验证、缺失覆盖区报告），主查看器里的合成资产全部降级为
"方法学演示"并加显著标注，不再与真实结构混排。

## 5. 立即执行项（待确认）

1. index.html 默认只显示 LeGO 实测/分割层；合成细胞与合成 H&E 移入
   "synthetic demo" 开关（默认关），并标注未配准；
2. 修正 `cells3d_lobe.json` 的 counts 为裁后实际值；
3. cleared.html 页头加标本身份声明（小鼠 MDA-MB-231 肺转移，非人 LUAD）；
4. 全站每层加 measured/segmented/inferred/synthetic 徽标。
