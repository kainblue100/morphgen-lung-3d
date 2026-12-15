# 混合器官查看器（Hybrid Organ Viewer）

本目录是一个自包含的 Three.js 交互查看器，展示 **合成混合器官**：MDA_lung2 光片实测标本（NSG 小鼠 + 人源 MDA-MB-231 乳腺癌肺转移模型）为形态底座，CODA 小鼠肺连续切片实测架构（血管树/细支气管树/癌灶）经**发明的仿射变形**嵌入。页面内所有元素按 实测 / 实测架构·变形合成 / 推断 / 文献常数 分级标注。

## 打开方式

**在线打开当前主模型**（GitHub Pages，含人体入口、送药、免疫和肿瘤三维连接性）：<https://kainblue100.github.io/morphgen-lung-3d/viewer/drug_demo_preview.html>

**旧版直达页**（同样保留肿瘤三维连接性入口）：<https://kainblue100.github.io/morphgen-lung-3d/viewer/hybrid.html>

**方法说明、原始数据示例、统计表与论文原图**：<https://kainblue100.github.io/morphgen-lung-3d/viewer/methodology.html>

## 乳腺癌空间组学工作台

- **细胞级三维与真实表达**：<https://kainblue100.github.io/morphgen-lung-3d/viewer/breast.html>
- **乳腺癌方法、原始图、统计表与论文来源**：<https://kainblue100.github.io/morphgen-lung-3d/viewer/breast_methodology.html>
- Xenium rep1／rep2：286,532 个实测细胞、20 类来源监督分型、30 基因原始 UMI；支持基因叠加、类型显隐、单细胞点选回查和肿瘤富集 ROI 几何邻接。
- HT397B1：默认只显示 588,479 个 CODEX 实测细胞；1,879,703 个层间合成对象需手动开启。H&E、组织／血管分割与 CD31-kNN 推断微血管分层标注。
- HT206B1：125,545 个 DeepSpatial 重建对象及组织、血管、腺体网格；P29：28,311 个 Visium spots 的主导解卷积标签。
- 四个数据集是独立视图，不跨标本赋予表达或解剖关系。虚拟细胞面板仅展示 MDA-MB-231 体外 L1000 签名，不生成无实测路径的送药、组织剂量或疗效。
- 数值构建与验收脚本：`scripts/viewer_pipeline/export_breast_xenium_expression.py`、`build_breast_derived.py`、`validate_breast_atlas.py`；产物目录：`docs/viewer/data/breast/`。

或本地：任意静态服务器指向本目录后打开 `hybrid.html`，例如：

```bash
cd viewer && npx serve .        # 或 python -m http.server
# 浏览器打开 http://localhost:3000/hybrid.html
```

## 功能

| 模块 | 内容 | 数据来源 |
|---|---|---|
| 3D 器官 | 肺叶轮廓、转移灶（488/561nm）、血管铸型、变形嵌入的 CODA 血管/细支气管/癌灶 | LeGO-3D S-BIAD2145（实测）；CODA 教程集复现（实测架构，变形为合成） |
| 血流动画 | 1500 粒子沿 CODA 实测骨架 264 条路径，心搏波形调制 | 骨架实测；生理参数为小鼠文献常数 |
| 呼吸扩张 | 器官随小鼠呼吸频率（180/min 文献值）节律膨胀 | 文献常数，非本数据测量 |
| 分子模块 | Visium spot 热图（缺氧/增殖/EMT/血管生成/髓系） | GSE300613（实测，MDA-MB-231 异种移植瘤 S5/S7 切片） |
| 单细胞层 | 131,062 细胞 UMAP（13 个 Leiden 簇按区分度模块命名），点击细胞显示 49 基因表达图谱 | GSE299393（实测） |
| 药物模拟 | 阿霉素/紫杉醇保留默认关闭的独立 PK/PD 探索区；MRTX1257 只提供 0–168 h 免疫证据显示，不套用其他药物的 PK、组织剂量或缩瘤参数 | DOX／PTX 参数为文献值（见 drug_model.json 逐项来源）；MRTX 的 PK／PD 与模拟天数控件禁用并明确无数据 |
| 肺癌给药后空间免疫 | MRTX1257 到达后，CD8、CD4、Treg、cDC1、其他 DC、巨噬细胞、中性粒细胞、B 细胞按 3LL ΔNRAS 原位肺癌 IMC 终点变化；890 个固定路径符号与暂停、时间和重播联动；DOX／PTX 显示无匹配肺癌空间数据 | Cole et al. 2024；免疫完整小鼠、6 鼠／12 ROI／282,837 分割细胞；3 只 vehicle 与 3 只 MRTX 为独立动物；统计实测，MDA 路径为跨标本显示映射，默认关闭 |
| 送药、药效与虚拟细胞统一面板 | 主面板唯一的药物选择器同时控制送药动画和当前药物的表达签名；阿霉素、紫杉醇、吉西他滨提供 MDA-MB-231／24 h／0.74 µM 签名，弹窗展示 33 个功能基因热图、CD 系数、Δ、筛选与 CSV 导出；前两种药的响应分数调节探索性 Emax | SigCom LINCS L1000 Level 5 真实扰动签名；吉西他滨无 PK／组织暴露参数，仅展示表达且不缩瘤；MRTX 无 LINCS 签名，仅保留肺癌 IMC 证据。CD 系数不是 log₂FC 或绝对表达；未运行 STATE／CellularAI；跨体外实验到组织与患者的迁移未验证 |
| 肿瘤三维空间连接性 | 右侧面板最下方入口；三维旋转、实测 Z 层切换／播放、最多分离岛定位、岛体素数与物理质心回查、跨层质心连线开关、CSV 下载和静态图回退 | CODA 小鼠肺 150 层连续切片 class 4 cancer 分类体素；参考 Storrs et al. 2026 图 3B 的方法思想，不使用其乳腺癌几何 |

## 肿瘤三维空间连接性

该面板直接分析 CODA 原始物理坐标中的分类体素，不与 MDA_lung2 混称配准。原始体素为 `4 × 4 × 10 µm`，三维采用 26 邻域，单层岛采用 8 邻域；跨层边只连接相邻实测层中实际接触的体素岛。全肺 141,801 个 cancer 分类体素形成 4,325 个三维分量。当前示例 `#3886` 含 4,429 个体素，覆盖 z=59–71 共 13 层；z=66 有 4 个二维分离岛，但属于同一三维分量，最大岛质心距离 102.6 µm。

显示网格为 `16 × 16 × 10 µm` 的 XY 降采样派生物，统计仍基于原始体素。质心连线只是派生连接示意，不是导管、血管或细胞迁移路径；cancer 分类标签不是病理确认的人原发 LUAD，也不表示 DCIS／MI／IDC 分期。没有插补缺层、MDA 变形或论文几何复用。

- 前端：`tumor_connectivity.js`、`tumor_connectivity.css`
- 数据：`data/coda/connectivity/`（manifest、网格、静态图、全部三维分量 CSV、构建报告）
- 服务器构建：`scripts/viewer_pipeline/build_tumor_connectivity.py`
- 服务器验收：`scripts/viewer_pipeline/validate_tumor_connectivity.py`；报告 `/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/acceptance_tumor_connectivity/report.json`

## 机制模块（参考"模块化机制建模"框架）

查看器内置 **虚拟肺机制总览**：10 个机制模块卡片，各带完成度条与 实测/推断/文献/缺失 徽章——解剖结构、血流动力学、通气/生物力学、分子机制(QSP)、细胞命运、免疫炎症、多细胞通讯(CellTalkDB L-R)、转运/PK、给药模拟与验证、个体异质性（4 只小鼠簇状态构成）。每个模块列出数据依据与缺口。

## 渲染与网格处理

- 肺叶实测 marching-cubes 网格经**高斯预平滑（各向异性 σ）+ Taubin 平滑 + fast-simplification**重建（服务器 `smooth_mesh.py`，30,001 顶点 / 59,998 面，坐标轴与包围盒与原网格对齐验证）；血管铸型不平滑（实测显示会失真）
- ACES 色调映射 + RoomEnvironment 环境反射 + MeshPhysicalMaterial（clearcoat 组织质感）；肺叶表面 ±12µm 正弦微起伏（显示用，非实测结构）

## 诚实声明（重要）

- **这是合成混合器官，不代表任何真实动物。** 跨标本拼合的变形是发明的，变形误差在页面"变形诚实度"面板量化（CODA→MDA 表面 median 225.5µm）。
- GSE299393 单细胞数据仅比对到人基因组（GRCh38），**捕获细胞全部为人源肿瘤细胞**；小鼠宿主细胞不可识别（需原始 FASTQ 重比对混合参考基因组）。
- DOX／PTX 的探索性 PK 为小鼠文献典型值，**未在本模型实测**；MRTX1257 无匹配 PK／组织暴露数据，不缩瘤、不生成组织剂量。校准缺口见 `data/hybrid/dynamics/drug_model.json` 的 `data_gaps_for_real_calibration` 和方法页 9.2。
- 缺氧-血管生成 spot 相关性实测 r = -0.038 / 0.122（弱），页面如实报告。
- MDA_lung2 宿主为 NSG 重度免疫缺陷小鼠，无功能性 T／B／NK。MRTX1257 可选免疫层的实测统计来自另一种标本：3LL ΔNRAS 原位肺癌、免疫完整小鼠。3 只 vehicle 与 3 只 MRTX 是独立动物终点，不是同一只鼠给药前后；0–168 h 中间帧为显示插值。3LL 比例与 MDA 路径是跨标本显示映射，不证明真实免疫招募或供血，默认关闭。
- 免疫证据与构建记录：`data/hybrid/dynamics/immune_response_evidence.json`、`immune_response_build_log.json`；服务器浏览器报告：`/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/acceptance_immune_response/report.json`。

## 服务器端产物溯源

- 构建脚本：仓库 `scripts/viewer_pipeline/`（服务器 `/mnt/storage/bzhang/morphgen/scripts/`：`hybrid_organ.py`、`spatial_dyn.py`、`scrna_annotate.py`、`scrna_cluster_labels.py`、`drug_dist.py`、`drug_model.py`、`build_immune_response.py`）
- 产物：`/mnt/storage/bzhang/morphgen/runs/hybrid_web/`（+`dynamics/`）；当前送药与免疫预览产物位于 `/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/`。
