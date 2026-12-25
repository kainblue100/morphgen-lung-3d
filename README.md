# MorphGen 3D — 数字人体与细胞级虚拟肺肿瘤组织

本项目以细胞级肺肿瘤组织为起点，逐步接入乳腺和大脑器官页面。肺组织沿两条互补路线构建：

- **路线 A（生成路线）**：以**学习到的组织模式**为种子（而非真实切片），用条件 3D 扩散模型生成 128 层肺癌组织体积，自下而上重建 27,895 个五类细胞、53 个腺腔与程序化血管树。
- **路线 B（真实数据路线）**：整合光片透明化成像、连续切片三维重建（CODA）、空间转录组（Visium）与单细胞转录组（scRNA-seq），构建带分子层与动态模拟的**合成混合器官**，所有元素按 实测 / 实测架构·变形合成 / 推断 / 文献常数 分级标注。
- **大脑神经基础模型（独立器官模块）**：使用 fsaverage 群体脑模板、Merk et al. 2022 的实测 ECoG／MNI 触点／握力，以及固定 revision 的 Universal Brain Model Tiny 真实推理；不把模板称为个体脑重建，不把 Tiny 输出称为论文主榜 Large 的结果。

## 🔗 快速入口

- ### 🧍 [数字人体图谱与混合肺模型（项目首页）](https://kainblue100.github.io/morphgen-lung-3d/)
  首先显示人体导航；头部进入大脑，肺部进入三维肺模型，乳腺进入多模态器官页面。
- **[大脑神经基础模型 3D 查看器](https://kainblue100.github.io/morphgen-lung-3d/viewer/brain_organ.html)** — 三维脑表面、实测 ECoG、UBM Tiny token／嵌入、留一运行次握力解码与坐标回查
- **[大脑方法、数据与论文](https://kainblue100.github.io/morphgen-lung-3d/viewer/brain_methodology.html)** — 原始波形、五设备输入规范、真实复跑指标、权重版本和限制
- **[直接打开混合器官 3D 查看器](https://kainblue100.github.io/morphgen-lung-3d/viewer/drug_demo_preview.html)**
- **[路线 A：3D 生成组织](https://kainblue100.github.io/morphgen-lung-3d/route-a.html)** — 学习模式种子、128 层扩散体与合成细胞
- **[方法说明 · 数据与论文](https://kainblue100.github.io/morphgen-lung-3d/viewer/methodology.html)** — 原始数据示例、处理前后图、统计表、论文原图与质控
- **[乳腺癌多模态器官整合模型](https://kainblue100.github.io/morphgen-lung-3d/viewer/breast_organ.html)** — Duke MRI 全乳 + HT206B1 局部病理与 Visium + MDA 光片血管架构，三级场景与逐对象回查
- **[乳腺癌细胞级空间组学工作台](https://kainblue100.github.io/morphgen-lung-3d/viewer/breast.html)** — Xenium / CODEX / Visium、30 基因实测表达、单细胞回查与空间邻接
- **[乳腺癌方法、统计与证据边界](https://kainblue100.github.io/morphgen-lung-3d/viewer/breast_methodology.html#organ-integration)** — 四模态适配器、原始 SEG、坐标变换与跨标本限制
- [方法教程（路线 A 旧版）](https://kainblue100.github.io/morphgen-lung-3d/tutorial.html)
- [混合器官查看器源码与说明](docs/viewer/README.md)
- 姊妹项目：[breast3d-digital-twin](https://github.com/kainblue100/breast3d-digital-twin)（人乳腺癌 CODEX 58.8 万细胞查看器）

---

## 大脑器官：真实 ECoG + Universal Brain Model

`scripts/prepare_brain_assets.py` 在服务器完成 NEMAR 数据下载、官方预处理、冻结 Tiny 编码器推理、留一运行次 RidgeCV 解码、fsaverage 网格简化、PCA 和资产哈希。页面只读取 `docs/viewer/data/brain/` 中的静态产物。

- 实测数据：NEMAR `nm000405` v1.0.3，Merk et al.（2022），`sub-000`，6 个 ECoG 触点、4 个运行次，CC0。
- 模型：`facebook/universal-brain-tiny`，公开 v0.1 子集权重；完整 revision 记录在 manifest。当前只有 iEEG 完成真实推理，EEG／MEG／fMRI／fNIRS 仅展示官方输入规范和未运行状态。
- 解剖：MNE fsaverage 1.1 pial + aparc，是群体模板；触点保留 BIDS 坐标，没有为贴合表面而移动，独立地标 TRE 未验证。
- 论文边界：主榜 308M Large 尚未发布；论文 396,000 步和当前 Tiny 90,000 步严格区分。
- 使用边界：代码 MIT，权重 CC BY-NC 4.0；禁止用于个体诊断、监测或医疗决策。

---

## 可复用多模态器官整合管线

`scripts/viewer_pipeline/build_organ_integration.py` 将四类输入转换为同一套可审三维资产，不把不同供体静默拼成真实病人：

| 适配器 | 当前实例 | 处理与产物 | 证据边界 |
|---|---|---|---|
| DICOM SEG | Duke `Breast_MRI_001` | 按 `ReferencedSegmentNumber` 分为 160／92／21 帧；逐帧 IPP、IOP 和像素间距转患者坐标；全乳、纤维腺体、Mass 网格 | MRI 分割提供全乳外形；不是病理连续切片 |
| DeepSpatial H5AD | HT206B1 | 125,545 个重建细胞、12 类、12 基因预测表达；与既有几何逐行坐标差为 0 | 重建对象与预测表达，不是原始 UMI |
| Visium H5AD | HT206B1 四层 | 16,666 个 spots、`slice_id + source_row + spot_id`、12 基因 `uint16` 原始 UMI、对应 H&E 回查 | 实测 spots；0／10／20／30 µm 层距仍未独立核验 |
| 光片网格 | LeGO-3D `MDA_lung2` | 血管铸型经矩匹配仿射放入 MRI 纤维腺体区域，保存完整 4×4 正逆矩阵 | NSG 小鼠乳腺癌肺转移模型；跨标本架构，不是真实乳腺血管 |

全乳总览、HT206B1 局部病理和实测 Visium 是三个可切换场景。HT206B1 到 MRI Mass 只使用均匀缩放、旋转和平移，当前均匀尺度为 1.0；局部 Z 拉伸不回写源坐标。跨标本放置均标记为发明变换，独立地标 TRE 为“未验证”，不支持真实供血、组织剂量或疗效结论。

- 显示网格预算：Breast 54,318 面、FGT 39,354 面、Mass 5,828 面；原始 marching-cubes 网格另存，显示体素级别和最近顶点误差写入 manifest。
- 配置：`scripts/viewer_pipeline/organ_integration.ht206_mda_duke001.json`；网页资产：`docs/viewer/data/breast/integrated/`。
- 服务器构建：`python scripts/viewer_pipeline/build_organ_integration.py scripts/viewer_pipeline/organ_integration.ht206_mda_duke001.json`。
- 服务器数据与浏览器验收：`scripts/viewer_pipeline/validate_organ_integration.py`；检查网格、矩阵、基因语义、三级导航、真实点选、原片回查、显隐、剖切和多尺寸布局。

---

## 数据集清单

| 数据集 | 来源 / 编号 | 物种与模型 | 内容 | 在项目中的用途 | 局限（如实标注） |
|---|---|---|---|---|---|
| PanNuke | Gamper et al.（公开） | 人，19 器官 H&E | 细胞核分割 + 5 类分型 | 路线 A：HoverNet 提取 12,808 条细胞类型条件 | 2D 切片，无 Z 信息 |
| LeGO-3D `MDA_lung2` | S-BIAD2145（BioImage Archive） | NSG 免疫缺陷小鼠 + 人源 MDA-MB-231 **乳腺癌肺转移**模型 | 透明化全肺光片 4 通道体数据（L3: 439×324×262，xy=32.93µm z=2.92µm）：肺叶轮廓、转移灶 488/561nm、血管铸型 638nm | 路线 B 形态底座；ROI01 样板 | **不是人原发肺腺癌**；65535 饱和伪影需置零 |
| CODA 教程数据集 | Kiemen et al., Nat Methods 2022（JHU Wirtz Lab） | 小鼠正常肺 | 150 层连续切片三维重建：血管树、细支气管树、肺泡、癌灶标注（4×4×10µm） | 路线 B：变形嵌入的实测架构；留出切片插值验证；结构统计先验 | 与 MDA_lung2 是**不同个体**，拼合变形为发明 |
| 3LL ΔNRAS 空间 IMC | Cole et al., Science Advances 2024；Crick Figshare `5270621`，CC BY 4.0 | 免疫完整小鼠原位肺癌，MRTX1257／vehicle，7 天 | IMC 6 只鼠、12 ROI、282,837 个分割细胞；266,530 个已分类细胞进入统计 | 8 类免疫细胞实测终点驱动 890 个固定路径符号；原始空间图、ROI／小鼠／分组统计表 | 每组 3 只为独立动物终点，非同鼠纵向前后；3LL 统计与 MDA 显示位置跨标本；MRTX 无 PK／缩瘤 |
| GSE300613 | GEO（公开） | MDA-MB-231 异种移植瘤 | 10x Visium 空间转录组 2 片（S5 1170 / S7 1105 spots，20,092 基因） | 分子模块分数热图（缺氧/增殖/EMT/血管生成/髓系） | 与形态层同模型不同个体（跨样本整合） |
| GSE299393 | GEO（公开），配套 AAnet 论文 | 同上，原发瘤 + 肺/肝/淋巴结转移 | 10x scRNA-seq 131,062 细胞 | 13 个 Leiden 簇细胞状态命名；点击细胞的 49 基因表达图谱；药物模拟基线状态构成 | **仅比对 GRCh38** → 捕获细胞全部为人源肿瘤细胞，小鼠宿主细胞不可识别 |
| HT397B1 | HTAN（CODEX） | 人乳腺癌 | 588,479 细胞 CODEX 多重成像 | 姊妹项目坐标回溯机制验证 | 乳腺癌非肺；z 带与 manifest 不一致已修正 |
| CellTalkDB | ZJUFanLab（GitHub，人工整理） | 人 | 3,398 对配体-受体互作（1,799 对可用） | 簇间通讯活性 top30 | 简化启发式，无置换检验 |
| 小鼠通气生理常数 | 文献（潮气量 200µL、顺应性 0.1mL/cmH₂O、呼吸 180/min） | 小鼠 | 文献常数 | 通气/生物力学机制模块 | 文献值非实测 |

## 方法清单

| 方法 | 引用 / 出处 | 用途 | 关键产物 |
|---|---|---|---|
| HoverNet (TorchScript) | Graham et al., MedIA 2019 | PanNuke 细胞核分割与分型 → 条件向量 | 12,808 条件 |
| 条件 3D 扩散模型 + 80k 步微调 | 本项目实现 | 生成 128×256×256 H&E 体 | 生成体（REAL 判别分 0.907） |
| CellSqueeze3D (PSO) | Kong & Lu, Adv. Sci. 2024 (ADVS-13-e18706) | 细胞立体化分散排布 | 27,895 细胞（5 类） |
| 光密度驱动绘制 + 飞镖投掷间距 | 本项目实现 | 细胞密度对齐生成体 | 同上 |
| 3D 连通域 + marching cubes | scikit-image | 腺腔网格化 | 53 腺腔网格 |
| 空间殖民 + Murray 定律 | 本项目实现 | 程序化血管树（占位支架） | 4,171 节点 |
| CODA 管线复现 | Kiemen et al. 2022 | 连续切片 → 血管/气道/肺泡三维架构 | 150 层注册体 + 骨架 |
| 骨架路径追踪 | 本项目实现 | 血流动画路径 | 264 条连续血管路径 |
| 仿射变形嵌入（发明） | 本项目实现 | CODA 架构嵌入 MDA 肺叶 | 变形诚实度：CODA→MDA 表面 median 225.5µm，Hausdorff ≈1343µm |
| scanpy 模块评分 + Leiden 聚类 | scanpy 1.11 | scRNA 细胞状态注释（簇级区分度命名） | 13 簇：增殖×4、免疫信号×3、代谢×3、EMT×2、缺氧×1 |
| 留出切片插值验证 | 本项目实现 | 补层能力边界实测 | Dice：肺泡 0.35–0.39、血管 0.14–0.48（10µm 间距） |
| 双房室 PK + Emax PD | 参数见 `drug_model.json` 逐项来源 | 阿霉素／紫杉醇的默认关闭探索模型；不套用于 MRTX | 浓度曲线、负荷曲线、状态演变 |
| 小鼠级肺癌空间 IMC 统计 | Cole et al., Science Advances 2024；van Maldegem et al., Nat Commun 2021 | MRTX1257 后 8 类免疫细胞的实测终点驱动；DOX／PTX 明确无匹配肺癌空间数据 | 6 鼠／12 ROI、8 类、890 个固定路径符号、原始空间图与三级审计表 |
| 逐顶点血管距离（KD 树） | scipy | 药物递送梯度 exp(-d/150µm) | 3 个肿瘤网格的距离场 |
| 高斯预平滑 + Taubin + fast-simplification | trimesh | 肺叶实测网格真实感重建（30k 顶点，坐标轴对齐验证） | mda_lobe_silhouette_smooth |
| L-R 簇间互作启发式 | CellTalkDB + scanpy | 多细胞通讯模块 | lr_interactions.json（top pair LGALS1→ITGB1） |
| 模块化机制框架（10 模块·完成度可视化） | 参考"长生不老研究员"虚拟人体框架 | 机制总览面板：解剖/血流/通气/QSP/细胞命运/免疫/通讯/转运PK/给药验证/异质性 | mechanisms.json |

## 虚拟细胞药效预测（真实 LINCS 扰动签名）

查看器已将送药动画、药效探索与虚拟细胞表达合并为同一个“送药、药效与虚拟细胞”面板：唯一的药物选择器同时控制送药动画与表达签名，弹窗只展示当前药物的基因表达和联动依据，不再提供第二套药物选择。数据使用 **SigCom LINCS L1000 Level 5** 的真实药物扰动共识差异签名；三种条件均为 MDA-MB-231、24 h、0.74 µM、REP.B 系列，每个完整签名 12,327 个基因，页面展示增殖／凋亡／应激模块的 33 个基因。

| 药物 | 签名 ID | 是否接入体积模型 |
|---|---|---|
| 阿霉素 | `cce5472b-8de5-5653-ac04-ae6e41808b46` | 是，以签名响应分数调节探索性 Emax |
| 紫杉醇 | `e5ef4b5d-4f63-55a0-ba20-a43d6e93652c` | 是，以签名响应分数调节探索性 Emax |
| 吉西他滨 | `7fed96fb-6d0e-550c-997c-7abc14e720a4` | 否，缺少本项目 PK／组织暴露参数，仅展示表达 |

- 数值为源文件 **CD-coefficient**，参考零点 0 只是“无差异”的显示约定；不是 log₂FC、绝对 UMI、配对前后表达或同板 DMSO 绝对表达。log₂FC、baseMean、padj、处理／对照细胞数未随签名提供，页面明确标“未提供”。
- 响应分数是服务器脚本固定的启发式计算：归一化 CD 系数 → 增殖下降／凋亡／应激模块分数 → Emax 系数。它只借鉴 STATE 的“扰动 → 表达状态 → 表型响应”思想，**没有运行 STATE 或 Illumina CellularAI 权重**，也不是临床疗效或剂量预测。
- 三个源文件大小与源记录一致，但源记录 SHA-256 与实下载 SHA-256 均不一致；页面同时保留两种摘要并标注“未通过哈希核验”。对照样本 ID 与重复数未随签名提供。
- 构建：`scripts/build_virtual_cell_signatures.py`；数据：`docs/viewer/data/hybrid/dynamics/virtual_cell_signatures.json`；服务器浏览器验收：`scripts/validate_virtual_cell.py`。

## MRTX1257 给药后肺癌空间免疫（默认关闭）

- **真实数据来源**：Cole et al. 2024 的 3LL ΔNRAS 原位肺癌、免疫完整小鼠、MRTX1257／vehicle、7 天 IMC。公开数据含每组 3 只、共 6 只鼠，12 ROI、282,837 个分割细胞；266,530 个已分类细胞进入统计。**3 只 vehicle 与 3 只 MRTX 是独立动物终点，不是同一只鼠给药前后连续成像。**
- **统计单位**：先在每只小鼠内汇总 ROI，再计算每组 3 只鼠均值和样本 SD；不把 ROI 当生物学重复，不计算缺少有效面积依据的密度，不把源像素写成微米。
- **八类显示**：CD8、CD4、Treg、cDC1、其他 DC、巨噬细胞、中性粒细胞和 B 细胞，共 890 个固定路径符号。每类型独立归一化显示数量，不能跨类型比较；中间 0–168 h 为显示插值，不是新增实测点。
- **跨标本边界**：3LL 实测统计只驱动符号状态；路径顶点来自 MDA_lung2 已核验显示路径。MDA_lung2 为 NSG 宿主，无功能性 T／B／NK；位置不称为 3LL 原始空间坐标或该 NSG 标本的免疫实测。
- **药物边界**：MRTX 不生成 PK、组织剂量或缩瘤；DOX／PTX 显示无匹配肺癌空间数据，不复用 MRTX 曲线。旧乳腺癌／黑色素瘤外推驱动已移除。
- 构建：`scripts/viewer_pipeline/build_immune_response.py`；证据与三级审计表：`docs/viewer/data/hybrid/dynamics/`；原始空间图构建：`scripts/viewer_pipeline/build_lung_imc_methodology.py`；服务器验收：`scripts/viewer_pipeline/validate_immune_response.py`，报告位于服务器 `runs/drug_demo_preview/acceptance_immune_response/report.json`。

## 肿瘤三维空间连接性（CODA 实测连续切片）

查看器右侧面板最下方新增“肿瘤三维空间连接性”入口。功能参考 Storrs et al., *Cancer Discovery* 2026 图 3B 的分析思想——**二维上分离的区域，沿 Z 方向可属于同一三维连通结构**；仅借鉴概念和方法，没有复用论文图片像素、乳腺癌／前列腺几何或 DCIS／MI／IDC 分期。论文 DOI：`10.1158/2159-8290.CD-26-0012`。

- **真实数据来源**：项目现有 CODA 小鼠肺 150 层连续切片分类体数据，class 4 = cancer，原始体素 `4 × 4 × 10 µm`。全肺共 141,801 个 cancer 分类体素，按三维 26 邻域得到 4,325 个分量；分类标签不等于病理确认的人原发肺腺癌。
- **可交互示例**：选中分量 `#3886`，含 4,429 个实测分类体素，覆盖 z=59–71 的 13 个实测断面（Z 跨度 120 µm）；10 层含多个二维岛，z=66 最多有 4 个二维岛，最大岛质心距离 102.6 µm。跨层图含 30 个岛节点、34 条实际接触边，整体为 1 个连通分量。
- **交互与产物**：旋转三维网格、切换／播放实测 Z 层、定位最多分离岛、点击二维岛读取体素数与物理质心、切换跨层质心连线、下载全部三维分量 CSV，并提供静态实测图回退。
- **计算边界**：单层岛使用 8 邻域；跨层边只在相邻实测层的体素按 26 邻域接触时建立。不插补缺层、不做 MDA 变形、不跨标本配准。显示网格仅 XY 4 倍 max-pool 到 `16 × 16 × 10 µm`；统计仍用原始体素。网格和质心连线是派生示意，不称为导管、血管、细胞迁移路径或克隆来源。
- **复现与验收**：服务器构建 `scripts/viewer_pipeline/build_tumor_connectivity.py`；浏览器验收 `scripts/viewer_pipeline/validate_tumor_connectivity.py`；数据位于 `docs/viewer/data/coda/connectivity/`；报告位于服务器 `runs/drug_demo_preview/acceptance_tumor_connectivity/report.json`。

## 定量质控摘要

- 生成体判别验证：REAL 0.907 / XY 0.003 / XZ 0.060 / YZ 0.051（XY 各向同性良好，Z 方向仍弱）
- ROI01 样板：留出层重叠率 0.9996；骨架断点 1、分叉 113；肿瘤边缘→实测血管中位 57.2µm vs 核心 66.0µm
- 坐标回溯验收：210 个留出点 XYZ 偏差 0；独立几何误差无跨通道共视地标 → **标注 unverified，不报 0µm**
- CODA 结构统计：血管直径 median 12.8µm、细支气管 14.3µm、分支点 21,287、肺泡密度 85.4%±8.6%
- 缺氧–血管生成 spot 相关 r = -0.038 / 0.122（**弱，如实报告**）

## 声明（务必阅读）

- 路线 A 组织为**生成模型产物**，不对应任何真实病人样本；血管树为程序化占位支架。
- 路线 B 混合器官为**合成拼合体**，不代表任何真实动物；跨标本变形为发明，不代表真实解剖关系。
- MDA_lung2 的 NSG 宿主无功能性 T/B/NK；本标本不模拟适应性免疫实测过程。MRTX 可选免疫层由独立的 3LL 免疫完整小鼠终点驱动，并默认关闭；3LL 统计与 MDA 显示位置属于跨标本映射。MRTX 无 PK／缩瘤，DOX／PTX 的探索性 PK/PD 为文献典型值，**未在本模型实测**。
- 校准所需补采的真实数据清单：[`viewer/data/hybrid/dynamics/drug_model.json`](docs/viewer/data/hybrid/dynamics/drug_model.json) 的 `data_gaps_for_real_calibration` 字段，以及方法页 9.2 的肺癌 IMC 数据缺口。

## 仓库结构

```
configs/                 路线 A 训练/生成配置
results/                 路线 A 定量报告、QC 图、训练日志
docs/index.html          项目根首页：即时进入数字人体导航
docs/route-a.html        路线 A 查看器（旧根页已保留）
docs/tutorial.html       路线 A 方法教程
docs/viewer/             路线 B 混合器官查看器、方法页与全部数据
scripts/viewer_pipeline/ 路线 B 服务器端构建与验收脚本（可复现）
```

## 参考文献

- Gamper et al., *PanNuke* (MICCAI 2019) · Graham et al., *HoverNet* (MedIA 2019)
- Kiemen et al., *CODA* (Nat. Methods 2022), Wirtz Lab, JHU
- Kong & Lu, *CellSqueeze3D* (Adv. Sci., ADVS-13-e18706)
- LeGO-3D / S-BIAD2145（BioImage Archive 透明化肺成像）
- van Maldegem et al., *Nature Communications* 2021，DOI `10.1038/s41467-021-26214-x`
- Cole et al., *Spatial multiplex analysis of lung cancer reveals that regulatory T cells attenuate KRAS-G12C inhibitor–induced immune responses*（Science Advances 2024），DOI `10.1126/sciadv.adl6464`；数据 Crick Figshare `5270621`
- AAnet（GSE299393/GSE300613 配套论文：单细胞 archetype 分析）
- 阿霉素 MDA-MB-231 异种移植 PK/PD：PMC11683345（2.5 mg/kg i.p., IC50 0.42µM）等
