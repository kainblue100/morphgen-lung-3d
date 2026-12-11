# MorphGen 3D — 细胞级虚拟肺肿瘤组织：从生成模型到真实数据数字孪生

本项目沿两条互补路线构建可交互的三维肺肿瘤组织：

- **路线 A（生成路线）**：以**学习到的组织模式**为种子（而非真实切片），用条件 3D 扩散模型生成 128 层肺癌组织体积，自下而上重建 27,895 个五类细胞、53 个腺腔与程序化血管树。
- **路线 B（真实数据路线）**：整合光片透明化成像、连续切片三维重建（CODA）、空间转录组（Visium）与单细胞转录组（scRNA-seq），构建带分子层与动态模拟的**合成混合器官**，所有元素按 实测 / 实测架构·变形合成 / 推断 / 文献常数 分级标注。

## 🔗 快速入口

- ### 🫁 [混合器官 3D 查看器（点击直接打开）](https://kainblue100.github.io/morphgen-lung-3d/viewer/)
  实测光片形态 + CODA 血管/气道架构 + 血流与呼吸动态 + 单细胞面板 + 药物模拟（路线 B）
- **[3D 结果查看器](https://kainblue100.github.io/morphgen-lung-3d/)** — 路线 A 生成组织
- **[方法说明 · 数据与论文](https://kainblue100.github.io/morphgen-lung-3d/viewer/methodology.html)** — 九个步骤、原始数据示例、处理前后图、统计表、论文原图与质控
- [方法教程（路线 A 旧版）](https://kainblue100.github.io/morphgen-lung-3d/tutorial.html)
- [混合器官查看器源码与说明](docs/viewer/README.md)
- 姊妹项目：[breast3d-digital-twin](https://github.com/kainblue100/breast3d-digital-twin)（人乳腺癌 CODEX 58.8 万细胞查看器）

---

## 数据集清单

| 数据集 | 来源 / 编号 | 物种与模型 | 内容 | 在项目中的用途 | 局限（如实标注） |
|---|---|---|---|---|---|
| PanNuke | Gamper et al.（公开） | 人，19 器官 H&E | 细胞核分割 + 5 类分型 | 路线 A：HoverNet 提取 12,808 条细胞类型条件 | 2D 切片，无 Z 信息 |
| LeGO-3D `MDA_lung2` | S-BIAD2145（BioImage Archive） | NSG 免疫缺陷小鼠 + 人源 MDA-MB-231 **乳腺癌肺转移**模型 | 透明化全肺光片 4 通道体数据（L3: 439×324×262，xy=32.93µm z=2.92µm）：肺叶轮廓、转移灶 488/561nm、血管铸型 638nm | 路线 B 形态底座；ROI01 样板 | **不是人原发肺腺癌**；65535 饱和伪影需置零 |
| CODA 教程数据集 | Kiemen et al., Nat Methods 2022（JHU Wirtz Lab） | 小鼠正常肺 | 150 层连续切片三维重建：血管树、细支气管树、肺泡、癌灶标注（4×4×10µm） | 路线 B：变形嵌入的实测架构；留出切片插值验证；结构统计先验 | 与 MDA_lung2 是**不同个体**，拼合变形为发明 |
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
| 双房室 PK + Emax PD | 参数见 `drug_model.json` 逐项来源 | 药物模拟（阿霉素/紫杉醇） | 浓度曲线、负荷曲线、状态演变 |
| 分类型免疫文献外推 | Alizadeh 2014；Zhao 2024；Mattarollo 2011 | DOX 后 MDSC／DC／CD8 的独立时序与激活动画；PTX 显示单药证据缺口 | 720 个 ROI 固定路径符号、实测终点表、证据 JSON |
| 逐顶点血管距离（KD 树） | scipy | 药物递送梯度 exp(-d/150µm) | 3 个肿瘤网格的距离场 |
| 高斯预平滑 + Taubin + fast-simplification | trimesh | 肺叶实测网格真实感重建（30k 顶点，坐标轴对齐验证） | mda_lobe_silhouette_smooth |
| L-R 簇间互作启发式 | CellTalkDB + scanpy | 多细胞通讯模块 | lr_interactions.json（top pair LGALS1→ITGB1） |
| 模块化机制框架（10 模块·完成度可视化） | 参考"长生不老研究员"虚拟人体框架 | 机制总览面板：解剖/血流/通气/QSP/细胞命运/免疫/通讯/转运PK/给药验证/异质性 | mechanisms.json |

## 虚拟细胞药效预测（真实 LINCS 扰动签名）

查看器的“虚拟细胞药效预测”独立视窗使用 **SigCom LINCS L1000 Level 5** 的真实药物扰动共识差异签名；三种条件均为 MDA-MB-231、24 h、0.74 µM、REP.B 系列，每个完整签名 12,327 个基因，页面展示增殖／凋亡／应激模块的 33 个基因。

| 药物 | 签名 ID | 是否接入体积模型 |
|---|---|---|
| 阿霉素 | `cce5472b-8de5-5653-ac04-ae6e41808b46` | 是，以签名响应分数调节探索性 Emax |
| 紫杉醇 | `e5ef4b5d-4f63-55a0-ba20-a43d6e93652c` | 是，以签名响应分数调节探索性 Emax |
| 吉西他滨 | `7fed96fb-6d0e-550c-997c-7abc14e720a4` | 否，缺少本项目 PK／组织暴露参数，仅展示表达 |

- 数值为源文件 **CD-coefficient**，参考零点 0 只是“无差异”的显示约定；不是 log₂FC、绝对 UMI、配对前后表达或同板 DMSO 绝对表达。log₂FC、baseMean、padj、处理／对照细胞数未随签名提供，页面明确标“未提供”。
- 响应分数是服务器脚本固定的启发式计算：归一化 CD 系数 → 增殖下降／凋亡／应激模块分数 → Emax 系数。它只借鉴 STATE 的“扰动 → 表达状态 → 表型响应”思想，**没有运行 STATE 或 Illumina CellularAI 权重**，也不是临床疗效或剂量预测。
- 三个源文件大小与源记录一致，但源记录 SHA-256 与实下载 SHA-256 均不一致；页面同时保留两种摘要并标注“未通过哈希核验”。对照样本 ID 与重复数未随签名提供。
- 构建：`scripts/build_virtual_cell_signatures.py`；数据：`docs/viewer/data/hybrid/dynamics/virtual_cell_signatures.json`；服务器浏览器验收：`scripts/validate_virtual_cell.py`。

## 给药后免疫文献外推（默认关闭）

- **阿霉素**：MDSC 依据 Alizadeh et al. 2014 的 4T1 乳腺癌时序呈现减少后部分恢复；DC 与 CD8 依据该文及 Zhao et al. 2024 的实测终点分别呈现延迟进入和激活。Mattarollo et al. 2011 提供乳腺癌 CD8／IFNγ 机制支持。
- **紫杉醇**：缺少匹配的单药同模型时间序列，不生成免疫曲线。PTX＋GM-CSF 疫苗或 PTX＋巨噬细胞干预的联合治疗证据没有被冒充为单药效应。
- 动画有 720 个固定种子显示符号，路径顶点全部来自 MDA_lung2 同标本已核验的血管与目标病灶掩膜路径；不跨标本撒点。文献比例、动画显示索引和局部位置映射分别保存，插值不称为新增测量点。
- **MDA_lung2 为 NSG 宿主**，无功能性 T／B／NK；这一层是免疫完整宿主的跨模型外推，不是当前标本实测免疫或临床预测。
- 构建：`scripts/viewer_pipeline/build_immune_response.py`；证据：`docs/viewer/data/hybrid/dynamics/immune_response_evidence.json`；服务器验收：`scripts/viewer_pipeline/validate_immune_response.py`，报告位于服务器 `runs/drug_demo_preview/acceptance_immune_response/report.json`。

## 定量质控摘要

- 生成体判别验证：REAL 0.907 / XY 0.003 / XZ 0.060 / YZ 0.051（XY 各向同性良好，Z 方向仍弱）
- ROI01 样板：留出层重叠率 0.9996；骨架断点 1、分叉 113；肿瘤边缘→实测血管中位 57.2µm vs 核心 66.0µm
- 坐标回溯验收：210 个留出点 XYZ 偏差 0；独立几何误差无跨通道共视地标 → **标注 unverified，不报 0µm**
- CODA 结构统计：血管直径 median 12.8µm、细支气管 14.3µm、分支点 21,287、肺泡密度 85.4%±8.6%
- 缺氧–血管生成 spot 相关 r = -0.038 / 0.122（**弱，如实报告**）

## 声明（务必阅读）

- 路线 A 组织为**生成模型产物**，不对应任何真实病人样本；血管树为程序化占位支架。
- 路线 B 混合器官为**合成拼合体**，不代表任何真实动物；跨标本变形为发明，不代表真实解剖关系。
- NSG 宿主无功能性 T/B/NK；本标本不模拟适应性免疫实测过程。可选的 MDSC／DC／CD8 层为外部文献外推并默认关闭；药物 PK/PD 为文献典型值，**未在本模型实测**。
- 校准所需补采的真实数据清单：[`viewer/data/hybrid/dynamics/drug_model.json`](docs/viewer/data/hybrid/dynamics/drug_model.json) 的 `data_gaps_for_real_calibration` 字段。

## 仓库结构

```
configs/                 路线 A 训练/生成配置
results/                 路线 A 定量报告、QC 图、训练日志
docs/                    GitHub Pages 站点（路线 A 查看器 + 教程）
docs/viewer/             路线 B 混合器官查看器（hybrid.html + 全部数据，Pages 在线可开）
scripts/viewer_pipeline/ 路线 B 服务器端构建脚本（可复现）
```

## 参考文献

- Gamper et al., *PanNuke* (MICCAI 2019) · Graham et al., *HoverNet* (MedIA 2019)
- Kiemen et al., *CODA* (Nat. Methods 2022), Wirtz Lab, JHU
- Kong & Lu, *CellSqueeze3D* (Adv. Sci., ADVS-13-e18706)
- LeGO-3D / S-BIAD2145（BioImage Archive 透明化肺成像）
- AAnet（GSE299393/GSE300613 配套论文：单细胞 archetype 分析）
- 阿霉素 MDA-MB-231 异种移植 PK/PD：PMC11683345（2.5 mg/kg i.p., IC50 0.42µM）等
