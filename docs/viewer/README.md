# 混合器官查看器（Hybrid Organ Viewer）

本目录是一个自包含的 Three.js 交互查看器，展示 **合成混合器官**：MDA_lung2 光片实测标本（NSG 小鼠 + 人源 MDA-MB-231 乳腺癌肺转移模型）为形态底座，CODA 小鼠肺连续切片实测架构（血管树/细支气管树/癌灶）经**发明的仿射变形**嵌入。页面内所有元素按 实测 / 实测架构·变形合成 / 推断 / 文献常数 分级标注。

## 打开方式

**在线打开**（GitHub Pages）：<https://kainblue100.github.io/morphgen-lung-3d/viewer/hybrid.html>

**方法说明、原始数据示例、统计表与论文原图**：<https://kainblue100.github.io/morphgen-lung-3d/viewer/methodology.html>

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
| 药物模拟 | 阿霉素/紫杉醇 PK/PD：浓度曲线、肿瘤负荷 vs 对照、状态构成演变、按血管距离的递送梯度着色 | PK/PD 参数为文献值（见 drug_model.json 逐项来源）；状态敏感性为定性假设 |
| 给药后免疫外推 | DOX 到达后 MDSC 减少／部分恢复、DC 延迟进入／CD86 激活、CD8 更晚进入／细胞毒性功能锚点；与药效滑块、暂停和重播联动；PTX 显示证据缺口 | Alizadeh 2014（4T1 乳腺癌）、Zhao 2024（B16F1 跨癌种）、Mattarollo 2011；720 个固定种子符号只沿 MDA ROI 已核验路径移动；非 NSG 实测，默认关闭 |
| 虚拟细胞表达视窗 | 阿霉素、紫杉醇、吉西他滨的 MDA-MB-231／24 h／0.74 µM 签名；33 个功能基因热图、CD 系数、Δ、筛选与 CSV 导出；前两种药的响应分数调节探索性 Emax | SigCom LINCS L1000 Level 5 真实扰动签名；吉西他滨无 PK／组织暴露参数，仅展示表达。CD 系数不是 log₂FC 或绝对表达；未运行 STATE／CellularAI；跨体外实验到组织与患者的迁移未验证 |

## 机制模块（参考"模块化机制建模"框架）

查看器内置 **虚拟肺机制总览**：10 个机制模块卡片，各带完成度条与 实测/推断/文献/缺失 徽章——解剖结构、血流动力学、通气/生物力学、分子机制(QSP)、细胞命运、免疫炎症、多细胞通讯(CellTalkDB L-R)、转运/PK、给药模拟与验证、个体异质性（4 只小鼠簇状态构成）。每个模块列出数据依据与缺口。

## 渲染与网格处理

- 肺叶实测 marching-cubes 网格经**高斯预平滑（各向异性 σ）+ Taubin 平滑 + fast-simplification**重建（服务器 `smooth_mesh.py`，30,001 顶点 / 59,998 面，坐标轴与包围盒与原网格对齐验证）；血管铸型不平滑（实测显示会失真）
- ACES 色调映射 + RoomEnvironment 环境反射 + MeshPhysicalMaterial（clearcoat 组织质感）；肺叶表面 ±12µm 正弦微起伏（显示用，非实测结构）

## 诚实声明（重要）

- **这是合成混合器官，不代表任何真实动物。** 跨标本拼合的变形是发明的，变形误差在页面"变形诚实度"面板量化（CODA→MDA 表面 median 225.5µm）。
- GSE299393 单细胞数据仅比对到人基因组（GRCh38），**捕获细胞全部为人源肿瘤细胞**；小鼠宿主细胞不可识别（需原始 FASTQ 重比对混合参考基因组）。
- 药物模拟 PK 为小鼠文献典型值，**未在本模型实测**；用于校准所需采集的真实数据清单见 `data/hybrid/dynamics/drug_model.json` 的 `data_gaps_for_real_calibration`。
- 缺氧-血管生成 spot 相关性实测 r = -0.038 / 0.122（弱），页面如实报告。
- 宿主为 NSG 重度免疫缺陷小鼠，无功能性 T／B／NK。可选三类型免疫层是其他免疫完整模型的文献外推，默认关闭；显示插值不是实测时间序列，局部路径不证明真实免疫招募或供血。
- 免疫证据与构建记录：`data/hybrid/dynamics/immune_response_evidence.json`、`immune_response_build_log.json`；服务器浏览器报告：`/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/acceptance_immune_response/report.json`。

## 服务器端产物溯源

- 构建脚本：仓库 `scripts/viewer_pipeline/`（服务器 `/mnt/storage/bzhang/morphgen/scripts/`：`hybrid_organ.py`、`spatial_dyn.py`、`scrna_annotate.py`、`scrna_cluster_labels.py`、`drug_dist.py`、`drug_model.py`、`build_immune_response.py`）
- 产物：`/mnt/storage/bzhang/morphgen/runs/hybrid_web/`（+`dynamics/`）；当前送药与免疫预览产物位于 `/mnt/storage/bzhang/morphgen/runs/drug_demo_preview/`。
