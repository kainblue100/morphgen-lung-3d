# MorphGen 3D：从学习到的模式到细胞级虚拟肺癌组织

> 本教程完整介绍 MorphGen 3D 管线的每一步：如何以**学习到的模式**（而非真实切片）为种子，
> 生成一个 128 层、256×256 µm、含 27,895 个五类细胞、带血管与腺体结构的虚拟肺癌组织模块。
>
> [▶ 打开 3D 结果查看器](https://kainblue100.github.io/morphgen-lung-3d/index.html?v=vessel1) · [Annotile 组织模式](https://kainblue100.github.io/annotile/) · [Annotile 三维小块](https://kainblue100.github.io/annotile/volume.html)

---

## 0. 总体思路

传统数字病理 3D 重建依赖真实连续切片（如 Wirtz 实验室的 CODA），采集成本高、周期长。
MorphGen 的问题是：**能否用生成模型"凭空"造出一个细胞级、统计上可信的 3D 组织模块？**

```
PanNuke 真实切片 ──HoverNet──▶ 细胞类型条件（12,808 条）
                                    │
                                    ▼
                    3D 扩散模型（80k 步条件微调）
                                    │
                                    ▼
              128 层 z-stack 组织体（256×256 px / 层）
                                    │
            ┌───────────────────────┼────────────────────────┐
            ▼                       ▼                        ▼
     细胞化管线               腺腔分割                   程序化血管树
  (细胞图→绘制→立体化)      (3D连通域→marching cubes)   (空间殖民+Murray定律)
            │                       │                        │
            └───────────────────────┼────────────────────────┘
                                    ▼
                     three.js 交互式 3D 查看器（本站点）
```

---

## 1. 条件提取：PanNuke + HoverNet

- **PanNuke**（Gamper et al.）是一个泛癌种细胞核分割数据集，含 19 种组织、
  5 类细胞核标注（肿瘤、上皮、炎症、结缔组织、坏死）。
- 我们用 TorchScript 版 **HoverNet**（Graham et al.）对切片做推理，
  从 `np_map`（核概率）与 `tp_map`（类型图）中提取了 **12,808 条细胞类型条件**，
  作为扩散模型的条件输入。

## 2. 3D 扩散模型与 80k 步微调

- 种子不是任何一张真实切片，而是模型从 PanNuke 分布中**学习到的组织模式**。
- 基础模型先预训练，再在肺鳞癌/肿瘤相关数据上做 **80,000 步**条件微调
  （训练日志见 `results/train_hn2.log`）。
- 生成参数：层内分辨率 256×256 px（约 1 µm/px），共 128 层，层距约 2 µm。

## 3. z-stack 生成与定量验证

生成 128 层连续切片后，用自研 validate3d 模块做定量验证
（对每层切片与真实分布在四个维度上做判别器打分）：

| 指标 | 含义 | 基础模型 | 80k 微调后 |
|---|---|---|---|
| REAL | 整体真实感（越高越好） | 0.918 | 0.907 |
| XY | 层内保真误差（越低越好） | 0.019 | **0.003** |
| XZ | 层间一致性误差 | 0.057 | 0.060 |
| YZ | 层间一致性误差 | 0.043 | 0.051 |

微调使层内保真度提升约 **6 倍**，层间一致性基本持平。

| XY 切面 | XZ 纵切 | YZ 纵切 |
|---|---|---|
| ![xy](figures/val_xy.png) | ![xz](figures/val_xz.png) | ![yz](figures/val_yz.png) |

3D 体旋转预览：

![rotation](figures/volume3d_rotation_hi.gif)

## 4. 细胞化：从纹理到一个个细胞

分三步把"组织纹理"变成"细胞实体"：

1. **细胞图提取**（`cellmaps_zstack.py`）：对每层 256×256 切片跑 HoverNet，
   得到核概率图 np_map 与类型图 tp_map。
2. **程序化细胞绘制**（`cellpaint3d.py`）：
   - 密度驱动 = 切片自身的**苏木精光密度**（颜色反卷积），间质区设密度下限 0.06；
   - 细胞类型 = 局部 HoverNet 类型 argmax + 全局/间质先验；
   - **飞镖投掷**最小间距约束：两核中心距 < (r_i+r_j)×0.92 即拒绝，
     保证细胞近乎相切但不重叠——既像组织又可分辨；
   - 细胞核为跨 1–4 层的椭球体（Z 方向连续）。
3. **CellSqueeze3D 立体化**（`cellsqueeze3d.py`，复现 Kong & Lu 的方法）：
   粒子群优化（PSO，28 粒子 × 80 迭代）调整每个细胞的 z 偏移（±4 层）与胞体半径
   （核质比 1.5–2.5），罚函数 λR=5e4 / λZ=1e4 / λO=1e6，KD-Tree 邻域分块计算。

最终得到 **27,895 个细胞**：肿瘤 17,945 / 炎症 3,261 / 上皮 2,852 / 结缔组织 2,672 / 坏死 1,165。

| z=16 | z=64 | z=112 |
|---|---|---|
| ![z16](figures/volume3d_cells_qc_z16.png) | ![z64](figures/volume3d_cells_qc_z64.png) | ![z112](figures/volume3d_cells_qc_z112.png) |

## 5. 管道结构：腺腔与血管

- **腺体/气道（数据驱动）**：在 H&E 体数据中提取"亮且低饱和"的白色内腔，
  取不接触体积边界的 3D 连通域（排除玻片背景），共发现 **53 个腺腔**，
  用 marching cubes 重建为光滑表面网格（约 60k 三角面）。
- **血管（程序化支架）**：⚠️ 当前体积分辨率不足以分割真实血管网，
  故用**空间殖民算法**程序化生长血管树作为占位支架：
  2 个根节点、4,171 个节点，半径按 **Murray 定律**（r³ = r₁³ + r₂³）从末梢 1.7 px
  渐变到主干 9 px，输出锥形管道网格（63k 面）。
  将来接入 CD31 等血管染色数据后可替换为数据驱动版本。

| 腺腔分割 QC | 血管树投影 |
|---|---|
| ![ducts](figures/mesh_qc.png) | ![tree](figures/mesh_tree_qc.png) |

## 6. 可视化

查看器（[打开](https://kainblue100.github.io/morphgen-lung-3d/index.html?v=vessel1) · [Annotile 结果](https://kainblue100.github.io/annotile/)）基于 three.js：

- H&E 体数据：raymarch 体渲染（伊红→苏木精调色板 + 密度梯度光照），按需加载；
- 细胞：双层 InstancedMesh（实心核 + 半透明胞质晕影），五型可开关；
- 管道：MeshPhysicalMaterial 实体网格（血管带自发光强调）；
- 交互：Z 剖切滑块、胞质透明度、自动旋转。

## 7. 局限与下一步

1. **血管为程序化占位**，非真实数据；需 CD31/血管染色或更高分辨率生成。
2. 层间一致性（XZ/YZ ≈ 0.05–0.06）仍有提升空间，可引入 3D 感知微调。
3. 体积仅 256×256×256 µm 级；向 cm 级扩展需要分层生成或 out-core 渲染。
4. 乳腺癌数字孪生姊妹项目（[breast3d-digital-twin](https://github.com/kainblue100/breast3d-digital-twin)）
   正在用真实 Xenium/Visium 连续切片（VALIS 配准）走另一条数据驱动路线。

## 参考

- Gamper et al. *PanNuke Dataset* · Graham et al. *HoverNet* (MedIA 2019)
- Kong & Lu. *CellSqueeze3D* (Adv. Sci., ADVS-13-e18706)
- Kiemen et al. *CODA* (Nat. Methods 2022) —— Wirtz Lab, Johns Hopkins
