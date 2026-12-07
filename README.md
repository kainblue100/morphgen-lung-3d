# MorphGen 3D — 细胞级虚拟肺癌组织生成

以**学习到的组织模式**为种子（而非真实切片），用条件 3D 扩散模型生成
128 层肺癌组织体积，再自下而上重建出 **27,895 个五类细胞**、
**53 个腺体/气道腔**和一棵**程序化血管树**，全部可在浏览器中交互查看。

## 🔗 快速入口

- **[3D 结果查看器（GitHub Pages）](https://kainblue100.github.io/morphgen-lung-3d/)**
- [方法教程（逐步讲解）](https://kainblue100.github.io/morphgen-lung-3d/tutorial.html)
- 姊妹项目（真实数据路线）：[breast3d-digital-twin](https://github.com/kainblue100/breast3d-digital-twin)

## 管线一览

| 步骤 | 方法 | 产物 |
|---|---|---|
| 1. 条件提取 | PanNuke + HoverNet (TorchScript) | 12,808 条细胞类型条件 |
| 2. 3D 生成 | 条件扩散模型，80k 步微调 | 128×256×256 H&E 体 |
| 3. 定量验证 | validate3d 判别器打分 | REAL 0.907 / XY 0.003 / XZ 0.060 / YZ 0.051 |
| 4. 细胞化 | 光密度驱动绘制 + 飞镖投掷间距 + CellSqueeze3D (PSO) | 27,895 细胞（5 类） |
| 5. 管道结构 | 腺腔 3D 连通域 + marching cubes；空间殖民血管树 + Murray 定律 | 53 腺腔网格 + 4,171 节点血管树 |
| 6. 可视化 | three.js raymarch + 实例化细胞 + 实体网格 | 本 Pages 站点 |

## 仓库结构

```
configs/            训练/生成配置
results/            定量报告、QC 图、细胞与网格元数据、训练日志
docs/               GitHub Pages 站点（查看器 + 教程 + 数据）
```

主要管线脚本（服务器端运行环境）见 `results/` 中各阶段日志与产物；
网页端数据为轻量版（体数据 256³ gzip，按需加载）。

## 声明

- 该组织模块为**生成模型产物**，不对应任何真实病人样本；
- 血管树为程序化占位支架（体积分辨率不足以分割真实血管网），
  腺腔网格为数据驱动分割结果。

## 参考

- Gamper et al., *PanNuke*; Graham et al., *HoverNet* (MedIA 2019)
- Kong & Lu, *CellSqueeze3D* (Adv. Sci. ADVS-13-e18706)
- Kiemen et al., *CODA* (Nat. Methods 2022), Wirtz Lab, JHU
