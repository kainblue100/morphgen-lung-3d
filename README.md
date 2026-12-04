# MorphGen — 从2D形态学模式到3D组织合成

对应方法图的完整实现，四个阶段：

1. **Stage 1 `extract_patches.py`** — 从 TCGA SVS 全切片提取 2D 组织 patch（Otsu 组织掩码 + 颜色/模糊过滤）。
2. **Stage 2 `cell_maps.py`** — 细胞类型感知表征：Hover-Net（PanNuke 5 类）或苏木精反卷积回退，输出核密度图 + 类型比例向量。
3. **Stage 3 `train_diffusion.py` / `sample.py`** — 条件扩散模型学习 2D 形态学模式（条件 = 密度图 + 类型向量），生成虚拟 2D 切片。
4. **Stage 4 `train_judge.py`** — 机器评审：条件判别器给 (图像, 条件) 一致性打分。
5. **Stage 5 `gen_zstack.py`** — 以**学习到的条件分布采样为种子**（非真实切片），沿 Z 轴 SDEdit 式逐层生成，堆叠成 3D 体。
6. **Stage 6 `validate3d.py`** — XY/XZ/YZ 正交切面用机器评审打分，输出通过率与拼图可视化。

入口脚本见 `scripts/`，配置见 `configs/base.yaml`。
