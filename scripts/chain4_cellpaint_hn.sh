#!/bin/bash
# Wait for CHAIN3_DONE (80k fine-tune + zstack) -> cell maps -> cell paint -> git sync.
M=/mnt/storage/bzhang/morphgen
P=/home/bzhang/miniforge3/envs/morphgen/bin/python
L=$M/runs/cellpaint_hn.log
cd $M

while ! grep -q CHAIN3_DONE $M/runs/train_hn2.log 2>/dev/null; do sleep 300; done

GPU=$(nvidia-smi --query-gpu=index,memory.free --format=csv,noheader,nounits | sort -t, -k2 -nr | head -1 | cut -d, -f1)
echo "chain4 on GPU $GPU $(date)" >> $L

CUDA_VISIBLE_DEVICES=$GPU PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:128 \
  $P scripts/cellmaps_zstack.py runs/zstack_hn/volume3d.pt runs/zstack_hn/cellmaps >> $L 2>&1 \
  || { echo CELLMAPS_FAIL >> $L; exit 1; }

$P scripts/cellpaint3d.py runs/zstack_hn/volume3d.pt runs/zstack_hn/cellmaps.npz \
  runs/zstack_hn/volume3d_cells runs/zstack_hn/cells3d_paint >> $L 2>&1 \
  || { echo PAINT_FAIL >> $L; exit 1; }

cp runs/zstack_hn/cells3d_paint.json runs/zstack_hn/volume3d_cells_qc_z*.png results/ 2>/dev/null
bash scripts/sync_results.sh morphgen \
  "cells: PanNuke-guided cell-level 3D volume from 80k model" >> $L 2>&1

echo CHAIN4_DONE >> $L
