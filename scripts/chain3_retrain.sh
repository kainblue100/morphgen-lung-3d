#!/bin/bash
# Retry chain: fine-tune -> zstack -> export -> validate -> render -> git sync.
set -u
M=/mnt/storage/bzhang/morphgen
P=/home/bzhang/miniforge3/envs/morphgen/bin/python
L=$M/runs/train_hn2.log
cd $M

GPU=$(nvidia-smi --query-gpu=index,memory.free --format=csv,noheader,nounits | sort -t, -k2 -nr | head -1 | cut -d, -f1)
echo "chain3 on GPU $GPU $(date)" >> $L
export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:128

PYTHONPATH=src CUDA_VISIBLE_DEVICES=$GPU $P -m morphgen.train_diffusion \
  --config configs/base_hn.yaml --resume runs/diffusion/final.pt >> $L 2>&1 \
  || { echo TRAIN_FAIL >> $L; exit 1; }
echo TRAIN_DONE >> $L

PYTHONPATH=src CUDA_VISIBLE_DEVICES=$GPU $P -m morphgen.gen_zstack \
  --config configs/base_hn.yaml --weights ema >> $L 2>&1 \
  || { echo ZSTACK_FAIL >> $L; exit 1; }

$P scripts/export3d_hi.py runs/zstack_hn/volume3d.pt runs/zstack_hn >> $L 2>&1 \
  || { echo EXPORT_FAIL >> $L; exit 1; }
echo EXPORT_DONE >> $L

PYTHONPATH=src CUDA_VISIBLE_DEVICES=$GPU $P -m morphgen.validate3d \
  --config configs/base_hn.yaml --volume runs/zstack_hn/volume3d.pt \
  --out runs/zstack_hn/validate_hn.json >> $L 2>&1 \
  || { echo VALIDATE_FAIL >> $L; exit 1; }

[ -f scripts/render3d_hn.py ] || sed 's|zstack_hi|zstack_hn|g' scripts/render3d_hi.py > scripts/render3d_hn.py
CUDA_VISIBLE_DEVICES=$GPU $P scripts/render3d_hn.py >> $L 2>&1 \
  || echo RENDER_FAIL >> $L

bash scripts/sync_results.sh morphgen \
  "results: PanNuke fine-tune 80k zstack + validation report" >> $L 2>&1

echo CHAIN3_DONE >> $L
