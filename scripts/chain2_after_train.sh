#!/bin/bash
# Phase 2: wait for CHAIN_DONE -> validate new 3D volume -> render preview -> sync to git.
M=/mnt/storage/bzhang/morphgen
P=/home/bzhang/miniforge3/envs/morphgen/bin/python
cd $M

while ! grep -q CHAIN_DONE $M/runs/train_hn.log 2>/dev/null; do sleep 600; done

GPU=$(nvidia-smi --query-gpu=index,memory.free --format=csv,noheader,nounits | sort -t, -k2 -nr | head -1 | cut -d, -f1)
echo "chain2 on GPU $GPU" >> $M/runs/train_hn.log

PYTHONPATH=src CUDA_VISIBLE_DEVICES=$GPU $P -m morphgen.validate3d \
  --config configs/base_hn.yaml --volume runs/zstack_hn/volume3d.pt \
  --out runs/zstack_hn/validate_hn.json >> $M/runs/train_hn.log 2>&1

sed 's|zstack_hi|zstack_hn|g' scripts/render3d_hi.py > scripts/render3d_hn.py
CUDA_VISIBLE_DEVICES=$GPU $P scripts/render3d_hn.py >> $M/runs/train_hn.log 2>&1

bash scripts/sync_results.sh morphgen \
  "results: PanNuke-conditioned fine-tune 80k, 128-slice zstack + validation" \
  >> $M/runs/train_hn.log 2>&1

echo CHAIN2_DONE >> $M/runs/train_hn.log
