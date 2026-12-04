#!/bin/bash
# Chain: wait for both extraction shards -> fine-tune diffusion on HoverNet
# conditions -> generate 128-slice 3D module -> export enhanced volumes.
M=/mnt/storage/bzhang/morphgen
P=/home/bzhang/miniforge3/envs/morphgen/bin/python
cd $M

while true; do
  d1=$(grep -c EXTRACT_HN_DONE $M/runs/extract_hn0.log 2>/dev/null)
  d2=$(grep -c EXTRACT_HN_DONE $M/runs/extract_hn1.log 2>/dev/null)
  if [ "${d1:-0}" -ge 1 ] && [ "${d2:-0}" -ge 1 ]; then break; fi
  sleep 300
done
echo "extraction complete: $(ls $M/data/conditions_hn | wc -l) conditions" >> $M/runs/train_hn.log

GPU=$(nvidia-smi --query-gpu=index,memory.free --format=csv,noheader,nounits | sort -t, -k2 -nr | head -1 | cut -d, -f1)
echo "training on GPU $GPU" >> $M/runs/train_hn.log

PYTHONPATH=src CUDA_VISIBLE_DEVICES=$GPU $P -m morphgen.train_diffusion \
  --config configs/base_hn.yaml --resume runs/diffusion/final.pt \
  >> $M/runs/train_hn.log 2>&1

PYTHONPATH=src CUDA_VISIBLE_DEVICES=$GPU $P -m morphgen.gen_zstack \
  --config configs/base_hn.yaml --weights ema \
  >> $M/runs/train_hn.log 2>&1

$P scripts/export3d_hi.py runs/zstack_hn/volume3d.pt runs/zstack_hn \
  >> $M/runs/train_hn.log 2>&1

echo CHAIN_DONE >> $M/runs/train_hn.log
