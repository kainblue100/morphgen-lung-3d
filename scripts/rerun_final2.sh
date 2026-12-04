#!/bin/bash
set -e
cd /mnt/storage/bzhang/morphgen
export PYTHONPATH=src
export CUDA_VISIBLE_DEVICES=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
PY=/home/bzhang/miniforge3/envs/morphgen/bin/python
CFG=configs/base.yaml

echo '== retrain judge (capped) =='
$PY -m morphgen.train_judge --config $CFG --fakes runs/final/virtual_sections/virtual_sections.pt --max-iters 800

echo '== regenerate 3D module (sdedit 0.55) =='
$PY -m morphgen.gen_zstack --config $CFG --ckpt runs/diffusion/final.pt --weights ema --out runs/final/zstack

echo '== orthogonal validation =='
$PY -m morphgen.validate3d --config $CFG --volume runs/final/zstack/volume3d.pt --out runs/final/validate

echo RERUN2_DONE
