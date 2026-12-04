#!/bin/bash
set -e
cd /mnt/storage/bzhang/morphgen
export PYTHONPATH=src
export CUDA_VISIBLE_DEVICES=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
PY=/home/bzhang/miniforge3/envs/morphgen/bin/python
CFG=configs/base.yaml

echo '== regenerate virtual sections (EMA, 60k) =='
$PY -m morphgen.sample --config $CFG --ckpt runs/diffusion/final.pt --n 256 --weights ema --batch 4 --out runs/final/virtual_sections

echo '== retrain judge =='
$PY -m morphgen.train_judge --config $CFG --fakes runs/final/virtual_sections/virtual_sections.pt

echo '== regenerate 3D module (sdedit 0.55) =='
$PY -m morphgen.gen_zstack --config $CFG --ckpt runs/diffusion/final.pt --weights ema --out runs/final/zstack

echo '== orthogonal validation =='
$PY -m morphgen.validate3d --config $CFG --volume runs/final/zstack/volume3d.pt --out runs/final/validate

echo RERUN_ALL_DONE
