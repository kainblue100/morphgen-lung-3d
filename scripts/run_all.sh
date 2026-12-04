#!/bin/bash
# Full MorphGen pipeline. Usage: bash scripts/run_all.sh [config]
set -e
CFG=${1:-/mnt/storage/bzhang/morphgen/configs/base.yaml}
ROOT=/mnt/storage/bzhang/morphgen
PY=/home/bzhang/miniforge3/envs/morphgen/bin/python
export PYTHONPATH=$ROOT/src
export CUDA_VISIBLE_DEVICES=0
cd $ROOT

echo "== Stage 1: extract patches =="
$PY -m morphgen.extract_patches --config $CFG

echo "== Stage 2: cell-type aware conditions =="
$PY -m morphgen.cell_maps --config $CFG

echo "== Stage 3: train conditional diffusion =="
$PY -m morphgen.train_diffusion --config $CFG

echo "== Stage 3b: generate virtual 2D sections =="
$PY -m morphgen.sample --config $CFG --n 256

echo "== Stage 4: train machine judge =="
$PY -m morphgen.train_judge --config $CFG \
    --fakes $ROOT/runs/diffusion/virtual_sections/virtual_sections.pt

echo "== Stage 5: 3D module along Z =="
$PY -m morphgen.gen_zstack --config $CFG

echo "== Stage 6: orthogonal validation =="
$PY -m morphgen.validate3d --config $CFG \
    --volume $ROOT/runs/zstack/volume3d.pt

echo "ALL_DONE"
