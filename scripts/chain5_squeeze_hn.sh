#!/bin/bash
# Wait for CHAIN4_DONE (cellpaint on 80k zstack_hn) -> CellSqueeze3D -> git sync.
M=/mnt/storage/bzhang/morphgen
P=/home/bzhang/miniforge3/envs/morphgen/bin/python
L=$M/runs/squeeze_hn.log
cd $M

while ! grep -q CHAIN4_DONE $M/runs/cellpaint_hn.log 2>/dev/null; do sleep 300; done

$P scripts/cellsqueeze3d.py runs/zstack_hn/cells3d_paint.bin \
  runs/zstack_hn/cells3d_paint.json runs/zstack_hn/cells3d_sq > $L 2>&1 \
  || { echo SQUEEZE_FAIL >> $L; exit 1; }

cp runs/zstack_hn/cells3d_sq.json runs/zstack_hn/cells3d_sq.ply results/ 2>/dev/null
bash scripts/sync_results.sh morphgen \
  "cells: CellSqueeze3D volumetric unsqueeze (80k model)" >> $L 2>&1

echo CHAIN5_DONE >> $L
