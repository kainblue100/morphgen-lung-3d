#!/bin/bash
# Wait for cellmaps -> paint cell-level volume for zstack_hi.
M=/mnt/storage/bzhang/morphgen
P=/home/bzhang/miniforge3/envs/morphgen/bin/python
cd $M
L=$M/runs/cellpaint_hi.log

while ! grep -q CELLMAPS_DONE $M/runs/cellmaps_hi.log 2>/dev/null; do sleep 60; done

$P scripts/cellpaint3d.py runs/zstack_hi/volume3d.pt runs/zstack_hi/cellmaps.npz \
   runs/zstack_hi/volume3d_cells runs/zstack_hi/cells3d_paint > $L 2>&1

echo PAINT_CHAIN_DONE >> $L
