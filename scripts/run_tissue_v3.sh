#!/bin/bash
# Tissue v3: dense adjacency cell repaint + squeeze, parallel vessel/duct meshing.
M=/mnt/storage/bzhang/morphgen
P=/home/bzhang/miniforge3/envs/morphgen/bin/python
L=$M/runs/tissue_v3.log
cd $M

$P scripts/vesselseg.py runs/zstack_hi/volume3d.rgb runs/zstack_hi/mesh > runs/vesselseg.log 2>&1 &
VPID=$!

$P scripts/cellpaint3d.py runs/zstack_hi/volume3d.pt runs/zstack_hi/cellmaps.npz \
  runs/zstack_hi/volume3d_cells runs/zstack_hi/cells3d_paint > $L 2>&1 \
  || { echo PAINT_FAIL >> $L; exit 1; }

$P scripts/cellsqueeze3d.py runs/zstack_hi/cells3d_paint.bin \
  runs/zstack_hi/cells3d_paint.json runs/zstack_hi/cells3d_sq >> $L 2>&1 \
  || { echo SQUEEZE_FAIL >> $L; exit 1; }

wait $VPID
grep -q VESSELSEG_DONE runs/vesselseg.log || { echo VESSELSEG_FAIL >> $L; exit 1; }

cp runs/zstack_hi/cells3d_sq.json runs/zstack_hi/cells3d_sq.ply \
   runs/zstack_hi/mesh_vessels3d.json runs/zstack_hi/mesh_ducts3d.json \
   runs/zstack_hi/mesh_qc.png results/ 2>/dev/null
bash scripts/sync_results.sh morphgen \
  "tissue v3: dense cell packing + vessel/duct surface meshes" >> $L 2>&1

echo TISSUE_V3_DONE >> $L
