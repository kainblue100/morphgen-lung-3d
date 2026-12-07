#!/bin/bash
# Sync small result artifacts into the git repo and push (if remote exists).
# Usage: sync_results.sh <morphgen|breast3d> <commit-message>
set -u
PROJ=${1:?project}; MSG=${2:-update}
case $PROJ in
  morphgen) R=/mnt/storage/bzhang/morphgen ;;
  breast3d) R=/mnt/storage/bzhang/breast3d ;;
  *) echo "unknown project $PROJ"; exit 1 ;;
esac
cd $R || exit 1

mkdir -p results
if [ "$PROJ" = morphgen ]; then
  for f in runs/zstack_hn/zstack_xy.png runs/zstack_hn/volume3d_rotation_hi.gif \
           runs/zstack_hn/validate_hn.json/report.json \
           runs/zstack_hn/validate_hn.json/val_xy.png \
           runs/zstack_hn/validate_hn.json/val_xz.png \
           runs/zstack_hn/validate_hn.json/val_yz.png \
           runs/zstack_hi/zstack_xy.png runs/zstack_hi/volume3d_rotation_hi.gif \
           runs/train_hn.log runs/train_hn2.log; do
    [ -f "$f" ] && cp -u "$f" results/ 2>/dev/null
  done
else
  [ -f data/download.log ] && cp -u data/download.log results/
  [ -f docs/datasets.md ] && cp -u docs/datasets.md results/
fi

git add -A
if git diff --cached --quiet; then echo "SYNC_NO_CHANGES"; exit 0; fi
git -c user.name=bzhang -c user.email=bzhang@local commit -qm "$MSG"
if git remote get-url origin >/dev/null 2>&1; then
  if git push -q origin HEAD:main 2>&1; then echo "SYNC_PUSHED"; else echo "SYNC_PUSH_FAILED"; fi
else
  echo "SYNC_COMMITTED_LOCAL (no remote yet)"
fi
