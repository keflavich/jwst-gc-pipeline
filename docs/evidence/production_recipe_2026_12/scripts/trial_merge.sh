#!/bin/bash
# trial_merge.sh BASE LABEL: merge the recipe PR heads, in the planned order, into a detached worktree at BASE.
# A conflicting merge is recorded and aborted; the sequence continues.  Local only; nothing is pushed.
set -u
BASE=$1; LABEL=$2
SCR=${SCR:?set SCR to the scratch directory}
REPO=${REPO:-/blue/adamginsburg/adamginsburg/repos/jwst-gc-pipeline}
WT=$SCR/recipe8/mt_$LABEL
cd $REPO
[ -d $WT ] && git worktree remove --force $WT
git worktree add -q --detach $WT $BASE
cd $WT
ORDER_DEFAULT="1360:mergedcat-residual-guards 1361:mergedcat-residual-footprint-mask 1362:satstar-dao-restore 1364:footprint-mask-ring-zone
1368:satstar-sidelobe-frac 1369:satstar-sidelobe-maskable 1370:footprint-mask-rejected-satstars 1372:footprint-mask-dqsat 1373:footprint-mask-edge-band
1374:positive-spike-pixel-mask 1392:spike-finder-tolerate-unusable 1375:footprint-mask-ring-tier2 1406:footprint-mask-kfac-per-band
1367:single-exposure-ramp-events 1408:negpix-saturated-f212n
1365:merge-pair-rescue 1366:dedup-nonpositive-winner 1371:satstar-fitter-maxiters 1394:near-saturation-continuous 1395:merge-partial-box-weight
1410:satstar-snowball-veto 1411:footprint-mask-snowball-veto 1376:relaxed-bright-seeds 1413:bright-seed-frac-perband 1377:companion-keep-far"
ORDER=${ORDER:-$ORDER_DEFAULT}
for e in $ORDER; do
  n=${e%%:*}; b=${e#*:}
  if git -c user.name=trial -c user.email=trial@localhost merge -q --no-edit --no-ff origin/$b >/dev/null 2>&1; then
    echo "#$n $b: clean"
  else
    echo "#$n $b: CONFLICT in $(git diff --name-only --diff-filter=U | tr '\n' ' ')"
    git merge --abort
  fi
done
echo "trial tip: $(git rev-parse --short HEAD)"
