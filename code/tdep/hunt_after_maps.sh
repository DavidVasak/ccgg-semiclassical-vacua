#!/bin/bash
# === CCGG semiclassical vacua, draft V12 ===
# tdep/hunt_after_maps.sh
# Starts "schw_asym.py NAME RH hunt TAG STEP PART NPARTS" (STEP from the environment, default 3) for each residual map as soon as that map has finished and a
# core is free (at most MAXP python processes of the user), V11-T9
# Run:    bash hunt_after_maps.sh "tag:name:rh:nparts ..."   (from code/tdep/; each part in its own unit via run_job.sh)
D=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$D/../.." && pwd); MAXP=${MAXP:-15}; STEP=${STEP:-3}
specs="$1"
declare -A started
while true; do
  left=0
  for sp in $specs; do
    IFS=: read tag nm rh np <<< "$sp"
    log=$(ls -t $D/schw_asym_${tag}_2026*.log 2>/dev/null | head -n 1)
    for ((p=0; p<np; p++)); do
      key=$tag.$p; [ -n "${started[$key]}" ] && continue
      left=1
      [ -n "$log" ] && grep -q "map done" "$log" || continue
      nrun=$(pgrep -u $(id -u) -c -x python3); nrun2=$(pgrep -u $(id -u) -c -x python)
      [ $((nrun + nrun2)) -ge $MAXP ] && continue
      TS=$(date +%Y%m%d_%H%M%S); h=h${tag#a}s${STEP}p$p
      $ROOT/tools/run_job.sh -o $D/schw_asym_${h}_$TS.log sa-$h 1G $D env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u schw_asym.py $nm $rh hunt $tag $STEP $p $np
      started[$key]=1; sleep 2
    done
  done
  [ $left -eq 0 ] && break
  sleep 60
done
