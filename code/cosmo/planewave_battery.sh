#!/bin/bash
# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_battery.sh
# All helicity blocks on all background points, followed with planewave_modes.py from x0 = 100 and x0 = 1000
# Paper:  Sec. 4.5 (perturbations that vary in space)
# Task:   programme step A3
# Method: one process per (block, background, x0), at most 8 in parallel, OMP_NUM_THREADS=1; logs
#         planewave_battery_<tag>_x<x0>.log. Ranges: hel2, hel1, hel0 odd from x0 to 0.01; hel0 even in the
#         longitudinal gauge from x0 to 0.3, in the flat gauge from 3 to 0.01 (see planewave_modes.py).
# Run:    cd code/cosmo && bash planewave_battery.sh      (after planewave_exact.mpl)
export OMP_NUM_THREADS=1
PY=../../.venv/bin/python
jobs=()
for bg in dS_H0.375 dS_H0.400 B_W0.333 B_W0.250 B_W0.222; do
  for x0 in 100 1000; do
    for blk in hel2_b1 hel1_b1 hel0long_b3; do jobs+=("$x0 0.01 ${blk}_$bg"); done
    jobs+=("$x0 0.3 hel0long_b1_$bg")
  done
  jobs+=("3 0.01 hel0flat_b1_$bg")
done
for j in "${jobs[@]}"; do
  set -- $j
  while [ "$(jobs -rp | wc -l)" -ge 8 ]; do sleep 5; done
  $PY -W ignore planewave_modes.py $1 $2 $3 > planewave_battery_$3_x$1.log 2>&1 &
done
wait
grep -h "=>" planewave_battery_*_x*.log
