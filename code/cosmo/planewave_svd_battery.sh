#!/bin/bash
# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_svd_battery.sh
# Battery of planewave_svd.py: largest amplification of all initial data, physical norm, all helicity blocks, the
# five exact backgrounds, x0 = 100, 1000, 3000, 10^4
# Paper:  Sec. 4.5 (plane waves, bound at short wavelength), App. G, Table planewavesvd
# Task:   V12-R-M1
# Method: one process per (x0, background), OMP_NUM_THREADS=1, at most 8 at a time; ranges as in the V11 battery
#         (hel2, hel1, hel0 odd: x0 -> 0.01; hel0 even longitudinal gauge x0 -> 0.3; flat gauge 3 -> 0.01).
#         Logs planewave_svd_battery_<bg>_x<x0>.log, results planewave_svd_<tag>_phys_x<x0>.pkl.
# Run:    cd code/cosmo && setsid nohup bash planewave_svd_battery.sh > planewave_svd_battery_$(date +%Y%m%d_%H%M%S).log 2>&1 < /dev/null &
export OMP_NUM_THREADS=1
jobs_=()
for x0 in 100 1000 3000 10000; do
  for bg in dS_H0.375 dS_H0.400 B_W0.222 B_W0.250 B_W0.333; do
    jobs_+=("$x0 $bg")
  done
done
run() {
  set -- $1
  local x0=$1 bg=$2 log=planewave_svd_battery_${2}_x${1}.log
  {
    python -u planewave_svd.py "$x0" 0.01 phys hel2_b1_$bg hel1_b1_$bg hel0long_b3_$bg
    python -u planewave_svd.py "$x0" 0.3 phys hel0long_b1_$bg
    if [ "$x0" = 100 ]; then python -u planewave_svd.py 3 0.01 phys hel0flat_b1_$bg; fi
  } > "$log" 2>&1
  echo "done $x0 $bg"
}
export -f run
printf '%s\n' "${jobs_[@]}" | xargs -P 8 -I{} bash -c 'run "{}"'
echo "battery finished $(date)"
