#!/bin/sh
# === CCGG semiclassical vacua, draft V12 ===
# ghost/battery.sh
# Battery of nonlinear homogeneous evolutions from perturbed vacuum B
# Paper:  Sec. 4.4 (basin of vacuum B, Fig. 14b), App. F (full homogeneous system)
# Method: Runs ghost_runs.py for lambda = 0, 0.2, 0.35 Mp^2, three kinds of perturbation (ghost multiplet alone,
#         ghost with the oscillating mode of positive energy, random combinations), three seeds and the amplitudes
#         in E, each up to t = 60. The time limit of 1200 s per run was chosen for a cloud sandbox; raise it for
#         extended runs. A run stopped by its budget counts as undecided. summarise.py reads the results.
# Run:    sh battery.sh > battery.log   (from code/ghost/)
# ============================================================
E=0.1,0.3,1,2,3,5
for lam in 0 0.2 0.35; do
 for kind in ghost ghost+pos random; do
  for seed in 1 2 3; do
   echo "### lam=$lam kind=$kind seed=$seed"
   timeout 1200 python3 -u ghost_runs.py $lam $kind $seed 60 $E
  done
 done
done
