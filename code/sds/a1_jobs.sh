#!/usr/bin/env bash
# === CCGG semiclassical vacua, draft V12 ===
# sds/a1_jobs.sh
# Start (or resume) the A1 runs on the complex pair of small-hole modes that appears near g3 = 2.93
# Paper:  Sec. 5.5 (radial stability against g3, complex rates)
# Task:   programme step A1 (notes/STATUS.md)
# Method: Five jobs, each in its own systemd user unit with a 2 GB cap and a sleep inhibitor (tools/run_job.sh):
#           cplx_up  track of the complex pair from g3 = 2.95 (x = 0.71561 + 0.04388 i) to 3.40, step 0.01
#           cplx_dn  the same pair from 2.95 back to 2.90 (collision point of the two real modes)
#           scan300, scan350, scan400  grid search in the complex x plane at g3 = 3.0, 3.5, 4.0 (cplx_scan.py)
#         Both scripts resume from their stored state (track_<tag>.pkl, cplx_scan_<tag>.part.pkl), so running this
#         script again after an interruption loses at most one step or one grid row per job.
# Run:    bash code/sds/a1_jobs.sh   (from the project folder or anywhere)
#         Watch:  systemctl --user list-units 'ccgg-*'      tail -f code/sds/<name>_<date>_<time>.log
#         Stop:   systemctl --user stop ccgg-cplx_up ccgg-cplx_dn ccgg-scan300 ccgg-scan350 ccgg-scan400
set -e
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
R="$ROOT/tools/run_job.sh"; D="$ROOT/code/sds"
start() {   # start a job unless it is already running
  if systemctl --user is-active --quiet "ccgg-$1"; then echo "ccgg-$1 is already running"; else "$R" "$1" 2G "$D" "${@:2}"; fi
}
start cplx_up python -u mode_track.py 2.95 3.40 0.01 0.71561 0.04388 0.08 cplx_up
start cplx_dn python -u mode_track.py 2.95 2.90 -0.01 0.71561 0.04388 0.08 cplx_dn
start scan300 python -u cplx_scan.py 3.0 0.3 1.1 0.0 0.3 0.01 0.08 g300
start scan350 python -u cplx_scan.py 3.5 0.02 1.2 0.0 0.5 0.02 0.08 g350
start scan400 python -u cplx_scan.py 4.0 0.02 1.2 0.0 0.5 0.02 0.08 g400
