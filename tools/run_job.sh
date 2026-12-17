#!/bin/bash
# === CCGG semiclassical vacua, workspace tool ===
# tools/run_job.sh
# Start a long calculation in its own systemd user unit with a memory cap.
# Why:    the machine has 14 GiB RAM and 0.5 GiB swap. A job started from the editor lives in the editor's control
#         group; when it exhausts the memory, the kernel kills it and systemd then stops the whole editor scope,
#         with Claude and every other job (seen on 9 Dec 2026, 17:51 and 18:22, Maple kernel at 5-6 GB). In its own
#         unit a job that exceeds its cap is killed alone; the editor and the other jobs survive. The unit also
#         survives closing the editor (it belongs to the user session, not to the editor).
#         Each job holds a sleep inhibitor (systemd-inhibit --what=sleep) while it runs, so that the machine does not
#         suspend during an overnight run (lost night of 9/10 Dec 2026, suspended 22:00-07:00); the lock ends with
#         the job. Other jobs: tools/run_job.sh -i NAME ... keeps the machine awake until unit ccgg-NAME ends.
# Usage:  tools/run_job.sh [-o LOGFILE] NAME MEM DIR CMD [ARGS...]
#         tools/run_job.sh -i NAME [NAME ...]     sleep inhibitor until the running units ccgg-NAME have ended
#           NAME     unit name ccgg-NAME (letters, digits, - _ .), also the log name
#           MEM      memory cap, e.g. 800M or 4G (no swap is allowed)
#           DIR      folder the job runs in (scripts must start from their own folder)
#           CMD      e.g.  python -u mode_track.py 2.6 3.4 0.05 0.19 0 0.08 lower   or   maple -q script.mpl
#           -o FILE  write the output to FILE (relative to DIR; default NAME_<date>_<time>.log in DIR)
#         PATH starts with .venv/bin and /opt/maple2026/bin; OMP_NUM_THREADS=1.
# Watch:  systemctl --user list-units 'ccgg-*'          running jobs
#         systemctl --user status ccgg-NAME             state, memory now and peak
#         systemctl --user stop ccgg-NAME               stop a job
#         journalctl --user -u ccgg-NAME                start, end, and an out-of-memory kill if it happened
#         systemd-inhibit --list                        sleep locks held (WHO = ccgg-NAME)
set -e
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LOG=""
if [ "$1" = "-i" ]; then
  shift
  for N in "$@"; do
    systemd-run --user --unit="ccgg-inhibit-$N" --collect --quiet \
      systemd-inhibit --what=sleep --who="ccgg-$N" --why="CCGG calculation running" --mode=block \
      /bin/bash -c "while systemctl --user is-active --quiet ccgg-$N; do sleep 60; done"
    echo "sleep inhibitor until ccgg-$N ends"
  done
  exit 0
fi
if [ "$1" = "-o" ]; then LOG="$2"; shift 2; fi
if [ $# -lt 4 ]; then sed -n '2,30p' "$0"; exit 1; fi
NAME="$1"; MEM="$2"; DIR="$(cd "$3" && pwd)"; shift 3
[ -z "$LOG" ] && LOG="${NAME}_$(date +%Y%m%d_%H%M%S).log"
case "$LOG" in /*) ;; *) LOG="$DIR/$LOG" ;; esac
systemd-run --user --unit="ccgg-$NAME" --collect --quiet \
  -p MemoryMax="$MEM" -p MemorySwapMax=0 -p WorkingDirectory="$DIR" \
  -E PATH="$ROOT/.venv/bin:/opt/maple2026/bin:/usr/local/bin:/usr/bin:/bin" -E OMP_NUM_THREADS=1 -E LOG="$LOG" \
  systemd-inhibit --what=sleep --who="ccgg-$NAME" --why="CCGG calculation running" --mode=block \
  /bin/bash -c 'exec "$@" > "$LOG" 2>&1 < /dev/null' bash "$@"
echo "started ccgg-$NAME (cap $MEM) in $DIR, output $LOG"
