#!/usr/bin/env bash
# === Workspace tool: reproduction of four benchmark results of the paper from a clean copy of the code ===
# Purpose: lets a reader check the main numerical claims without reading the 190 scripts (referee report on V11,
#          comment M5). The four benchmarks, their inputs, settings, tolerances and expected outputs are described in
#          REPRODUCE.md:
#            1. plane-wave gain G (Sec. 4.5, Table planewavesvd)         chain: planewave_hel{2,1,0}.mpl ->
#               planewave_exact.mpl -> planewave_svd.py
#            2. real small-hole mode at g3 = 5/7 (Sec. 5.5)             chain: smallhole_limit.mpl -> smallhole_modes.py
#            3. complex small-hole mode at g3 = 4 (Sec. 5.5)            same chain
#            4. static zero mode r_* behind M_* (Sec. 7.5)              chain: tdep_derive_general.mpl ->
#               tdep_from_maple_general.py -> sixth.py
# Method:  exports the code of revision REV (default HEAD) with git archive into a temporary folder, deletes there the
#          intermediate files that the chains produce (so that every benchmark starts from the scripts), runs the
#          chains, reads the numbers from their output and compares them with the expected values. The repository
#          itself is not touched. Maple's text output may differ byte by byte from the stored files (order of terms);
#          only the numbers are compared.
# Run:     bash tools/reproduce.sh [REV]           (from the project folder; about two minutes)
#          environment: MAPLE (default /opt/maple2026/bin/maple, else maple on PATH), PYTHON (default .venv/bin/python),
#          KEEP=1 keeps the temporary folder with all logs
set -euo pipefail
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
REV="${1:-HEAD}"
MAPLE="${MAPLE:-/opt/maple2026/bin/maple}"; [ -x "$MAPLE" ] || MAPLE="$(command -v maple)"
PYTHON="${PYTHON:-$ROOT/.venv/bin/python}"; [ -x "$PYTHON" ] || PYTHON="$(command -v python3)"
export OMP_NUM_THREADS=1
W="$(mktemp -d "${TMPDIR:-/tmp}/ccgg_reproduce.XXXXXX")"
cleanup() { if [ "${KEEP:-0}" = 1 ]; then echo "logs kept in $W"; else rm -rf "$W"; fi; }
trap cleanup EXIT
echo "revision $(git -C "$ROOT" rev-parse --short "$REV") ($REV), Maple: $MAPLE, Python: $("$PYTHON" --version 2>&1)"
git -C "$ROOT" archive "$REV" code | tar -x -C "$W"
C="$W/code"
rm -f "$C"/cosmo/planewave_hel0.m "$C"/cosmo/planewave_hel1_M.m "$C"/cosmo/planewave_hel2_M.m "$C"/cosmo/planewave_exact_*.txt \
      "$C"/cosmo/planewave_svd_*.pkl "$C"/sds/smallhole_limit_matrices.txt "$C"/tdep/tdep_derive_general.txt
t0=$(date +%s)
# 1. plane-wave gain: exact systems from the Maple scripts, then the largest singular value of the evolution map
( cd "$C/cosmo" && for s in planewave_hel2 planewave_hel1 planewave_hel0 planewave_exact; do
    "$MAPLE" -q "$s.mpl" > "$s.out" 2>&1; done
  "$PYTHON" planewave_svd.py 1000 0.3 phys hel0long_b1_dS_H0.375 > "$W/b1.log" 2>&1 )
echo "benchmark 1 done ($(( $(date +%s) - t0 )) s)"
# 2, 3. small-hole limit system from Maple, then two modes by the secant method from nearby starts
( cd "$C/sds" && "$MAPLE" -q smallhole_limit.mpl > smallhole_limit.out 2>&1
  "$PYTHON" smallhole_modes.py root 5/7 1.9 0 > "$W/b2.log" 2>&1
  "$PYTHON" smallhole_modes.py root 4 0.73 0.33 > "$W/b3.log" 2>&1 )
echo "benchmarks 2, 3 done ($(( $(date +%s) - t0 )) s)"
# 4. radial equations of the modified theory (g1 = 1, c = (3/2, 0, -2)) from Maple, then the static zero mode
( cd "$C/tdep" && "$MAPLE" -q tdep_derive_general.mpl > tdep_derive_general.out 2>&1
  "$PYTHON" tdep_from_maple_general.py modR 1 3/2 0 -2 > "$W/b4a.log" 2>&1
  TDEP_EQ=modR "$PYTHON" sixth.py > "$W/b4.log" 2>&1 )
echo "benchmark 4 done ($(( $(date +%s) - t0 )) s)"
# compare with the expected values (REPRODUCE.md)
"$PYTHON" - "$W" <<'EOF'
import re, sys, math
W = sys.argv[1]
txt = lambda f: open('%s/%s' % (W, f)).read()
res = []
m = re.search(r'max G = ([0-9.]+) at x = ([0-9.]+)', txt('b1.log'))
res.append(('1 plane-wave gain G, helicity 0 even, dS H = 3/8, x0 = 1000', float(m.group(1)), 2.904, 2e-3))
for f, name, ex in (('b2.log', '2 real small-hole mode Omega/kappa_h, g3 = 5/7', 1.93031894 + 0j),
                    ('b3.log', '3 complex small-hole mode Omega/kappa_h, g3 = 4', 0.73418863 + 0.33317197j)):
    m = re.search(r'x = ([-+0-9.]+) ([-+][0-9.]+)i\s+converged True', txt(f))
    res.append((name, complex(float(m.group(1)), float(m.group(2))), ex, 1e-7))
pts = [(float(a), float(b)) for a, b in re.findall(r'r_h=([0-9.]+)\s+6th sv ([0-9.e+-]+)', txt('b4.log').split('N=28')[1])]
i = min(range(len(pts)), key=lambda k: pts[k][1])          # the singular value vanishes linearly: intersect the flanks
(r1, s1), (r2, s2) = pts[i - 2], pts[i - 1]; zl = r2 + s2*(r2 - r1)/(s1 - s2)
(r3, s3), (r4, s4) = pts[i + 1], pts[i + 2]; zr = r3 - s3*(r4 - r3)/(s4 - s3)
rs = 0.5*(zl + zr)
res.append(('4 static zero mode r_* (M_* = 4 pi r_*), modified theory', rs, 3.3057, 5e-4))
ok = True
print('\n%-62s %-28s %-24s %s' % ('benchmark', 'computed', 'expected', 'result'))
for name, val, ex, tol in res:
    good = abs(val - ex) <= tol; ok &= good
    fmt = (lambda v: '%.8f%+.8fi' % (v.real, v.imag)) if isinstance(val, complex) else (lambda v: '%.4f' % v)
    print('%-62s %-28s %-24s %s' % (name, fmt(val), fmt(ex) + ' +- %.0e' % tol, 'PASS' if good else 'FAIL'))
print('M_* = 4 pi r_* = %.2f sqrt(g1) Mp (paper: 41.5)' % (4*math.pi*rs))
sys.exit(0 if ok else 1)
EOF
