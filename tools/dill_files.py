#!/usr/bin/env python3
# === Workspace tool: the two dill files of code/mod ===
# Purpose: code/mod/odefun_1_3_-2.pkl and code/mod/series_fun.pkl (Sec. 7.4, read by shoot2.py) store compiled
#          functions together with the Python byte code of the version that wrote them (3.13). Under another
#          Python they still load but crash when called. This tool checks that they run, and regenerates them
#          from the stored symbolic results if they do not (about two seconds, identical values).
# Method:  "check" loads and calls each function in a separate process, so that a crash cannot take the caller
#          down. "regenerate" runs build2.py 1 3 -2 and series2.py in code/mod. "ensure" does both as needed.
# Run:     python tools/dill_files.py check | regenerate | ensure      (from the workspace root)
import subprocess
import sys
from pathlib import Path

MOD = Path(__file__).resolve().parent.parent / 'code' / 'mod'
TEST = r'''
import dill, inspect, numpy as np
fA, fb, fc = dill.load(open('odefun_1_3_-2.pkl', 'rb'))
fs1, sA, sb = dill.load(open('series_fun.pkl', 'rb'))
for f in (fA, fb, fc, fs1, sA, sb):
    n = len(inspect.signature(f).parameters)
    assert np.all(np.isfinite(np.asarray(f(*([0.37] * n)), dtype=float)))
# reference values computed with the original files under Python 3.13
assert abs(float(np.asarray(fc(*([0.37] * 8))).ravel()[0]) + 3.9315028) < 1e-6
'''


def check() -> bool:
    r = subprocess.run([sys.executable, '-c', TEST], cwd=MOD, capture_output=True)
    return r.returncode == 0


def regenerate() -> None:
    for cmd in (['build2.py', '1', '3', '-2'], ['series2.py']):
        subprocess.run([sys.executable] + cmd, cwd=MOD, check=True, capture_output=True)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if what == 'regenerate' or (what == 'ensure' and not check()):
        print(f'Regenerating the dill files in code/mod for Python {sys.version.split()[0]}')
        regenerate()
    ok = check()
    print('dill files of code/mod run' if ok else 'dill files of code/mod do NOT run')
    sys.exit(0 if ok else 1)
