#!/usr/bin/env python3
# === Workspace tool: check that this machine reproduces the V10 environment ===
# Purpose: after `bash setup.sh`, confirm in one run that
#          (1) Python and the packages have the versions of requirements.txt,
#          (2) JAX works in 64-bit precision (needed by code/ghost),
#          (3) every stored result file (*.pkl) under code/ loads,
#          (4) the LaTeX tools for the paper are installed.
# Method:  version comparison with requirements.txt, a small JAX gradient test, dill.load of every .pkl with the
#          script directories on sys.path (in case a pickle refers to a class defined in a script), a call of the
#          compiled functions in the two dill files of code/mod (tools/dill_files.py), and a PATH lookup for
#          pdflatex, latexmk and latexdiff.
# Run:     .venv/bin/python tools/check_env.py          (from the workspace root; takes about a minute)
import importlib.metadata as md
import os
import pickle
import re
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ok = True


def report(flag, text):
    global ok
    ok &= flag
    print(('  ok    ' if flag else '  FAIL  ') + text)


print(f'Workspace: {ROOT}')
print('1. Python and packages')
report(sys.version_info >= (3, 12), f'Python {sys.version.split()[0]} (3.12 or later needed, 3.13 recommended)')
for line in (ROOT / 'requirements.txt').read_text().splitlines():
    m = re.match(r'^([A-Za-z0-9_.-]+)(\[[^]]*\])?==([^\s#]+)', line.strip())
    if not m:
        continue
    name, want = m.group(1), m.group(3)
    try:
        have = md.version(name)
        report(have == want, f'{name} {have}' + ('' if have == want else f' (requirements.txt: {want})'))
    except md.PackageNotFoundError:
        report(False, f'{name} missing')

print('2. JAX in 64-bit precision')
try:
    import jax
    jax.config.update('jax_enable_x64', True)
    import jax.numpy as jnp
    g = jax.grad(lambda x: jnp.sin(x) * x**2)(1.0)
    exact = 2 * 1.0 * __import__('math').sin(1.0) + __import__('math').cos(1.0)
    report(abs(float(g) - exact) < 1e-14 and g.dtype == jnp.float64,
           f'grad test exact to 1e-14, dtype {g.dtype}, devices {jax.devices()}')
except Exception as e:  # noqa: BLE001
    report(False, f'JAX error: {e!r}')

print('3. Stored results (*.pkl)')
# scripts import their neighbours by relative paths (sys.path.insert(0,'../bh') etc.); make all script
# directories importable so that pickles referring to script-defined classes can be resolved
for d in sorted({p.parent for p in (ROOT / 'code').rglob('*.py')}):
    sys.path.append(str(d))
files = sorted((ROOT / 'code').rglob('*.pkl'))
try:
    import dill                         # two files in code/mod are dill pickles; dill also reads plain pickles
    loader = dill.load
except ImportError:
    loader = pickle.load
bad = []
t0 = time.time()
for f in files:
    cwd = os.getcwd()
    try:
        os.chdir(f.parent)              # load each file from its own folder, as the scripts do
        with open(f, 'rb') as fh:
            loader(fh)
    except Exception as e:  # noqa: BLE001
        bad.append((f.relative_to(ROOT), repr(e)[:120]))
    finally:
        os.chdir(cwd)
report(not bad, f'{len(files) - len(bad)} of {len(files)} files load ({time.time() - t0:.0f} s)')
for f, e in bad:
    print(f'        {f}: {e}')
sys.path.insert(0, str(ROOT / 'tools'))
from dill_files import check as dill_check   # noqa: E402  (calls the stored functions in a separate process)
dok = dill_check()
report(dok, 'compiled functions in the two dill files of code/mod run'
       + ('' if dok else ' (repair: python tools/dill_files.py regenerate)'))

print('4. LaTeX tools (needed for the paper only)')
for tool in ('pdflatex', 'latexmk', 'latexdiff'):
    path = shutil.which(tool)               # a missing LaTeX tool is a warning, not a failure of the Python setup
    print(('  ok    ' if path else '  WARN  ') + f'{tool}: {path or "not found (see SETUP_VSCODIUM.md, step 1)"}')

print('\nAll checks passed.' if ok else '\nSome checks failed, see SETUP_VSCODIUM.md, section "If something goes wrong".')
sys.exit(0 if ok else 1)
