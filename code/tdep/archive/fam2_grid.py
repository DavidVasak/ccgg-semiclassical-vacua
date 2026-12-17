# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/fam2_grid.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/fam2_grid.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_cx import *
Oms=[0.03,0.02,0.01,0.005,0.002,1e-3,1e-4,1e-6,1e-9]
for rh in (3.0,3.2,3.3,3.4):
    row=[det_c(rh,Om,key='grid').real for Om in Oms]
    print('r_h=%.1f  '%rh+'  '.join('%+.3e'%v for v in row),flush=True)
print('Omega grid:',Oms)
