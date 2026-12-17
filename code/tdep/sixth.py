# === CCGG semiclassical vacua, draft V12 ===
# tdep/sixth.py
# Second static zero mode r_* = 3.306
# Paper:  Sec. 7.5 (M_* = 4.11 M_b)
# Method: Sixth singular value of the static series vanishes linearly.
# Run:    python3 sixth.py   (from code/tdep/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
import tdep_det; Cf=tdep_det.Cf
for N in (20,28):
    out=[]
    for rh in np.arange(3.20,3.46,0.02):
        Y0,svs,r0=regular_space(Cf,rh,0.0,0.0,lambda x: bg_sds(x,rh),6,N=N); out.append((rh,svs[1],svs[0]))
    print('N=%d'%N+'\n'.join('  r_h=%.2f  6th sv %.2e   7th %.2e'%o for o in out),flush=True)
