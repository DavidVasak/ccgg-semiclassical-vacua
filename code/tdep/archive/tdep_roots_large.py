# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_roots_large.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_roots_large.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
import tdep_det
from tdep_det import det_omega
for rh in (2.0,4.0):
    tdep_det.REF[0]=None
    grid=list(np.array([0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0])/rh)
    d=[det_omega(rh,Om,L=30.0)[0] for Om in grid]
    s=''.join('+' if x>0 else '-' for x in d); roots=[]
    for i in range(len(grid)-1):
        if np.sign(d[i])!=np.sign(d[i+1]):
            a,b,fa=grid[i],grid[i+1],d[i]
            for it in range(12):
                m=(a+b)/2; fm=det_omega(rh,m,L=30.0)[0]
                if np.sign(fm)==np.sign(fa): a,fa=m,fm
                else: b=m
            roots.append((a+b)/2)
    print('r_h=%.1f signs %s roots Omega*=%s  Omega*.r_h=%s'%(rh,s,np.round(roots,5),np.round(np.array(roots)*rh,4)),flush=True)
