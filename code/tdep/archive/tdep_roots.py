# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_roots.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_roots.py).
# ============================================================
import sys, pickle, numpy as np; sys.path.insert(0,'../tdep')
import tdep_det
from tdep_det import det_omega
rhs_=[float(x) for x in sys.argv[1].split(',')]; OUT=sys.argv[2]
grid=[0.005,0.01,0.02,0.04,0.07,0.1,0.15,0.22,0.3,0.4,0.55]
res={}
for rh in rhs_:
    tdep_det.REF[0]=None
    d=[det_omega(rh,Om)[0] for Om in grid]; roots=[]
    for i in range(len(grid)-1):
        if np.sign(d[i])!=np.sign(d[i+1]):
            a,b,fa=grid[i],grid[i+1],d[i]
            for it in range(14):
                m=(a+b)/2; fm=det_omega(rh,m)[0]
                if np.sign(fm)==np.sign(fa): a,fa=m,fm
                else: b=m
            sv=det_omega(rh,(a+b)/2)[1]; roots.append(((a+b)/2,sv[-1]/sv[0]))
    print('r_h=%.3f  det signs %s  roots Omega* %s'%(rh,''.join('+' if x>0 else '-' for x in d),['%.5f (sv %.0e)'%r for r in roots]),flush=True)
    res[rh]=(d,roots); pickle.dump({'grid':grid,'res':res},open(OUT,'wb'))
