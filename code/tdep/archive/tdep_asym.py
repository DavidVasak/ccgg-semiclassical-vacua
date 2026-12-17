# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_asym.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_asym.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
import tdep_det
from tdep_num import *
Cf=tdep_det.Cf
rh=1.0
for Om in (0.0,0.2):
    for R in (25.0,60.0):
        b=bg_sds(R,rh); A=np.zeros((10,10))
        for j in range(10):
            e=np.zeros(10); e[j]=1.0; A[:,j]=rhs_lin(Cf,R,Om,0.0,b,e)
        ev,V=np.linalg.eig(A); o=np.argsort(-ev.real)
        print('Omega=%.1f R=%.0f'%(Om,R))
        g=gauge_state(R,Om,b); 
        for i in o:
            u=np.real(V[:,i]); u/=np.linalg.norm(u)
            # constraint residual: equations with the least-squares highest derivatives
            C=np.array(Cf(R,Om,0.0,*b),dtype=float); Ah=C[:,[idx(k,n) for k,n in HIGH]]; Bm=C[:,[idx(k,n) for k,n in STATE]]
            z=np.linalg.lstsq(Ah,-Bm@u,rcond=None)[0]; cres=np.linalg.norm(Ah@z+Bm@u)
            gov=abs(u@g)/np.linalg.norm(g)
            print('   eig %+.4f  constraint residual %.1e  overlap with gauge %.2f'%(ev[i].real,cres,gov))
