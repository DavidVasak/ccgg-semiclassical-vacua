# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/mres.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/mres.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_cx import rhs_c, Cf
from tdep_num import bg_sds
def Mres(rh,Om,rho=None,K=64):
    rho=rho or 0.05*rh; w=np.exp(2j*np.pi*np.arange(K)/K); xs=rh+rho*w; bv=bg_sds(xs,rh)
    acc=np.zeros((10,10),dtype=complex)
    for j,x in enumerate(xs):
        b=[v[j] if np.ndim(v) else v for v in bv]
        A=np.array([rhs_c(x,Om,0.0,b,e) for e in np.eye(10)]).T
        acc+=A*(x-rh)
    return acc/K
for Om in (0.0,0.01):
    for rh in (0.8,2.0,3.0,3.25,3.30,3.306,3.31,3.35,4.0):
        s=np.linalg.svd(Mres(rh,Om),compute_uv=False)
        print('Om=%.2f r_h=%.3f  singular values of residue: %s'%(Om,rh,np.array2string(s,precision=2,max_line_width=200)),flush=True)
