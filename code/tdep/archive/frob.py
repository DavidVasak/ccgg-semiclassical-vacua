# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/frob.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/frob.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
import tdep_det; Cf=tdep_det.Cf
def expo(rh,Om,eps=1e-6):
    x=rh+eps; bv=bg_sds(x,rh)
    A=np.array([rhs_lin(Cf,x,Om,0.0,bv,e) for e in np.eye(10)]).T
    return np.sort_complex(np.linalg.eigvals(eps*A))
for rh in (0.6,0.8,1.2,2.0,3.0,3.31,4.3):
    kap=1/(2*rh)
    for Om in (0.0,0.05):
        e=expo(rh,Om); e2=expo(rh,Om,1e-7)
        print('r_h=%.2f Om=%.2f Om/kappa=%.4f exps: %s | stable in eps: %.1e'%(rh,Om,Om/kap,np.array2string(e[np.abs(e)>1e-6],precision=4,max_line_width=200),np.max(np.abs(np.sort_complex(e)-np.sort_complex(e2)))),flush=True)
