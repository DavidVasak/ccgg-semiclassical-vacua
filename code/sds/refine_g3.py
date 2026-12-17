# === CCGG semiclassical vacua, draft V12 ===
# sds/refine_g3.py
# Refinement of the fine-scan minima
# Paper:  App. F
# Method: Bounded minimisation of log(smallest singular value).
# Run:    python3 refine_g3.py ccgg3 rh lam c1,c2,...   (from code/sds/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'.')
from sds_modes import *
from scipy.optimize import minimize_scalar
which=sys.argv[1]; rh=float(sys.argv[2]); lam=float(sys.argv[3]); cands=[float(c) for c in sys.argv[4].split(',')]
rc,kh,kc=horizons(rh,lam)
def f(x):
    Om=x*kh; q=Om/kc
    if abs(q-round(q))<2e-3: Om*=1.003; q=Om/kc
    try: return match(which,rh,lam,Om,q-2)
    except Exception: return np.nan
for c in cands:
    r=minimize_scalar(lambda x: np.log(f(x)),bounds=(c-0.04,c+0.04),method='bounded',options={'xatol':1e-5})
    e1,e2=f(r.x-0.01),f(r.x+0.01)
    print('%s r_h=%.2f lam=%.2f: near %.3f min at Omega/kappa_h=%.4f sv=%.1e, edges %.1e %.1e, ratio %.0e'%(which,rh,lam,c,r.x,np.exp(r.fun),e1,e2,np.exp(r.fun)/min(e1,e2)),flush=True)
