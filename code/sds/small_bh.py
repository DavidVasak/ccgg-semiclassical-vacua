# === CCGG semiclassical vacua, draft V12 ===
# sds/small_bh.py
# Small-black-hole limit of the fast CCGG modes
# Paper:  Sec. 5.5 (Omega/kappa_h -> 0.926, 1.930)
# Method: Follows the modes to r_h = 0.08, 0.04.
# Run:    python3 small_bh.py   (from code/sds/)
# ============================================================
# small-black-hole limit of the two fast CCGG modes (Omega ~ 0.92 and 1.93 kappa_h), lambda = 0.40
import sys, numpy as np; sys.path.insert(0,'.')
from sds_modes import *
from scipy.optimize import minimize_scalar
lam=0.40
for rh in (0.08,0.04):
    rc,kh,kc=horizons(rh,lam)
    for q0 in (0.92,1.93):
        Om0=q0*kh
        f=lambda Om: np.log(match('ccgg',rh,lam,Om,Om/kc-2))
        r=minimize_scalar(f,bounds=(Om0*0.94,Om0*1.06),method='bounded',options={'xatol':1e-6})
        print('r_h=%.3f kappa_h=%.3f: minimum at Omega=%.4f (Omega/kappa_h=%.4f) sv=%.1e, edges %.1e %.1e'%(rh,kh,r.x,r.x/kh,np.exp(r.fun),np.exp(f(Om0*0.94)),np.exp(f(Om0*1.06))),flush=True)
