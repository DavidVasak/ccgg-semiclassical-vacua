# === CCGG semiclassical vacua, draft V12 ===
# sds/ccgg_fill.py
# Refinement of selected modes
# Paper:  Sec. 5.5
# Method: Bounded minimisation around the scan minima.
# Run:    python3 ccgg_fill.py   (from code/sds/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
from scipy.optimize import minimize_scalar
for rh,lam,Om0 in ((0.3,0.3667,1.478),(0.3,0.38,3.10),(0.3,0.45,1.46),(0.5,0.40,1.72),(1.4,0.40,0.064),(0.15,0.40,3.05)):
    rc,kh,kc=horizons(rh,lam); f=lambda Om: np.log(match('ccgg',rh,lam,Om,Om/kc-2))
    r=minimize_scalar(f,bounds=(Om0*0.96,Om0*1.04),method='bounded',options={'xatol':1e-6})
    print('r_h=%.2f lam=%.4f near %.3f: Omega=%.5f sv=%.1e (edges %.1e %.1e)  Omega/kappa_h=%.3f'%(rh,lam,Om0,r.x,np.exp(r.fun),np.exp(f(Om0*0.96)),np.exp(f(Om0*1.04)),r.x/kh),flush=True)
