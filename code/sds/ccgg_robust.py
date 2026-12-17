# === CCGG semiclassical vacua, draft V12 ===
# sds/ccgg_robust.py
# Robustness of the CCGG modes
# Paper:  App. F
# Method: Number of terms and matching radius.
# Run:    python3 ccgg_robust.py   (from code/sds/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
from scipy.optimize import minimize_scalar
rh,lam=0.3,0.372; rc,kh,kc=horizons(rh,lam)
for Om0 in (1.480,3.110):
    for N,rm in ((20,None),(26,None),(20,0.6),(20,1.5)):
        f=lambda Om: np.log(match('ccgg',rh,lam,Om,Om/kc-2,N=N,rm=rm))
        r=minimize_scalar(f,bounds=(Om0*0.97,Om0*1.03),method='bounded',options={'xatol':1e-6})
        print('Om0=%.3f N=%d r_m=%s: minimum at Omega=%.5f sv=%.1e (edges %.1e %.1e)'%(Om0,N,rm,r.x,np.exp(r.fun),np.exp(f(Om0*0.97)),np.exp(f(Om0*1.03))),flush=True)
