# === CCGG semiclassical vacua, draft V12 ===
# sds/ccgg_robust2.py
# Robustness at r_h = 0.8
# Paper:  App. F
# Method: As ccgg_robust.py.
# Run:    python3 ccgg_robust2.py   (from code/sds/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
from scipy.optimize import minimize_scalar
rh,lam=0.8,0.40; rc,kh,kc=horizons(rh,lam)
for Om0 in (0.1861,0.31222,0.40409,0.87776):
    for N,rm in ((26,None),(20,1.0),(20,1.8)):
        f=lambda Om: np.log(match('ccgg',rh,lam,Om,Om/kc-2,N=N,rm=rm))
        r=minimize_scalar(f,bounds=(Om0*0.98,Om0*1.02),method='bounded',options={'xatol':1e-6})
        print('r_h=0.8 Om0=%.4f N=%d r_m=%s: Omega=%.5f sv=%.1e (edges %.1e %.1e)'%(Om0,N,rm,r.x,np.exp(r.fun),np.exp(f(Om0*0.98)),np.exp(f(Om0*1.02))),flush=True)
