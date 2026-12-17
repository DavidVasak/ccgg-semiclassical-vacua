# === CCGG semiclassical vacua, draft V12 ===
# sds/sds_test1.py
# Exponents at the cosmological horizon
# Paper:  App. F
# Method: Validation.
# Run:    python3 sds_test1.py   (from code/sds/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
which='mod'; Cf=getCf(which)
for rh,lam in ((0.78,0.002),(0.78,0.02)):
    rc,kh,kc=horizons(rh,lam); bgf=lambda x: bg_sds(x,rh,lam)
    for Om in (0.0,0.2):
        e=exps(Cf,rc,Om,lam,bgf,-1e-6); print('r_h=%.2f lam=%g r_c=%.3f kappa_c=%.4f Om=%.2f Om/kappa_c=%.4f  exponents at r_c: %s'%(rh,lam,rc,kc,Om,Om/kc,np.array2string(e[np.abs(e)>1e-4].real,precision=4)),flush=True)
