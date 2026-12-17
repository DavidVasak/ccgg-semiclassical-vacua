# === CCGG semiclassical vacua, draft V12 ===
# sds/sds_test2.py
# Modified theory at lambda = 0.002 reproduces the flat families
# Paper:  App. F
# Method: Validation.
# Run:    python3 sds_test2.py   (from code/sds/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
rh,lam=0.78,0.002; rc,kh,kc=horizons(rh,lam)
for Om in (0.006,0.008,0.009,0.010,0.012,0.40,0.44,0.455,0.47,0.50):
    s=Om/kc-2; r,sv,svh,svc=match('mod',rh,lam,Om,s,info=True)
    print('Om=%.3f s_c=%.3f  sv_min/max=%.2e  sv=%s | BH series sv %s | rc series sv %s'%(Om,s,r,np.array2string(sv,precision=1),np.array2string(svh,precision=1),np.array2string(svc,precision=1)),flush=True)
