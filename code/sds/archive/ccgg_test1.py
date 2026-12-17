# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: sds/ccgg_test1.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/sds/ if at all (python3 archive/ccgg_test1.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
which='ccgg'; Cf=getCf(which)
for rh,lam in ((0.3,0.3667),(0.2,0.385)):
    rc,kh,kc=horizons(rh,lam); bgf=lambda x: bg_sds(x,rh,lam)
    for Om in (0.0,0.3):
        eh=exps(Cf,rh,Om,lam,bgf,1e-6); ec=exps(Cf,rc,Om,lam,bgf,-1e-6)
        print('r_h=%.2f lam=%.4f r_c=%.3f kappa_h=%.3f kappa_c=%.4f Om=%.2f | exps at r_h %s | at r_c %s'%(rh,lam,rc,kh,kc,Om,np.array2string(eh[np.abs(eh)>1e-4].real,precision=3),np.array2string(ec[np.abs(ec)>1e-4].real,precision=3)),flush=True)
        Y,sv,x0=regular_space(Cf,rh,Om,lam,bgf,6,N=20,rho_f=0.1); print('   BH regular-space singular values (7 smallest):',np.array2string(sv,precision=1),flush=True)
