# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_count.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_count.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
Cf,Bf,order=build('mod')
rh=0.8
for Om in (0.0,0.05,0.2,0.5):
    Y,sig0,S2,k,null,S=horizon_basis(Cf,rh,Om,0.0,lambda x: bg_sds(x,rh))
    ev,W,eg=growing(Cf,25.0,Om,0.0,bg_sds(25.0,rh))
    print('Omega=%.2f: null space of series map %d, regular solutions at the horizon k_h=%d (sv of states %s)'%(Om,len(null),k,np.array2string(S2[:8],precision=1)))
    print('            eigenvalues at R=25: %s'%(' '.join('%+.3f'%z.real for z in ev)))
