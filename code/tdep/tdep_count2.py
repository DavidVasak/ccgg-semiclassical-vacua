# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_count2.py
# Counts of regular solutions
# Paper:  App. F
# Method: Number of regular horizon solutions for N = 12, 16.
# Run:    python3 tdep_count2.py   (from code/tdep/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
Cf,Bf,order=build('mod'); rh=0.8
for N in (12,16):
    for Om in (0.0,0.2):
        Y,sig0,S2,k,null,S=horizon_basis(Cf,rh,Om,0.0,lambda x: bg_sds(x,rh),N=N,tol=1e-12)
        print('N=%d Omega=%.1f: smallest singular values of series map %s ; states sv %s'%(N,Om,np.array2string(S[-8:]/S[0],precision=1),np.array2string(S2/S2[0],precision=1)))
