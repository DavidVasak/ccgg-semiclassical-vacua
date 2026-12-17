# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/fdtest.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/fdtest.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
out=pickle.load(open('svd_rh0.300.pkl','rb')); lam,S,v=[o for o in out if abs(o[0]-0.3663)<1e-4][0]
for lam in (0.3667,0.30):
    u0,dh,dc=sds(lam); LAM[0]=lam
    def Fx(u):
        sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); R=sh.residual(u); return np.concatenate([R,[sh.dh_new[1,0]-1]])
    F0=Fx(u0); print('lam=%.4f |F0|=%.1e'%(lam,np.abs(F0).max()))
    for e in (1e-2,1e-3,1e-4,1e-5,1e-6):
        Fp=Fx(u0+e*v); Fm=Fx(u0-e*v)
        print('  eps=%.0e  |F(+)|/eps=%.3e  |F(-)|/eps=%.3e  |central|=%.3e  |even part|/eps^2=%.3e'%(e,np.linalg.norm(Fp)/e,np.linalg.norm(Fm)/e,np.linalg.norm(Fp-Fm)/(2*e),np.linalg.norm(Fp+Fm-2*F0)/e**2),flush=True)
