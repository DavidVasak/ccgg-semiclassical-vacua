# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/probe.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/probe.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
B_=pickle.load(open('bif.pkl','rb')); ls,v=B_['lam_s'],B_['v']
def solve(lam,u_guess,dh,dc,nfev=45):
    LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); best=[1e9,None]
    def fun(u):
        try: R=sh.residual(u)
        except Exception: return np.full(10,10.)
        n=np.abs(R).max()
        if n<best[0]: best[0]=n; best[1]=u.copy()
        return R
    least_squares(fun,u_guess,method='lm',xtol=1e-15,ftol=1e-15,max_nfev=nfev)
    return best
if __name__=="__main__":
    for dl in (-0.004,0.004):
      lam=ls+dl; u0,dh,dc=sds(lam)
      for eps in (0.05,-0.05):
          n,u=solve(lam,u0+eps*v,dh,dc)
          dist=np.linalg.norm(u-u0) if u is not None else np.nan
          print('lambda=%.5f eps=%+.2f  |R|=%.1e  distance from SdS=%.4f'%(lam,eps,n,dist),flush=True)
