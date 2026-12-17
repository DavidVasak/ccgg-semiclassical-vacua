# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/sdscheck.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/sdscheck.py).
# ============================================================
import sys; sys.path.insert(0,'../bhm')
from contL import *
lam=0.35882653; LAM[0]=lam; rh=0.3; rm=1.0
K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]])
sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc)
R=sh.residual(u0); print('SdS (exact) matching residual:',np.round(R,8))
print('BH side state :',np.round(sh.side_h(u0[:4]),6))
print('cosmo converted:',np.round(sh.side_c(u0[4],u0[5:]),6))
