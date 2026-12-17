# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/bifscan.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/bifscan.py).
# ============================================================
import sys; sys.path.insert(0,'../bhm')
from contL import *
rh=float(sys.argv[1]); rm=float(sys.argv[2]); lams=[float(x) for x in sys.argv[3].split(',')]
out=[]
for lam in lams:
    LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
    u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]])
    sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); R0=sh.residual(u0)
    J=np.zeros((10,9))
    for j in range(9):
        du=np.zeros(9); du[j]=1e-4*max(1,abs(u0[j])); J[:,j]=(sh.residual(u0+du)-sh.residual(u0-du))/(2*du[j])
    S=np.linalg.svd(J,compute_uv=False)
    print('lambda=%.4f |R0|=%.1e  smallest singular values: %s'%(lam,np.abs(R0).max(),' '.join('%.2e'%x for x in S[-3:])),flush=True)
