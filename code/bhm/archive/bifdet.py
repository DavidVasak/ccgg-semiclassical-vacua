# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/bifdet.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/bifdet.py).
# ============================================================
import sys; sys.path.insert(0,'../bhm')
from contL import *
rh=float(sys.argv[1]); rm=float(sys.argv[2]); lams=[float(x) for x in sys.argv[3].split(',')]
rows=[0,1,3,4,6,7,8,9]; cols=[1,2,3,4,5,6,7,8]
for lam in lams:
    LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
    u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]])
    sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc)
    J=np.zeros((10,9))
    for j in range(9):
        du=np.zeros(9); du[j]=1e-4*max(1,abs(u0[j])); J[:,j]=(sh.residual(u0+du)-sh.residual(u0-du))/(2*du[j])
    Js=J[np.ix_(rows,cols)]
    print('lambda=%.4f  det(8x8)=%+.4e   cond=%.1e'%(lam,np.linalg.det(Js),np.linalg.cond(Js)),flush=True)
