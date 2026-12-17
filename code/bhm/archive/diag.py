# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/diag.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/diag.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from contL import *
D=pickle.load(open('cont_0.3588_0.300.pkl','rb')); lam,rh,rm=D['lam'],D['rh'],D['rm']; n0,u,dh,dc=D['best']
LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc)
R=sh.residual(u); labels=['h','hp','sigma','a1','a1p','a2','P','Pp','Q','Qp']
print('residual components:',dict(zip(labels,np.round(R,4))))
Xh=sh.side_h(u[:4]); Xc=sh.side_c(u[4],u[5:])
print('BH side   :',np.round(Xh,4)); print('cosmo side:',np.round(Xc,4))
J=np.zeros((10,9))
for j in range(9):
    du=np.zeros(9); du[j]=1e-6*max(1,abs(u[j])); J[:,j]=(sh.residual(u+du)-R)/du[j]
print('Jacobian singular values:',np.round(np.linalg.svd(J,compute_uv=False),6))
