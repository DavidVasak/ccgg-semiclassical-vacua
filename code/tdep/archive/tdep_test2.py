# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_test2.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_test2.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
import tdep_det
from tdep_num import *
Cf=tdep_det.Cf
def det_var(rh,Om,L,N,piv):
    lam=0.0; bgf=lambda x: bg_sds(x,rh,lam)
    Bp,res,r0=regular_pivot(Cf,rh,Om,lam,bgf,pivots=piv,N=N)
    R=rh+L
    sol=solve_ivp(lambda x,y: np.column_stack([rhs_lin(Cf,x,Om,lam,bgf(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel(),[r0,R],Bp.ravel(),method='DOP853',rtol=1e-10,atol=1e-14)
    YR=sol.y[:,-1].reshape(10,3); ev,W,eg=growing(Cf,R,Om,lam,bgf(R),ng=3); W=W/np.linalg.norm(W,axis=1)[:,None]
    sv=np.linalg.svd(W@(YR/np.linalg.norm(YR,axis=0)),compute_uv=False)
    return sv[-1]/sv[0],eg.real
P1=(('a1',1),('a2',1),('Q',1)); P2=(('h',1),('a2',1),('P',1))
for rh,Om0 in ((1.2,0.2682),(0.7,0.04251)):
    print('r_h=%.1f, root found at Omega=%.4f'%(rh,Om0))
    for L,N,piv,nm in ((20,20,P1,'reference'),(35,20,P1,'L=35'),(20,26,P1,'N=26'),(20,20,P2,'other pivots')):
        vals=[det_var(rh,Om,L,N,piv)[0] for Om in (0.8*Om0,Om0,1.2*Om0)]
        print('   %-12s sv_min/max at 0.8, 1.0, 1.2 x Omega*: %s'%(nm,' '.join('%.1e'%v for v in vals)),flush=True)
