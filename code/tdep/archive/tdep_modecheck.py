# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_modecheck.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_modecheck.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
import tdep_det
from tdep_num import *
Cf=tdep_det.Cf
def mode(rh,Om,L=20.0):
    lam=0.0; bgf=lambda x: bg_sds(x,rh,lam)
    Bp,res,r0=regular_pivot(Cf,rh,Om,lam,bgf); R=rh+L
    f=lambda x,y: np.column_stack([rhs_lin(Cf,x,Om,lam,bgf(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel()
    sol=solve_ivp(f,[r0,R],Bp.ravel(),method='DOP853',rtol=1e-10,atol=1e-14)
    YR=sol.y[:,-1].reshape(10,3); ev,W,eg=growing(Cf,R,Om,lam,bgf(R),ng=3); W=W/np.linalg.norm(W,axis=1)[:,None]
    U,S,Vt=np.linalg.svd(W@YR); c=Vt[-1]
    y0=Bp@c; s1=solve_ivp(lambda x,y: rhs_lin(Cf,x,Om,lam,bgf(x),y),[r0,rh+45],y0,method='DOP853',rtol=1e-11,atol=1e-16,dense_output=True)
    print('r_h=%.2f Omega=%.4f  (Omega/kappa=%.3f)'%(rh,Om,2*rh*Om))
    for x in (r0,rh+1,rh+3,rh+6,rh+10,rh+15,rh+20,rh+30,rh+40):
        if x>s1.t[-1]: break
        y=s1.sol(x); g=gauge_state(x,Om,bgf(x)); gn=g/np.linalg.norm(g)
        perp=y-(y@gn)*gn
        print('   r=%6.2f |y|=%.2e  non-gauge part %.2e  torsion |da2|=%.2e'%(x,np.linalg.norm(y),np.linalg.norm(perp),abs(y[5])))
mode(0.7,0.04251)
mode(1.2,0.26820)
