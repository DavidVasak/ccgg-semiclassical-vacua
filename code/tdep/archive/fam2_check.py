# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/fam2_check.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/fam2_check.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
import tdep_det
Cf=tdep_det.Cf
def sv_indep(rh,Om,L=20.0,N=24):
    lam=0.0; bgf=lambda x: bg_sds(x,rh,lam)
    Y0,svs,r0=regular_space(Cf,rh,Om,lam,bgf,4,N=N)          # exact null space, 4 regular solutions (incl. gauge)
    g0=gauge_state(r0,Om,bg_sds(r0,rh,lam))
    Q_,_=np.linalg.qr(np.column_stack([g0,Y0])); Bp=Q_[:,1:4]
    # check that the gauge mode lies in the regular space (it must)
    res=np.linalg.lstsq(Y0,g0,rcond=None); gin=np.linalg.norm(Y0@res[0]-g0)/np.linalg.norm(g0)
    R=rh+L; f=lambda x,y: np.column_stack([rhs_lin(Cf,x,Om,lam,bgf(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel()
    sol=solve_ivp(f,[r0,R],Bp.ravel(),method='DOP853',rtol=1e-10,atol=1e-14); YR=sol.y[:,-1].reshape(10,3)
    ev,W,eg=growing(Cf,R,Om,lam,bgf(R),ng=3); W=W/np.linalg.norm(W,axis=1)[:,None]
    sv=np.linalg.svd(W@(YR/np.linalg.norm(YR,axis=0)),compute_uv=False)
    return sv[-1]/sv[0],gin,svs
for rh,Om0 in ((1.2,0.2682),(0.7,0.04251),(0.9,0.38528)):
    out=[sv_indep(rh,Om) for Om in (0.85*Om0,0.95*Om0,Om0,1.05*Om0,1.15*Om0)]
    print('r_h=%.1f around Omega*=%.4f: sv_min/max %s | gauge in regular space to %.0e | series sv %s'%(rh,Om0,' '.join('%.1e'%o[0] for o in out),out[2][1],np.array2string(out[2][2],precision=1)),flush=True)
