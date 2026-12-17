# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/fam2_limit.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/fam2_limit.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
import tdep_det; Cf=tdep_det.Cf
def ms_state(x,rh):   # Schwarzschild mass shift, sigma=1 background
    dh=-2/x; dh1=2/x**2; dh2=-4/x**3
    return np.array([dh,dh1,0.0,-dh1/2,-dh2/2,0.0,dh/2,dh1/2,-dh/2,-dh1/2])
def svr(rh,Om,L=24.0,N=24,static=False):
    lam=0.0; bgf=lambda x: bg_sds(x,rh,lam)
    Y0,svs,r0=regular_space(Cf,rh,Om,lam,bgf,5 if static else 4,N=N)
    ex=[gauge_state(r0,Om,bg_sds(r0,rh,lam))]+([ms_state(r0,rh)] if static else [])
    Q_,_=np.linalg.qr(np.column_stack(ex+[Y0])); Bp=Q_[:,len(ex):len(ex)+3]
    R=rh+L; f=lambda x,y: np.column_stack([rhs_lin(Cf,x,Om,lam,bgf(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel()
    sol=solve_ivp(f,[r0,R],Bp.ravel(),method='DOP853',rtol=1e-10,atol=1e-14); YR=sol.y[:,-1].reshape(10,3)
    ev,W,eg=growing(Cf,R,Om,lam,bgf(R),ng=3); W=W/np.linalg.norm(W,axis=1)[:,None]
    s=np.linalg.svd(W@(YR/np.linalg.norm(YR,axis=0)),compute_uv=False); return s[-1]/s[0],svs
# 1) large-R spectrum vs Omega
rh=3.3; R=rh+24
for Om in (0.3,0.03,1e-3,0.0):
    A=np.array([rhs_lin(Cf,R,Om,0.0,bg_sds(R,rh),e) for e in np.eye(10)]).T
    ev=np.sort_complex(np.linalg.eigvals(A)); print('Omega=%g  eigenvalues at R: %s'%(Om,np.array2string(ev,precision=4,max_line_width=250)),flush=True)
# 2) static (5 regular, gauge and mass shift removed) and Omega=1e-5 (4 regular) scans
for rh in (2.8,3.1,3.3,3.5,3.8,4.1,4.3,4.5,4.7,5.0):
    s0,sv0=svr(rh,0.0,static=True); s1,_=svr(rh,1e-5)
    print('r_h=%.2f  static sv=%.2e  (series sv %s)   Omega=1e-5 sv=%.2e'%(rh,s0,np.array2string(sv0,precision=1),s1),flush=True)
