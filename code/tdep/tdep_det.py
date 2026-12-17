# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_det.py
# Radial modes of Schwarzschild in the modified theory: det(Omega)
# Paper:  Sec. 7.5
# Method: Determinant of the matching problem.
# Run:    python3 tdep_det.py rh Om1 Om2   (from code/tdep/)
# ============================================================
# unstable radial modes of Schwarzschild in the modified theory: det(Omega; r_h)
import sys, os, pickle, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
# equation set: tdep_<TDEP_EQ>.pkl (default 'mod', the example point of the modified theory)
Cf,Bf,order=build(os.environ.get('TDEP_EQ','mod'))
REF=[None]
def det_omega(rh,Om,L=20.0,lam=0.0):
    bgf=lambda x: bg_sds(x,rh,lam)
    Bp,svs,r0=regular_pivot(Cf,rh,Om,lam,bgf)
    R=rh+L
    sol=solve_ivp(lambda x,y: np.column_stack([rhs_lin(Cf,x,Om,lam,bgf(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel(),
                  [r0,R],Bp.ravel(),method='DOP853',rtol=1e-9,atol=1e-12)
    YR=sol.y[:,-1].reshape(10,3)
    ev,W,eg=growing(Cf,R,Om,lam,bgf(R),ng=3)
    W=W/np.linalg.norm(W,axis=1)[:,None]
    if REF[0] is None: REF[0]=[int(np.argmax(np.abs(W[i]))) for i in range(3)]
    for i in range(3):
        if W[i][REF[0][i]]<0: W[i]*=-1
    M=W@(YR/np.linalg.norm(YR,axis=0)); return np.linalg.det(M),np.linalg.svd(M,compute_uv=False),svs
if __name__=='__main__':
    rhs_=[float(x) for x in sys.argv[1].split(',')]; Oms=[float(x) for x in sys.argv[2].split(',')]
    out={}
    for rh in rhs_:
        row=[]
        for Om in Oms:
            d,sv,svs=det_omega(rh,Om); row.append(d)
            print('rh=%.3f Omega=%.3f det=%+.3e sv_min/max=%.2e  series sv(gap) %s'%(rh,Om,d,sv[-1]/sv[0],np.array2string(svs,precision=1)),flush=True)
        out[rh]=row
    pickle.dump({'rh':rhs_,'Om':Oms,'det':out},open('tdep_det_%s.pkl'%sys.argv[3] if len(sys.argv)>3 else 'tdep_det.pkl','wb'))
