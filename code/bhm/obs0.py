# === CCGG semiclassical vacua, draft V12 ===
# bhm/obs0.py
# Observables of the hairy branch (V06)
# Paper:  Sec. 7.5
# Method: Mass from fitted Yukawa tails, surface gravity, photon sphere. Output: obs0.pkl.
# Run:    python3 obs0.py   (from code/bhm/)
# ============================================================
# observables of the lambda = 0 hairy branch: mass (Yukawa tails fitted), surface gravity, photon sphere, horizon contortion
import sys, pickle, numpy as np; sys.path.insert(0,'../bhm')
from nonlin0 import *
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq as bq
rates=[0.4082,0.5,0.5774]
P=[p for f in ('nl_neg.pkl','nl_pos.pkl') for p in pickle.load(open(f,'rb')) if p['A']!=0.0]
P=sorted(P,key=lambda p:p['A']); out=[]
for p in P:
    z=p['z']; rh=z[4]; sol,d,ser=solve_out(z,dense=True); R=rh+L
    rr=np.linspace(rh+4,R,200); X=np.array([sol.sol(x) for x in rr]); h,s=X[:,0],X[:,2]
    m=(rr/2)*(1-h/s**2)
    A_=np.vstack([np.ones_like(rr)]+[np.exp(-k*rr)/rr for k in rates]).T
    cm=np.linalg.lstsq(A_,m,rcond=None)[0]; Minf=cm[0]
    cs=np.linalg.lstsq(np.vstack([np.ones_like(rr)]+[np.exp(-k*rr)/rr for k in rates]+[1/rr]).T,s,rcond=None)[0]; sinf=cs[0]
    kap=(d[0,1]/ser.rho)/(2*d[1,0]*sinf)
    xs=np.linspace(rh+0.2*ser.rho,R,3000); hs=CubicSpline(xs,[sol.sol(x)[0] for x in xs])
    rph=bq(lambda x:hs(x,1)*x-2*hs(x),1.05*rh,3.0)
    a2h=d[3,0]
    row=(p['A'],rh,Minf,kap,rph,a2h)
    print('A=%+.3f r_h=%.5f M=%.6f r_h/2M-1=%+.3e  4M kappa-1=%+.2e  r_ph/3M-1=%+.2e  contortion a2(r_h)=%+.4f  |F|=%.0e'%(p['A'],rh,Minf,rh/(2*Minf)-1,4*Minf*kap-1,rph/(3*Minf)-1,a2h,p['R']),flush=True)
    out.append(row)
pickle.dump(out,open('obs0.pkl','wb'))
