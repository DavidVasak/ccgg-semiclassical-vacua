# === CCGG semiclassical vacua, draft V12 ===
# evol/fixed.py
# Anisotropic fixed point (vacuum C)
# Paper:  Sec. 4.3 (status of anisotropic end states)
# Method: fsolve for constant rates (p, q, u, v, w, x). Output: fixedC.pkl.
# Run:    python3 fixed.py   (from code/evol/)
# ============================================================
import sys; sys.path.insert(0,'../evol')
from bianchi6_run import *
from scipy.optimize import fsolve
G1,G3=7/3,-0.5; C1=G3/2
# constant rates: a=e^{p t}, b=e^{q t}, U=u a, V=v b, W1=w a, W3=x b ; evaluate at t=0 (a=b=1)
def eqs(z):
    p,q,u,v,w,x=z
    qv=[1,1,u,v,w,x]; qd=[p,q,u*p,v*q,w*p,x*q]; qdd=[p*p,q*q,u*p*p,v*q*q,w*p*p,x*q*q]
    M=np.array(fM(qv,qd,G1,C1,0),dtype=float); r=np.array(fr(qv,qd,G1,C1,0),dtype=float).ravel()
    return M@np.array(qdd)+r
z0=[0.02179,4.47953,0.51154,0.01579,0.77654,-0.29131]
z=fsolve(eqs,z0,xtol=1e-14); print('fixed point (H1,H3,Hw1,Hw3,W1,W3):',np.round(z,6),' residual',np.abs(eqs(z)).max())
p,q,u,v,w,x=z; print('constraint at fixed point:',fc([1,1,u,v,w,x],[p,q,u*p,v*q,w*p,x*q],G1,C1,0))
pickle.dump(z,open('fixedC.pkl','wb'))
