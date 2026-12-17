# === CCGG semiclassical vacua, draft V12 ===
# bhm/asym_eigs.py
# Yukawa modes at large r
# Paper:  Sec. 7.5 (m = 0.577, 0.500, 0.408)
# Method: Eigenvalues of the radial ODE linearised around Schwarzschild at large r.
# Run:    python3 asym_eigs.py   (from code/bhm/)
# ============================================================
# eigenvalues of the radial ODE linearised around Schwarzschild at large r (lambda = 0): which Yukawa modes exist?
import sys, numpy as np; sys.path.insert(0,'../bhm')
from contL import *
LAM[0]=0.0
def schw(r,rh):
    h=1-rh/r; hp=rh/r**2; return np.array([h,hp,1.0,-hp/2,rh/r**3,0.0,(h-1)/2,hp/2,(-h-1)/2,-hp/2])
def Jf(r,X,eps=1e-6):
    J=np.zeros((10,10))
    for j in range(10):
        d=np.zeros(10); d[j]=eps; J[:,j]=(derivs(r,X+d)-derivs(r,X-d))/(2*eps)
    return J
rh=1.0
print('residual of Schwarzschild in the ODE:',np.abs(derivs(5.0,schw(5.0,rh))-np.array([schw(5.0,rh)[1],-2*rh/5.0**3,0,rh/5.0**3,-3*rh/5.0**4,0,schw(5.0,rh)[7],-rh/5.0**3,schw(5.0,rh)[9],rh/5.0**3])).max())
for R in (10.,30.,100.,1000.):
    ev=np.linalg.eigvals(Jf(R,schw(R,rh))); ev=ev[np.argsort(-ev.real)]
    print('R=%6.0f eigenvalues:'%R,' '.join('%+.4f%+.4fi'%(z.real,z.imag) for z in ev))
print('masses at the example point: 0+ %.4f 1a %.4f 1b %.4f 2a %.4f 2b %.4f 0- %.4f'%(np.sqrt(1/3),np.sqrt(2/3),0.5,0.5,np.sqrt(1/6),2.0))
