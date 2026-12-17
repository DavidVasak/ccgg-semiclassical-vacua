# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_check.py
# Background residuals and the Omega = 0 limit
# Paper:  App. F
# Method: Residuals 1e-16 on Schwarzschild; Omega = 0 equals the static Jacobian.
# Run:    python3 tdep_check.py   (from code/tdep/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
Cf,Bf,order=build('mod')
for x in (1.0,2.5,7.0):
    print('background residuals on Schwarzschild r_h=0.8 at r=%.1f:'%x,np.abs(np.array(Bf(x,0.0,*bg_sds(x,0.8)),dtype=float)).max())
# compare Omega=0 linear system with finite differences of the static ODE (bhm derivs)
sys.path.insert(0,'../bhm'); from lin0 import schw, Jf, LAM
LAM[0]=0.0
x=3.0; rh=0.8; J=Jf(x,schw(x,rh)); Jl=np.zeros((10,10))
for j in range(10):
    e=np.zeros(10); e[j]=1.0; Jl[:,j]=rhs_lin(Cf,x,0.0,0.0,bg_sds(x,rh),e)
print('Omega=0 linear system vs static Jacobian: max diff %.2e (scale %.2e)'%(np.abs(Jl-J).max(),np.abs(J).max()))
