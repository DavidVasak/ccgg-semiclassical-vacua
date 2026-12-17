# === CCGG semiclassical vacua, draft V12 ===
# ghost/test_bg.py
# Check that B and de Sitter are exact fixed points
# Paper:  App. F
# Method: Residual of the equations and of the constraints on the backgrounds.
# Run:    python3 test_bg.py   (from code/ghost/)
# ============================================================
import numpy as np, jax.numpy as jnp, time
from hom import *
g1=7/3; g3=5/7; lam=0.0
pars=(g1, g3/2, 0.0, 0.0, lam)
kap=(3*(4+g3)**2-64*g1*lam)/(48*g1*g3); H=np.sqrt(kap); Hw=-H/2+np.sqrt(H**2/4+(4+g3)/(8*g1))
print('H_B',H,'Hw_B',Hw)
t0=time.time(); rhs,cons,jac,jcons=make_system(pars,H)
for sgn in (1,-1):
    Z=jnp.array(flrw_point(Hw,sgn)); r=rhs(Z); c=cons(Z)
    print('sgn',sgn,'|rhs|=%.2e'%float(jnp.max(jnp.abs(r))),'cons',np.round(np.array(c),8),' %.1fs'%(time.time()-t0))
# torsion-free de Sitter check at lam=0.45
lam2=0.45; pars2=(g1,g3/2,0,0,lam2); Hd=np.sqrt(lam2/3); rhs2,cons2,_,_=make_system(pars2,Hd)
for sgn in (1,-1):
    Z=jnp.array(flrw_point(Hd,sgn)); print('dS sgn',sgn,'|rhs|=%.2e'%float(jnp.max(jnp.abs(rhs2(Z)))),'cons',np.round(np.array(cons2(Z)),8))
