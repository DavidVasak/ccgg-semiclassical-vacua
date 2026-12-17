# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ef_num.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ef_num.py).
# ============================================================
# numerical form of the gauge-fixed EF equations: residuals as functions of r and (y, y', y'')
import sympy as sp, pickle, time
T0=time.time()
r=sp.Symbol('r')
D=pickle.load(open('ef_EL.pkl','rb')); EL=D['EL']
E00,E01,E10,E11,rho=[sp.Function(n)(r) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[sp.Function(n)(r) for n in ('a1','a2','P','Q')]
h,sg=sp.Function('h')(r),sp.Function('sigma')(r)
gauge={E00:(1+h)/2,E01:-sg,E10:(h-1)/2,E11:-sg,rho:r}
funcs=[h,sg,a1,a2,P,Q]
Y=sp.symbols('y0:6'); Y1=sp.symbols('yp0:6'); Y2=sp.symbols('ypp0:6')
rep={}
for f,s2 in zip(funcs,Y2): rep[sp.Derivative(f,(r,2))]=s2
rep1={sp.Derivative(f,r):s1 for f,s1 in zip(funcs,Y1)}
rep0={f:s0 for f,s0 in zip(funcs,Y)}
names=('E00','E01','E10','E11','rho','a1','a2','P','Q')
exprs=[]
for k in names:
    ex=EL[k].subs(gauge).doit()
    ex=ex.subs(rep).subs(rep1).subs(rep0)
    exprs.append(ex)
print('substituted %.0fs'%(time.time()-T0),flush=True)
pickle.dump({'names':names,'exprs':exprs,'syms':(r,Y,Y1,Y2)},open('ef_num.pkl','wb'))
f=sp.lambdify([r,Y,Y1,Y2],exprs,'numpy',cse=True)
import numpy as np
# test on Schwarzschild M=0.1 at r=0.7
M=0.1; rr=0.7
y=[1-2*M/rr,1,-M/rr**2,0,-M/rr,M/rr-1]; yp=[2*M/rr**2,0,2*M/rr**3,0,M/rr**2,-M/rr**2]; ypp=[-4*M/rr**3,0,-6*M/rr**4,0,-2*M/rr**3,2*M/rr**3]
print('Schwarzschild residuals:',np.max(np.abs(f(rr,y,yp,ypp))),' %.0fs'%(time.time()-T0))
