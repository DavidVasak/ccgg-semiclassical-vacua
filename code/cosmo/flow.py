# === CCGG semiclassical vacua, draft V12 ===
# cosmo/flow.py
# Nonlinear isotropic flow between the vacua
# Paper:  Sec. 4.2 (decay of flat space towards B)
# Method: Integrates the reduced homogeneous equations (n, a, P, Q) from slightly perturbed flat space
#         (SciPy solve_ivp).
# Run:    python3 flow.py   (from code/cosmo/)
# ============================================================
import sympy as sp, pickle, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
t=sp.symbols('t'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
D=pickle.load(open('flrw.pkl','rb')); EL=D['EL']
n,a,P,Q=[sp.Function(s)(t) for s in ('n','a','P','Q')]
al,cf=[sp.Function(s)(t) for s in ('alpha','cc')]
sample={g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)}
sub={n:1,a:sp.exp(al),P:cf*sp.exp(al),Q:0}
eq={k:sp.simplify((EL[k].subs(sub).doit())*sp.exp(-(3 if k=='n' else 2)*al)).subs(sample) for k in ('n','a','P')}
H,Hd,c,cd,cdd=sp.symbols('H Hd c cd cdd')
rep={sp.Derivative(al,(t,2)):Hd,sp.Derivative(al,t):H,sp.Derivative(cf,(t,2)):cdd,sp.Derivative(cf,t):cd,cf:c}
E={k:sp.expand(v.subs(rep)) for k,v in eq.items()}
print('constraint:',sp.factor(E['n']))
sol=sp.solve([E['a'],E['P']],[Hd,cdd],dict=True)[0]
fH=sp.lambdify((H,c,cd),sol[Hd]); fc=sp.lambdify((H,c,cd),sol[cdd]); fn=sp.lambdify((H,c,cd),E['n'])
def rhs(tt,y): return [fH(*y),y[2],fc(*y)]
for c0 in (1e-3,-1e-3):
    # near-flat initial data on the constraint surface: choose c, cd=0, solve for small H
    cands=[]
    for lo,hi in ((1e-9,0.5),(-0.5,-1e-9)):
        try: cands.append(brentq(lambda h: fn(h,c0,0.0),lo,hi))
        except Exception: pass
    for H0 in cands:
        s=solve_ivp(rhs,[0,40],[H0,c0,0.0],rtol=1e-10,atol=1e-12,method='LSODA')
        print('start H=%.3e c=%.1e -> t=%.1f: H=%.6f c=%.6f cd=%.2e constraint=%.1e status=%s'%(H0,c0,s.t[-1],s.y[0,-1],s.y[1,-1],s.y[2,-1],fn(*s.y[:,-1]),s.message[:40]))
