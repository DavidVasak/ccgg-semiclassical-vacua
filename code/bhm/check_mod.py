# === CCGG semiclassical vacua, draft V12 ===
# bhm/check_mod.py
# Exact solutions of the modified theory
# Paper:  Sec. 7.5
# Method: Residuals of Schwarzschild-de Sitter and vacuum B, 1e-14.
# Run:    python3 check_mod.py   (from code/bhm/)
# ============================================================
import sys, pickle, sympy as sp, numpy as np; sys.path.insert(0,'../bhm')
from bhL import *
r_=sp.Symbol('r')
def resid(h,s,a1,a2,P,Q,lam,rs):
    LAM[0]=lam; fs=[h,s,a1,a2,P,Q]
    f0=[sp.lambdify(r_,f) for f in fs]; f1=[sp.lambdify(r_,sp.diff(f,r_)) for f in fs]; f2=[sp.lambdify(r_,sp.diff(f,r_,2)) for f in fs]
    out=[]
    for x in rs:
        y=[float(g(x)) for g in f0]; yp=[float(g(x)) for g in f1]; ypp=[float(g(x)) for g in f2]
        out.append(np.abs(np.array(RES(x,y,yp,ypp),dtype=float)).max())
    return max(out)
for lam in (0.0,0.1,0.3):
    M=0.4; h=1-2*M/r_-lam*r_**2/3
    print('SdS lam=%.2f M=0.4: max residual %.1e'%(lam,resid(h,sp.Integer(1),-sp.diff(h,r_)/2,sp.Integer(0),(h-1)/2,(-h-1)/2,lam,[0.9,1.3,2.0,2.7])))
B=pickle.load(open('../bh/Bout.pkl','rb'))['symbolic']; Hs,bs=sp.symbols('H_s beta_s')
for lam in (0.06,0.1,0.3):
    H,Hw,beta=vacB(lam); fsy={s_.name:s_ for s_ in B['a1'].free_symbols}; sub={fsy['H_s']:H,fsy['beta_s']:beta,fsy['r']:r_}
    hB=1-H**2*r_**2
    res=resid(hB,sp.Integer(-1),*[B[k].subs(sub) for k in ('a1','a2','P','Q')],lam,[0.5,1.0,2.0])
    print('vacuum B lam=%.2f H=%.5f Hw=%.5f beta=%.5f: max residual %.1e'%(lam,H,Hw,beta,res))
