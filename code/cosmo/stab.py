# === CCGG semiclassical vacua, draft V12 ===
# cosmo/stab.py
# Fixed points of the homogeneous equations
# Paper:  Sec. 3.4
# Method: Lists the de Sitter fixed points (H, H_omega, q) at the sample couplings and evaluates the reduced
#         Lagrangian on them.
# Run:    python3 stab.py   (from code/cosmo/)
# ============================================================
import sympy as sp, pickle
t=sp.symbols('t'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3'); H,c,q=sp.symbols('H c q')
D=pickle.load(open('flrw.pkl','rb')); EL=D['EL']; Ldens=D['Ldens']
n,a,P,Q=[sp.Function(s)(t) for s in ('n','a','P','Q')]
En,Ea,EP,EQ=pickle.load(open('ds_eqs.pkl','rb'))
sample={g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)}
# simpler: brute force nsolve from a grid
import itertools, mpmath as mp
f=sp.lambdify((H,c,q),[e.subs(sample) for e in (En,EP,EQ)],'mpmath')
found=[]
for h0,c0,q0 in itertools.product([-1.5,-0.9,-0.3,0.3,0.9,1.5],[-1.5,-0.7,-0.2,0.2,0.7,1.5],[0,0.5,1.2]):
    try:
        s=mp.findroot(lambda *v:f(*v),(h0,c0,q0),tol=1e-20,maxsteps=60)
        v=tuple(round(float(mp.re(x)),8) for x in s)
        if all(abs(mp.im(x))<1e-12 for x in s) and v not in found and abs(float(Ea.subs(sample).subs({H:v[0],c:v[1],q:v[2]})))<1e-6: found.append(v)
    except Exception: pass
found=sorted(set((h,cc,abs(qq)) for h,cc,qq in found))
print('fixed points (H,c,|q|):')
for v in found: print('  ',v)
# ---- linear stability
al,cf,qf=[sp.Function(s)(t) for s in ('alpha','cc','qq')]
sub={n:1,a:sp.exp(al),P:cf*sp.exp(al),Q:qf*sp.exp(al)}
eqs={k:sp.simplify((EL[k].subs(sub).doit())*sp.exp(-(3 if k=='n' else 2)*al)) for k in ('n','a','P','Q')}
eps,sig=sp.symbols('epsilon sigma'); h1,c1,q1=sp.symbols('h1 c1 q1')
def spectrum(v):
    H0,c0,q0=[sp.nsimplify(x) if False else sp.Float(x,20) for x in v]
    pert={al:H0*t+eps*h1*sp.exp(sig*t)/sig, cf:c0+eps*c1*sp.exp(sig*t), qf:q0+eps*q1*sp.exp(sig*t)}
    rows=[]
    for k in ('n','P','Q'):
        e=eqs[k].subs(sample).subs(pert).doit()
        lin=sp.diff(e,eps).subs(eps,0)*sp.exp(-sig*t)
        lin=sp.simplify(lin)
        rows.append([sp.expand(sp.diff(lin,x)) for x in (h1,c1,q1)])
    M=sp.Matrix(rows)
    if q0==0:
        M=M[:2,:2]
        axial=sp.Poly(sp.expand(rows[2][2]),sig).nroots()
    else: axial=None
    det=sp.Poly(sp.expand(M.det()),sig)
    return det.nroots(), axial
Lf=sp.lambdify((H,c,q),sp.simplify(Ldens.subs({n:1,a:sp.exp(H*t),P:c*sp.exp(H*t),Q:q*sp.exp(H*t)}).doit()).subs(sample))
for v in found:
    if v[0]<0: continue
    roots,ax=spectrum(v)
    print('H=%.5f c=%.5f q=%.5f  V0=c-H=%.5f  L=%.5f'%(v[0],v[1],v[2],v[1]-v[0],Lf(*v)))
    print('    sigma/H (vector+metric):',[sp.N(r/ v[0],5) if v[0]!=0 else sp.N(r,5) for r in roots])
    if ax is not None: print('    sigma/H (axial perturbation):',[sp.N(r/v[0],5) if v[0]!=0 else sp.N(r,5) for r in ax])
