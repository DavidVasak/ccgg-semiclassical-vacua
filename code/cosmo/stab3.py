# === CCGG semiclassical vacua, draft V12 ===
# cosmo/stab3.py
# Isotropic thresholds lambda_c and lambda_ax
# Paper:  Sec. 4.3, Table 11
# Method: Determinants of the axial and vector/metric blocks on the vacua; their zeros give lambda_c and
#         lambda_ax.
# Run:    python3 stab3.py   (from code/cosmo/)
# ============================================================
import sympy as sp, pickle
t=sp.symbols('t'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3'); H0,c0=sp.symbols('H c')
D=pickle.load(open('flrw.pkl','rb')); EL=D['EL']
n,a,P,Q=[sp.Function(s)(t) for s in ('n','a','P','Q')]
al,cf,qf=[sp.Function(s)(t) for s in ('alpha','cc','qq')]
sub={n:1,a:sp.exp(al),P:cf*sp.exp(al),Q:qf*sp.exp(al)}
eqs={k:sp.simplify((EL[k].subs(sub).doit())*sp.exp(-(3 if k=='n' else 2)*al)) for k in ('n','a','P','Q')}
eps,sig=sp.symbols('epsilon sigma'); h1,c1,q1=sp.symbols('h1 c1 q1')
pert={al:H0*t+eps*h1*sp.exp(sig*t)/sig, cf:c0+eps*c1*sp.exp(sig*t), qf:eps*q1*sp.exp(sig*t)}
rows={}
for k in ('n','P','Q'):
    lin=sp.simplify(sp.diff(eqs[k].subs(pert).doit(),eps).subs(eps,0)*sp.exp(-sig*t))
    rows[k]=[sp.expand(sp.diff(lin,x)) for x in (h1,c1,q1)]
ax=sp.factor(rows['Q'][2]); print('axial:',ax)
det=sp.factor(sp.Matrix([rows['n'][:2],rows['P'][:2]]).det()); print('vector/metric det:',det)
# impose vacuum relation H=(4Mp^2+g3-8 g1 c^2)/(8 g1 c)
Hc=(4*Mp**2+g3-8*g1*c0**2)/(8*g1*c0)
axv=sp.factor(sp.simplify(ax.subs(H0,Hc))); detv=sp.factor(sp.simplify(det.subs(H0,Hc)))
print('axial on vacuum:',axv); print('vector on vacuum:',detv)
pickle.dump((ax,det,axv,detv),open('stab3.pkl','wb'))
sample={g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)}
for cv in (0.222441544730164,-1.13535904776477):
    print(cv,[sp.N(x,6) for x in sp.Poly(sp.numer(axv).subs(sample).subs(c0,cv),sig).nroots()],[sp.N(x,6) for x in sp.Poly(sp.numer(detv).subs(sample).subs(c0,cv),sig).nroots()])
