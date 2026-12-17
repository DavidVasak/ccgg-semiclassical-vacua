# === CCGG semiclassical vacua, draft V12 ===
# cosmo/vac.py
# Homogeneous vacua: vector and axial branches
# Paper:  Sec. 3.3-3.4 (vacua A and B, eqs. Hc, c2, kappa), Table 1
# Method: Factorises the connection equation at q = 0 and solves for H(H_omega); shows that both roots give
#         H^2 = kappa.
# Run:    python3 vac.py   (from code/cosmo/)
# ============================================================
import sympy as sp, pickle
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3'); H,c,q=sp.symbols('H c q')
eqs=pickle.load(open('ds_eqs.pkl','rb')); En,Ea,EP,EQ=eqs
print('P-eq at q=0 factor:',sp.factor(EP.subs(q,0)))
print('identity check (a-eq given n,P,Q)?')
# --- vector branch: q=0, c != H
s=sp.symbols('s')   # s=c-H : V_0
br=sp.solve(sp.factor(EP.subs(q,0))/(c-H)*sp.Integer(1),H)   # H in terms of c
print('H(c) =',[sp.factor(x) for x in br])
res=[]
for Hc in br:
    e=sp.numer(sp.together(En.subs(q,0).subs(H,Hc)))
    print('n-eq polynomial in c:',sp.factor(e))
    print('a-eq consistent:',sp.simplify(sp.rem(sp.numer(sp.together(Ea.subs(q,0).subs(H,Hc))),e,c)))
    res.append((Hc,e))
pickle.dump(res,open('vecbranch.pkl','wb'))
sample={g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)}
for Hc,e in res:
    for root in sp.Poly(e.subs(sample),c).nroots():
        Hn=sp.N(Hc.subs(sample).subs(c,root))
        print(' sample: c=%s H=%s H^2=%s (c-H)^2=%s'%(root,Hn,Hn**2,(root-Hn)**2))
# --- axial and mixed branches
sol=sp.solve([En,EP,EQ],[H,c,q],dict=True)
print('number of solution branches:',len(sol))
for so in sol:
    print({k:sp.simplify(v) for k,v in so.items()}, ' a-eq:',sp.simplify(Ea.subs(so)))
