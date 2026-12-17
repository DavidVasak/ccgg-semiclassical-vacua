# === CCGG semiclassical vacua, draft V12 ===
# tors/symu.py
# Radial vector torsion: the de Sitter solution at a regular centre
# Paper:  Sec. 5.3, eq. (staticdS)
# Method: Solves the lowest orders of serv_u.pkl and verifies F^2 = 1/G^2 = 1 - kappa r^2 with the
#         coefficient a0.
# Run:    python3 symu.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
g1,Mp,lam,g3,k=sp.symbols('g1 Mp lambda g3 kappa')
out,(f,h,a,b)=pickle.load(open('serv_u.pkl','rb'))
E={(nm,o):c for nm,o,c in out}
dS={f[0]:-k/2,h[0]:k/2,f[1]:-k**2/8,h[1]:3*k**2/8}
e4=[sp.expand(E[(n,4)].subs(dS)) for n in ('F','G')]
sol=sp.solve(e4,[k,a[0]],dict=True)
for s in sol: print({x:sp.factor(y) for x,y in s.items()})
s=[x for x in sol if x[a[0]]!=0][0]
a1=sp.solve(E[('w1',3)].subs(dS),a[1])[0]
for key in [('w5',4),('F',6),('G',6),('rho',6)]:
    print(key, sp.simplify(E[key].subs(dS).subs(a[1],a1).subs(s)))
print('a1 =',sp.factor(a1.subs(s)))
print('check sample:',[sp.nsimplify(y.subs({g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)})) for y in s.values()])
