# === CCGG semiclassical vacua, draft V12 ===
# tors/solve_p.py
# Radial axial torsion at a regular centre
# Paper:  Sec. 5.3, the conditions on f1, p0 and g3
# Method: Solves the series conditions of ser_p.pkl order by order; shows that only g3 = -3 Mp^2 survives
#         the second order and that the next order fails.
# Run:    python3 solve_p.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
out,(f,h,t)=pickle.load(open('ser_p.pkl','rb'))
E={(nm,k):c for nm,k,c in out}
f1,f2,f3=f; h1,h2,h3=h; t0,t1,t2,t3=t
s={h1:f1+lam/3}
s[f2]=sp.solve(E[('w1',4)],f2)[0].subs(s)
s[h2]=sp.solve(E[('w5',4)],h2)[0].subs(s)
s[t1]=sp.solve(E[('w4',4)],t1)[0].subs(s)
T2=sp.symbols('T2')   # t0^2
def red(e):
    e=sp.expand(e.subs(s).subs(s))
    # replace t0^2 using order-4 relation
    rel=sp.solve(sp.expand(E[('G',4)].subs(s)).subs(t0**2,T2),T2)[0]
    P=sp.Poly(e,t0)
    return sp.factor(sum(c*(rel**(m[0]//2))*t0**(m[0]%2) for m,c in P.terms()))
print('t0^2 =',sp.factor(sp.solve(sp.expand(E[('G',4)].subs(s)).subs(t0**2,T2),T2)[0]))
for key in [('F',4),('rho',4),('F',6),('G',6),('rho',6)]:
    print(key, red(E[key]))
