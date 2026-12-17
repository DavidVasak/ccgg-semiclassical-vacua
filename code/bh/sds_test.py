# === CCGG semiclassical vacua, draft V12 ===
# bh/sds_test.py
# Can the metric be Schwarzschild-de Sitter with vector torsion?
# Paper:  Sec. 5.4 (item 1)
# Method: Reduces grad_eqs.pkl on F^2 = 1/G^2 = 1 - r_s/r - K r^2. Output: sds_red.pkl.
# Run:    python3 sds_test.py   (from code/bh/)
# ============================================================
import sympy as sp, pickle
r=sp.Symbol('r'); beta,M,K=sp.symbols('beta M K')
F,G,phi=[sp.Function(n)(r) for n in ('F','G','phi')]
E=pickle.load(open('grad_eqs.pkl','rb'))
h=1-2*M/r-K*r**2
p=sp.Symbol('p'); pp=sp.Symbol('pp'); ppp=sp.Symbol('ppp')
def red(ex):
    ex=sp.numer(sp.together(ex))
    ex=ex.subs({sp.Derivative(phi,(r,2)):pp}).subs({sp.Derivative(phi,r):p}).subs(phi,sp.Symbol('PH'))
    ex=ex.subs({F:sp.sqrt(h),G:1/sp.sqrt(h)}).doit()
    return sp.simplify(ex)
R={k:red(v) for k,v in E.items() if v!=0}
PH=sp.Symbol('PH')
for k,v in R.items():
    print(k,'contains p:',v.has(p),'pp:',v.has(pp), 'degree in PH:',sp.Poly(sp.numer(sp.together(v)),PH).degree() if v.has(PH) else 0)
psol=sp.solve(R['w2'],p)
print('phi\' from w2-eq:',psol)
pickle.dump((R,psol),open('sds_red.pkl','wb'))
