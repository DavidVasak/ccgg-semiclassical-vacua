# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/sds_test.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/sds_test.py).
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
