# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/sds_test2.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/sds_test2.py).
# ============================================================
import sympy as sp, pickle
r=sp.Symbol('r'); beta,M,K=sp.symbols('beta M K'); p,pp,PH=sp.symbols('p pp PH')
R,psol=pickle.load(open('sds_red.pkl','rb'))
P=psol[0]
PP=sp.diff(P,r)+sp.diff(P,PH)*P
polys={}
for k,v in R.items():
    if k=='w2': continue
    e=sp.numer(sp.together(v.subs(pp,PP).subs(p,P)))
    e=sp.expand(e)
    polys[k]=sp.Poly(e,PH)
    print(k,'deg',polys[k].degree(),flush=True)
# numeric test: random values, look for common roots in PH
import random
vals={r:sp.Rational(3,5),M:sp.Rational(1,20),beta:sp.Rational(-7,10),K:sp.Rational(4,5)}
for k,pl in polys.items():
    q=sp.Poly(pl.as_expr().subs(vals),PH)
    print(k, [complex(z) for z in sp.Poly(q,PH).nroots()] if q.degree()>0 else q)
# symbolic: gcd of all
g=None
for k,pl in polys.items():
    g=pl if g is None else sp.gcd(g,pl)
print('gcd degree in PH:',sp.Poly(g,PH).degree())
pickle.dump(polys,open('sds_polys.pkl','wb'))
