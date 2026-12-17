# === CCGG semiclassical vacua, draft V12 ===
# bh/sds_test2.py
# Polynomial conditions r_s beta = 0, r_s = 0
# Paper:  Sec. 5.4 (item 1)
# Method: Output: sds_polys.pkl.
# Run:    python3 sds_test2.py   (from code/bh/)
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
