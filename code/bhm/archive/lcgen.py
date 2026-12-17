# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/lcgen.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/lcgen.py).
# ============================================================
import sympy as sp, pickle
src=open('../bhm/ef_check.py').read(); exec(src.split("M=sp.Rational(1,10)")[0])
hf,sf=sp.Function('hh')(r),sp.Function('ss')(r)
c=lc_conn(hf,sf,0,0)
H0,H1,S0,S1=sp.symbols('H0 H1 S0 S1')
out={}
for k,vv in c.items():
    e=sp.simplify(vv).subs({sp.Derivative(hf,r):H1,sp.Derivative(sf,r):S1}).subs({hf:H0,sf:S0})
    out[str(k.func)]=e; print(k.func,'=',e)
pickle.dump(out,open('lc_general.pkl','wb'))
