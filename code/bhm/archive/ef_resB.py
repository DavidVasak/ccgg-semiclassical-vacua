# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ef_resB.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ef_resB.py).
# ============================================================
import sympy as sp, pickle, mpmath as mp
mp.mp.dps=90
r=sp.Symbol('r')
D=pickle.load(open('ef_EL.pkl','rb')); EL=D['EL']
E00,E01,E10,E11,rho=[sp.Function(n)(r) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[sp.Function(n)(r) for n in ('a1','a2','P','Q')]
h,sg=sp.Function('h')(r),sp.Function('sigma')(r)
gauge={E00:(1+h)/2,E01:-sg,E10:(h-1)/2,E11:-sg,rho:r}
B=pickle.load(open('Bout.pkl','rb')); Hs=B['H']
print('H digits:',sp.N(Hs,55))
bg={h:1-Hs**2*r**2,sg:sp.Integer(-1),a1:B['conn']['a1'],a2:B['conn']['a2'],P:B['conn']['P'],Q:B['conn']['Q']}
for k,ex in EL.items():
    e2=ex.subs(gauge).subs(bg).doit()
    print(k, sp.N(e2.subs(r,sp.Rational(1,2)),30))
