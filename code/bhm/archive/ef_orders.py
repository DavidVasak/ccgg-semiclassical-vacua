# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ef_orders.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ef_orders.py).
# ============================================================
import sympy as sp, pickle
r=sp.Symbol('r')
D=pickle.load(open('ef_EL.pkl','rb')); EL=D['EL']
E00,E01,E10,E11,rho=[sp.Function(n)(r) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[sp.Function(n)(r) for n in ('a1','a2','P','Q')]
h,sg=sp.Function('h')(r),sp.Function('sigma')(r)
gauge={E00:(1+h)/2,E01:-sg,E10:(h-1)/2,E11:-sg,rho:r}
funcs=[h,sg,a1,a2,P,Q]
for k in ('E00','E01','E10','E11','rho','a1','a2','P','Q'):
    ex=sp.numer(sp.together(EL[k].subs(gauge).doit()))
    o={str(f.func):max([0]+[dd.derivative_count for dd in ex.atoms(sp.Derivative) if dd.expr==f]) for f in funcs}
    # coefficient of highest derivatives (does it vanish at h=0?)
    hd=[]
    for f in funcs:
        if o[str(f.func)]==2:
            cf=sp.factor(ex.coeff(sp.Derivative(f,(r,2))))
            hd.append((str(f.func),cf))
    print(k,o)
    for nm,cf in hd: print('     d2',nm,':',cf)
