# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_inspect.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_inspect.py).
# ============================================================
import pickle, sympy as sp
D=pickle.load(open('tdep_mod.pkl','rb')); LIN,BG,B,Pt=D['LIN'],D['BG'],D['B'],D['Pt']
r=sp.Symbol('r'); Om=sp.Symbol('Omega')
for nm,ex in LIN.items():
    orders={}
    for k,f in Pt.items():
        o=max([d.derivative_count for d in ex.atoms(sp.Derivative) if d.expr==f]+[0 if ex.has(f) else -1])
        orders[k]=o
    ob={k:max([d.derivative_count for d in ex.atoms(sp.Derivative) if d.expr==f]+[0 if ex.has(f) else -1]) for k,f in B.items()}
    om_deg=sp.Poly(sp.expand(ex),Om).degree() if ex.has(Om) else 0
    print('%-4s perturbation orders %s | background orders %s | degree in Omega %d'%(nm,orders,ob,om_deg))
