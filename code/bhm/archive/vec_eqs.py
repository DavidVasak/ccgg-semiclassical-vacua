# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/vec_eqs.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/vec_eqs.py).
# ============================================================
import sympy as sp, pickle
r=sp.Symbol('r'); g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
EL=pickle.load(open('../mod/static_EL_c3.pkl','rb'))
F,G,u,z=[sp.Function(n)(r) for n in ('F','G','u','z')]
w=[sp.Function('w%d'%i)(r) for i in range(1,9)]
sub={w[0]:sp.diff(F,r)/G+F*u, w[1]:G*z, w[2]:r*z, w[4]:1/G+r*u, w[3]:0, w[5]:0, w[6]:0, w[7]:0}
par={c2:0,c3:0,c1:sp.Rational(5,14),g1:sp.Rational(7,3),Mp:1,lam:0}
out={k:sp.numer(sp.together(sp.simplify(EL[k].subs(par).subs(sub).doit()))) for k in ('F','N','G','rho','w1','w2','w3','w5')}
pickle.dump(out,open('vec_eqs.pkl','wb'))
