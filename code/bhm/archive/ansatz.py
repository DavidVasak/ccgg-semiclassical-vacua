# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ansatz.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ansatz.py).
# ============================================================
import sympy as sp, pickle, time
r=sp.Symbol('r'); g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
EL=pickle.load(open('../mod/static_EL_c3.pkl','rb'))
F,G=sp.Function('F')(r),sp.Function('G')(r)
w=[sp.Function('w%d'%i)(r) for i in range(1,9)]
phi=sp.Function('phi')(r); beta=sp.Symbol('beta')
# gradient vector torsion: v = (3/2) d ln Omega, ln Omega = beta*T + f(r), phi = f'
sub={w[0]:sp.diff(F,r)/G+F*phi/G, w[1]:G*beta/F, w[2]:r*beta/F, w[4]:1/G+r*phi/G, w[3]:0, w[5]:0, w[6]:0, w[7]:0}
par={c2:0,c3:0,c1:sp.Rational(5,14),g1:sp.Rational(7,3),Mp:1,lam:0}
out={}
for k,ex in EL.items():
    t0=time.time()
    e2=ex.subs(par).subs(sub).doit()
    e2=sp.simplify(sp.together(e2))
    out[k]=e2
    print(k, 'zero' if e2==0 else 'nonzero', 'ops=%d'%sp.count_ops(e2), '%.0fs'%(time.time()-t0), flush=True)
pickle.dump(out,open('grad_eqs.pkl','wb'))
