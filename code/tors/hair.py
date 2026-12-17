# === CCGG semiclassical vacua, draft V12 ===
# tors/hair.py
# Linear torsion perturbations on Schwarzschild
# Paper:  Sec. 5.4 (torsion outside a horizon), App. H.5
# Method: Linearises el.pkl around Schwarzschild (lambda = 0) and separates the parity-odd torsion. Output:
#         hair_odd.pkl.
# Run:    python3 hair.py   (from code/tors/)
# ============================================================
# Linear torsion perturbations on the Schwarzschild background (lambda=0)
import sympy as sp, pickle
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3'); rs,eps=sp.symbols('r_s epsilon')
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
EL=pickle.load(open('el.pkl','rb'))
A=1-rs/r; F0=sp.sqrt(A); G0=1/sp.sqrt(A)
d=[fn('d%d'%i) for i in range(1,9)]; dF,dG=fn('dF'),fn('dG')
LC=[sp.diff(F0,r)/G0,0,0,0,1/G0,0,0,0]
def lin(nm,active,metric=False):
    sub={w[i]:LC[i]+(eps*d[i] if i in active else 0) for i in range(8)}
    # note: w1, w5 LC parts depend on the metric; perturb consistently
    Fp=F0+(eps*dF if metric else 0); Gp=G0+(eps*dG if metric else 0)
    sub[w[0]]=sp.diff(Fp,r)/Gp+(eps*d[0] if 0 in active else 0); sub[w[4]]=1/Gp+(eps*d[4] if 4 in active else 0)
    e=EL[nm].subs(lam,0).subs(sub).subs({F:Fp,G:Gp}).doit()
    return sp.simplify(sp.diff(e,eps).subs(eps,0))
print('zeroth order check:',[sp.simplify(EL[k].subs(lam,0).subs({w[i]:LC[i] for i in range(8)}).subs({F:F0,G:G0}).doit()) for k in ('w1','w5','F')])
odd=[3,5,6,7]
res={}
for nm in ('w4','w6','w7','w8','N','w2'):
    res[nm]=sp.factor(lin(nm,odd)); print('ODD',nm,':',res[nm],'\n')
pickle.dump(res,open('hair_odd.pkl','wb'))
