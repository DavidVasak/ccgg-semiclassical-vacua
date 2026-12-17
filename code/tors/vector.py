# === CCGG semiclassical vacua, draft V12 ===
# tors/vector.py
# Vector-torsion sector of the static equations
# Paper:  Sec. 5.3 (vector torsion)
# Method: Restricts el.pkl to vector torsion (radial u, timelike z). Output: vector.pkl.
# Run:    python3 vector.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
EL=pickle.load(open('el.pkl','rb'))
u,v=fn('u'),fn('v')   # vector torsion T^i_jk = d^i_j V_k - d^i_k V_j, V_0=v (time), V_1=u (radial)
vec={w[0]:(sp.diff(F,r)+F*G*u)/G,w[1]:G*v,w[2]:r*v,w[3]:0,w[4]:(1+G*r*u)/G,w[5]:0,w[6]:0,w[7]:0}
res={}
for nm,eq in EL.items():
    x=sp.factor(sp.simplify(eq.subs(vec).doit())); res[nm]=x
    if nm in ('N','w2','w8','w3','w5','w1') or True:
        print(nm,':',x if len(str(x))<1500 else '(long, %d chars)'%len(str(x)),'\n')
pickle.dump(res,open('vector.pkl','wb'))
