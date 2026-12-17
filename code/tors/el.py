# === CCGG semiclassical vacua, draft V12 ===
# tors/el.py
# Euler-Lagrange equations of the static reduction
# Paper:  Sec. 5.1, App. H
# Method: Varies the reduced Lagrangian of red.pkl with respect to the 12 radial functions (SymPy
#         euler_equations). Output: el.pkl, used by all static analyses.
# Run:    python3 el.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
L=pickle.load(open('red.pkl','rb'))['L']
Q=[F,N,G,rho]+w; names=['F','N','G','rho']+['w%d'%i for i in range(1,9)]
EL={}
for q,nm in zip(Q,names):
    eq=sp.diff(L,q)-sp.diff(sp.diff(L,sp.diff(q,r)),r)
    eq=eq.subs(sp.Derivative(N,r),0).subs(sp.Derivative(rho,(r,2)),0).subs(sp.Derivative(rho,r),1).subs({N:0,rho:r})
    EL[nm]=sp.together(sp.expand(eq.doit()))
pickle.dump(EL,open('el.pkl','wb'))
# torsion-free check with Schwarzschild-de Sitter
rs=sp.symbols('r_s'); A=1-rs/r-lam*r**2/3
tf={w[0]:sp.diff(F,r)/G,w[1]:0,w[2]:0,w[3]:0,w[4]:1/G,w[5]:0,w[6]:0,w[7]:0}
for nm in names:
    x=EL[nm].subs(tf).doit().subs({F:sp.sqrt(A),G:1/sp.sqrt(A)}).doit()
    print(nm, sp.simplify(x))
