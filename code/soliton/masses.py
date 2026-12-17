# === CCGG semiclassical vacua, draft V12 ===
# soliton/masses.py
# Leading behaviour of the static equations at large r
# Paper:  Sec. 4.2 (Yukawa masses)
# Method: Leading powers of el.pkl around flat space. Output: lead.pkl.
# Run:    python3 masses.py   (from code/soliton/)
# ============================================================
import sympy as sp, pickle
r=sp.Symbol('r',positive=False)
r=sp.Symbol('r')
E=pickle.load(open('../tors/el.pkl','rb'))
g1,g3,Mp,lam=sp.symbols('g1 g3 Mp lambda')
print([str(x) for x in list(E.values())[0].free_symbols])
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
eps,m=sp.symbols('epsilon m')
A=sp.symbols('A0:12')
ex=sp.exp(-m*r)
bg={F:1+eps*A[0]*ex, N:eps*A[1]*ex, G:1+eps*A[2]*ex, rho:r,
    w[0]:eps*A[3]*ex, w[1]:eps*A[4]*ex, w[2]:eps*A[5]*ex, w[3]:eps*A[6]*ex,
    w[4]:1+eps*A[7]*ex, w[5]:eps*A[8]*ex, w[6]:eps*A[9]*ex, w[7]:eps*A[10]*ex}
names=list(E.keys()); print(names)
rows=[]
syms=[g1,g3,Mp,lam]
for nm in names:
    e=E[nm]
    e=e.subs(bg).doit()
    e=e.subs(lam,0)
    lin=sp.diff(e,eps).subs(eps,0)
    lin=sp.simplify(lin/ex)
    # leading large-r behaviour: series in 1/r
    x=sp.Symbol('x',positive=True)
    lx=sp.simplify(lin.subs(r,1/x))
    lead=sp.limit(lx*x**0,x,0) if False else None
    num=sp.numer(sp.together(lx)); den=sp.denom(sp.together(lx))
    num=sp.expand(num); den=sp.expand(den)
    # lowest power of x in num minus lowest in den gives leading behaviour
    pn=sp.Poly(num,x); pd=sp.Poly(den,x)
    ln=min(mm[0] for mm in pn.monoms()); ld=min(mm[0] for mm in pd.monoms())
    lead=sp.factor(pn.coeff_monomial(x**ln)/pd.coeff_monomial(x**ld))
    rows.append((nm,ln-ld,lead))
    print(nm,'order x^',ln-ld,':',lead)
pickle.dump(rows,open('lead.pkl','wb'))
