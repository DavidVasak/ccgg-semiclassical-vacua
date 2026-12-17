# === CCGG semiclassical vacua, draft V12 ===
# mod/sector.py
# Static parity-even sector of the modified theory
# Paper:  Sec. 7.4
# Method: Restricts static_EL_c3.pkl to {F, G, w1, w5} and checks against the CCGG equations. Output:
#         sector_eqs.pkl.
# Run:    python3 sector.py   (from code/mod/)
# ============================================================
import sympy as sp, pickle
r=sp.Symbol('r')
EL=pickle.load(open('static_EL_c3.pkl','rb'))
old=pickle.load(open('../tors/el.pkl','rb'))
g1,c1,c2,c3,Mp,lam,g3=sp.symbols('g1 c1 c2 c3 Mp lambda g3')
fn=lambda nm: sp.Function(nm)(r)
F,G=fn('F'),fn('G'); w=[fn('w%d'%i) for i in range(1,9)]
# consistency check with the published CCGG reduction (c1=g3/2, c2=c3=0)
import random
random.seed(3)
vals={g1:sp.Rational(7,3),g3:sp.Rational(5,7),Mp:1,lam:sp.Rational(1,5)}
pol=lambda: sum(sp.Rational(random.randint(-5,5),7)*r**k for k in range(4))+1
fv={F:pol(),G:pol()}
for i in range(8): fv[w[i]]=pol()
r0=sp.Rational(6,5)
def ev(e):
    return sp.N(e.subs(fv).doit().subs(r,r0),15)
for nm in ('F','G','w1','w5','w3'):
    a=ev(EL[nm].subs({c1:g3/2,c2:0,c3:0}).subs(vals))
    b=ev(old[nm].subs(vals))
    print('check',nm,a,b,'ratio',a/b if b!=0 else None)
# sector: w2=w3=w4=w6=w7=w8=0
z={w[1]:0,w[2]:0,w[3]:0,w[5]:0,w[6]:0,w[7]:0}
sec={}
for nm,e in EL.items():
    es=sp.simplify(e.subs(z).doit())
    print(nm,'vanishes in sector' if es==0 else 'nonzero')
    sec[nm]=es
pickle.dump({k:sec[k] for k in ('F','G','w1','w5','rho')},open('sector_eqs.pkl','wb'))
# derivative orders
for nm in ('F','G','w1','w5','rho'):
    e=sec[nm]
    print(nm,{str(f):max([0]+[d.derivative_count for d in e.atoms(sp.Derivative) if d.expr==f]) for f in (F,G,w[0],w[4])})
