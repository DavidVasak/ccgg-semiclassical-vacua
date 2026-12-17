# === CCGG semiclassical vacua, draft V12 ===
# tors/axial.py
# Axial-torsion sectors of the static equations
# Paper:  Sec. 5.3 (axial torsion), Table 7
# Method: Restricts el.pkl to the sectors with totally antisymmetric torsion (radial p and timelike y) and
#         separates evolution from constraint equations. Output: axial.pkl.
# Run:    python3 axial.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
EL=pickle.load(open('el.pkl','rb'))
p,q=fn('p'),fn('q')     # w4=p, w6=q ; axial torsion T_023=-2p/r, T_123=-2q/r
def sector(pp,qq,label):
    ax={w[0]:sp.diff(F,r)/G,w[1]:0,w[2]:0,w[3]:pp,w[4]:1/G,w[5]:qq,w[6]:F*pp/r,w[7]:G*qq/r}
    res={}
    print('=====',label)
    for nm,eq in EL.items():
        x=sp.factor(sp.simplify(eq.subs(ax).doit()))
        res[nm]=x; print(nm,':',x,'\n')
    return res
res={'p':sector(p,0,'radial axial vector: p only'),'q':sector(0,q,'timelike axial vector: q only')}
ax={w[0]:sp.diff(F,r)/G,w[1]:0,w[2]:0,w[3]:p,w[4]:1/G,w[5]:q,w[6]:F*p/r,w[7]:G*q/r}
print('===== both: algebraic/constraint equations')
for nm in ('N','w2','w8'):
    print(nm,':',sp.factor(sp.simplify(EL[nm].subs(ax).doit())),'\n')
pickle.dump(res,open('axial.pkl','wb'))
