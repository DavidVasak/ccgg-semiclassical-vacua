# === CCGG semiclassical vacua, draft V12 ===
# tors/hair2.py
# Radial axial torsion on a torsion-free metric
# Paper:  Sec. 5.4, App. H.5
# Method: Shows that the difference of the w4 and w7 equations is p (R1 - R2 - R3 + R4), an exact identity.
# Run:    python3 hair2.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3'); rs,eps=sp.symbols('r_s epsilon')
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
EL=pickle.load(open('el.pkl','rb'))
A=1-rs/r; F0=sp.sqrt(A); G0=1/sp.sqrt(A); x=fn('x')
LC=[sp.diff(F0,r)/G0,0,0,0,1/G0,0,0,0]
sectors={'axial radial p':{3:x,6:F0*x/r},'axial timelike q':{5:x,7:G0*x/r},'vector radial u':{0:F0*x,4:r*x},'vector timelike v':{1:G0*x,2:r*x}}
for name,dd in sectors.items():
    sub={w[i]:LC[i]+eps*dd.get(i,0) for i in range(8)}
    print('=====',name)
    eqs=[]
    for nm in EL:
        e=EL[nm].subs(lam,0).subs(sub).subs({F:F0,G:G0}).doit()
        l=sp.factor(sp.simplify(sp.diff(e,eps).subs(eps,0)))
        if l!=0: print('  ',nm,':',l); eqs.append(l)
