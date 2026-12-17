# === CCGG semiclassical vacua, draft V12 ===
# mod/ode.py
# First-order radial ODE of the sector
# Paper:  Sec. 7.4
# Method: Builds the numerical right-hand side and checks that the equations are linear in the second
#         derivatives. Writes only the marker file ode_ok. The stored right-hand side comes from build2.py.
# Run:    python3 ode.py   (from code/mod/)
# ============================================================
import sympy as sp, pickle, numpy as np
r=sp.Symbol('r')
sec=pickle.load(open('sector_eqs.pkl','rb'))
g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
def build(cpl):
    fn=lambda nm: sp.Function(nm)(r)
    F,G,w1,w5=fn('F'),fn('G'),fn('w1'),fn('w5')
    Y=sp.symbols('F Fp w1 w1p w5 w5p G')
    Fpp,w1pp,w5pp,Gp=sp.symbols('Fpp w1pp w5pp Gp')
    rep=[(sp.Derivative(F,(r,2)),Fpp),(sp.Derivative(w1,(r,2)),w1pp),(sp.Derivative(w5,(r,2)),w5pp),
         (sp.Derivative(F,r),Y[1]),(sp.Derivative(w1,r),Y[3]),(sp.Derivative(w5,r),Y[5]),(sp.Derivative(G,r),Gp),
         (F,Y[0]),(w1,Y[2]),(w5,Y[4]),(G,Y[6])]
    E={}
    for nm in ('F','G','w1','w5'):
        e=sec[nm].subs(cpl)
        E[nm]=sp.numer(sp.together(e))
    dG=sp.diff(E['G'],r)       # total derivative of the constraint
    E['dG']=dG
    rows=[]
    for nm in ('F','w1','w5','dG'):
        e=E[nm]
        for a,b in rep: e=e.subs(a,b)
        rows.append(sp.expand(e))
    U=[Fpp,w1pp,w5pp,Gp]
    A=sp.Matrix([[sp.diff(e,u) for u in U] for e in rows])
    b=sp.Matrix([-(e.subs({u:0 for u in U})) for e in rows])
    for e in rows:
        assert all(sp.diff(e,u1,u2)==0 for u1 in U for u2 in U)
    con=E['G']
    for a,bb in rep: con=con.subs(a,bb)
    fA=sp.lambdify([r]+list(Y),A,'numpy'); fb=sp.lambdify([r]+list(Y),b,'numpy'); fc=sp.lambdify([r]+list(Y),con,'numpy')
    return fA,fb,fc
if __name__=='__main__':
    cpl={g1:1,c1:sp.Rational(3,2),c2:0,c3:-2,Mp:1,lam:0}
    fA,fb,fc=build(cpl)
    pickle.dump(None,open('ode_ok','wb'))
    print('built')
