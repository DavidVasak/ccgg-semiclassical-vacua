# === CCGG semiclassical vacua, draft V12 ===
# mod/build2.py
# Numerical right-hand side of the radial ODE, stored with dill
# Paper:  Sec. 7.4
# Method: Substitutes the couplings into sector_eqs.pkl, writes the equations as A(r,Y) Y'' = b(r,Y)
#         together with the constraint, lambdifies A, b and the constraint with common-subexpression
#         elimination and stores the three functions with dill. Output: odefun_<g1>_<g3>_<c3>.pkl, read by
#         shoot2.py. The stored file holds Python byte code, so regenerate it when the Python version
#         changes (about a second).
# Run:    python3 build2.py 1 3 -2   (from code/mod/)
# ============================================================
import sympy as sp, pickle, time, dill, sys
r=sp.Symbol('r')
T0=time.time()
sec=pickle.load(open('sector_eqs.pkl','rb'))
g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
vals=[sp.Rational(x) for x in sys.argv[1:4]]   # g1 g3 c3 ; c1=g3/2, c2=0
cpl={g1:vals[0],c1:vals[1]/2,c2:0,c3:vals[2],Mp:1,lam:0}
fn=lambda nm: sp.Function(nm)(r)
F,G,w1,w5=fn('F'),fn('G'),fn('w1'),fn('w5')
Y=sp.symbols('F Fp w1 w1p w5 w5p G')
U=sp.symbols('Fpp w1pp w5pp Gp')
def tosym(e):
    e=e.subs({sp.Derivative(F,(r,2)):U[0],sp.Derivative(w1,(r,2)):U[1],sp.Derivative(w5,(r,2)):U[2]})
    e=e.subs({sp.Derivative(F,r):Y[1],sp.Derivative(w1,r):Y[3],sp.Derivative(w5,r):Y[5],sp.Derivative(G,r):U[3]})
    return e.subs({F:Y[0],w1:Y[2],w5:Y[4],G:Y[6]})
E={nm:sec[nm].subs(cpl) for nm in ('F','G','w1','w5')}
dG=sp.diff(E['G'],r)
rows=[tosym(E['F']),tosym(E['w1']),tosym(E['w5']),tosym(dG)]
print('subs done %.1fs'%(time.time()-T0),flush=True)
A=sp.Matrix([[sp.diff(e,u) for u in U] for e in rows])
b=sp.Matrix([-e.subs({u:0 for u in U}) for e in rows])
con=tosym(E['G'])
print('matrices %.1fs'%(time.time()-T0),flush=True)
fA=sp.lambdify([r]+list(Y),A,'numpy',cse=True); fb=sp.lambdify([r]+list(Y),b,'numpy',cse=True); fc=sp.lambdify([r]+list(Y),con,'numpy',cse=True)
print('lambdify %.1fs'%(time.time()-T0),flush=True)
dill.settings['recurse']=True
dill.dump((fA,fb,fc),open('odefun_%s.pkl'%'_'.join(a.replace('/','o') for a in sys.argv[1:4]),'wb'))
print('saved %.1fs'%(time.time()-T0),flush=True)
