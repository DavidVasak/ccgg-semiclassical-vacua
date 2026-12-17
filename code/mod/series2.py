# === CCGG semiclassical vacua, draft V12 ===
# mod/series2.py
# Regular-centre series as functions
# Paper:  Sec. 7.4
# Method: Lambdified series of centre_series.pkl in terms of k0, q0. Output: series_fun.pkl.
# Run:    python3 series2.py   (from code/mod/)
# ============================================================
import sympy as sp, pickle, dill, time
r=sp.Symbol('r'); T0=time.time()
eqs=pickle.load(open('centre_series.pkl','rb'))
f=sp.symbols('f1:5'); h=sp.symbols('h1:5'); k=sp.symbols('k0:4'); q=sp.symbols('q0:4')
s1=sp.solve([eqs['F'].coeff(r,2),eqs['G'].coeff(r,2)],[f[0],h[0]],dict=True)[0]
new=[h[1],q[1],f[1],k[1]]
o2=[eqs[nm].coeff(r,p) for nm,p in (('w5',2),('w1',3),('F',4),('G',4))]
for e in o2:
    assert all(sp.diff(e,u1,u2)==0 for u1 in new for u2 in new), 'nonlinear'
A=sp.Matrix([[sp.cancel(sp.diff(e,u)) for u in new] for e in o2]); b=sp.Matrix([sp.cancel(-e.subs({u:0 for u in new})) for e in o2])
fs1=sp.lambdify([k[0],q[0]],[s1[f[0]],s1[h[0]]],'numpy')
fA=sp.lambdify([k[0],q[0],f[0],h[0]],A,'numpy'); fb=sp.lambdify([k[0],q[0],f[0],h[0]],b,'numpy')
dill.settings['recurse']=True
dill.dump((fs1,fA,fb),open('series_fun.pkl','wb'))
print('ok %.1fs'%(time.time()-T0), 'free symbols in A:',A.free_symbols)
