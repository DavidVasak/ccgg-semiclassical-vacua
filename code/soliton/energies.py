# === CCGG semiclassical vacua, draft V12 ===
# soliton/energies.py
# Spectral polynomial and energy signs on Minkowski
# Paper:  Sec. 4.2, Sec. 7.2 (ghosts 0+, 1a, 2b)
# Method: Reads a quad*.pkl, computes gcd of the spectral polynomials and the energy of each oscillating
#         root.
# Run:    python3 energies.py quadG_1_3o2_0_-2.pkl   (from code/soliton/)
# ============================================================
import sympy as sp, pickle, sys, random, numpy as np
A,B,C=pickle.load(open(sys.argv[1],'rb'))
n=A.shape[0]; sig=sp.Symbol('sigma')
basis=[]
for a in range(1,4):
    for b in range(a,4):
        v=[0]*n; v[4*a+b]=1; v[4*b+a]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=sp.Matrix(basis).T
M=sig**2*A+sig*(B-B.T)-C
Mg=M*T
# find roots from gcd of two random projections of full reduced matrix (rank 30 generic?)
r0=Mg.subs(sig,sp.Rational(37,11)).rank()
polys=[]
for trial in range(2):
    random.seed(trial+7)
    Q=sp.Matrix(r0,Mg.shape[0],lambda a,b: random.randint(-3,3))
    d=sp.Poly(sp.expand((Q*Mg).det(method='berkowitz')),sig); polys.append(d)
g=sp.gcd(polys[0],polys[1]); print('spectral polynomial:',sp.factor(g.as_expr()))
roots=set()
for fac,mult in sp.factor_list(g.as_expr())[1]:
    for rt in sp.solve(fac,sig): roots.add(rt)
An=np.array(A.tolist(),dtype=float); Cn=np.array(C.tolist(),dtype=float); Tn=np.array(T.tolist(),dtype=float)
for rt in sorted(roots,key=lambda z: complex(z).imag):
    z=complex(rt)
    if abs(z)<1e-12: continue
    Mz=np.array(Mg.subs(sig,rt).evalf().tolist(),dtype=complex)
    u,s,vh=np.linalg.svd(Mz)
    null=vh[np.abs(s)<1e-8*max(s)].conj()
    if len(null)==0: null=vh[-1:].conj()
    for vr in null:
        X=Tn@vr
        w=z.imag
        E=0.25*(abs(w)**2*np.real(X.conj()@An@X)-np.real(X.conj()@Cn@X))
        print('sigma=%s  m^2=%.4f  energy sign: %+.3e'%(rt,(-z*z).real,E))
