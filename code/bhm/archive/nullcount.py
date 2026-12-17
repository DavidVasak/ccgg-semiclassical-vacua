# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/nullcount.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/nullcount.py).
# ============================================================
# dimension of the local space of static solutions near vacuum B, counted by Taylor series of the
# linearised equations at a regular point r0 (gradient ansatz and full parity-even sector)
import sympy as sp, pickle, mpmath as mp, numpy as np, sys
r,eps,s=sp.symbols('r epsilon s')
F,G,phi=[sp.Function(n)(r) for n in ('F','G','phi')]; beta=sp.Symbol('beta')
w=[sp.Function('w%d'%i)(r) for i in range(1,9)]
G1,G3=mp.mpf(7)/3,mp.mpf(5)/7
qa=192*G1**2*G3; qb=-4*G1*(48+72*G3+15*G3**2); qc=3*G3*(4+G3)**2
x2=(-qb-mp.sqrt(qb**2-4*qa*qc))/(2*qa); c=mp.sqrt(x2); H=(4+G3-8*G1*c**2)/(8*G1*c)
Hs,cs=sp.Float(H,30),sp.Float(c,30); b=cs-Hs
FB=sp.sqrt(1-Hs**2*r**2); GB=1/FB; phiB=-b*Hs*r/(1-Hs**2*r**2)
bg={F:FB,G:GB,phi:phiB}
bgw={F:FB,G:GB,w[0]:sp.diff(FB,r)/GB+FB*phiB/GB,w[1]:GB*b/FB,w[2]:r*b/FB,w[4]:1/GB+r*phiB/GB}
r0=sp.Rational(1,2); N=int(sys.argv[2]) if len(sys.argv)>2 else 10
def count(eqs,funcs,bgsub,extra):
    d=[sp.Function('d%d'%i)(r) for i in range(len(funcs))]
    lin=[]
    for e in eqs:
        ex=e.subs({f:bgsub[f]+eps*dd for f,dd in zip(funcs,d)})
        if extra is not None: ex=ex.subs(extra[0],extra[1]+eps*extra[2])
        ex=sp.diff(ex,eps).subs(eps,0).doit()
        lin.append(ex)
    # Taylor coefficients
    coef=[[sp.Symbol('a%d_%d'%(i,k)) for k in range(N+1)] for i in range(len(funcs))]
    unknowns=[x for row in coef for x in row]
    if extra is not None: unknowns.append(extra[2])
    poly={dd:sum(coef[i][k]*(r-r0)**k for k in range(N+1)) for i,dd in enumerate(d)}
    rows=[]
    for ex in lin:
        e2=ex.subs(poly).doit().subs(r,r0+s)
        ser=sp.series(e2,s,0,N-1).removeO()
        for k in range(N-1):
            ck=sp.expand(ser.coeff(s,k))
            rows.append([complex(sp.N(ck.coeff(u),20)) for u in unknowns])
    A=np.array(rows)
    sv=np.linalg.svd(A,compute_uv=False)
    rank=int(sum(sv>1e-9*sv[0]))
    return len(unknowns)-rank, len(unknowns), rank
mode=sys.argv[1]
if mode=='grad':
    E=pickle.load(open('grad_eqs.pkl','rb'))
    eqs=[sp.numer(sp.together(E[k])) for k in ('F','N','G','rho','w1','w2','w3','w5')]
    print('gradient ansatz N=%d: null dim, unknowns, rank ='%N, count(eqs,[F,G,phi],bg,(beta,b,sp.Symbol('db'))))
else:
    E=pickle.load(open('sector6_eqs.pkl','rb'))
    eqs=[E[k] for k in ('F','N','G','rho','w1','w2','w3','w5')]
    print('even sector N=%d: null dim, unknowns, rank ='%N, count(eqs,[F,G,w[0],w[1],w[2],w[4]],bgw,None))
