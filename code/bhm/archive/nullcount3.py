# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/nullcount3.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/nullcount3.py).
# ============================================================
# local dimension of static solutions near vacuum B: Taylor series of the linearised equations at r0
import sympy as sp, pickle, mpmath as mp, numpy as np, sys
mp.mp.dps=60
r,eps=sp.symbols('r epsilon')
F,G,phi=[sp.Function(n)(r) for n in ('F','G','phi')]; beta=sp.Symbol('beta')
w=[sp.Function('w%d'%i)(r) for i in range(1,9)]
G1,G3=mp.mpf(7)/3,mp.mpf(5)/7
qa=192*G1**2*G3; qb=-4*G1*(48+72*G3+15*G3**2); qc=3*G3*(4+G3)**2
x2=(-qb-mp.sqrt(qb**2-4*qa*qc))/(2*qa); c=mp.sqrt(x2); H=(4+G3-8*G1*c**2)/(8*G1*c)
Hs,cs=sp.Float(H,50),sp.Float(c,50); b=cs-Hs
FB=sp.sqrt(1-Hs**2*r**2); GB=1/FB; phiB=-b*Hs*r/(1-Hs**2*r**2)
r0=mp.mpf(1)/2; N=int(sys.argv[2])
def lincoef(eqs,funcs,bgsub,extra=None):
    d=[sp.Function('d%d'%i)(r) for i in range(len(funcs))]
    out=[]
    for e in eqs:
        ex=e.subs({f:bgsub[f]+eps*dd for f,dd in zip(funcs,d)})
        if extra: ex=ex.subs(extra[0],extra[1]+eps*extra[2])
        ex=sp.expand(sp.diff(ex,eps).subs(eps,0).doit())
        terms={}
        for i,dd in enumerate(d):
            for k in range(3):
                dk=dd if k==0 else sp.Derivative(dd,(r,k))
                cf=ex.coeff(dk)
                if cf!=0: terms[(i,k)]=sp.lambdify(r,cf,'mpmath')
        if extra:
            cf=ex.coeff(extra[2])
            if cf!=0: terms[('x',0)]=sp.lambdify(r,cf,'mpmath')
        out.append(terms)
    return out
def count(lin,nf,extra=False):
    nunk=nf*(N+1)+(1 if extra else 0)
    rows=[]
    for terms in lin:
        # residual Taylor coefficients up to order N-2
        L=N-2
        R=[[mp.mpf(0)]*nunk for _ in range(L+1)]
        for key,fn in terms.items():
            tc=mp.taylor(fn,r0,L)
            if key[0]=='x':
                for m in range(L+1): R[m][nunk-1]+=tc[m]
                continue
            i,k=key
            # d_i^{(k)} = sum_n a_n n!/(n-k)! s^{n-k}
            for n in range(k,N+1):
                fac=mp.factorial(n)/mp.factorial(n-k)
                for m in range(L+1):
                    p=m+(n-k)
                    if p<=L: R[p][i*(N+1)+n]+=tc[m]*fac
        rows+=R
    A=mp.matrix(rows)
    U,S,V=mp.svd_r(A,full_matrices=True)
    sv=[S[i] for i in range(min(A.rows,A.cols))]
    tol=mp.mpf(10)**(-30)*sv[0]
    rank=sum(1 for x in sv if x>tol)
    nullv=[V[j,:] for j in range(rank,V.rows)]
    K=3
    idx=[i*(N+1)+n for i in range(nf) for n in range(K+1)]+([nunk-1] if extra else [])
    Pm=mp.matrix(len(nullv),len(idx))
    for a,vec in enumerate(nullv):
        for b_,ii in enumerate(idx): Pm[a,b_]=vec[ii]
    s2=mp.svd_r(Pm,compute_uv=False)
    pr=sum(1 for x in s2 if x>mp.mpf(10)**(-15)*max(s2))
    return nunk-rank, 'projected rank (K=3):', pr
mode=sys.argv[1]
if mode=='vec':
    u_,z_=sp.Function('u')(r),sp.Function('z')(r)
    E=pickle.load(open('vec_eqs.pkl','rb'))
    eqs=[E[k] for k in ('F','N','G','rho','w1','w2','w3','w5')]
    lin=lincoef(eqs,[F,G,u_,z_],{F:FB,G:GB,u_:phiB/GB,z_:b/FB})
    print('general vector sector N=%d:'%N, count(lin,4)); sys.exit()
if mode=='grad':
    E=pickle.load(open('grad_eqs.pkl','rb'))
    eqs=[sp.numer(sp.together(E[k])) for k in ('F','N','G','rho','w1','w2','w3','w5')]
    lin=lincoef(eqs,[F,G,phi],{F:FB,G:GB,phi:phiB},(beta,b,sp.Symbol('db')))
    print('gradient ansatz N=%d:'%N, count(lin,3,True))
else:
    E=pickle.load(open('sector6_eqs.pkl','rb'))
    eqs=[E[k] for k in ('F','N','G','rho','w1','w2','w3','w5')]
    bgw={F:FB,G:GB,w[0]:sp.diff(FB,r)/GB+FB*phiB/GB,w[1]:GB*b/FB,w[2]:r*b/FB,w[4]:1/GB+r*phiB/GB}
    lin=lincoef(eqs,[F,G,w[0],w[1],w[2],w[4]],bgw)
    print('even sector N=%d:'%N, count(lin,6))
