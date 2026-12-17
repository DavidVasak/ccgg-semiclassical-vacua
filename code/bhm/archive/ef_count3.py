# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ef_count3.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ef_count3.py).
# ============================================================
# Dimension of analytic solutions near a point r0 (regular point or Killing horizon), linearised around a background,
# for the gauge-fixed EF system {h, sigma, a1, a2, P, Q}. Method: unknown Taylor coefficients up to order N+2,
# equations up to order N, rank of the null space projected on orders 0..K.
import sympy as sp, pickle, mpmath as mp, sys
mp.mp.dps=int(sys.argv[2]) if len(sys.argv)>2 else 50
r,eps=sp.symbols('r epsilon')
D=pickle.load(open('ef_EL.pkl','rb')); EL=D['EL']
E00,E01,E10,E11,rho=[sp.Function(n)(r) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[sp.Function(n)(r) for n in ('a1','a2','P','Q')]
h,sg=sp.Function('h')(r),sp.Function('sigma')(r)
gauge={E00:(1+h)/2,E01:-sg,E10:(h-1)/2,E11:-sg,rho:r}
funcs=[h,sg,a1,a2,P,Q]
EQ=[EL[k].subs(gauge).doit() for k in ('E00','E01','E10','E11','rho','a1','a2','P','Q')]
def linearise(bg):
    d=[sp.Function('d%d'%i)(r) for i in range(6)]
    out=[]
    for e in EQ:
        ex=e.subs({f:bg[f]+eps*dd for f,dd in zip(funcs,d)}).doit()
        ex=sp.diff(ex,eps).subs(eps,0).doit()
        ex=sp.expand(ex)
        terms={}
        for i,dd in enumerate(d):
            for k in range(3):
                dk=dd if k==0 else sp.Derivative(dd,(r,k))
                cf=ex.coeff(dk)
                if cf!=0: terms[(i,k)]=sp.lambdify(r,cf,'mpmath')
        out.append(terms)
    return out
def count(lin,r0,N,K):
    nf=6; NU=N+2; nunk=nf*(NU+1); rows=[]
    for terms in lin:
        R=[[mp.mpf(0)]*nunk for _ in range(N+1)]
        for (i,k),fn in terms.items():
            tc=mp.taylor(fn,r0,N)
            for n in range(k,NU+1):
                fac=mp.factorial(n)/mp.factorial(n-k)
                for m in range(N+1):
                    p=m+(n-k)
                    if p<=N: R[p][i*(NU+1)+n]+=tc[m]*fac
        rows+=R
    A=mp.matrix(rows)
    U,S,V=mp.svd_r(A)
    sv=[S[i] for i in range(min(A.rows,A.cols))]
    tol=mp.mpf(10)**(-int(sys.argv[3]) if len(sys.argv)>3 else -25)*max(sv)
    rank=sum(1 for x in sv if x>tol)
    # null space basis = rows of V beyond rank (V is n x n with rows as right singular vectors)
    nullvecs=[V[j,:] for j in range(rank,V.rows)]
    if len(sv)<nunk: pass
    idx=[i*(NU+1)+n for i in range(nf) for n in range(K+1)]
    Pm=mp.matrix(len(nullvecs),len(idx))
    for a,vec in enumerate(nullvecs):
        for b,ii in enumerate(idx): Pm[a,b]=vec[ii]
    if len(nullvecs)==0: return 0,0
    s2=mp.svd_r(Pm,compute_uv=False)
    tol2=mp.mpf(10)**(-15)*max(s2)
    prank=sum(1 for x in s2 if x>tol2)
    import numpy as np, scipy.linalg as sla
    low=[i*(NU+1)+n for i in range(nf) for n in range(2)]
    Pl=np.array([[float(vec[ii]) for ii in low] for vec in nullvecs])
    q,rr,piv=sla.qr(Pl,pivoting=True)
    labels=[(i,n) for i in range(nf) for n in range(2)]
    rk=int((np.abs(np.diag(rr))>1e-10*abs(rr[0,0])).sum())
    print('   rank on orders<2:',rk,' pivots (func,order):',[labels[p] for p in piv[:rk]])
    return len(nullvecs),prank
case=sys.argv[1]
if case=='schw':
    M=sp.Rational(1,10)
    bg={h:1-2*M/r,sg:sp.Integer(1),a1:-M/r**2,a2:sp.Integer(0),P:-M/r,Q:M/r-1}
    pts=[('horizon r=2M',2*M)]
else:
    exec(open('ef_Bbg.py').read())
    pts=[('cosmological horizon r=1/H',1/Hs)]
lin=linearise(bg)
for lab,r0 in pts:
    for N,K in ((10,4),):
        nd,pr=count(lin,mp.mpf(sp.N(r0,50)),N,K)
        print(case,lab,'N=%d K=%d: null dim %d, projected rank %d'%(N,K,nd,pr),flush=True)
