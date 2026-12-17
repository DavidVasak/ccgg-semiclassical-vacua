# === CCGG semiclassical vacua, draft V12 ===
# soliton/energies2.py
# Energy signs with mode tracking
# Paper:  Sec. 7.2
# Method: As energies.py with explicit null vectors per multiplet.
# Run:    python3 energies2.py quadG_...pkl   (from code/soliton/)
# ============================================================
import sympy as sp, pickle, sys, collections, numpy as np
A,B,C=pickle.load(open(sys.argv[1],'rb'))
n=A.shape[0]; sig=sp.Symbol('sigma')
basis=[]
for a in range(1,4):
    for b in range(a,4):
        v=[0]*n; v[4*a+b]=1; v[4*b+a]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=sp.Matrix(basis).T
Mg=(sig**2*A+sig*(B-B.T)-C)*T
parent={}
def find(x):
    while parent.setdefault(x,x)!=x: x=parent[x]
    return x
for i in range(Mg.shape[0]):
    for j in range(Mg.shape[1]):
        if Mg[i,j]!=0: parent[find(('r',i))]=find(('c',j))
groups=collections.defaultdict(lambda:[[],[]])
for i in range(Mg.shape[0]):
    if any(Mg[i,j]!=0 for j in range(Mg.shape[1])): groups[find(('r',i))][0].append(i)
for j in range(Mg.shape[1]): groups[find(('c',j))][1].append(j)
An=np.array(A.tolist(),dtype=float); Cn=np.array(C.tolist(),dtype=float); Tn=np.array(T.tolist(),dtype=float)
for gk,(rr,cc) in groups.items():
    sub=Mg.extract(rr,cc)
    # roots: values where rank drops; use all maximal minors via sympy on small block
    r0=sub.subs(sig,sp.Rational(37,11)).rank()
    import itertools
    polys=[]
    for rows in itertools.combinations(range(len(rr)),r0):
        for cols in itertools.combinations(range(len(cc)),r0):
            d=sp.expand(sub.extract(list(rows),list(cols)).det())
            if d!=0: polys.append(sp.Poly(d,sig))
    g=polys[0]
    for p in polys[1:]: g=sp.gcd(g,p)
    roots=[rt for rt in sp.roots(g.as_expr(),sig) if rt!=0]
    for rt in roots:
        z=complex(rt)
        if z.imag<=0: continue
        Mz=np.array(sub.subs(sig,rt).evalf().tolist(),dtype=complex)
        u,s,vh=np.linalg.svd(Mz)
        null=vh[np.abs(s)<1e-9*max(s)].conj() if max(s)>0 else vh.conj()
        for vr in null:
            X=Tn[:,cc]@vr
            w=z.imag
            E=0.25*(w*w*np.real(X.conj()@An@X)-np.real(X.conj()@Cn@X))
            print('block %dx%d  m^2=%.4f  mode energy %+.3e'%(len(rr),len(cc),w*w,E))
