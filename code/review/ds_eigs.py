# === CCGG semiclassical vacua, draft V12 ===
# review/ds_eigs.py
# Exponents sigma of all homogeneous modes
# Paper:  Sec. 4.2-4.3, Tables 2 and 3, Fig. 9
# Method: Substitutes a background into ds_quad.pkl, eliminates gauge directions and solves det M(sigma) = 0
#         with M = sigma^2 A + sigma (B - B^T + 3H A) + 3H B - C, using mpmath at 40 digits; groups roots
#         into multiplets.
# Run:    python3 ds_eigs.py   (from code/review/)
# ============================================================
import sympy as sp, pickle, itertools, collections, mpmath as mp, sys, json
mp.mp.dps=40
A,B,C,lin=pickle.load(open('ds_quad.pkl','rb'))
H,cc,g1,c1,c3,lam=sp.symbols('H cc g1 c1 c3 lambda')
sig=sp.Symbol('sigma')
def analyse(name,vals):
    sub={k:sp.Float(v,40) if not isinstance(v,(sp.Rational,int)) else v for k,v in vals.items()}
    linv=[sp.N(x.subs(sub),20) for x in lin]
    n=A.shape[0]
    Hn=sub[H]
    # residual of background equations: 3H dL1/dxdot - dL1/dx
    # Background check: the linear terms must satisfy the Euler-Lagrange equations of the a^3-weighted action.
    res=max(abs(sp.N(3*Hn*linv[n+p]-linv[p])) for p in range(n))
    An=A.subs(sub); Bn=B.subs(sub); Cn=C.subs(sub)
    # Mode equation for X ~ exp(sigma t) from the a^3-weighted quadratic action, eq. (mode) of the paper.
    M=sig**2*An+sig*(Bn-Bn.T+3*Hn*An)+3*Hn*Bn-Cn
    # Gauge fixing: symmetric spatial tetrad perturbation (h_ab = h_ba) and h^i_0 removed; all connection
    # components kept.
    basis=[]
    for a_ in range(1,4):
        for b_ in range(a_,4):
            v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
    for k in range(16,n):
        v=[0]*n; v[k]=1; basis.append(v)
    T=sp.Matrix(basis).T
    Mg=(M*T).applyfunc(lambda x: sp.expand(x))
    # Union-find: split M(sigma) into decoupled blocks (rows and columns that share non-zero entries).
    parent={}
    def find(x):
        while parent.setdefault(x,x)!=x: x=parent[x]
        return x
    for i in range(Mg.shape[0]):
        for j in range(Mg.shape[1]):
            if abs(sp.N(Mg[i,j].subs(sig,sp.Rational(7,3))))>1e-25 or Mg[i,j].has(sig) and sp.Poly(Mg[i,j],sig).coeffs()!=[0]:
                if any(abs(cf)>1e-25 for cf in sp.Poly(Mg[i,j],sig).coeffs()): parent[find(('r',i))]=find(('c',j))
    groups=collections.defaultdict(lambda:[[],[]])
    for i in range(Mg.shape[0]):
        if find(('r',i))!=('r',i) or any(find(('c',j))==find(('r',i)) for j in range(Mg.shape[1])):
            groups[find(('r',i))][0].append(i)
    for j in range(Mg.shape[1]): groups[find(('c',j))][1].append(j)
    out=[]
    for gk,(rr,cols) in groups.items():
        if not rr: continue
        sub_=Mg.extract(rr,cols)
        test=sp.Matrix(sub_.subs(sig,sp.Rational(37,11))).evalf(30)
        r0=min(len(rr),len(cols))
        # numeric rank
        import numpy as np
        sv=np.linalg.svd(np.array(test.tolist(),dtype=float),compute_uv=False)
        r0=int(sum(sv>1e-9*sv[0]))
        rootsets=[]
        # Exponents of a block: common roots of several maximal minors (robust against spurious roots of one
        # minor).
        for rows in itertools.combinations(range(len(rr)),r0):
            for cs in itertools.combinations(range(len(cols)),r0):
                d=sp.expand(sub_.extract(list(rows),list(cs)).det(method='berkowitz'))
                if d==0: continue
                p=sp.Poly(d,sig)
                cf=[complex(c_) for c_ in p.all_coeffs()]
                if max(abs(c_) for c_ in cf)<1e-20: continue
                import numpy as np
                cfa=np.array(cf); sc=max(abs(cfa))
                cfa=cfa/sc
                while len(cfa)>1 and abs(cfa[0])<1e-14: cfa=cfa[1:]
                nz=0
                while len(cfa)>1 and abs(cfa[-1])<1e-14: cfa=cfa[:-1]; nz+=1
                rts=list(np.roots(cfa))+[0j]*nz
                rootsets.append([complex(z) for z in rts])
            if len(rootsets)>=4: break
        common=[]
        if rootsets:
            for z in rootsets[0]:
                if all(any(abs(z-w)<1e-4*(1+abs(z)) for w in rs) for rs in rootsets[1:]):
                    common.append(z)
        out.append((len(rr),len(cols),r0,common))
    print('==',name,' background residual %.1e'%res)
    allr=[]
    for (nr,nc,r0,common) in out:
        print('  block %dx%d rank %d exponents:'%(nr,nc,r0),' '.join('%+.4f%+.4fi'%(z.real,z.imag) for z in sorted(common,key=lambda z:(z.real,z.imag))))
        allr+=common
    unst=[z for z in allr if z.real>1e-6]
    print('  growing modes:',len(unst), ' max Re sigma = %+.4f'%max([z.real for z in allr]+[0]))
    sys.stdout.flush()
g1v=sp.Rational(7,3); g3v=sp.Rational(5,7)
# flat check
analyse('flat (CCGG, sample couplings)',{H:0,cc:0,g1:g1v,c1:g3v/2,c3:0,lam:0})
# vacua B and A at lambda=0
G1,G3=mp.mpf(7)/3,mp.mpf(5)/7
qa=192*G1**2*G3; qb=-4*G1*(48+72*G3+15*G3**2); qc=3*G3*(4+G3)**2
for x2 in sorted([(-qb+s*mp.sqrt(qb**2-4*qa*qc))/(2*qa) for s in (1,-1)]):
    for sgn in (1,-1):
        c=sgn*mp.sqrt(x2); Hb=(4+G3-8*G1*c**2)/(8*G1*c)
        if Hb>0: analyse('torsionful vacuum c=%.6f H=%.6f'%(float(c),float(Hb)),{H:Hb,cc:c,g1:g1v,c1:g3v/2,c3:0,lam:0})
# torsion-free de Sitter, q=0 state: lambda=lambda0=3/(2 g1), H^2=lambda/3
l0=mp.mpf(3)/(2*G1); Hq=mp.sqrt(l0/3)
analyse('torsion-free de Sitter q=0, lambda=lambda0',{H:Hq,cc:Hq,g1:g1v,c1:g3v/2,c3:0,lam:sp.Rational(9,14)})
