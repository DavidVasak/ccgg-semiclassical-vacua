# === CCGG semiclassical vacua, draft V12 ===
# soliton/spectrum2S.py
# Gauge-fixed spectrum, symbolic couplings
# Paper:  Sec. 4.2
# Method: As spectrum2.py with symbolic g1, g3.
# Run:    python3 spectrum2S.py   (from code/soliton/)
# ============================================================
import sympy as sp, pickle, sys, random
A,B,C=pickle.load(open(sys.argv[1],'rb'))
n=A.shape[0]
sig=sp.Symbol('sigma')
M=sig**2*A+sig*(B-B.T)-C        # EL equations: M X = 0 for X e^{sigma t}
# variables: first 16 are h[i,mu] (row-major i,mu), then 24 omegas
eta=[1,-1,-1,-1]
# gauge conditions: h_{[i mu]} = 0 with h_{i mu} = eta_ii h^i_mu ; h^i_0 = 0
# parametrise h^i_mu (i,mu spatial-or-not) by symmetric spatial part only: h^a_b with eta_aa h^a_b symmetric -> h^a_b = h^b_a
cols=[]
basis=[]
for a in range(1,4):
    for b in range(a,4):
        v=[0]*n
        v[4*a+b]=1; v[4*b+a]=1
        basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=sp.Matrix(basis).T          # n x 30
Mg=M*T
print('reduced',Mg.shape)
# block structure
rows=range(Mg.shape[0]); colsr=range(Mg.shape[1])
adj={}
import collections
parent={}
def find(x):
    while parent.setdefault(x,x)!=x: x=parent[x]
    return x
def union(a,b): parent[find(a)]=find(b)
for i in rows:
    for j in colsr:
        if Mg[i,j]!=0: union(('r',i),('c',j))
groups=collections.defaultdict(lambda:[[],[]])
for i in rows:
    if any(Mg[i,j]!=0 for j in colsr): groups[find(('r',i))][0].append(i)
for j in colsr: groups[find(('c',j))][1].append(j)
res=[]
for gk,(rr,cc) in groups.items():
    sub=Mg.extract(rr,cc)
    # generic rank
    r0=sub.subs({sig:sp.Rational(37,11),sp.Symbol('g1'):sp.Rational(7,3),sp.Symbol('c1'):sp.Rational(2,7),sp.Symbol('c2'):sp.Rational(-3,11),sp.Symbol('c3'):sp.Rational(5,13)}).rank()
    # combine rows randomly to a square r0 x r0 against columns: need rank drop of sub
    polys=[]
    for trial in range(2):
        random.seed(trial+1)
        Q=sp.Matrix(r0,len(rr),lambda a,b: random.randint(-5,5))
        Pm=sp.Matrix(len(cc),r0,lambda a,b: random.randint(-5,5)) if len(cc)>r0 else sp.eye(len(cc))
        d=sp.expand((Q*sub*Pm).det(method='berkowitz'))
        polys.append(sp.Poly(d,sig))
    gpoly=sp.gcd(polys[0],polys[1])
    gpoly=sp.Poly(sp.factor(gpoly.as_expr()),sig)
    print('block rows',len(rr),'cols',len(cc),'rank',r0,' gcd:',sp.factor(gpoly.as_expr()))
    res.append(gpoly.as_expr())
