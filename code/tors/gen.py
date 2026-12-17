# === CCGG semiclassical vacua, draft V12 ===
# tors/gen.py
# General static torsion with a regular centre: series analysis
# Paper:  Sec. 5.3 (tensor torsion, at most six parameters)
# Method: Expands all parity-even functions around r = 0 at the sample couplings and solves the series
#         conditions order by order. Output: gen_<n>_<m>.pkl.
# Run:    python3 gen.py nmin nmax   (from code/tors/)
# ============================================================
# General static spherically symmetric torsion, smooth at the centre: series analysis at sample couplings
import sympy as sp, pickle, sys, time
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
vals={g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)}
EL={k:v.subs(vals) for k,v in pickle.load(open('el.pkl','rb')).items()}
M=int(sys.argv[1]); n=int(sys.argv[2])       # M coefficients per function, truncate at r^n
f=sp.symbols('f1:%d'%(M+1)); h=sp.symbols('h1:%d'%(M+1))
k=[sp.symbols('k%d_0:%d'%(i,M)) for i in range(1,9)]
Fs=1+sum(f[i]*r**(2*i+2) for i in range(M)); Gs=1+sum(h[i]*r**(2*i+2) for i in range(M))
ks=[sum(k[i][j]*r**(2*j) for j in range(M)) for i in range(8)]
def ser(e,nn): return sp.series(e,r,0,nn+1).removeO()
Ginv=ser(1/Gs,n+2)
ws=[ser(sp.diff(Fs,r)*Ginv,n+2)+Fs*r*ks[0], Gs*(ks[1]+r**2*ks[2]), r*ks[1], r**2*ks[3],
    Ginv-r**2*ks[5], r*(ks[6]-r**2*ks[7]), Fs*r*ks[4], Gs*ks[6]]
def trunc(e,nn):
    P=sp.Poly(sp.expand(e),r); return sum(c*r**m[0] for m,c in P.terms() if m[0]<=nn)
def tmul(a,b,nn): return trunc(sp.expand(a*b),nn)
names={}; rep={}
for fun,s,nm in [(F,Fs,'F'),(G,Gs,'G')]+[(w[i],ws[i],'w%d'%(i+1)) for i in range(8)]:
    for d in (2,1):
        sy=sp.Symbol('%s_d%d'%(nm,d)); names[sy]=sp.expand(sp.diff(s,r,d)); rep[sp.Derivative(fun,(r,d)) if d>1 else sp.Derivative(fun,r)]=sy
    sy=sp.Symbol('%s_d0'%nm); names[sy]=sp.expand(s); rep[fun]=sy
syms=list(names.keys())
out=[]
for nm,e in EL.items():
    t0=time.time()
    num=sp.numer(sp.together(e)).subs(rep)
    P=sp.Poly(num,*syms,r)
    # lowest r-power present bounds what we need; evaluate with truncation at n_eff
    tot=0; cache={}
    def pw(s,p):
        if (s,p) not in cache:
            cache[(s,p)]=sp.Integer(1) if p==0 else tmul(pw(s,p-1),names[s],nmax)
        return cache[(s,p)]
    nmax=n+6
    for mon,c in P.terms():
        if mon[-1]>nmax: continue
        term=c*r**mon[-1]
        for s,p in zip(syms,mon[:-1]):
            if p: term=tmul(term,pw(s,p),nmax)
        tot+=term
    tot=sp.expand(tot)
    if tot==0: continue
    PP=sp.Poly(tot,r); low=min(m[0] for m in PP.monoms())
    for m,c in PP.terms():
        if m[0]<low+n: out.append((nm,m[0]-low,sp.factor(c)))
    print(nm,'lowest power',low,'time %.0fs'%(time.time()-t0),flush=True)
pickle.dump((out,f,h,k),open('gen_%d_%d.pkl'%(M,n),'wb'))
