# === CCGG semiclassical vacua, draft V12 ===
# tors/ser3n.py
# Regular-centre series, vector sector (sample couplings)
# Paper:  Sec. 5.3
# Method: As ser3.py with numeric sample couplings, to eighth order. Output: servn_<mode>.pkl.
# Run:    python3 ser3n.py u|z|uz   (from code/tors/)
# ============================================================
import sympy as sp, pickle, sys
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
fn=lambda n: sp.Function(n)(r)
F,G,u,v=fn('F'),fn('G'),fn('u'),fn('v')
vals={g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)}
res={k:x.subs(vals) for k,x in pickle.load(open('vector.pkl','rb')).items()}
def trunc(e,n):
    P=sp.Poly(sp.expand(e),r); return sum(c*r**m[0] for m,c in P.terms() if m[0]<=n)
def tmul(a,b,n): return trunc(sp.expand(a*b),n)
def tpow(a,k,n):
    out=sp.Integer(1)
    for _ in range(k): out=tmul(out,a,n)
    return out
def evalseries(num,subs,n):
    syms=list(subs.keys()); P=sp.Poly(num,*syms,r); tot=0
    for mon,c in P.terms():
        if mon[-1]>n: continue
        term=sp.sympify(c)*r**mon[-1]
        for s,k in zip(syms,mon[:-1]):
            if k: term=tmul(term,tpow(subs[s],k,n),n)
        tot+=term
    return sp.expand(trunc(tot,n))
mode=sys.argv[1]; M=int(sys.argv[3]); n=int(sys.argv[2])
f=sp.symbols('f1:%d'%(M+1)); h=sp.symbols('h1:%d'%(M+1)); a=sp.symbols('a0:%d'%(M+1)); b=sp.symbols('b0:%d'%(M+1))
Fs=1+sum(f[i]*r**(2*i+2) for i in range(M)); Gs=1+sum(h[i]*r**(2*i+2) for i in range(M))
us=sum(a[i]*r**(2*i+1) for i in range(M+1)) if mode in ('u','uv') else sp.Integer(0)
vs=sum(b[i]*r**(2*i) for i in range(M+1)) if mode in ('v','uv') else sp.Integer(0)
names={}; rep={}
for fun,ser in ((F,Fs),(G,Gs),(u,us),(v,vs)):
    for k in (3,2,1):
        s=sp.Symbol('%s_%d'%(fun.func.__name__,k)); names[s]=sp.diff(ser,r,k); rep[sp.Derivative(fun,(r,k)) if k>1 else sp.Derivative(fun,r)]=s
    s=sp.Symbol('%s_0'%fun.func.__name__); names[s]=ser; rep[fun]=s
out=[]
for nm,e in res.items():
    if e==0: continue
    num=sp.numer(sp.together(e)).subs(rep)
    ser=evalseries(num,names,n)
    if ser==0: continue
    P=sp.Poly(ser,r)
    for m,c in sorted(P.terms(),key=lambda x:x[0][0]): out.append((nm,m[0],sp.factor(c)))
pickle.dump((out,(f,h,a,b)),open('servn_%s.pkl'%mode,'wb'))
for nm,k,c in sorted(out,key=lambda x:(x[1],x[0])):
    if len(str(c))<700: print(nm,k,':',c)
