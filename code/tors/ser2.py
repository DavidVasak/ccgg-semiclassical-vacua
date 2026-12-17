# === CCGG semiclassical vacua, draft V12 ===
# tors/ser2.py
# Regular-centre series, axial sector
# Paper:  Sec. 5.3 (axial torsion)
# Method: Truncated power series around a regular centre for the axial sector of axial.pkl, order by order.
# Run:    python3 ser2.py   (from code/tors/)
# ============================================================
# Truncated power-series analysis around a regular centre.
import sympy as sp, pickle, itertools
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
fn=lambda n: sp.Function(n)(r)
F,G,p,q=fn('F'),fn('G'),fn('p'),fn('q')
res=pickle.load(open('axial.pkl','rb'))
def trunc(e,n):
    P=sp.Poly(sp.expand(e),r)
    return sum(c*r**m[0] for m,c in P.terms() if m[0]<=n)
def tmul(a,b,n): return trunc(sp.expand(a*b),n)
def tpow(a,k,n):
    out=sp.Integer(1)
    for _ in range(k): out=tmul(out,a,n)
    return out
def evalseries(num,subs,n):
    # num: polynomial expression in function symbols; subs: dict symbol->series
    syms=list(subs.keys())
    P=sp.Poly(num,*syms,r)
    tot=0
    for mon,c in P.terms():
        term=sp.sympify(c)*r**mon[-1]
        if mon[-1]>n: continue
        for s,k in zip(syms,mon[:-1]):
            if k: term=tmul(term,tpow(subs[s],k,n),n)
        tot+=term
    return sp.expand(trunc(tot,n))
def analyse(sec,tor,parity,M,n):
    f=sp.symbols('f1:%d'%(M+1)); g=sp.symbols('h1:%d'%(M+1)); t=sp.symbols('t0:%d'%(M+1))
    Fs=1+sum(f[i]*r**(2*i+2) for i in range(M)); Gs=1+sum(g[i]*r**(2*i+2) for i in range(M))
    Ts=sum(t[i]*r**(2*i+parity) for i in range(M+1))
    D=sp.Derivative
    names={}
    def sym(fun,ser,k):
        s=sp.Symbol('%s_%d'%(fun.func.__name__,k)); names[s]=sp.diff(ser,r,k); return s
    rep={}
    for fun,ser in ((F,Fs),(G,Gs),(tor,Ts)):
        for k in (3,2,1): rep[D(fun,(r,k)) if k>1 else D(fun,r)]=sym(fun,ser,k)
        rep[fun]=sym(fun,ser,0)
    out=[]
    for nm,e in res[sec].items():
        if e==0: continue
        num=sp.numer(sp.together(e)).subs(rep)
        ser=evalseries(num,names,n)
        P=sp.Poly(ser,r)
        for m,c in sorted(P.terms(),key=lambda x:x[0][0]):
            out.append((nm,m[0],sp.factor(c)))
    return out,(f,g,t)
import sys
sec=sys.argv[1]
if sec=='p': out,(f,g,t)=analyse('p',p,2,3,8)
else: out,(f,g,t)=analyse('q',q,1,3,7)
pickle.dump((out,(f,g,t)),open('ser_%s.pkl'%sec,'wb'))
for nm,k,c in out:
    if k<=6: print(nm,k,':',c)
