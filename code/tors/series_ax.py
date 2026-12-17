# === CCGG semiclassical vacua, draft V12 ===
# tors/series_ax.py
# Regular-centre series of the axial sector, higher orders
# Paper:  Sec. 5.3
# Method: Same as ser2.py to higher order. Output: ser_p.pkl, ser_q.pkl (radial and timelike axial torsion).
# Run:    python3 series_ax.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle, sys
r=sp.symbols('r'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
fn=lambda n: sp.Function(n)(r)
F,G,p,q=fn('F'),fn('G'),fn('p'),fn('q')
res=pickle.load(open('axial.pkl','rb'))
def run(sec,tor,parity,M=4):
    eqs=[sp.numer(sp.together(e)) for e in res[sec].values() if e!=0]
    f=sp.symbols('f1:%d'%(M+1)); g=sp.symbols('g1_1:%d'%(M+1)); t=sp.symbols('t0:%d'%(M+1))
    Fs=1+sum(f[i]*r**(2*i+2) for i in range(M)); Gs=1+sum(g[i]*r**(2*i+2) for i in range(M))
    Ts=sum(t[i]*r**(2*i+parity) for i in range(M+1))
    unknown=list(f)+list(g)+list(t)
    coeffs=[]
    for e in eqs:
        ex=sp.expand(e.subs({F:Fs,G:Gs,tor:Ts}).doit())
        P=sp.Poly(ex,r)
        low=min(m[0] for m in P.monoms())
        for k in range(low,low+2*M-1):
            c=P.coeff_monomial(r**k)
            if c!=0: coeffs.append((k,sp.factor(c)))
    return coeffs,unknown,(f,g,t)
for sec,tor,par in (('p',p,2),('q',q,1)):
    coeffs,unknown,(f,g,t)=run(sec,tor,par,M=3)
    print('=====',sec,' lowest-order conditions')
    coeffs.sort(key=lambda x:x[0])
    for k,c in coeffs[:14]: print(k,':',c)
    # solve lowest orders for nontrivial torsion
    lowest=[c for k,c in coeffs[:14]]
    sol=sp.solve(lowest,[f[0],g[0],t[0],f[1],g[1],t[1]],dict=True)
    print('solutions:',sol)
