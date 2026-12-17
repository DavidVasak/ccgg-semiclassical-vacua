# === CCGG semiclassical vacua, draft V12 ===
# mod/centre.py
# Regular-centre expansion of the sector
# Paper:  Sec. 7.4
# Method: Lowest orders of the sector equations at r = 0. Output: centre_series.pkl.
# Run:    python3 centre.py   (from code/mod/)
# ============================================================
import sympy as sp, pickle
r=sp.Symbol('r')
sec=pickle.load(open('sector_eqs.pkl','rb'))
g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
cpl={g1:1,c1:sp.Rational(3,2),c2:0,c3:-2,Mp:1,lam:0}
fn=lambda nm: sp.Function(nm)(r)
F,G,w1,w5=fn('F'),fn('G'),fn('w1'),fn('w5')
M=4
f=sp.symbols('f1:%d'%(M+1)); h=sp.symbols('h1:%d'%(M+1)); k=sp.symbols('k0:%d'%M); q=sp.symbols('q0:%d'%M)
Fs=1+sum(f[i]*r**(2*i+2) for i in range(M))
Gs=1+sum(h[i]*r**(2*i+2) for i in range(M))
# w1 = F'/G + F r K(r), w5 = 1/G - r^2 Q(r)  (K, Q even series)
Ks=sum(k[i]*r**(2*i) for i in range(M)); Qs=sum(q[i]*r**(2*i) for i in range(M))
w1s=sp.diff(Fs,r)/Gs+Fs*r*Ks; w5s=1/Gs-r**2*Qs
subs={F:Fs,G:Gs,w1:w1s,w5:w5s}
eqs={}
for nm in ('F','G','w1','w5'):
    e=sec[nm].subs(cpl).subs(subs).doit()
    e=sp.series(sp.together(e),r,0,7).removeO()
    eqs[nm]=sp.expand(e)
    print(nm,'lowest terms:',[ (p, sp.factor(eqs[nm].coeff(r,p))) for p in range(-3,3) if eqs[nm].coeff(r,p)!=0][:3])
pickle.dump(eqs,open('centre_series.pkl','wb'))
