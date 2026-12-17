# === CCGG semiclassical vacua, draft V12 ===
# bh/checkB.py
# Vacuum B in static form
# Paper:  Sec. 5.4, eq. (ABstatic)
# Method: Checks the static form of B in grad_eqs.pkl.
# Run:    python3 checkB.py   (from code/bh/)
# ============================================================
import sympy as sp, pickle, mpmath as mp
r=sp.Symbol('r'); beta=sp.Symbol('beta')
F,G,phi=[sp.Function(n)(r) for n in ('F','G','phi')]
E=pickle.load(open('grad_eqs.pkl','rb'))
for k in ('w2','N'):
    print(k,':',sp.factor(E[k]))
G1,G3=mp.mpf(7)/3,mp.mpf(5)/7
qa=192*G1**2*G3; qb=-4*G1*(48+72*G3+15*G3**2); qc=3*G3*(4+G3)**2
for x2 in [(-qb+s*mp.sqrt(qb**2-4*qa*qc))/(2*qa) for s in (1,-1)]:
  for sg in (1,-1):
    c=sg*mp.sqrt(x2); H=(4+G3-8*G1*c**2)/(8*G1*c)
    if H<=0: continue
    Hs,cs=sp.Float(H,30),sp.Float(c,30); b=cs-Hs
    Fx=sp.sqrt(1-Hs**2*r**2)
    sub={F:Fx,G:1/Fx,phi:-b*Hs*r/(1-Hs**2*r**2),beta:b}
    res={k:sp.N(sp.simplify(ex.subs(sub).doit()).subs(r,sp.Rational(3,10)),15) for k,ex in E.items() if ex!=0}
    print('c=%.6f H=%.6f'%(c,H), {k:float(abs(v)) for k,v in res.items()})
