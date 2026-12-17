# === CCGG semiclassical vacua, draft V12 ===
# tors/solve_q.py
# Timelike axial torsion at a regular centre
# Paper:  Sec. 5.3
# Method: Series conditions of ser_q.pkl up to sixth order; no solution with y0 != 0 for generic couplings.
# Run:    python3 solve_q.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
out,(f,h,t)=pickle.load(open('ser_q.pkl','rb'))
E={(nm,k):c for nm,k,c in out}
print(sorted(E.keys(),key=lambda x:(x[1],x[0])))
f1,f2,f3=f; h1,h2,h3=h; t0,t1,t2,t3=t
s={}
s[h1]=sp.solve(sp.expand(E[('F',4)]+3*E[('G',4)]),h1)[0]
s[t1]=sp.solve(E[('w6',3)],t1)[0].subs(s)
s[f2]=sp.solve(E[('w1',3)],f2)[0].subs(s)
s[h2]=sp.solve(E[('w5',4)],h2)[0].subs(s)
def red(e):
    e=e.subs(s).subs(s).subs(s); return sp.factor(sp.expand(e))
c4=red(E[('G',4)]); print('order 4 constraint:',c4)
# two expressions for t2
t2a=sp.solve(E[('w6',5)],t2)[0]; t2b=sp.solve(E[('w8',5)],t2)[0]
c5=red(t2a-t2b); print('order 5 compatibility:',c5)
c6=[red(E[(k,6)]) for k in ('F','G','rho')]
for c in c6: print('order 6:',c)
eqs=[sp.numer(sp.together(x)) for x in [c4,c5]+c6]
G=sp.groebner([e/t0**0 for e in eqs]+[1-sp.Symbol('z')*t0],sp.Symbol('z'),f1,t0,order='lex')
print('Groebner basis for t0!=0:')
for b in G.exprs: print('  ',sp.factor(b))
