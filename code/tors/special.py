# === CCGG semiclassical vacua, draft V12 ===
# tors/special.py
# Axial sectors at the special couplings g3 = -Mp^2 and g3 = -3 Mp^2
# Paper:  Sec. 5.3
# Method: Repeats solve_p/solve_q at the two special couplings where lower orders degenerate.
# Run:    python3 special.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
# ---- q sector, special g3=-Mp^2
out,(f,h,t)=pickle.load(open('ser_q.pkl','rb')); E={(nm,k):c.subs(g3,-Mp**2) for nm,k,c in out}
f1,f2,f3=f; h1,h2,h3=h; t0,t1,t2,t3=t
s={}
s[h1]=sp.solve(sp.expand(E[('F',4)]+3*E[('G',4)]),h1)[0]
s[t1]=sp.solve(E[('w6',3)],t1)[0].subs(s)
s[f2]=sp.solve(E[('w1',3)],f2)[0].subs(s); s[h2]=sp.solve(E[('w5',4)],h2)[0].subs(s)
red=lambda e: sp.factor(sp.expand(e.subs(s).subs(s).subs(s)))
eqs=[red(E[('G',4)]),red(sp.solve(E[('w6',5)],t2)[0]-sp.solve(E[('w8',5)],t2)[0])]+[red(E[(k,6)]) for k in ('F','G','rho')]
eqs=[sp.numer(sp.together(x)) for x in eqs if x!=0]
z=sp.Symbol('z')
print('q sector, g3=-Mp^2:',[sp.factor(b) for b in sp.groebner(eqs+[1-z*t0],z,f1,t0,order='lex').exprs])
# ---- p sector, special g3=-3Mp^2
out,(f,h,t)=pickle.load(open('ser_p.pkl','rb')); E={(nm,k):c.subs(g3,-3*Mp**2) for nm,k,c in out}
print('p keys',sorted(set(k for _,k in E)))
f1,f2,f3=f; h1,h2,h3=h; t0,t1,t2,t3=t
s={h1:f1+lam/3}
s[f2]=sp.solve(E[('w1',4)],f2)[0].subs(s); s[h2]=sp.solve(E[('w5',4)],h2)[0].subs(s); s[t1]=sp.solve(E[('w4',4)],t1)[0].subs(s)
s[f3]=sp.solve(E[('w1',6)],f3)[0]; s[h3]=sp.solve(E[('w5',6)],h3)[0]; s[t2]=sp.solve(E[('w4',6)],t2)[0]
red=lambda e: sp.expand(e.subs(s).subs(s).subs(s).subs(s))
eqs=[red(E[('G',4)])]+[red(E[(k,6)]) for k in ('F','G','rho')]+[red(E[(k,8)]) for k in ('F','G','rho') if (k,8) in E]
eqs=[sp.numer(sp.together(x)) for x in eqs if x!=0]
print('p sector, g3=-3Mp^2:',[sp.factor(b) for b in sp.groebner(eqs+[1-z*t0],z,f1,t0,order='lex').exprs])
