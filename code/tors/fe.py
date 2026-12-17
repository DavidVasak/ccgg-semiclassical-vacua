# === CCGG semiclassical vacua, draft V12 ===
# tors/fe.py
# Torsion-free static field equations
# Paper:  Sec. 5.2 (no torsion)
# Method: Field equations for the metric A(r), B(r) with Levi-Civita connection, curvature in mixed
#         components. Output: fe.pkl.
# Run:    python3 fe.py   (from code/tors/)
# ============================================================
import sympy as sp
t,r,th,ph=sp.symbols('t r theta phi',positive=True)
g1,Mp,l0=sp.symbols('g1 Mp lambda0',real=True)
A=sp.Function('A')(r); B=sp.Function('B')(r)
X=[t,r,th,ph]; n=4
g=sp.diag(A,-B,-r**2,-r**2*sp.sin(th)**2); gi=g.inv()
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(g[m,s],X[v])+sp.diff(g[m,v],X[s])-sp.diff(g[s,v],X[m]))/2 for m in range(n))) for v in range(n)] for s in range(n)] for l in range(n)]
def Rud(l,s,m,v):
    return sp.diff(Gam[l][s][v],X[m])-sp.diff(Gam[l][s][m],X[v])+sum(Gam[l][d][m]*Gam[d][s][v]-Gam[l][d][v]*Gam[d][s][m] for d in range(n))
Ru=[[[[sp.simplify(Rud(l,s,m,v)) for v in range(n)] for m in range(n)] for s in range(n)] for l in range(n)]
# R^{ab}_{cd}
def Rm(a,b,c,d): return sp.simplify(sum(gi[b,s]*Ru[a][s][c][d] for s in range(n)))
Rmix=[[[[Rm(a,b,c,d) for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
# sectional-type invariants K_ij = R^{ij}_{ij}
K={ (i,j): sp.simplify(Rmix[i][j][i][j]) for i in range(n) for j in range(n) if i<j}
for k,v in K.items(): print('K',k,'=',v)
# check off-diagonal curvature operator vanishes
off=[(a,b,c,d) for a in range(n) for b in range(a+1,n) for c in range(n) for d in range(c+1,n) if (a,b)!=(c,d) and sp.simplify(Rmix[a][b][c][d])!=0]
print('offdiag',off)
Ric=sp.Matrix(n,n,lambda s,v: sp.simplify(sum(Ru[l][s][l][v] for l in range(n))))
Rs=sp.simplify(sum(gi[i,j]*Ric[i,j] for i in range(n) for j in range(n)))
# mixed tensors
Ricm=sp.simplify(gi*Ric)
# T^mu_nu = R^{abc mu} R_{abc nu} = R^{ab}_{c}^{mu} ... use mixed: T^m_v = sum R^{ab}{}_{c e} g^{e m}... do with full lowering
Rl=[[[[sum(g[a,l]*Ru[l][b][c][d] for l in range(n)) for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
Rup=[[[[sp.simplify(sum(gi[a,a]*gi[b,b]*gi[c,c]*gi[d,d]*Rl[a][b][c][d] for _ in [0])) for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]  # diagonal metric
T=sp.Matrix(n,n,lambda m,v: sp.simplify(sum(Rup[a][b][c][m]*Rl[a][b][c][v] for a in range(n) for b in range(n) for c in range(n))))
Kr=sp.simplify(sum(T[m,m] for m in range(n)))
E=[sp.simplify(g1*(T[m,m]-Kr/4)+Mp**2*(Ricm[m,m]-Rs/2-l0)) for m in range(n)]
a,b,c,d=sp.symbols('a b c d')
print('Ricci mixed diag',[Ricm[i,i] for i in range(n)]); print('R',Rs)
import pickle
pickle.dump({'K':K,'E':E,'Ric':[Ricm[i,i] for i in range(n)],'R':Rs,'T':[T[i,i] for i in range(n)],'Kr':Kr},open('fe.pkl','wb'))
# express in K's: a=K01,b=K02,c=K12,d=K23
print('T diag in K:'); 
subsK={}
for m in range(n):
    expr=sum(2*K[tuple(sorted((m,j)))]**2 for j in range(n) if j!=m)
    print(m, sp.simplify(T[m,m]-expr))
print('Ric in K:', [sp.simplify(Ricm[m,m]-sum(K[tuple(sorted((m,j)))] for j in range(n) if j!=m)) for m in range(n)])
