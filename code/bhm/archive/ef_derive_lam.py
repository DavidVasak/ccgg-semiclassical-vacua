# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ef_derive_lam.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ef_derive_lam.py).
# ============================================================
# Static, spherically symmetric reduction in Eddington-Finkelstein coordinates (v, r) with a general 2D vierbein,
# parity-even connection. Couplings numeric: g1=7/3, c1=g3/2=5/14, c2=c3=0, Mp=1, lambda=0 (CCGG sample point).
import sympy as sp, pickle, time
T0=time.time()
v,r,th,ph=sp.symbols('v r theta phi'); X=[v,r,th,ph]; I4=range(4)
g1=sp.Rational(7,3); c1=sp.Rational(5,14); Mp=1; lam=sp.Symbol('lam')
fn=lambda nm: sp.Function(nm)(r)
E00,E01,E10,E11,rho=[fn(n) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[fn(n) for n in ('a1','a2','P','Q')]
eta=sp.diag(1,-1,-1,-1); s=sp.sin(th)
e=sp.Matrix([[E00,E01,0,0],[E10,E11,0,0],[0,0,rho,0],[0,0,0,rho*s]])
ei=sp.simplify(e.inv()); eps=sp.simplify(e.det())
ol=[[[0]*4 for _ in I4] for _ in I4]
def setp(i,j,vec):
    ol[i][j]=list(vec); ol[j][i]=[-q for q in vec]
setp(0,1,[a1,a2,0,0]); setp(0,2,[0,0,P,0]); setp(0,3,[0,0,0,P*s])
setp(1,2,[0,0,Q,0]); setp(1,3,[0,0,0,Q*s]); setp(2,3,[0,0,0,sp.cos(th)])
om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]
R=[[[[sp.diff(om[i][j][n],X[m])-sp.diff(om[i][j][m],X[n])+sum(om[i][q][m]*om[q][j][n]-om[i][q][n]*om[q][j][m] for q in I4) for n in I4] for m in I4] for j in I4] for i in I4]
S=[[[sp.Rational(1,2)*(sp.diff(e[i,m],X[n])-sp.diff(e[i,n],X[m])+sum(om[i][j][n]*e[j,m]-om[i][j][m]*e[j,n] for j in I4)) for n in I4] for m in I4] for i in I4]
Rf=[[[[sp.simplify(sum(R[i][j][m][n]*ei[m,k]*ei[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
Sf=[[[sp.simplify(sum(S[i][m][n]*ei[m,k]*ei[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
SS=sum(eta[i,i]*eta[k,k]*eta[l,l]*Sf[i][k][l]**2 for i in I4 for k in I4 for l in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
Lag=-g1/4*RR-sp.Rational(1,2)*Mp**2*(Rs+2*lam)+c1*SS
Ld=sp.simplify(eps*Lag/s)
print('theta-free:',not Ld.has(th),' %.0fs'%(time.time()-T0),flush=True)
fields=[('E00',E00),('E01',E01),('E10',E10),('E11',E11),('rho',rho),('a1',a1),('a2',a2),('P',P),('Q',Q)]
EL={}
for nm,f in fields:
    ex=sp.diff(Ld,f)-sp.diff(sp.diff(Ld,sp.diff(f,r)),r)
    EL[nm]=ex
pickle.dump({'Ld':Ld,'EL':EL},open('ef_EL_lam.pkl','wb'))
print('saved %.0fs'%(time.time()-T0))
