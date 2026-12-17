# === CCGG semiclassical vacua, draft V12 ===
# bhm/ent_derive.py
# Wald entropy density
# Paper:  Sec. 7.5, eq. (Wald)
# Method: Derivative of the reduced Lagrangian with respect to R^{01}_{vr}. Output: ent_D.pkl.
# Run:    python3 ent_derive.py   (from code/bhm/)
# ============================================================
# Wald entropy density: derivative of the reduced Lagrangian pieces with respect to a1' = d(omega^{01}_v)/dr,
# i.e. with respect to the Cartan curvature R^{01}_{vr}. Coupling-independent pieces: D_RR from RR, D_Rs from R.
import sympy as sp, pickle, time
T0=time.time()
v,r,th,ph=sp.symbols('v r theta phi'); X=[v,r,th,ph]; I4=range(4)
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
Rf=[[[[sp.simplify(sum(R[i][j][m][n]*ei[m,k]*ei[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
a1p=sp.diff(a1,r)
D_RR=sp.simplify(sp.diff(sp.simplify(eps*RR/s),a1p)); D_Rs=sp.simplify(sp.diff(sp.simplify(eps*Rs/s),a1p))
# also the frame component R^{01}_{01} (curvature of the full connection) for interpretation
R0101=sp.simplify(Rf[0][1][0][1])
print('D_Rs =',D_Rs); print('D_RR =',D_RR); print('R^01_01 =',R0101)
pickle.dump({'D_RR':D_RR,'D_Rs':D_Rs,'R0101':R0101},open('ent_D.pkl','wb')); print('%.0fs'%(time.time()-T0))
