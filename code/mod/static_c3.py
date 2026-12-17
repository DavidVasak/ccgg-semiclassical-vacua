# === CCGG semiclassical vacua, draft V12 ===
# mod/static_c3.py
# Static spherically symmetric reduction with the general torsion term
# Paper:  Sec. 5.1, Sec. 7.4, App. H
# Method: Full 12-function static ansatz with c1 S^2 + c2 S.S' + c3 v^2 (c2 = c3 = 0 is CCGG). Output:
#         static_Ld.pkl, static_EL_c3.pkl.
# Run:    python3 static_c3.py   (from code/mod/)
# ============================================================
# Static spherically symmetric configurations, full ansatz (12 functions), torsion term c1 S^2 + c2 S.S' + c3 v^2
import sympy as sp, pickle
t,r,th,ph=sp.symbols('t r theta phi'); X=[t,r,th,ph]; I4=range(4)
g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
fn=lambda nm: sp.Function(nm)(r)
F,N,G,rho=[fn(nm) for nm in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1); s=sp.sin(th)
e=sp.Matrix([[F,N,0,0],[0,G,0,0],[0,0,rho,0],[0,0,0,rho*s]])
ei=e.inv(); eps=e.det()
ol=[[[0]*4 for _ in I4] for _ in I4]
def setp(i,j,vec):
    ol[i][j]=list(vec); ol[j][i]=[-q for q in vec]
setp(0,1,[w[0],w[1],0,0]); setp(0,2,[0,0,w[2],w[3]*s]); setp(0,3,[0,0,-w[3],w[2]*s])
setp(1,2,[0,0,w[4],w[5]*s]); setp(1,3,[0,0,-w[5],w[4]*s]); setp(2,3,[w[6],w[7],0,sp.cos(th)])
om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]
R=[[[[sp.diff(om[i][j][v],X[m])-sp.diff(om[i][j][m],X[v])+sum(om[i][q][m]*om[q][j][v]-om[i][q][v]*om[q][j][m] for q in I4) for v in I4] for m in I4] for j in I4] for i in I4]
S=[[[sp.Rational(1,2)*(sp.diff(e[i,m],X[v])-sp.diff(e[i,v],X[m])+sum(om[i][j][v]*e[j,m]-om[i][j][m]*e[j,v] for j in I4)) for v in I4] for m in I4] for i in I4]
Rf=[[[[sp.simplify(sum(R[i][j][m][v]*ei[m,k]*ei[v,l] for m in I4 for v in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
Sf=[[[sp.simplify(sum(S[i][m][v]*ei[m,k]*ei[v,l] for m in I4 for v in I4)) for l in I4] for k in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
SS=sum(eta[i,i]*eta[k,k]*eta[l,l]*Sf[i][k][l]**2 for i in I4 for k in I4 for l in I4)
SX=sum(eta[k,k]*Sf[i][k][l]*Sf[l][k][i] for i in I4 for k in I4 for l in I4)   # S_{ikl}S^{lki}; corrected 11 Dec 2026: Sf has its first index up, so only eta_kk (the former eta_ii eta_kk eta_ll was wrong for c2 != 0; every result of the paper from this script used c2 = 0; the spin-1 masses for c2 != 0 are in mod/flat_spectrum_general.mpl)
vv=[sum(Sf[m][s_][m] for m in I4) for s_ in I4]
V2=sum(eta[s_,s_]*vv[s_]**2 for s_ in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
Lag=-g1/4*RR-Mp**2/2*(Rs+2*lam)+c1*SS+c2*SX+c3*V2
Ld=sp.simplify(eps*Lag/s)
print('theta-free:',not Ld.has(th))
pickle.dump({'Ld':Ld},open('static_Ld.pkl','wb'))
# Euler-Lagrange equations, then N=0, rho=r
fields=[('F',F),('N',N),('G',G),('rho',rho)]+[('w%d'%(i+1),w[i]) for i in range(8)]
EL={}
for nm,f in fields:
    ex=sp.diff(Ld,f)-sp.diff(sp.diff(Ld,sp.diff(f,r)),r)
    ex=ex.subs({N:0}).doit().subs({rho:r}).doit()
    EL[nm]=sp.simplify(ex)
    print('done',nm,flush=True)
pickle.dump(EL,open('static_EL_c3.pkl','wb'))
