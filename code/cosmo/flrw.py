# === CCGG semiclassical vacua, draft V12 ===
# cosmo/flrw.py
# Reduced CCGG action for flat FLRW with homogeneous isotropic torsion
# Paper:  Sec. 3.1-3.2, eq. (Lred), App. D
# Method: Builds e^0 = n dt, e^b = a dx^b and the connection with vector (P) and axial (Q) torsion
#         functions, computes the reduced Lagrangian and its Euler-Lagrange equations (SymPy). Output:
#         flrw.pkl, ds_eqs.pkl.
# Run:    python3 flrw.py   (from code/cosmo/)
# ============================================================
# Reduced CCGG action for spatially flat FLRW with general homogeneous isotropic torsion
import sympy as sp, pickle
t,x,y,z=sp.symbols('t x y z'); X=[t,x,y,z]
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
n,a,P,Q=[sp.Function(s)(t) for s in ('n','a','P','Q')]
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1)
e=sp.diag(n,a,a,a); ei=e.inv()
Z=[0,0,0,0]
ol=[[list(Z) for _ in range(4)] for _ in range(4)]
def setpair(i,j,v): ol[i][j]=list(v); ol[j][i]=[-q for q in v]
for k in (1,2,3):
    v=list(Z); v[k]=P; setpair(0,k,v)
for (i,j,k) in ((1,2,3),(2,3,1),(3,1,2)):
    v=list(Z); v[k]=Q; setpair(i,j,v)
om=[[[eta[i,i]*ol[i][j][m] for m in range(4)] for j in range(4)] for i in range(4)]
R=lambda i,j,m,v: sp.diff(om[i][j][v],X[m])-sp.diff(om[i][j][m],X[v])+sum(om[i][k][m]*om[k][j][v]-om[i][k][v]*om[k][j][m] for k in range(4))
T=lambda i,m,v: sp.diff(e[i,v],X[m])-sp.diff(e[i,m],X[v])+sum(om[i][j][m]*e[j,v]-om[i][j][v]*e[j,m] for j in range(4))
Rf=[[[[sp.simplify(sum(R(i,j,m,v)*ei[m,k]*ei[v,l] for m in range(4) for v in range(4))) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
Tf=[[[sp.simplify(sum(T(i,m,v)*ei[m,k]*ei[v,l] for m in range(4) for v in range(4))) for l in range(4)] for k in range(4)] for i in range(4)]
Riem2=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in range(4) for j in range(4) for k in range(4) for l in range(4))
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in range(4) for j in range(4))
S2=sum(eta[i,i]*eta[k,k]*eta[l,l]*(Tf[i][k][l]/2)**2 for i in range(4) for k in range(4) for l in range(4))
Ldens=-g1/4*Riem2-Mp**2/2*(Rs+2*lam)+g3/2*S2
L=sp.expand(n*a**3*Ldens)
print('torsion: T^1_01 =',Tf[1][0][1],'  T^1_23 =',Tf[1][2][3])
print('R scalar =',sp.simplify(Rs))
EL={}
for q,nm in ((n,'n'),(a,'a'),(P,'P'),(Q,'Q')):
    EL[nm]=sp.simplify(sp.diff(L,q)-sp.diff(sp.diff(L,sp.diff(q,t)),t))
pickle.dump({'EL':EL,'Ldens':Ldens,'Tf':Tf,'Rf':Rf},open('flrw.pkl','wb'))
# de Sitter ansatz with constant torsion
H,c,q=sp.symbols('H c q')
ans={n:1,a:sp.exp(H*t),P:c*sp.exp(H*t),Q:q*sp.exp(H*t)}
eqs=[sp.factor(sp.simplify(EL[k].subs(ans).doit()/sp.exp(3*H*t))) if k in('n',) else sp.factor(sp.simplify(EL[k].subs(ans).doit()/sp.exp(2*H*t))) for k in ('n','a','P','Q')]
for k,eq in zip(('n','a','P','Q'),eqs): print(k,':',eq)
pickle.dump(eqs,open('ds_eqs.pkl','wb'))
print('L on-shell density:',sp.factor(sp.simplify(Ldens.subs(ans).doit())))
