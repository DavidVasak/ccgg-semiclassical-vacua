# === CCGG semiclassical vacua, draft V12 ===
# tors/derive.py
# Reduced action of static, spherically symmetric CCGG with general torsion
# Paper:  Sec. 5.1 (ansatz, Tables 6 and 7), App. H
# Method: Builds tetrad (F, N, G, rho) and the eight connection functions w1..w8 of the parity-general
#         static ansatz, computes curvature and torsion in the orthonormal frame with SymPy, and integrates
#         the Lagrangian density over the angles. Output: red.pkl (reduced Lagrangian).
# Run:    python3 derive.py   (from code/tors/)
# ============================================================
# Reduced action for static, spherically symmetric CCGG with general torsion.
# Independent fields: tetrad (F,N,G,rho) and spin connection (w1..w8).
import sympy as sp, pickle, time
t,r,th,ph=sp.symbols('t r theta phi')
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
X=[t,r,th,ph]
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]
w=[fn('w%d'%i) for i in range(1,9)]
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1)
s=sp.sin(th)
# tetrad e^i_mu
e=sp.Matrix([[F,N,0,0],[0,G,0,0],[0,0,rho,0],[0,0,0,rho*s]])
ei=e.inv()            # ei[mu,i] = e_i^mu
gdn=sp.simplify(e.T*eta*e); gup=sp.simplify(gdn.inv())
# spin connection, lower frame indices: om_low[i][j] = 4-vector of components
Z=[0,0,0,0]
om_low=[[list(Z) for _ in range(4)] for _ in range(4)]
def setpair(i,j,v):
    om_low[i][j]=list(v); om_low[j][i]=[-x for x in v]
setpair(0,1,[w[0],w[1],0,0])
setpair(0,2,[0,0,w[2],w[3]*s]); setpair(0,3,[0,0,-w[3],w[2]*s])
setpair(1,2,[0,0,w[4],w[5]*s]); setpair(1,3,[0,0,-w[5],w[4]*s])
setpair(2,3,[w[6],w[7],0,sp.cos(th)])
om=[[[eta[i,i]*om_low[i][j][m] for m in range(4)] for j in range(4)] for i in range(4)]  # om^i_j mu
def R(i,j,m,v):
    return sp.diff(om[i][j][v],X[m])-sp.diff(om[i][j][m],X[v])+sum(om[i][n][m]*om[n][j][v]-om[i][n][v]*om[n][j][m] for n in range(4))
Rc=[[[[sp.simplify(R(i,j,m,v)) for v in range(4)] for m in range(4)] for j in range(4)] for i in range(4)]
def T(i,m,v):
    return sp.diff(e[i,v],X[m])-sp.diff(e[i,m],X[v])+sum(om[i][j][m]*e[j,v]-om[i][j][v]*e[j,m] for j in range(4))
Tc=[[[sp.simplify(T(i,m,v)) for v in range(4)] for m in range(4)] for i in range(4)]
# frame components
def Rfr(i,j,k,l): return sum(Rc[i][j][m][v]*ei[m,k]*ei[v,l] for m in range(4) for v in range(4))
Rf=[[[[sp.simplify(Rfr(i,j,k,l)) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
Tf=[[[sp.simplify(sum(Tc[i][m][v]*ei[m,k]*ei[v,l] for m in range(4) for v in range(4))) for l in range(4)] for k in range(4)] for i in range(4)]
dep=[x for i in range(4) for j in range(4) for k in range(4) for l in range(4) for x in [Rf[i][j][k][l]] if x.has(th)]
dep+=[x for i in range(4) for k in range(4) for l in range(4) for x in [Tf[i][k][l]] if x.has(th)]
print('theta-dependent frame components:',len(dep))
# invariants (frame): R^i_j kl with i up, j down, k,l down
Riem2=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in range(4) for j in range(4) for k in range(4) for l in range(4))
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in range(4) for j in range(4))     # R = R^i_{j i l} eta^{jl}
S2=sum(eta[i,i]*eta[k,k]*eta[l,l]*(Tf[i][k][l]/2)**2 for i in range(4) for k in range(4) for l in range(4))
dete=F*G*rho**2
L=sp.expand(dete*(-g1/4*Riem2-Mp**2/2*(Rs+2*lam)+g3/2*S2))
print('L has theta:',L.has(th))
pickle.dump({'L':L,'Rf':Rf,'Tf':Tf,'Riem2':Riem2,'Rs':Rs,'S2':S2},open('red.pkl','wb'))
print('Rs=',sp.simplify(Rs))
print('nonzero torsion frame comps:')
for i in range(4):
    for k in range(4):
        for l in range(k+1,4):
            if Tf[i][k][l]!=0: print(' T^%d_%d%d ='%(i,k,l),Tf[i][k][l])
