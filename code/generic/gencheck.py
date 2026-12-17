# === CCGG semiclassical vacua, draft V12 ===
# generic/gencheck.py
# Checks of the generic CCGG field equations
# Paper:  Sec. 2.3-2.4, App. A, App. B
# Method: For random numerical tetrads and connections (no symmetry) the script checks (1) the conversion of
#         density divergences into full covariant derivatives with torsion terms, (2) the momentum form of
#         both field equations, (3) the Lorentz and diffeomorphism Noether identities. Covers the full
#         Lagrangian.
# Run:    python3 gencheck.py   (from code/generic/)
# ============================================================
# Generic CCGG field equations: checks of
#  (1) density-divergence -> full covariant derivative conversion (torsion terms)
#  (2) momentum form of both equations
#  (3) Lorentz and diffeomorphism Noether identities
# on a static configuration with general (random polynomial) functions.
import sympy as sp, random, time
t,r,th,ph=sp.symbols('t r theta phi'); X=[t,r,th,ph]; I4=range(4)
g1,g3,lam=sp.Rational(7,3),sp.Rational(5,7),sp.Rational(2,11)     # numeric couplings, lambda != lambda0
g2=sp.Rational(3,10); Mp2=2*g1*g2; lam0=3*g2
random.seed(5)
rp=lambda: sp.Rational(random.randint(-9,9),random.randint(5,12))
poly=lambda c0: c0+rp()*r+rp()*r**2+rp()*r**3
Fv,Nv,Gv,rhov=poly(1),poly(0)/3,poly(1),r*poly(1)
wv=[poly(rp()) for _ in range(8)]
eta=sp.diag(1,-1,-1,-1); s=sp.sin(th)
e=sp.Matrix([[Fv,Nv,0,0],[0,Gv,0,0],[0,0,rhov,0],[0,0,0,rhov*s]])   # e[i,mu]
ei=e.inv(); eps=e.det()                                               # ei[mu,i] = e_i^mu
g=sp.simplify(e.T*eta*e); gi=sp.simplify(ei*eta*ei.T)
Z=[0,0,0,0]; ol=[[list(Z) for _ in I4] for _ in I4]
def sp_(i,j,v): ol[i][j]=list(v); ol[j][i]=[-x for x in v]
sp_(0,1,[wv[0],wv[1],0,0]); sp_(0,2,[0,0,wv[2],wv[3]*s]); sp_(0,3,[0,0,-wv[3],wv[2]*s])
sp_(1,2,[0,0,wv[4],wv[5]*s]); sp_(1,3,[0,0,-wv[5],wv[4]*s]); sp_(2,3,[wv[6],wv[7],0,sp.cos(th)])
om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]       # om^i_{j mu}
x0={r:sp.Rational(7,5),th:sp.Rational(9,10)}
N=lambda ex: sp.N(sp.sympify(ex).subs(x0),40)
T0=time.time()
# field strengths (Lorentz first, coordinates last)
R=[[[[sp.diff(om[i][j][v],X[m])-sp.diff(om[i][j][m],X[v])+sum(om[i][n][m]*om[n][j][v]-om[i][n][v]*om[n][j][m] for n in I4) for v in I4] for m in I4] for j in I4] for i in I4]  # R^i_{j mu nu}
S=[[[sp.Rational(1,2)*(sp.diff(e[i,m],X[v])-sp.diff(e[i,v],X[m])+sum(om[i][j][v]*e[j,m]-om[i][j][m]*e[j,v] for j in I4)) for v in I4] for m in I4] for i in I4]   # S^i_{mu nu}
# affine connection from the vierbein postulate: gam[l][m][n] = gamma^l_{m n}, derivative index last
gam=[[[sum(ei[l,i]*(sp.diff(e[i,m],X[n])+sum(om[i][j][n]*e[j,m] for j in I4)) for i in I4) for n in I4] for m in I4] for l in I4]
Sc=[[[sum(ei[l,i]*S[i][m][n] for i in I4) for n in I4] for m in I4] for l in I4]      # S^l_{mn}
chk=max(abs(N(Sc[l][m][n]-(gam[l][m][n]-gam[l][n][m])/2)) for l in I4 for m in I4 for n in I4)
print('S = gamma_[mn]:',chk)
v=[sum(Sc[m][sg][m] for m in I4) for sg in I4]                                    # v_sigma = S^mu_{sigma mu}
# metric compatibility check: nabla g = 0
mc=max(abs(N(sp.diff(g[a,b],X[c])-sum(gam[d][a][c]*g[d,b]+gam[d][b][c]*g[a,d] for d in I4))) for a in I4 for b in I4 for c in I4)
print('nabla g = 0:',mc)
print('gamma^mu_{mu l} = d ln eps:',max(abs(N(sum(gam[m][m][l] for m in I4)-sp.diff(sp.log(eps),X[l]))) for l in I4))
# index gymnastics: Lorentz lowered tensors with coordinate indices up
Rl=[[[[eta[i,i]*R[i][j][m][n] for n in I4] for m in I4] for j in I4] for i in I4]           # R_{ij mu nu}
up2=lambda A: [[sum(gi[m,a]*gi[n,b]*A[a][b] for a in I4 for b in I4) for n in I4] for m in I4]
Ru=[[up2(Rl[i][j]) for j in I4] for i in I4]                                                 # R_{ij}^{mu nu}
Sl=[[[eta[i,i]*S[i][m][n] for n in I4] for m in I4] for i in I4]
Su=[up2(Sl[i]) for i in I4]                                                                  # S_i^{mu nu}
RR=sum(eta[i,i]*eta[j,j]*Rl[i][j][m][n]*Ru[i][j][m][n] for i in I4 for j in I4 for m in I4 for n in I4)
SS=sum(eta[i,i]*Sl[i][m][n]*Su[i][m][n] for i in I4 for m in I4 for n in I4)
Rsc=sum(ei[m,i]*ei[n,j]*eta[j,j]*R[i][j][m][n] for i in I4 for j in I4 for m in I4 for n in I4)
el=lambda j,m: eta[j,j]*e[j,m]     # e_{j mu} = eta_{jj} e^j_mu
# ---------------- vierbein equation E_k^rho (density divergence form, as derived)
def Ehyb(k,rho):
    a=g1*(sum(eta[i,i]*eta[j,j]*Ru[i][j][rho][n]*Rl[i][j][m][n]*ei[m,k] for i in I4 for j in I4 for m in I4 for n in I4)-ei[rho,k]*RR/4)
    ric=sum(ei[rho,i]*eta[j,j]*R[i][j][m][n]*ei[m,k]*ei[n,j] for i in I4 for j in I4 for m in I4 for n in I4)
    b=Mp2*(ric-ei[rho,k]*(Rsc+2*lam)/2)
    c=-2*g3*(sum(eta[i,i]*Su[i][rho][n]*Sl[i][m][n]*ei[m,k] for i in I4 for m in I4 for n in I4)-ei[rho,k]*SS/4)
    d=-g3*(sum(sp.diff(eps*Su[k][rho][n],X[n]) for n in I4)/eps-sum(om[i][k][n]*Su[i][rho][n] for i in I4 for n in I4))
    return a+b+c+d, d
# ---------------- connection equation C_{ij}^nu
def Chyb(i,j,nu):
    div=sum(sp.diff(eps*Ru[i][j][m][nu],X[m]) for m in I4)/eps-sum(om[k][i][m]*Ru[k][j][m][nu]+om[k][j][m]*Ru[i][k][m][nu] for k in I4 for m in I4)
    Snij=sum(Sc[nu][m][n]*ei[m,i]*ei[n,j] for m in I4 for n in I4)
    vi=sum(v[a]*ei[a,i] for a in I4); vj=sum(v[a]*ei[a,j] for a in I4)
    Sab=lambda a_,b_: sum(Su[a_][m][nu]*el(b_,m) for m in I4)
    return g1*div+Mp2*(Snij+ei[nu,i]*vj-ei[nu,j]*vi)+g3*(Sab(i,j)-Sab(j,i))/2, div
# ---------------- (1) conversion with full covariant derivative
def nabla_div_first(A,i,j,nu):   # (nabla_mu - 2 v_mu) A_{ij}^{mu nu} + S^nu_{l m} A_{ij}^{l m}, with A[i][j][mu][nu]
    tot=0
    for m in I4:
        d=sp.diff(A[i][j][m][nu],X[m])
        d+=-sum(om[k][i][m]*A[k][j][m][nu]+om[k][j][m]*A[i][k][m][nu] for k in I4)
        d+=sum(gam[m][l][m]*A[i][j][l][nu]+gam[nu][l][m]*A[i][j][m][l] for l in I4)
        tot+=d-2*v[m]*A[i][j][m][nu]
    return tot+sum(Sc[nu][l][m]*A[i][j][l][m] for l in I4 for m in I4)
for (i,j,nu) in ((0,1,0),(0,1,1),(0,2,2),(1,2,3),(2,3,0),(2,3,1)):
    _,div=Chyb(i,j,nu)
    print('conn. divergence (i,j,nu)=',(i,j,nu),' diff =',sp.N(N(div-nabla_div_first(Ru,i,j,nu)),5))
def nabla_div_second_S(k,rho):  # (nabla_nu - 2 v_nu) S_k^{rho nu} - S^rho_{l n} S_k^{l n}
    tot=0
    for n in I4:
        d=sp.diff(Su[k][rho][n],X[n])-sum(om[i][k][n]*Su[i][rho][n] for i in I4)
        d+=sum(gam[rho][l][n]*Su[k][l][n]+gam[n][l][n]*Su[k][rho][l] for l in I4)
        tot+=d-2*v[n]*Su[k][rho][n]
    return tot-sum(Sc[rho][l][n]*Su[k][l][n] for l in I4 for n in I4)
for (k,rho) in ((0,0),(0,1),(1,0),(1,1),(2,2),(3,2),(2,3)):
    _,d=Ehyb(k,rho)
    print('vierbein divergence (k,rho)=',(k,rho),' diff =',sp.N(N(d+g3*nabla_div_second_S(k,rho)),5))
print('time',time.time()-T0)
# ---------------- (2) momentum form
Rbar=[[[[ -g2*(ei[m,i]*ei[n,j]-ei[n,i]*ei[m,j]) for n in I4] for m in I4] for j in I4] for i in I4]   # Rbar_{ij}^{mu nu}
q=[[[[g1*(Ru[i][j][m][n]-Rbar[i][j][m][n]) for n in I4] for m in I4] for j in I4] for i in I4]                         # q_{ij}^{mu nu}
kk=[[[g3*Su[i][m][n] for n in I4] for m in I4] for i in I4]                                                            # k_i^{mu nu}
qlow=lambda i,j,a,b: sum(g[a,m]*g[b,n]*q[i][j][m][n] for m in I4 for n in I4)
qq=sum(eta[i,i]*eta[j,j]*q[i][j][m][n]*qlow(i,j,m,n) for i in I4 for j in I4 for m in I4 for n in I4)
klow=lambda i,a,b: sum(g[a,m]*g[b,n]*kk[i][m][n] for m in I4 for n in I4)
k2=sum(eta[i,i]*kk[i][m][n]*klow(i,m,n) for i in I4 for m in I4 for n in I4)
def Emom(k,rho):
    a=(sum(eta[i,i]*eta[j,j]*q[i][j][rho][n]*qlow(i,j,m,n)*ei[m,k] for i in I4 for j in I4 for m in I4 for n in I4)-ei[rho,k]*qq/4)/g1
    # Q^rho_k = e_i^rho q^{ij}_{mu nu} e_k^mu e_j^nu ; Q_k^rho = q_{kj}^{rho nu} e^j_nu
    Qrk=sum(ei[rho,i]*eta[i,i]*eta[j,j]*qlow(i,j,m,n)*ei[m,k]*ei[n,j] for i in I4 for j in I4 for m in I4 for n in I4)
    Qkr=sum(q[k][j][rho][n]*e[j,n] for j in I4 for n in I4)
    b=-2*g2*Qkr
    c=-2/g3*(sum(eta[i,i]*kk[i][rho][n]*klow(i,m,n)*ei[m,k] for i in I4 for m in I4 for n in I4)-ei[rho,k]*k2/4)
    d=-(sum(sp.diff(eps*kk[k][rho][n],X[n]) for n in I4)/eps-sum(om[i][k][n]*kk[i][rho][n] for i in I4 for n in I4))
    return a+b+c+d+Mp2*(lam0-lam)*ei[rho,k]
for (k,rho) in ((0,0),(0,1),(1,0),(1,1),(2,2),(3,2),(2,3),(3,3)):
    print('momentum form E (k,rho)=',(k,rho),' diff =',sp.N(N(Ehyb(k,rho)[0]-Emom(k,rho)),5))
def Cmom(i,j,nu):
    div=sum(sp.diff(eps*q[i][j][m][nu],X[m]) for m in I4)/eps-sum(om[k][i][m]*q[k][j][m][nu]+om[k][j][m]*q[i][k][m][nu] for k in I4 for m in I4)
    kab=lambda a_,b_: sum(kk[a_][m][nu]*el(b_,m) for m in I4)
    return div+(kab(i,j)-kab(j,i))/2
for (i,j,nu) in ((0,1,0),(0,1,1),(0,2,2),(1,2,3),(2,3,0),(2,3,1),(0,3,2)):
    print('momentum form C (i,j,nu)=',(i,j,nu),' diff =',sp.N(N(Chyb(i,j,nu)[0]-Cmom(i,j,nu)),5))
print('time',time.time()-T0)
# ---------------- (3) Noether identities
Esym={(k,rho):Ehyb(k,rho)[0] for k in I4 for rho in I4}
Csym={}
for i in I4:
    for j in I4:
        for nu in I4:
            if i<j:
                Csym[(i,j,nu)]=Chyb(i,j,nu)[0]; Csym[(j,i,nu)]=-Csym[(i,j,nu)]
            elif i==j: Csym[(i,j,nu)]=0
print('built E, C', time.time()-T0)
Elow=lambda k,j: sum(Esym[(k,rho)]*el(j,rho) for rho in I4)    # E_{kj} = E_k^rho e_{j rho}
for (i,j) in ((0,1),(2,3),(0,2),(1,2),(0,3),(1,3)):
    div=sum(sp.diff(eps*Csym[(i,j,n)],X[n]) for n in I4)/eps-sum(om[k][i][n]*Csym[(k,j,n)]+om[k][j][n]*Csym[(i,k,n)] for k in I4 for n in I4)
    print('Lorentz identity (i,j)=',(i,j),' div C =',sp.N(N(div),6),'  E_[ij] =',sp.N(N((Elow(i,j)-Elow(j,i))/2),6),'  sum =',sp.N(N(div+(Elow(i,j)-Elow(j,i))/2),5))
for nu in (0,1,2):
    lhs=sum(e[i,nu]*(sum(sp.diff(eps*Esym[(i,m)],X[m]) for m in I4)/eps-sum(om[k][i][m]*Esym[(k,m)] for k in I4 for m in I4)) for i in I4)
    rhs=sum(2*Esym[(i,m)]*S[i][m][nu] for i in I4 for m in I4)+sum(Csym[(i,j,m)]*eta[j,j]*R[i][j][nu][m] for i in I4 for j in I4 for m in I4)
    print('diffeo identity nu=',nu,' lhs =',sp.N(N(lhs),6),' rhs =',sp.N(N(rhs),6),' diff =',sp.N(N(lhs-rhs),5))
print('time',time.time()-T0)
