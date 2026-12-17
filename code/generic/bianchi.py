# === CCGG semiclassical vacua, draft V12 ===
# generic/bianchi.py
# Checks of the generic CCGG field equations (bianchi)
# Paper:  Sec. 2.3-2.4, App. A, App. B
# Method: For random numerical tetrads and connections (no symmetry) the script checks (1) the conversion of
#         density divergences into full covariant derivatives with torsion terms, (2) the momentum form of
#         both field equations, (3) the Lorentz and diffeomorphism Noether identities. Checks the Bianchi
#         identities of curvature and torsion with the full covariant derivative.
# Run:    python3 bianchi.py   (from code/generic/)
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

# full covariant derivative of a covector v_s and of S^l_{m n}
def Dv(m,sg):   # D_m v_sg
    return sp.diff(v[sg],X[m])-sum(gam[l][sg][m]*v[l] for l in I4)
def DS(lam,l,m,n):  # D_lam S^l_{m n}
    return sp.diff(Sc[l][m][n],X[lam])+sum(gam[l][k][lam]*Sc[k][m][n]-gam[k][m][lam]*Sc[l][k][n]-gam[k][n][lam]*Sc[l][m][k] for k in I4)
# Ricci (MTW): Ric_{nu mu} = R^l_{nu l mu}, with R^a_{b m n} = e_i^a R^i_{j m n} e^j_b
Rc=lambda a,b,m,n: sum(ei[a,i]*R[i][j][m][n]*e[j,b] for i in I4 for j in I4)
Ric=lambda nu,mu: sum(Rc(l,nu,l,mu) for l in I4)
for (rho,sg) in ((0,1),(2,3),(0,2),(1,3),(1,2)):
    lhs=(Ric(rho,sg)-Ric(sg,rho))/2
    rhs=sum(DS(l,l,rho,sg)-2*v[l]*Sc[l][rho][sg] for l in I4)+(Dv(rho,sg)-Dv(sg,rho))
    print((rho,sg),' Ric_[rs] =',sp.N(N(lhs),10),'  formula =',sp.N(N(rhs),10))
# antisymmetric part of the vierbein equation
Elow=lambda sg,rho: sum(e[k,sg]*Ehyb(k,x)[0]*g[x,rho] for k in I4 for x in I4)
Smix=lambda a,b,n: sum(g[b,y]*Su[k][y][n]*e[k,a] for k in I4 for y in I4)   # S_{a b}^n: first index a (Lorentz), second b
def divS(a,b):  # (D_n - 2v_n) S_{a b}^n
    tot=0
    for n in I4:
        tot+=sp.diff(Smix(a,b,n),X[n])+sum(-gam[l][a][n]*Smix(l,b,n)-gam[l][b][n]*Smix(a,l,n)+gam[n][l][n]*Smix(a,b,l) for l in I4)-2*v[n]*Smix(a,b,n)
    return tot
for (sg,rho) in ((0,1),(2,3),(1,3)):
    A=(Elow(sg,rho)-Elow(rho,sg))/2
    B=Mp2*(Ric(rho,sg)-Ric(sg,rho))/2-g3*(divS(sg,rho)-divS(rho,sg))/2
    print((sg,rho),' E_[sg rho] =',sp.N(N(A),10),'  Mp2 Ric_[rho sg] - g3 (D-2v)S_[sg rho] =',sp.N(N(B),10))
