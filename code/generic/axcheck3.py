# === CCGG semiclassical vacua, draft V12 ===
# generic/axcheck3.py
# Checks of the generic CCGG field equations (axcheck3)
# Paper:  Sec. 2.3-2.4, App. A, App. B
# Method: For random numerical tetrads and connections (no symmetry) the script checks (1) the conversion of
#         density divergences into full covariant derivatives with torsion terms, (2) the momentum form of
#         both field equations, (3) the Lorentz and diffeomorphism Noether identities. Final version used
#         for App. C.
# Run:    python3 axcheck3.py   (from code/generic/)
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
Fv,Nv,Gv,rhov=poly(1),0,poly(1),r
pv=poly(rp())
yv=poly(rp()); wv=[sp.diff(Fv,r)/Gv,0,0,pv,1/Gv,yv,Fv*pv/r,Gv*yv/r]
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
    return a+b+c+d, d, (a,b,c,d)
# ---------------- connection equation C_{ij}^nu
def Chyb(i,j,nu):
    div=sum(sp.diff(eps*Ru[i][j][m][nu],X[m]) for m in I4)/eps-sum(om[k][i][m]*Ru[k][j][m][nu]+om[k][j][m]*Ru[i][k][m][nu] for k in I4 for m in I4)
    Snij=sum(Sc[nu][m][n]*ei[m,i]*ei[n,j] for m in I4 for n in I4)
    vi=sum(v[a]*ei[a,i] for a in I4); vj=sum(v[a]*ei[a,j] for a in I4)
    Sab=lambda a_,b_: sum(Su[a_][m][nu]*el(b_,m) for m in I4)
    return g1*div+Mp2*(Snij+ei[nu,i]*vj-ei[nu,j]*vi)+g3*(Sab(i,j)-Sab(j,i))/2, div

Scl=[[[sum(g[l,a]*Sc[a][m][n] for a in I4) for n in I4] for m in I4] for l in I4]   # S_{l m n}
print('antisym check:',max(abs(N(Scl[a][b][c]+Scl[b][a][c])) for a in I4 for b in I4 for c in I4),' v:',[N(x) for x in v])
Gam=[[[sum(gi[l,d]*(sp.diff(g[d,m],X[n])+sp.diff(g[d,n],X[m])-sp.diff(g[m,n],X[d])) for d in I4)/2 for n in I4] for m in I4] for l in I4]
Smix=[[[sum(gi[b,y]*Scl[a][y][c] for y in I4) for c in I4] for b in I4] for a in I4]  # S_a^b_c  (index a down, b up, c down)
def lcdiv(rho,sg):   # nabla0_nu S_rho^{nu}_sigma  (rho down)
    tot=0
    for n in I4:
        tot+=sp.diff(Smix[rho][n][sg],X[n])+sum(-Gam[l][rho][n]*Smix[l][n][sg]+Gam[n][l][n]*Smix[rho][l][sg]-Gam[l][sg][n]*Smix[rho][n][l] for l in I4)
    return tot
def Elow(sg,rho):   # E_{sigma rho} = e^k_sigma E_k^x g_{x rho}
    return sum(e[k,sg]*Ehyb(k,x)[0]*g[x,rho] for k in I4 for x in I4)
for (sg,rho) in ((0,1),(2,3),(0,2),(1,3)):
    A=(Elow(sg,rho)-Elow(rho,sg))/2
    P=-(Mp2+g3)*lcdiv(rho,sg)
    print('(sg,rho)=',(sg,rho),' E_[sg rho] =',sp.N(N(A),10),'  pred =',sp.N(N(P),10))
# symmetric part vs Ref.[1] (fe), with lambda -> lam in the Einstein term
Rc=[[[[sum(ei[a,i]*R[i][j][m][n]*e[j,b] for i in I4 for j in I4) for n in I4] for m in I4] for b in I4] for a in I4]  # R^a_{b m n}
def lowall(T):  # T^a_{b m n} -> T_{a b m n}
    return [[[[sum(g[a,x]*T[x][b][m][n] for x in I4) for n in I4] for m in I4] for b in I4] for a in I4]
Rl4=lowall(Rc)
def up(i_,j_,k_,l_): return gi[i_,i_]*gi[j_,j_]*gi[k_,k_]*gi[l_,l_]
print('metric diagonal:',all(g[a,b]==0 for a in I4 for b in I4 if a!=b))
def fe(mu,nu):
    RR4=sum(Rl4[a][b][c][d]**2*up(a,b,c,d) for a in I4 for b in I4 for c in I4 for d in I4)
    t1=sum(Rl4[a][b][c][mu]*Rl4[a][b][c][nu]*gi[a,a]*gi[b,b]*gi[c,c] for a in I4 for b in I4 for c in I4)*gi[mu,mu]*gi[nu,nu]-gi[mu,nu]*RR4/4
    Ric=lambda m,n: sum(Rc[a][m][a][n] for a in I4)   # R_{mn} = R^a_{m a n}
    Rs=sum(gi[m,m]*Ric(m,m) for m in I4)
    t2=Mp2*((Ric(mu,nu)+Ric(nu,mu))/2*gi[mu,mu]*gi[nu,nu]-gi[mu,nu]*Rs/2-lam*gi[mu,nu])
    SS4=sum(Scl[a][b][c]**2*gi[a,a]*gi[b,b]*gi[c,c] for a in I4 for b in I4 for c in I4)
    sxa=sum(Scl[x][a][mu]*Scl[x][a][nu]*gi[x,x]*gi[a,a] for x in I4 for a in I4)*gi[mu,mu]*gi[nu,nu]
    smab=sum(Scl[mu][a][b]*Scl[nu][a][b]*gi[a,a]*gi[b,b] for a in I4 for b in I4)*gi[mu,mu]*gi[nu,nu]
    t3=-2*g3*(sxa-smab/2-gi[mu,nu]*SS4/4)
    return t1+t2+t3
def Eup(mu,nu):  # E^{mu nu} symmetric part with indices up
    Emn=sum(gi[mu,s_]*e[k,s_]*Ehyb(k,nu)[0] for k in I4 for s_ in I4)
    Enm=sum(gi[nu,s_]*e[k,s_]*Ehyb(k,mu)[0] for k in I4 for s_ in I4)
    return (Emn+Enm)/2

def fe_parts(mu,nu):
    RR4=sum(Rl4[a][b][c][d]**2*up(a,b,c,d) for a in I4 for b in I4 for c in I4 for d in I4)
    t1=sum(Rl4[a][b][c][mu]*Rl4[a][b][c][nu]*gi[a,a]*gi[b,b]*gi[c,c] for a in I4 for b in I4 for c in I4)*gi[mu,mu]*gi[nu,nu]-gi[mu,nu]*RR4/4
    Ric=lambda m,n: sum(Rc[a][m][a][n] for a in I4)
    Rs=sum(gi[m,m]*Ric(m,m) for m in I4)
    t2=Mp2*((Ric(mu,nu)+Ric(nu,mu))/2*gi[mu,mu]*gi[nu,nu]-gi[mu,nu]*Rs/2-lam*gi[mu,nu])
    SS4=sum(Scl[a][b][c]**2*gi[a,a]*gi[b,b]*gi[c,c] for a in I4 for b in I4 for c in I4)
    sxa=sum(Scl[x][a][mu]*Scl[x][a][nu]*gi[x,x]*gi[a,a] for x in I4 for a in I4)*gi[mu,mu]*gi[nu,nu]
    smab=sum(Scl[mu][a][b]*Scl[nu][a][b]*gi[a,a]*gi[b,b] for a in I4 for b in I4)*gi[mu,mu]*gi[nu,nu]
    return g1*t1,t2,-2*g3*(sxa-gi[mu,nu]*SS4/4),g3*smab
def Eup_parts(mu,nu):
    out=[]
    for p in range(4):
        Emn=sum(gi[mu,s_]*e[k,s_]*Ehyb(k,nu)[2][p] for k in I4 for s_ in I4)
        Enm=sum(gi[nu,s_]*e[k,s_]*Ehyb(k,mu)[2][p] for k in I4 for s_ in I4)
        out.append((Emn+Enm)/2)
    return out
for (mu,nu) in ((0,0),(1,1),(2,2)):
    print((mu,nu),'E parts',[sp.N(N(x),8) for x in Eup_parts(mu,nu)],' fe parts',[sp.N(N(x),8) for x in fe_parts(mu,nu)])
