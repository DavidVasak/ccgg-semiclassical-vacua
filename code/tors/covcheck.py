# === CCGG semiclassical vacua, draft V12 ===
# tors/covcheck.py
# Covariant field equations against the reduced equations
# Paper:  Sec. 2.3, App. B
# Method: Evaluates the covariant vierbein and connection equations (derived by hand, Sec. 2.3) on the
#         static ansatz and compares them term by term with the Euler-Lagrange equations of el.pkl
#         (principle of symmetric criticality).
# Run:    python3 covcheck.py   (from code/tors/)
# ============================================================
# Check the covariant Euler-Lagrange equations (derived by hand) against the reduced static equations
import sympy as sp, pickle, random
t,r,th,ph=sp.symbols('t r theta phi'); X=[t,r,th,ph]
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
random.seed(3)
rp=lambda: sp.Rational(random.randint(-9,9),random.randint(5,12))
poly=lambda c0: c0+rp()*r+rp()*r**2+rp()*r**3
Fv,Nv,Gv,rhov=poly(1),poly(0)*sp.Rational(1,3),poly(1),r*poly(1)
wv=[poly(rp()) for _ in range(8)]
eta=sp.diag(1,-1,-1,-1); s=sp.sin(th)
e=sp.Matrix([[Fv,Nv,0,0],[0,Gv,0,0],[0,0,rhov,0],[0,0,0,rhov*s]]); ei=e.inv(); eps=e.det()
gup=sp.simplify(ei*eta*ei.T)   # g^{mu nu} = e_i^mu eta^{ij} e_j^nu ; ei[mu,i]
Z=[0,0,0,0]; ol=[[list(Z) for _ in range(4)] for _ in range(4)]
def sp_(i,j,v): ol[i][j]=list(v); ol[j][i]=[-x for x in v]
sp_(0,1,[wv[0],wv[1],0,0]); sp_(0,2,[0,0,wv[2],wv[3]*s]); sp_(0,3,[0,0,-wv[3],wv[2]*s])
sp_(1,2,[0,0,wv[4],wv[5]*s]); sp_(1,3,[0,0,-wv[5],wv[4]*s]); sp_(2,3,[wv[6],wv[7],0,sp.cos(th)])
om=[[[eta[i,i]*ol[i][j][m] for m in range(4)] for j in range(4)] for i in range(4)]   # om^i_j mu
R=[[[[sp.diff(om[i][j][v],X[m])-sp.diff(om[i][j][m],X[v])+sum(om[i][n][m]*om[n][j][v]-om[i][n][v]*om[n][j][m] for n in range(4)) for v in range(4)] for m in range(4)] for j in range(4)] for i in range(4)]
# S^i_{mu nu} in the convention of Ref.[1]
S=[[[sp.Rational(1,2)*(sp.diff(e[i,m],X[v])-sp.diff(e[i,v],X[m])+sum(om[i][j][v]*e[j,m]-om[i][j][m]*e[j,v] for j in range(4))) for v in range(4)] for m in range(4)] for i in range(4)]
I4=range(4)
up2=lambda Tn: [[sum(gup[m,a]*gup[v,b]*Tn[a][b] for a in I4 for b in I4) for v in I4] for m in I4]
Rlow=[[[[eta[i,i]*R[i][j][m][v] for v in I4] for m in I4] for j in I4] for i in I4]            # R_{ij mu nu}
Rup=[[up2(Rlow[i][j]) for j in I4] for i in I4]                                                 # R_{ij}^{mu nu}
Slow=[[[eta[i,i]*S[i][m][v] for v in I4] for m in I4] for i in I4]                               # S_{i mu nu}
Sup=[up2(Slow[i]) for i in I4]                                                                  # S_i^{mu nu}
RR=sum(eta[i,i]*eta[j,j]*Rlow[i][j][m][v]*Rup[i][j][m][v] for i in I4 for j in I4 for m in I4 for v in I4)
SS=sum(eta[i,i]*Slow[i][m][v]*Sup[i][m][v] for i in I4 for m in I4 for v in I4)
Rsc=sum(ei[m,i]*ei[v,j]*eta[j,j]*R[i][j][m][v] for i in I4 for j in I4 for m in I4 for v in I4)
x0={r:sp.Rational(7,5),th:sp.Rational(9,10)}
num=lambda ex: sp.N(ex.subs(x0),30)
# ---- vierbein equation E_k^rho
def E(k,rho):
    a=g1*(sum(eta[i,i]*eta[j,j]*Rup[i][j][rho][v]*Rlow[i][j][m][v]*ei[m,k] for i in I4 for j in I4 for m in I4 for v in I4)-sp.Rational(1,4)*ei[rho,k]*RR)
    ric=sum(ei[rho,i]*eta[j,j]*R[i][j][m][v]*ei[m,k]*ei[v,j] for i in I4 for j in I4 for m in I4 for v in I4)   # e_i^rho R^{ij}_{mu nu} e_k^mu e_j^nu
    b=Mp**2*(ric-sp.Rational(1,2)*ei[rho,k]*(Rsc+2*lam))
    c=-2*g3*(sum(eta[i,i]*Sup[i][rho][v]*Slow[i][m][v]*ei[m,k] for i in I4 for m in I4 for v in I4)-sp.Rational(1,4)*ei[rho,k]*SS)
    d=-g3*(sum(sp.diff(eps*Sup[k][rho][v],X[v]) for v in I4)/eps-sum(om[i][k][v]*Sup[i][rho][v] for i in I4 for v in I4))
    return a,b,c,d
# reduced Lagrangian with the same functions, to get EL numerically by perturbation
Ldens=-g1/4*RR-Mp**2/2*(Rsc+2*lam)+g3/2*SS
print('theta dependence of L:',sp.simplify(sp.diff(Ldens,th))==0)
pickle.dump({'E':None},open('covcheck.pkl','wb'))
EL=pickle.load(open('el.pkl','rb'))   # these were taken at N=0, rho=r: redo with general N, rho below
fn=lambda n: sp.Function(n)(r)
F,N,G,rho=[fn(n) for n in ('F','N','G','rho')]; w=[fn('w%d'%i) for i in range(1,9)]
Lred=pickle.load(open('red.pkl','rb'))['L']
vals={F:Fv,N:Nv,G:Gv,rho:rhov}; vals.update({w[i]:wv[i] for i in range(8)})
def ELnum(q):
    ex=sp.diff(Lred,q)-sp.diff(sp.diff(Lred,sp.diff(q,r)),r)
    return sp.N(ex.subs(vals).doit().subs(x0),30)
pref=(eps/s)
for name,q,(k,rh) in (('F',F,(0,0)),('N',N,(0,1)),('G',G,(1,1))):
    parts=E(k,rh); tot=sum(parts)
    lhs=ELnum(q); rhs=sp.N((pref*tot).subs(x0),30)
    cf=sp.Poly(sp.expand(rhs),g1,Mp,lam,g3); cl=sp.Poly(sp.expand(lhs),g1,Mp,lam,g3)
    print(name,'EL / (eps E_k^rho) coefficient ratios:',[sp.N(cl.coeff_monomial(mn)/cf.coeff_monomial(mn),8) for mn in cf.monoms()])

# ---- connection equation: C_{ij}^nu = g1 D_mu R_{ij}^{mu nu} + Mp^2 (S^nu_{ij} + e_i^nu s_j - e_j^nu s_i) + g3 S_{[ij]}^nu
gdn=sp.simplify(e.T*eta*e)
Scoord=[[[sum(ei[l,i]*S[i][m][v] for i in I4) for v in I4] for m in I4] for l in I4]      # S^lambda_{mu nu}
strace=[sum(Scoord[m][sg][m] for m in I4) for sg in I4]                                   # s_sigma = S^mu_{sigma mu}
def C(i,j,nu):
    div=sum(sp.diff(eps*Rup[i][j][m][nu],X[m]) for m in I4)/eps-sum(om[k][i][m]*Rup[k][j][m][nu]+om[k][j][m]*Rup[i][k][m][nu] for k in I4 for m in I4)
    Snij=sum(Scoord[nu][m][v]*ei[m,i]*ei[v,j] for m in I4 for v in I4)
    si=sum(strace[sg]*ei[sg,i] for sg in I4); sj=sum(strace[sg]*ei[sg,j] for sg in I4)
    Sij_nu=lambda a,b: sum(Sup[a][m][nu]*gdn[m,l]*ei[l,b] for m in I4 for l in I4)        # S_{a b}^nu = S_a^{mu nu} e_{b mu}
    return g1*div, Mp**2*(Snij+ei[nu,i]*sj-ei[nu,j]*si), g3*sp.Rational(1,2)*(Sij_nu(i,j)-Sij_nu(j,i))
for name,q,(i,j,nu) in (('w1',w[0],(0,1,0)),('w2',w[1],(0,1,1)),('w3',w[2],(0,2,2)),('w7',w[6],(2,3,0)),('w5',w[4],(1,2,2)),('w8',w[7],(2,3,1))):
    parts=C(i,j,nu); tot=sum(parts)
    lhs=ELnum(q); rhs=sp.N((pref*tot).subs(x0),30)
    cf=sp.Poly(sp.expand(rhs),g1,Mp,lam,g3); cl=sp.Poly(sp.expand(lhs),g1,Mp,lam,g3)
    print(name,cf.monoms(),[sp.N(cl.coeff_monomial(mn)/cf.coeff_monomial(mn),8) for mn in cf.monoms()])
