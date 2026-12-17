# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_derive.py
# Linearised time-dependent spherically symmetric equations
# Paper:  Sec. 5.5, Sec. 7.5, App. F
# Method: Fields of (v, r), perturbations F(r) exp(Omega v) in the ingoing gauge around a static background.
#         Output: tdep_<theory>.pkl.
# Run:    python3 tdep_derive.py mod|ccgg|ccgg3   (from code/tdep/)
# ============================================================
# Time-dependent spherically symmetric reduction (fields of v and r), Euler-Lagrange equations, and their linearisation
# around a static background with perturbations F(r) exp(Omega v) in the ingoing gauge
#   E00=(1+h)/2, E01=-sigma, E10=(h-1)/2, E11=-sigma, rho=r.
# usage: python3 tdep_derive.py mod|ccgg
import sys, sympy as sp, pickle, time
T0=time.time(); which=sys.argv[1]
v,r,th,ph=sp.symbols('v r theta phi'); X=[v,r,th,ph]; I4=range(4)
if which=='mod': g1=sp.Integer(1); c1=sp.Rational(3,2); c2=sp.Integer(0); c3=sp.Integer(-2)
elif which=='ccgg3': g1=sp.Rational(7,3); c1=sp.Rational(3,2); c2=sp.Integer(0); c3=sp.Integer(0)
else:            g1=sp.Rational(7,3); c1=sp.Rational(5,14); c2=sp.Integer(0); c3=sp.Integer(0)
Mp=1; lam=sp.Symbol('lam')
fn=lambda nm: sp.Function(nm)(v,r)
E00,E01,E10,E11,rho=[fn(n) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[fn(n) for n in ('a1','a2','P','Q')]
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1); s=sp.sin(th)
# Most general static (or (v,r)-dependent) spherically symmetric tetrad: a 2D vierbein in (v, r) times the
# sphere of radius rho.
e=sp.Matrix([[E00,E01,0,0],[E10,E11,0,0],[0,0,rho,0],[0,0,0,rho*s]])
ei=sp.simplify(e.inv()); eps=sp.simplify(e.det())
ol=[[[0]*4 for _ in I4] for _ in I4]
def setp(i,j,vec):
    ol[i][j]=list(vec); ol[j][i]=[-q for q in vec]
# Parity-even connection: boost part (a1, a2), the angular parts P, Q and the sphere part cos(theta).
setp(0,1,[a1,a2,0,0]); setp(0,2,[0,0,P,0]); setp(0,3,[0,0,0,P*s])
setp(1,2,[0,0,Q,0]); setp(1,3,[0,0,0,Q*s]); setp(2,3,[0,0,0,sp.cos(th)])
om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]
R=[[[[sp.diff(om[i][j][n],X[m])-sp.diff(om[i][j][m],X[n])+sum(om[i][q][m]*om[q][j][n]-om[i][q][n]*om[q][j][m] for q in I4) for n in I4] for m in I4] for j in I4] for i in I4]
S=[[[sp.Rational(1,2)*(sp.diff(e[i,m],X[n])-sp.diff(e[i,n],X[m])+sum(om[i][j][n]*e[j,m]-om[i][j][m]*e[j,n] for j in I4)) for n in I4] for m in I4] for i in I4]
Rf=[[[[sp.simplify(sum(R[i][j][m][n]*ei[m,k]*ei[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
Sf=[[[sp.simplify(sum(S[i][m][n]*ei[m,k]*ei[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
SS=sum(eta[i,i]*eta[k,k]*eta[l,l]*Sf[i][k][l]**2 for i in I4 for k in I4 for l in I4)
SX=sum(eta[k,k]*Sf[i][k][l]*Sf[l][k][i] for i in I4 for k in I4 for l in I4)   # S_{ikl}S^{lki}; corrected 11 Dec 2026: Sf has its first index up, so only eta_kk (the former eta_ii eta_kk eta_ll was wrong for c2 != 0; every result of the paper from this script used c2 = 0; the spin-1 masses for c2 != 0 are in mod/flat_spectrum_general.mpl)
vv=[sum(Sf[m][s_][m] for m in I4) for s_ in I4]
V2=sum(eta[s_,s_]*vv[s_]**2 for s_ in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
Lag=-g1/4*RR-sp.Rational(1,2)*Mp**2*(Rs+2*lam)+c1*SS+c2*SX+c3*V2
# Angular integration: the density divided by sin(theta) must be theta-free (checked below).
Ld=sp.expand(sp.simplify(eps*Lag/s))
print('Lagrangian: theta-free',not Ld.has(th),' %.0fs'%(time.time()-T0),flush=True)
fields=[('E00',E00),('E01',E01),('E10',E10),('E11',E11),('rho',rho),('a1',a1),('a2',a2),('P',P),('Q',Q)]
EL={}
for nm,f in fields:
    fv=sp.Derivative(f,v); fr=sp.Derivative(f,r)
    EL[nm]=sp.diff(Ld,f)-sp.diff(sp.diff(Ld,fv),v)-sp.diff(sp.diff(Ld,fr),r)
print('EL done %.0fs'%(time.time()-T0),flush=True)
# linearisation in the ingoing gauge
ep,Om=sp.symbols('epsilon Omega')
rr=sp.Symbol('r')
B={k:sp.Function(k+'0')(r) for k in ('h','s','a1','a2','P','Q')}
Pt={k:sp.Function('d'+k)(r) for k in ('h','s','a1','a2','P','Q')}
ex=sp.exp(Om*v)
# Background plus eps times perturbation F(r) exp(Omega v), in the ingoing gauge rho = r.
full={k:B[k]+ep*Pt[k]*ex for k in B}
sub={E00:(1+full['h'])/2, E01:-full['s'], E10:(full['h']-1)/2, E11:-full['s'], rho:r,
     a1:full['a1'], a2:full['a2'], P:full['P'], Q:full['Q']}
LIN={}; BG={}
for nm in EL:
    exs=EL[nm].subs(sub).doit()
    BG[nm]=sp.simplify(exs.subs(ep,0))
    LIN[nm]=sp.simplify(sp.diff(exs,ep).subs(ep,0)/ex)
    print('linearised',nm,'%.0fs'%(time.time()-T0),flush=True)
pickle.dump({'LIN':LIN,'BG':BG,'B':B,'Pt':Pt},open('tdep_%s.pkl'%which,'wb'))
print('saved %.0fs'%(time.time()-T0))
