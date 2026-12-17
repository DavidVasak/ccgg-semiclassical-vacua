# === CCGG semiclassical vacua, draft V12 ===
# review/ds_spectrum.py
# Quadratic action of all homogeneous perturbations on FLRW backgrounds
# Paper:  Sec. 4.1, eqs. (pertansatz)-(L2)
# Method: All 16 tetrad and 24 connection components depend on t only. The Lagrangian is expanded to second
#         order around e^0 = dt, e^b = a dx^b, omega_0bk = cc delta_bk (a = exp(Ht)) with symbolic H, cc and
#         couplings (c1 S^2 + c3 v^2). Output: ds_quad.pkl = matrices A, B, C of L2 = a^3 (X'AX'/2 + X'BX +
#         XCX/2) and the linear terms.
# Run:    python3 ds_spectrum.py   (from code/review/)
# ============================================================
# Homogeneous perturbations (all 40 components, time-dependent only) of a homogeneous isotropic
# background e^0=dt, e^b = a dx^b, omega_{0b k} = cc delta_{bk} (frame), a = exp(H t), in CCGG with c1 S^2 + c3 v^2
import sympy as sp, pickle, sys, time
T0=time.time()
t=sp.Symbol('t'); X=[t]+list(sp.symbols('x y z')); I4=range(4)
H,cc,g1,c1,c3,lam=sp.symbols('H cc g1 c1 c3 lambda'); Mp2=sp.Integer(1)
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1); a=sp.exp(H*t)
eps=sp.Symbol('eps')
# Perturbation of the tetrad: e = (1 + eps h) e_bar with 16 functions h_{i mu}(t).
hf=[[sp.Function('h%d%d'%(i,j))(t) for j in I4] for i in I4]
pairs=[(i,j) for i in I4 for j in I4 if i<j]
# Perturbation of the connection: 24 frame components w_{ij k}(t), i < j.
wf={(i,j,k):sp.Function('w%d%d%d'%(i,j,k))(t) for (i,j) in pairs for k in I4}
ebar=sp.diag(1,a,a,a)
P=sp.eye(4)+eps*sp.Matrix(4,4,lambda i,j: hf[i][j])
e=P*ebar                                   # e[i,mu]
# Background connection in frame components: omega_{0b k} = cc delta_{bk} (cc = H_omega).
def wbar(i,j,k):
    if i==0 and j>0 and k==j: return cc
    if j==0 and i>0 and k==i: return -cc
    return 0
def wfr(i,j,k):
    if i==j: return 0
    if i<j: return wbar(i,j,k)+eps*wf[(i,j,k)]
    return wbar(i,j,k)-eps*wf[(j,i,k)]
ol=lambda i,j,m: sum(wfr(i,j,k)*ebar[k,m] for k in I4)    # omega_{ij mu}
om=lambda i,j,m: eta[i,i]*ol(i,j,m)
dX=lambda f,m: sp.diff(f,t) if m==0 else 0
S=[[[sp.Rational(1,2)*(dX(e[i,m],n)-dX(e[i,n],m)+sum(om(i,j,n)*e[j,m]-om(i,j,m)*e[j,n] for j in I4)) for n in I4] for m in I4] for i in I4]
R=[[[[dX(om(i,j,n),m)-dX(om(i,j,m),n)+sum(om(i,k,m)*om(k,j,n)-om(i,k,n)*om(k,j,m) for k in I4) for n in I4] for m in I4] for j in I4] for i in I4]
hm=sp.Matrix(4,4,lambda i,j: hf[i][j])
# Inverse tetrad and determinant to second order in eps (enough for the quadratic action).
Pinv=sp.eye(4)-eps*hm+eps**2*hm*hm
ebinv=sp.diag(1,1/a,1/a,1/a)
Ein=ebinv*Pinv          # Ein[mu,i] = e_i^mu
detP=1+eps*hm.trace()+eps**2*((hm.trace())**2-(hm*hm).trace())/2
# Keep orders eps^0..eps^2 only; this keeps the symbolic expressions small.
def trunc(x):
    x=sp.expand(x)
    return sum(x.coeff(eps,k)*eps**k for k in range(3))
Sf=[[[trunc(sum(S[i][m][n]*Ein[m,k]*Ein[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for i in I4]
Rf=[[[[trunc(sum(R[i][j][m][n]*Ein[m,k]*Ein[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
print('field strengths %.0fs'%(time.time()-T0),flush=True)
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
SS=sum(eta[i,i]*eta[k,k]*eta[l,l]*Sf[i][k][l]**2 for i in I4 for k in I4 for l in I4)
vv=[sum(Sf[m][s_][m] for m in I4) for s_ in I4]
V2=sum(eta[s_,s_]*vv[s_]**2 for s_ in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
# Lagrangian density divided by a^3; the factor a^3 is restored in eq. (L2) of the paper.
L=detP*(-g1/4*RR-Mp2/2*(Rs+2*lam)+c1*SS+c3*V2)   # density divided by a^3
L=sp.expand(L)
# L1 vanishes on shell (background equations); L2 is the quadratic action.
L1=sp.simplify(L.coeff(eps,1)); L2=L.coeff(eps,2)
print('expanded %.0fs'%(time.time()-T0),flush=True)
# replace functions by symbols
hs=[[sp.Symbol('h%d%d'%(i,j)) for j in I4] for i in I4]; hd=[[sp.Symbol('hd%d%d'%(i,j)) for j in I4] for i in I4]
ws={k:sp.Symbol('w%d%d%d'%k) for k in wf}; wd={k:sp.Symbol('wd%d%d%d'%k) for k in wf}
rep={}
for i in I4:
    for j in I4:
        rep[sp.Derivative(hf[i][j],t)]=hd[i][j]
for k in wf: rep[sp.Derivative(wf[k],t)]=wd[k]
rep2={hf[i][j]:hs[i][j] for i in I4 for j in I4}; rep2.update({wf[k]:ws[k] for k in wf})
L1=L1.subs(rep).subs(rep2); L2=sp.expand(L2.subs(rep).subs(rep2))
print('t remains in L2:',L2.has(t),' in L1:',L1.has(t),flush=True)
Xs=[hs[i][j] for i in I4 for j in I4]+[ws[k] for k in sorted(ws)]
Xd=[hd[i][j] for i in I4 for j in I4]+[wd[k] for k in sorted(wd)]
n=len(Xs)
# L2 = Xd.A.Xd/2 + Xd.B.X + X.C.X/2 with X = (h, w): read off A, B, C by differentiation.
A=sp.Matrix(n,n,lambda p,q: sp.diff(L2,Xd[p],Xd[q]))
B=sp.Matrix(n,n,lambda p,q: sp.diff(L2,Xd[p],Xs[q]))
C=sp.Matrix(n,n,lambda p,q: sp.diff(L2,Xs[p],Xs[q]))
lin=[sp.diff(L1,x) for x in Xs]+[sp.diff(L1,x) for x in Xd]
pickle.dump((A,B,C,lin),open('ds_quad.pkl','wb'))
print('saved %.0fs'%(time.time()-T0),flush=True)
