# === CCGG semiclassical vacua, draft V12 ===
# curved/curved.py
# Homogeneous configurations with spatial curvature k = +1, -1
# Paper:  Sec. 3.5, App. D
# Method: Reduced Lagrangian and Euler-Lagrange equations for closed and open slicings with vector and axial
#         torsion; k = 0 as check. Output: curved_k<k>.pkl, static_k<k>.pkl.
# Run:    python3 curved.py 1|-1|0   (from code/curved/)
# ============================================================
# Homogeneous, isotropic configurations with spatial curvature k = +1, -1 (and 0 as check),
# with vector torsion (U) and axial torsion (W). Reduced Lagrangian and EL equations.
import sympy as sp, pickle, sys
k=int(sys.argv[1])
t,chi,th,ph=sp.symbols('t chi theta phi'); X=[t,chi,th,ph]; I4=range(4)
g1,g3,Mp,lam=sp.symbols('g1 g3 Mp lambda')
n,a,U,W=[sp.Function(s)(t) for s in ('n','a','U','W')]
Sk={1:sp.sin(chi),-1:sp.sinh(chi),0:chi}[k]
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1)
e=sp.diag(n,a,a*Sk,a*Sk*sp.sin(th))            # e^i_mu
ei=e.inv(); eps=e.det()
# Levi-Civita spin connection of the spatial part (S^3, H^3, R^3 in hyperspherical coords), lower indices omega_{ij mu}
Z=[0,0,0,0]
ol=[[list(Z) for _ in I4] for _ in I4]
def setp(i,j,vec):
    ol[i][j]=list(vec); ol[j][i]=[-x for x in vec]
Skp=sp.diff(Sk,chi)
# omega_{0b} = (U/a) e^b  (lower Lorentz: omega_{0b mu} = eta_00 ... we set omega_{0b mu} = (U/a) e^b_mu)
setp(0,1,[0,U,0,0]); setp(0,2,[0,0,U*Sk,0]); setp(0,3,[0,0,0,U*Sk*sp.sin(th)])
# spatial LC part: e^1=a dchi, e^2=a Sk dth, e^3=a Sk sin th dph
# de^2 = a Sk' dchi^dth = -omega^2_1 ^ e^1 -> omega^2_1 = Sk' dth ; omega_{21} = eta_22 omega^2_1 = -Sk' dth -> omega_{12}=Sk' dth
# de^3 = a Sk' sin dchi^dph + a Sk cos dth^dph -> omega^3_1 = Sk' sin dph, omega^3_2 = cos dph -> omega_{13} = Sk' sin dph, omega_{23} = cos dph
# axial part: + (W/a) eps_{bcd} e^d : omega_{12} += (W/a) e^3, omega_{23} += (W/a) e^1, omega_{31} += (W/a) e^2
setp(1,2,[0,0,Skp,W*Sk*sp.sin(th)])
setp(1,3,[0,0,-W*Sk,Skp*sp.sin(th)])
setp(2,3,[0,W,0,sp.cos(th)])
om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]   # omega^i_{j mu}
R=[[[[sp.diff(om[i][j][v],X[m])-sp.diff(om[i][j][m],X[v])+sum(om[i][q][m]*om[q][j][v]-om[i][q][v]*om[q][j][m] for q in I4) for v in I4] for m in I4] for j in I4] for i in I4]
S=[[[sp.Rational(1,2)*(sp.diff(e[i,m],X[v])-sp.diff(e[i,v],X[m])+sum(om[i][j][v]*e[j,m]-om[i][j][m]*e[j,v] for j in I4)) for v in I4] for m in I4] for i in I4]
# frame components
Rf=[[[[sp.simplify(sum(R[i][j][m][v]*ei[m,kk]*ei[v,l] for m in I4 for v in I4)) for l in I4] for kk in I4] for j in I4] for i in I4]
Sf=[[[sp.simplify(sum(S[i][m][v]*ei[m,kk]*ei[v,l] for m in I4 for v in I4)) for l in I4] for kk in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[kk,kk]*eta[l,l]*Rf[i][j][kk][l]**2 for i in I4 for j in I4 for kk in I4 for l in I4)
SS=sum(eta[i,i]*eta[kk,kk]*eta[l,l]*Sf[i][kk][l]**2 for i in I4 for kk in I4 for l in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
Lag=-g1/4*RR-Mp**2/2*(Rs+2*lam)+g3/2*SS
Ld=sp.simplify(eps*Lag/(Sk**2*sp.sin(th)))
print('k=',k,' depends on chi/theta:',Ld.has(chi),Ld.has(th))
Ld=sp.simplify(sp.expand(Ld))
print('Ld =',Ld)
EL={}
for nm,f in (('n',n),('a',a),('U',U),('W',W)):
    ex=sp.diff(Ld,f)-sp.diff(sp.diff(Ld,sp.diff(f,t)),t)+sp.diff(sp.diff(Ld,sp.diff(f,t,2)),t,2)
    EL[nm]=sp.simplify(ex.subs(n,1).doit())
pickle.dump({'Ld':Ld,'EL':EL,'Sf':Sf,'Rf':Rf},open('curved_k%d.pkl'%k,'wb'))
# static vacua: a=a0, U=U0, W=W0 constant
a0,U0,W0=sp.symbols('a0 U0 W0')
st={}
for nm,ex in EL.items():
    e2=ex.subs({sp.Derivative(a,(t,2)):0,sp.Derivative(U,(t,2)):0,sp.Derivative(W,(t,2)):0}).subs({sp.Derivative(a,t):0,sp.Derivative(U,t):0,sp.Derivative(W,t):0}).subs({a:a0,U:U0,W:W0})
    st[nm]=sp.factor(sp.simplify(e2))
    print('static',nm,':',st[nm])
pickle.dump(st,open('static_k%d.pkl'%k,'wb'))
