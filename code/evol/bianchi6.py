# === CCGG semiclassical vacua, draft V12 ===
# evol/bianchi6.py
# Axisymmetric Bianchi I with tensor torsion
# Paper:  Sec. 4.2-4.3
# Method: Adds the connection functions W1, W3. Output: bianchi6_EL.pkl.
# Run:    python3 bianchi6.py   (from code/evol/)
# ============================================================
# axisymmetric Bianchi I: e0=n dt, e1=a dx, e2=a dy, e3=b dz; omega_{01x}=omega_{02y}=U, omega_{03z}=V
import sympy as sp, pickle
t=sp.Symbol('t'); X=[t]+list(sp.symbols('x y z')); I4=range(4)
g1,c1,lam=sp.symbols('g1 c1 lam')
n,a,b,U,V,W1,W3=[sp.Function(s)(t) for s in ('n','a','b','U','V','W1','W3')]
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1)
e=sp.diag(n,a,a,b); ei=e.inv(); eps=n*a*a*b
ol=[[[0]*4 for _ in I4] for _ in I4]
def setp(i,j,vec):
    ol[i][j]=list(vec); ol[j][i]=[-q for q in vec]
setp(0,1,[0,U,0,0]); setp(0,2,[0,0,U,0]); setp(0,3,[0,0,0,V]); setp(2,3,[0,W1,0,0]); setp(3,1,[0,0,W1,0]); setp(1,2,[0,0,0,W3])
om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]
dX=lambda f,m: sp.diff(f,t) if m==0 else 0
R=[[[[dX(om[i][j][nn],m)-dX(om[i][j][m],nn)+sum(om[i][k][m]*om[k][j][nn]-om[i][k][nn]*om[k][j][m] for k in I4) for nn in I4] for m in I4] for j in I4] for i in I4]
S=[[[sp.Rational(1,2)*(dX(e[i,m],nn)-dX(e[i,nn],m)+sum(om[i][j][nn]*e[j,m]-om[i][j][m]*e[j,nn] for j in I4)) for nn in I4] for m in I4] for i in I4]
Rf=[[[[sp.simplify(sum(R[i][j][m][nn]*ei[m,k]*ei[nn,l] for m in I4 for nn in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
Sf=[[[sp.simplify(sum(S[i][m][nn]*ei[m,k]*ei[nn,l] for m in I4 for nn in I4)) for l in I4] for k in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
SS=sum(eta[i,i]*eta[k,k]*eta[l,l]*Sf[i][k][l]**2 for i in I4 for k in I4 for l in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
Ld=sp.simplify(eps*(-g1/4*RR-sp.Rational(1,2)*(Rs+2*lam)+c1*SS))
EL={}
for nm,f in (('n',n),('a',a),('b',b),('U',U),('V',V),('W1',W1),('W3',W3)):
    ex=sp.diff(Ld,f)-sp.diff(sp.diff(Ld,sp.diff(f,t)),t)
    EL[nm]=sp.simplify(ex.subs(n,1).doit())
pickle.dump(EL,open('bianchi6_EL.pkl','wb'))
for k,v in EL.items(): print(k, sp.count_ops(v))
