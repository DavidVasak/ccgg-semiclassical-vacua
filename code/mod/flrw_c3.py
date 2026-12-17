# === CCGG semiclassical vacua, draft V12 ===
# mod/flrw_c3.py
# Homogeneous isotropic reduction with the general torsion term
# Paper:  Sec. 7.3
# Method: As cosmo/flrw.py with c1, c2, c3. Output: flrw_c3.pkl.
# Run:    python3 flrw_c3.py   (from code/mod/)
# ============================================================
# Homogeneous isotropic configurations (k=0) with the torsion term c1 S^2 + c2 S.S' + c3 v^2
import sympy as sp, pickle
t,x,y,z=sp.symbols('t x y z'); X=[t,x,y,z]; I4=range(4)
g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
n,a,U,W=[sp.Function(s)(t) for s in ('n','a','U','W')]
# Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz
# indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m
# e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl
# R^ijkl - Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.
eta=sp.diag(1,-1,-1,-1)
e=sp.diag(n,a,a,a); ei=e.inv(); eps=e.det()
ol=[[[0]*4 for _ in I4] for _ in I4]
def setp(i,j,vec):
    ol[i][j]=list(vec); ol[j][i]=[-q for q in vec]
for b in (1,2,3):
    v=[0,0,0,0]; v[b]=U; setp(0,b,v)
setp(1,2,[0,0,0,W]); setp(2,3,[0,W,0,0]); setp(1,3,[0,0,-W,0])   # omega_{bc beta} = W eps_{bc beta}
om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]
R=[[[[sp.diff(om[i][j][v],X[m])-sp.diff(om[i][j][m],X[v])+sum(om[i][q][m]*om[q][j][v]-om[i][q][v]*om[q][j][m] for q in I4) for v in I4] for m in I4] for j in I4] for i in I4]
S=[[[sp.Rational(1,2)*(sp.diff(e[i,m],X[v])-sp.diff(e[i,v],X[m])+sum(om[i][j][v]*e[j,m]-om[i][j][m]*e[j,v] for j in I4)) for v in I4] for m in I4] for i in I4]
Rf=[[[[sp.simplify(sum(R[i][j][m][v]*ei[m,k]*ei[v,l] for m in I4 for v in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
Sf=[[[sp.simplify(sum(S[i][m][v]*ei[m,k]*ei[v,l] for m in I4 for v in I4)) for l in I4] for k in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
SS=sum(eta[i,i]*eta[k,k]*eta[l,l]*Sf[i][k][l]**2 for i in I4 for k in I4 for l in I4)
SX=sum(eta[k,k]*Sf[i][k][l]*Sf[l][k][i] for i in I4 for k in I4 for l in I4)   # S_{ikl}S^{lki}; corrected 11 Dec 2026: Sf has its first index up, so only eta_kk (the former eta_ii eta_kk eta_ll was wrong for c2 != 0; every result of the paper from this script used c2 = 0; the spin-1 masses for c2 != 0 are in mod/flat_spectrum_general.mpl)
vv=[sum(Sf[m][s_][m] for m in I4) for s_ in I4]
V2=sum(eta[s_,s_]*vv[s_]**2 for s_ in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
Lag=-g1/4*RR-Mp**2/2*(Rs+2*lam)+c1*SS+c2*SX+c3*V2
Ld=sp.simplify(eps*Lag)
print('Ld =',sp.collect(sp.expand(sp.simplify(Ld*4*a*n)),[g1,c1,c2,c3]))
EL={}
for nm,f in (('n',n),('a',a),('U',U),('W',W)):
    ex=sp.diff(Ld,f)-sp.diff(sp.diff(Ld,sp.diff(f,t)),t)
    EL[nm]=ex
H,c,yy=[sp.Function(s)(t) for s in ('H','c','y')]
al=sp.Function('alpha')(t)
sub={n:1,a:sp.exp(al),U:c*sp.exp(al),W:yy*sp.exp(al)}
out={}
for nm,ex in EL.items():
    e2=sp.simplify(ex.subs(sub).doit())
    e2=sp.simplify(e2.subs(sp.Derivative(al,(t,2)),sp.Derivative(H,t)).subs(sp.Derivative(al,t),H))
    out[nm]=e2
    print(nm,':',sp.factor(e2))
pickle.dump(out,open('flrw_c3.pkl','wb'))
