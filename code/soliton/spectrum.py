# === CCGG semiclassical vacua, draft V12 ===
# soliton/spectrum.py
# Mass spectrum around Minkowski (first version, CCGG)
# Paper:  Sec. 4.2
# Method: CCGG only; superseded by spectrumG.py but kept as an independent check.
# Run:    python3 spectrum.py   (from code/soliton/)
# ============================================================
# Rest-frame mass spectrum of CCGG around Minkowski: all 16+24 field components depend on t only.
import sympy as sp, itertools, sys, pickle
g1v,g3v=[sp.Rational(x) for x in sys.argv[1:3]]
Mp2=sp.Integer(1); I4=range(4)
eta=sp.diag(1,-1,-1,-1)
h=sp.Matrix(4,4,lambda i,m: sp.Symbol('h%d%d'%(i,m)))
hd=sp.Matrix(4,4,lambda i,m: sp.Symbol('hd%d%d'%(i,m)))
pairs=[(i,j) for i in I4 for j in I4 if i<j]
W={};Wd={}
for (i,j) in pairs:
    for m in I4:
        W[(i,j,m)]=sp.Symbol('w%d%d%d'%(i,j,m)); Wd[(i,j,m)]=sp.Symbol('wd%d%d%d'%(i,j,m))
eps=sp.Symbol('eps')
def ol(i,j,m,d=False):   # omega_{ij m} (lower Lorentz), or its time derivative
    src=Wd if d else W
    if i==j: return 0
    if i<j: return eps*src[(i,j,m)]
    return -eps*src[(j,i,m)]
om=lambda i,j,m: eta[i,i]*ol(i,j,m)        # omega^i_{j m}
omd=lambda i,j,m: eta[i,i]*ol(i,j,m,True)
e=sp.eye(4)+eps*h        # e[i,mu]
ed=eps*hd                # d/dt e[i,mu]
def de(i,m,n):          # partial_n e^i_m
    return ed[i,m] if n==0 else 0
def dom(i,j,m,n):       # partial_n omega^i_{j m}
    return omd(i,j,m) if n==0 else 0
S=[[[sp.Rational(1,2)*(de(i,m,n)-de(i,n,m)+sum(om(i,j,n)*e[j,m]-om(i,j,m)*e[j,n] for j in I4)) for n in I4] for m in I4] for i in I4]
R=[[[[dom(i,j,n,m)-dom(i,j,m,n)+sum(om(i,k,m)*om(k,j,n)-om(i,k,n)*om(k,j,m) for k in I4) for n in I4] for m in I4] for j in I4] for i in I4]
# inverse vierbein and determinant to second order
ei=(sp.eye(4)-eps*h+eps**2*h*h).T     # ei[mu,i] approx e_i^mu ... careful transpose: (e^{-1})[mu,i]
# e as matrix E[i,mu]; inverse Einv[mu,i] with sum_mu E[i,mu]Einv[mu,j]=delta
Einv=(sp.eye(4)-eps*h+eps**2*h*h).inv() if False else None
Ei=sp.eye(4)-eps*h+eps**2*(h*h)   # (1+eps h)^{-1} as matrix in (i,mu) layout -> gives Einv[i?]
# for E = 1+eps h (rows i, cols mu), E^{-1} = 1 - eps h + eps^2 h^2 (rows mu, cols i)
Ein=Ei
det=1+eps*h.trace()+eps**2*((h.trace())**2-(h*h).trace())/2
def trunc(x):
    x=sp.expand(x)
    return sum(x.coeff(eps,k)*eps**k for k in range(3))
# frame components
Sf=[[[trunc(sum(S[i][m][n]*Ein[m,k]*Ein[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for i in I4]
Rf=[[[[trunc(sum(R[i][j][m][n]*Ein[m,k]*Ein[n,l] for m in I4 for n in I4)) for l in I4] for k in I4] for j in I4] for i in I4]
RR=sum(eta[i,i]*eta[j,j]*eta[k,k]*eta[l,l]*Rf[i][j][k][l]**2 for i in I4 for j in I4 for k in I4 for l in I4)
SS=sum(eta[i,i]*eta[k,k]*eta[l,l]*Sf[i][k][l]**2 for i in I4 for k in I4 for l in I4)
Rs=sum(eta[j,j]*Rf[i][j][i][j] for i in I4 for j in I4)
L=det*(-g1v/4*RR-Mp2/2*Rs+g3v/2*SS)   # lambda = 0 for the flat background
L2=sp.expand(L).coeff(eps,2)
X=list(h)+[W[p] for p in sorted(W)]
Xd=list(hd)+[Wd[p] for p in sorted(Wd)]
n=len(X)
A=sp.Matrix(n,n,lambda a,b: sp.diff(L2,Xd[a],Xd[b]))
B=sp.Matrix(n,n,lambda a,b: sp.diff(L2,Xd[a],X[b]))
C=sp.Matrix(n,n,lambda a,b: sp.diff(L2,X[a],X[b]))
sig=sp.Symbol('sigma')
M=sig**2*A+sig*(B-B.T)-C
pickle.dump((A,B,C),open('quad_%s_%s.pkl'%(sys.argv[1].replace('/','_'),sys.argv[2].replace('/','_')),'wb'))
# rank deficiency (gauge + multipliers): use characteristic polynomial via determinant of reduced matrix
P=sp.Poly(M.det(method='berkowitz'),sig) if False else None
# numeric: evaluate det at many sigma and fit? Instead find eigen-structure: generalized problem
# remove zero rows/cols
import numpy as np
keep=[a for a in range(n) if any(M[a,b]!=0 for b in range(n))]
Mr=M.extract(keep,keep)
print('nonzero dof',len(keep))
d=sp.factor(Mr.det(method='berkowitz'))
print('det =',d)
