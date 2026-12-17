# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: review/modes_content.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/review/ if at all (python3 archive/modes_content.py).
# ============================================================
import sympy as sp, pickle, numpy as np
A,B,C,lin=pickle.load(open('ds_quad.pkl','rb'))
H,cc,g1,c1,c3,lam=sp.symbols('H cc g1 c1 c3 lambda')
I4=range(4); pairs=[(i,j) for i in I4 for j in I4 if i<j]
wkeys=sorted([(i,j,k) for (i,j) in pairs for k in I4]); n=A.shape[0]
G1,G3=7/3,5/7; Mp=1.0
sub={H:0,cc:0,g1:sp.Rational(7,3),c1:sp.Rational(5,14),c3:0,lam:0}
An,Bn,Cn=[np.array(sp.Matrix(X.subs(sub)).evalf(30).tolist(),dtype=float) for X in (A,B,C)]
masses={'0-':(Mp**2+G3)/G1,'0+':-Mp**2*(4*Mp**2+G3)/(G1*G3),'1a':(G3-2)*(G3+1)/(2*G1*G3),
        '1b':(G3+4)*(G3-2)/(4*G1*G3),'2a':(G3-2)/(4*G1),'2b':(G3-2)/(2*G1*G3)}
basis=[]
for a_ in range(1,4):
    for b_ in range(a_,4):
        v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=np.array(basis,dtype=complex).T
eta=np.diag([1,-1,-1,-1])
for lab,m2 in masses.items():
    s=np.sqrt(complex(-m2))
    M=s**2*An+s*(Bn-Bn.T)-Cn
    U,S,Vt=np.linalg.svd(M@T)
    null=[Vt[-k-1].conj() for k in range(len(S)) if S[-k-1]<1e-9*S[0]]
    res=[]
    for v in null:
        X=T@v; h=X[:16].reshape(4,4); w={key:X[16+q] for q,key in enumerate(wkeys)}
        hs=h[1:,1:]; tr=np.trace(hs); shear=hs-tr/3*np.eye(3)
        def om(i,j,m):
            if i==j: return 0
            return eta[i,i]*(w[(i,j,m)] if i<j else -w[(j,i,m)])
        Sx=np.zeros((4,4,4),dtype=complex)
        for i in I4:
            for m_ in I4:
                for n_ in I4:
                    dn=s if n_==0 else 0; dm=s if m_==0 else 0
                    Sx[i,m_,n_]=0.5*(dn*h[i,m_]-dm*h[i,n_]+om(i,m_,n_)-om(i,n_,m_))
        res.append((abs(s)*np.linalg.norm(shear),abs(s*tr),np.linalg.norm(Sx)))
    res=np.array(res)
    print('%s  m^2=%+.4f  multiplicity %d  max |d shear/dt| %.2e  max |d trace/dt| %.2e  |S| %.3f'%(lab,m2,len(null),res[:,0].max(),res[:,1].max(),res[:,2].max()))
