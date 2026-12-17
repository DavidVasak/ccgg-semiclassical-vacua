# === CCGG semiclassical vacua, draft V12 ===
# review/modes_content2.py
# Field content of each multiplet
# Paper:  Sec. 4.1, Table 2, Fig. 5
# Method: Projects the null vectors of M(sigma) on metric shear, vector, axial and tensor torsion and the
#         spin 0, 1, 2 parts.
# Run:    python3 modes_content2.py   (from code/review/)
# ============================================================
import sympy as sp, pickle, numpy as np, itertools
A,B,C,lin=pickle.load(open('ds_quad.pkl','rb'))
H,cc,g1,c1,c3,lam=sp.symbols('H cc g1 c1 c3 lambda')
I4=range(4); pairs=[(i,j) for i in I4 for j in I4 if i<j]
wkeys=sorted([(i,j,k) for (i,j) in pairs for k in I4]); n=A.shape[0]
G1,G3=7/3,5/7
sub={H:0,cc:0,g1:sp.Rational(7,3),c1:sp.Rational(5,14),c3:0,lam:0}
An,Bn,Cn=[np.array(sp.Matrix(X.subs(sub)).evalf(30).tolist(),dtype=float) for X in (A,B,C)]
masses={'0-':(1+G3)/G1,'0+':-(4+G3)/(G1*G3),'1a':(G3-2)*(G3+1)/(2*G1*G3),'1b':(G3+4)*(G3-2)/(4*G1*G3),'2a':(G3-2)/(4*G1),'2b':(G3-2)/(2*G1*G3)}
basis=[]
for a_ in range(1,4):
    for b_ in range(a_,4):
        v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=np.array(basis,dtype=complex).T
eta=np.diag([1.,-1,-1,-1])
eps=np.zeros((4,4,4,4))
for p in itertools.permutations(range(4)):
    sgn=np.linalg.det(np.eye(4)[list(p)]); eps[p]=sgn
for lab,m2 in masses.items():
    s=np.sqrt(complex(-m2)); M=s**2*An+s*(Bn-Bn.T)-Cn
    U,S,Vt=np.linalg.svd(M@T)
    null=[Vt[-k-1].conj() for k in range(len(S)) if S[-k-1]<1e-9*S[0]]
    out=[]
    for v in null:
        X=T@v; h=X[:16].reshape(4,4); w={key:X[16+q] for q,key in enumerate(wkeys)}
        hs=h[1:,1:]; tr=np.trace(hs); shear=hs-tr/3*np.eye(3)
        def om(i,j,m):
            if i==j: return 0
            return eta[i,i]*(w[(i,j,m)] if i<j else -w[(j,i,m)])
        Sx=np.zeros((4,4,4),dtype=complex)   # S^i_{mn}
        for i in I4:
            for m_ in I4:
                for n_ in I4:
                    dn=s if n_==0 else 0; dm=s if m_==0 else 0
                    Sx[i,m_,n_]=0.5*(dn*h[i,m_]-dm*h[i,n_]+om(i,m_,n_)-om(i,n_,m_))
        Sl=np.einsum('il,imn->lmn',eta,Sx)   # S_{lambda mu nu}
        v_=np.array([sum(Sx[l,mu,l] for l in I4) for mu in I4])           # v_mu = S^l_{mu l}
        s_=np.einsum('slmn,lmn->s',eps,Sl)/6                                # s^sigma (flat, up to sign)
        Sv=np.zeros((4,4,4),dtype=complex)
        for l in I4:
            for mu in I4:
                for nu in I4:
                    Sv[l,mu,nu]=(eta[l,nu]*v_[mu]-eta[l,mu]*v_[nu])/3
        Sa=np.zeros((4,4,4),dtype=complex)
        for p in itertools.permutations(range(3)):
            sg=np.linalg.det(np.eye(3)[list(p)])
            Sa+=sg*np.transpose(Sl,p)/6
        tt=Sl-Sv-Sa
        nv,ns,nt=np.linalg.norm(Sv),np.linalg.norm(Sa),np.linalg.norm(tt)
        out.append((abs(s*tr),abs(s)*np.linalg.norm(shear),nv,ns,nt))
    o=np.array(out).max(axis=0); tot=o[2]+o[3]+o[4]
    print('%-3s volume %.2e shear %.2e | vector %.3f axial %.3f tensor %.3f'%(lab,o[0],o[1],o[2]/tot,o[3]/tot,o[4]/tot))
