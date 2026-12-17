# === CCGG semiclassical vacua, draft V12 ===
# review/spin2_vec.py
# Composition of the growing spin-2 mode of flat spacetime
# Paper:  Sec. 4.2
# Method: Metric shear versus tensor torsion in the unstable spin-2 mode.
# Run:    python3 spin2_vec.py   (from code/review/)
# ============================================================
# composition of the growing spin-2 mode of flat spacetime: metric shear versus tensor torsion
import sympy as sp, pickle, numpy as np, itertools
A,B,C,lin=pickle.load(open('ds_quad.pkl','rb'))
H,cc,g1,c1,c3,lam=sp.symbols('H cc g1 c1 c3 lambda'); sig=sp.Symbol('sigma')
I4=range(4)
pairs=[(i,j) for i in I4 for j in I4 if i<j]
wkeys=sorted([(i,j,k) for (i,j) in pairs for k in I4])
n=A.shape[0]
def analyse(G1,G3,label):
    sub={H:0,cc:0,g1:G1,c1:G3/2,c3:0,lam:0}
    An,Bn,Cn=[np.array(sp.Matrix(X.subs(sub)).evalf(30).tolist(),dtype=float) for X in (A,B,C)]
    m2a=(G3-2)/(4*G1); s=np.sqrt(-float(m2a))
    M=s**2*An+s*(Bn-Bn.T)-Cn
    basis=[]
    for a_ in range(1,4):
        for b_ in range(a_,4):
            v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
    for k in range(16,n):
        v=[0]*n; v[k]=1; basis.append(v)
    T=np.array(basis,dtype=float).T
    U,S,Vt=np.linalg.svd(M@T)
    null=[Vt[-k-1] for k in range(len(S)) if S[-k-1]<1e-9*S[0]]
    print('==',label,' sigma_2a = %.4f'%s,' null dim',len(null), ' smallest sv',S[-7:])
    for v in null[:2]:
        X=T@v
        h=np.array(X[:16]).reshape(4,4)
        w={key:X[16+q] for q,key in enumerate(wkeys)}
        hs=h[1:,1:]; tr=np.trace(hs)
        shear=hs-tr/3*np.eye(3)
        # linear torsion with d/dt -> sigma: S^i_{mn} = 1/2(d_n h_im - d_m h_in + om_ijn delta_jm - om_ijm delta_jn)
        eta=np.diag([1,-1,-1,-1])
        def om(i,j,m):
            if i==j: return 0.0
            val=w[(i,j,m)] if i<j else -w[(j,i,m)]
            return eta[i,i]*val
        Sx=np.zeros((4,4,4))
        for i in I4:
            for m_ in I4:
                for n_ in I4:
                    d_n=s if n_==0 else 0; d_m=s if m_==0 else 0
                    Sx[i,m_,n_]=0.5*(d_n*h[i,m_]-d_m*h[i,n_]+om(i,m_,n_)-om(i,n_,m_))
        vtr=np.array([sum(Sx[m_,s_,m_] for m_ in I4) for s_ in I4])
        # LC (torsion-free) connection of the shear would give S=0; report norms
        print('   metric: |shear h_ab| = %.4f, trace h = %.2e, |h_0a|+|h_a0| = %.2e'%(np.linalg.norm(shear),tr,np.abs(h[0,1:]).sum()+np.abs(h[1:,0]).sum()))
        print('   torsion: |S| = %.4f, |vector trace| = %.2e'%(np.linalg.norm(Sx),np.linalg.norm(vtr)))
        print('   ratio |S|/(sigma |shear|) = %.4f'%(np.linalg.norm(Sx)/(s*np.linalg.norm(shear)+1e-300)))
for (G1,G3,lab) in [(sp.Rational(7,3),sp.Rational(-1,2),'inside the window, g1=7/3 g3=-1/2'),(sp.Rational(7,3),sp.Rational(5,7),'sample couplings g1=7/3 g3=5/7')]:
    analyse(G1,G3,lab)
