# === CCGG semiclassical vacua, draft V12 ===
# review/kin_eff.py
# Effective kinetic matrix after eliminating auxiliary components
# Paper:  Sec. 4.4 (A has negative eigenvalues on every state)
# Method: Eliminates velocity-free components per decoupled block and counts the signature of the remaining
#         kinetic matrix.
# Run:    python3 kin_eff.py   (from code/review/)
# ============================================================
# signature of the effective kinetic matrix after eliminating the auxiliary (velocity-free) components, per decoupled block
import sympy as sp, numpy as np, pickle, sys, collections
A,B,C,lin=pickle.load(open('ds_quad.pkl','rb'))
H,cc,g1,c1,c3,lam=sp.symbols('H cc g1 c1 c3 lambda')
n=A.shape[0]; basis=[]
for a_ in range(1,4):
    for b_ in range(a_,4):
        v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=np.array(basis,dtype=float).T
def sig(vals,label):
    An,Bn,Cn=[np.array(sp.Matrix(X.subs(vals)).evalf(25).tolist(),dtype=float) for X in (A,B,C)]
    AT,BT,CT=T.T@An@T,T.T@Bn@T,T.T@(Cn+Cn.T)/2@T
    m=AT.shape[0]
    # decoupled blocks from the full structure (A, B, C couplings)
    S=(np.abs(AT)+np.abs(BT)+np.abs(BT.T)+np.abs(CT))>1e-12
    par=list(range(m))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i in range(m):
        for j in range(m):
            if S[i,j]: par[f(i)]=f(j)
    blocks=collections.defaultdict(list)
    for i in range(m): blocks[f(i)].append(i)
    print('==',label); tot=[0,0]
    for bl in sorted(blocks.values(),key=len):
        bl=np.array(bl); a=AT[np.ix_(bl,bl)]; b=BT[np.ix_(bl,bl)]; c=CT[np.ix_(bl,bl)]
        d=np.where(np.abs(a).sum(1)>1e-12)[0]; x=np.where(np.abs(a).sum(1)<=1e-12)[0]
        if len(d)==0: continue
        Add=a[np.ix_(d,d)]
        if len(x):
            Bdx=b[np.ix_(d,x)]; Cxx=c[np.ix_(x,x)]
            U,s,Vt=np.linalg.svd(Cxx); r=int(sum(s>1e-10*max(s.max(),1e-30)))
            Cpinv=Vt[:r].T@np.diag(1/s[:r])@U[:,:r].T
            Aeff=Add-Bdx@Cpinv@Bdx.T
            N0=Vt[r:].T                                  # multipliers: constraints on the velocities
            if N0.shape[1]:
                K=(Bdx@N0).T; uu,ss,vv=np.linalg.svd(K); rk=int(sum(ss>1e-10*max(ss.max(),1e-30))); V=vv[rk:].T
            else: V=np.eye(len(d))
        else: Aeff=Add; V=np.eye(len(d))
        ev=np.linalg.eigvalsh(V.T@((Aeff+Aeff.T)/2)@V)
        sc=max(np.abs(ev).max(),1e-30); npos=int(sum(ev>1e-9*sc)); nneg=int(sum(ev<-1e-9*sc))
        tot[0]+=npos; tot[1]+=nneg
        print('  block of %2d components (%2d dynamical): kinetic signature +%d -%d'%(len(bl),len(d),npos,nneg))
    print('  total +%d -%d'%tuple(tot)); sys.stdout.flush()
G1=sp.Rational(7,3); G3=sp.Rational(5,7)
sig({H:0,cc:0,g1:1,c1:sp.Rational(3,2),c3:-2,lam:0},'modified theory, flat')
sig({H:0,cc:0,g1:G1,c1:G3/2,c3:0,lam:0},'CCGG flat')
for l in (sp.Rational(2,5),sp.Rational(1,2)):
    Hq=sp.sqrt(l/3); sig({H:sp.N(Hq,25),cc:sp.N(Hq,25),g1:G1,c1:G3/2,c3:0,lam:l},'CCGG de Sitter lambda=%s'%l)
for l in (sp.Integer(0),sp.Rational(7,20)):
    kap=(3*(4+G3)**2-64*G1*l)/(48*G1*G3); Hn=sp.sqrt(kap); Hw=-Hn/2+sp.sqrt(Hn**2/4+(4+G3)/(8*G1))
    sig({H:sp.N(Hn,25),cc:sp.N(Hw,25),g1:G1,c1:G3/2,c3:0,lam:l},'CCGG vacuum B lambda=%s'%l)
l0=sp.Rational(9,14); Hq=sp.sqrt(l0/3); sig({H:sp.N(Hq,25),cc:sp.N(Hq,25),g1:G1,c1:sp.Rational(3,2),c3:0,lam:l0},'q=0 state g3=3')
