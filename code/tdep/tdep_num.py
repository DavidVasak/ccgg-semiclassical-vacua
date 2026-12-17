# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_num.py
# Numerics for radial perturbations
# Paper:  App. F
# Method: Coefficient functions, gauge mode, horizon series (regular_space, regular_pivot).
# Run:    python3 tdep_num.py   (from code/tdep/)
# ============================================================
# numerics for linear radial perturbations ~ exp(Omega v) of static backgrounds
import pickle, sympy as sp, numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
KEYS=['h','s','a1','a2','P','Q']
# Linear operator of the radial perturbations: coefficients of the perturbation and its first two derivatives in
# each of the nine linearised equations, lambdified as functions of r, Omega, lambda and the background.
def build(which):
    D=pickle.load(open('../tdep/tdep_%s.pkl'%which,'rb')); LIN,BG,B,Pt=D['LIN'],D['BG'],D['B'],D['Pt']
    r=sp.Symbol('r'); Om=sp.Symbol('Omega'); lam=sp.Symbol('lam')
    bsym={(k,n):sp.Symbol('b_%s_%d'%(k,n)) for k in KEYS for n in range(3)}
    psym={(k,n):sp.Symbol('p_%s_%d'%(k,n)) for k in KEYS for n in range(3)}
    rep={}
    for k in KEYS:
        for n in (2,1):
            rep[sp.Derivative(B[k],(r,n))]=bsym[(k,n)]; rep[sp.Derivative(Pt[k],(r,n))]=psym[(k,n)]
    order=list(LIN.keys())
    rep0={B[k]:bsym[(k,0)] for k in KEYS}; rep0.update({Pt[k]:psym[(k,0)] for k in KEYS})
    def conv(ex): return ex.subs(rep).subs(rep0)
    Lc=[conv(LIN[nm]) for nm in order]; Bc=[conv(BG[nm]) for nm in order]
    plist=[psym[(k,n)] for k in KEYS for n in range(3)]
    coef=[[sp.diff(L,p) for p in plist] for L in Lc]
    args=[r,Om,lam]+[bsym[(k,n)] for k in KEYS for n in range(3)]
    Cf=sp.lambdify(args,coef,'numpy'); Bf=sp.lambdify(args[:1]+args[2:],Bc,'numpy')
    return Cf,Bf,order
# index helpers: plist order is (k, n) for k in KEYS, n=0,1,2  -> idx = 3*ik + n
def idx(k,n): return 3*KEYS.index(k)+n
# Highest derivatives solved for, and the ten-component state of the first-order system.
HIGH=[('h',2),('s',1),('a1',2),('a2',1),('P',2),('Q',2)]          # highest derivatives
STATE=[('h',0),('h',1),('s',0),('a1',0),('a1',1),('a2',0),('P',0),('P',1),('Q',0),('Q',1)]
def Cmat(Cf,x,Om,lam,bvals):
    C=np.array(Cf(x,Om,lam,*bvals),dtype=complex if np.iscomplexobj(x) else float)
    return C
def rhs_lin(Cf,x,Om,lam,bvals,y):
    C=np.array(Cf(x,Om,lam,*bvals),dtype=float)
    A=C[:,[idx(k,n) for k,n in HIGH]]; Bm=C[:,[idx(k,n) for k,n in STATE]]
    z=np.linalg.lstsq(A,-Bm@y,rcond=None)[0]
    d={}; 
    for (k,n),val in zip(STATE,y): d[(k,n)]=val
    for (k,n),val in zip(HIGH,z): d[(k,n)]=val
    return np.array([d[('h',1)],d[('h',2)],d[('s',1)],d[('a1',1)],d[('a1',2)],d[('a2',1)],d[('P',1)],d[('P',2)],d[('Q',1)],d[('Q',2)]])
# Schwarzschild(-de Sitter) background, analytic (complex-safe); returns b_{k,n} list in KEYS x n order
# Analytic Schwarzschild-de Sitter background in the gauge of Sec. 5.5 (complex r allowed).
def bg_sds(x,rh,lam=0.0):
    M=rh*(1-lam*rh**2/3)/2
    h=1-2*M/x-lam*x**2/3; h1=2*M/x**2-2*lam*x/3; h2=-4*M/x**3-2*lam/3; h3=12*M/x**4
    z=0*x
    vals={'h':(h,h1,h2),'s':(1+z,z,z),'a1':(-h1/2,-h2/2,-h3/2),'a2':(z,z,z),'P':((h-1)/2,h1/2,h2/2),'Q':((-h-1)/2,-h1/2,-h2/2)}
    return [vals[k][n] for k in KEYS for n in range(3)]
# ---- regular solutions at the horizon (Frobenius via FFT on a circle) ----
# Regular solutions at the horizon: expand each perturbation in powers of (r - r_h), evaluate the residuals on a
# circle around r_h, FFT to Taylor coefficients, null space of the coefficient matrix = regular solutions.
def horizon_basis(Cf,rh,Om,lam,bgfun,N=12,rho_f=0.4,start=0.2,tol=1e-8):
    rho=rho_f*rh; K=4*(N+1); th=2*np.pi*np.arange(K)/K; w=np.exp(1j*th); xs=rh+rho*w
    bv=bgfun(xs)                       # list of arrays (complex)
    C=np.array([[np.array(Cf(x,Om,lam,*[b[j] for b in bv]),dtype=complex) for j,x in enumerate(xs)]][0])  # K x 9 x 18
    nc=6*(N+1); Mrows=[]
    for kk,k in enumerate(KEYS):
        for n in range(N+1):
            # perturbation f_k = (x-rh)^n / rho^n * 1  -> values and derivatives at circle points
            u=w**n; up=n*w**(n-1)/rho if n>=1 else 0*w; upp=n*(n-1)*w**(n-2)/rho**2 if n>=2 else 0*w
            vals=np.zeros((K,18),dtype=complex); vals[:,idx(k,0)]=u; vals[:,idx(k,1)]=up; vals[:,idx(k,2)]=upp
            res=np.einsum('kel,kl->ke',C,vals)          # K x 9 residuals
            tc=np.fft.fft(res,axis=0)/K                  # Taylor coefficients (scaled) of each equation
            Mrows.append(tc[:N,:].ravel())
    Mmat=np.array(Mrows).T                                # (N*9) x nc
    Mr=np.vstack([Mmat.real,Mmat.imag])
    U,S,Vt=np.linalg.svd(Mr); null=Vt[np.sum(S>tol*S[0]):]
    # states at r0 = rh + start*rho and sigma(r_h)
    t=start
    Y=[]; sig0=[]
    for c in null:
        cc=c.reshape(6,N+1); y=np.zeros(10)
        f0=[sum(cc[i,n]*t**n for n in range(N+1)) for i in range(6)]
        f1=[sum(cc[i,n]*n*t**(n-1) for n in range(1,N+1))/rho for i in range(6)]
        y=np.array([f0[0],f1[0],f0[1],f0[2],f1[2],f0[3],f0[4],f1[4],f0[5],f1[5]])
        Y.append(y); sig0.append(cc[1,0])
    Y=np.array(Y).T; sig0=np.array(sig0)
    U2,S2,V2=np.linalg.svd(Y,full_matrices=False)
    k=np.sum(S2>1e-6*S2[0])
    return Y,sig0,S2,k,null,S
# Growing exponents of the first-order system at large r (Yukawa modes that must be absent).
def growing(Cf,x,Om,lam,bvals,ng=None,thr=0.05):
    A=np.zeros((10,10))
    for j in range(10):
        e=np.zeros(10); e[j]=1.0; A[:,j]=rhs_lin(Cf,x,Om,lam,bvals,e)
    ev,V=np.linalg.eig(A); Wl=np.linalg.inv(V); o=np.argsort(-ev.real)
    g=[i for i in o if ev[i].real>thr] if ng is None else list(o[:ng])
    return ev[o],np.real(Wl[g]),ev[g]
def regular_space(Cf,rh,Om,lam,bgfun,kreg,N=20,rho_f=0.4,start=0.2):
    rho=rho_f*rh; K=4*(N+1); th=2*np.pi*np.arange(K)/K; w=np.exp(1j*th); xs=rh+rho*w
    bv=bgfun(xs); C=np.array([np.array(Cf(x,Om,lam,*[b[j] for b in bv]),dtype=complex) for j,x in enumerate(xs)])
    Mrows=[]
    for kk,k in enumerate(KEYS):
        for n in range(N+1):
            u=w**n; up=n*w**(n-1)/rho if n>=1 else 0*w; upp=n*(n-1)*w**(n-2)/rho**2 if n>=2 else 0*w
            vals=np.zeros((K,18),dtype=complex); vals[:,idx(k,0)]=u; vals[:,idx(k,1)]=up; vals[:,idx(k,2)]=upp
            tc=np.fft.fft(np.einsum('kel,kl->ke',C,vals),axis=0)/K; Mrows.append(tc[:N,:].ravel())
    Mmat=np.array(Mrows).T; Mr=np.vstack([Mmat.real,Mmat.imag]); U,S,Vt=np.linalg.svd(Mr)
    null=Vt[-kreg:]; t=start; Y=[]
    for c in null:
        cc=c.reshape(6,N+1); f0=[sum(cc[i,n]*t**n for n in range(N+1)) for i in range(6)]
        f1=[sum(cc[i,n]*n*t**(n-1) for n in range(1,N+1))/rho for i in range(6)]
        Y.append(np.array([f0[0],f1[0],f0[1],f0[2],f1[2],f0[3],f0[4],f1[4],f0[5],f1[5]]))
    return np.array(Y).T, S[-kreg-1:]/S[0], rh+t*rho
# The residual gauge mode (time reparametrisation v -> v + eps exp(Omega v)), to be projected out.
def gauge_state(x,Om,bvals):
    b=np.array(bvals,dtype=float).reshape(6,3)
    # (h,h',s,a1,a1',a2,P,P',Q,Q') of dh=-2h0, ds=-s0, da1=-a10+Om, dP=Q0, dQ=P0
    return np.array([-2*b[0,0],-2*b[0,1],-b[1,0],-b[2,0]+Om,-b[2,1],0.0,b[5,0],b[5,1],b[4,0],b[4,1]])
# Smooth basis of regular solutions: fix pivot coefficients (a1_1, a2_1, Q_1) and sigma_0 = 0, solve for the
# rest; gives a determinant that is analytic in Omega (App. G).
def regular_pivot(Cf,rh,Om,lam,bgfun,pivots=(('a1',1),('a2',1),('Q',1)),zero=(('s',0),),N=20,rho_f=0.4,start=0.2):
    rho=rho_f*rh; K=4*(N+1); th=2*np.pi*np.arange(K)/K; w=np.exp(1j*th); xs=rh+rho*w
    bv=bgfun(xs); C=np.array([np.array(Cf(x,Om,lam,*[b[j] for b in bv]),dtype=complex) for j,x in enumerate(xs)])
    cols=[]; labels=[]
    for k in KEYS:
        for n in range(N+1):
            u=w**n; up=n*w**(n-1)/rho if n>=1 else 0*w; upp=n*(n-1)*w**(n-2)/rho**2 if n>=2 else 0*w
            vals=np.zeros((K,18),dtype=complex); vals[:,idx(k,0)]=u; vals[:,idx(k,1)]=up; vals[:,idx(k,2)]=upp
            tc=np.fft.fft(np.einsum('kel,kl->ke',C,vals),axis=0)/K; cols.append(tc[:N,:].ravel()); labels.append((k,n))
    Mmat=np.array(cols).T; Mr=np.vstack([Mmat.real,Mmat.imag])
    fixed=[labels.index(p) for p in pivots]+[labels.index(z) for z in zero]
    free=[i for i in range(len(labels)) if i not in fixed]
    t=start; Y=[]; res=[]
    for j in range(len(pivots)):
        c=np.zeros(len(labels)); c[fixed[j]]=1.0
        sol=np.linalg.lstsq(Mr[:,free],-Mr[:,fixed]@c[fixed],rcond=None)[0]; c[free]=sol
        res.append(np.linalg.norm(Mr@c)/np.linalg.norm(c))
        cc=c.reshape(6,N+1); f0=[sum(cc[i,n]*t**n for n in range(N+1)) for i in range(6)]
        f1=[sum(cc[i,n]*n*t**(n-1) for n in range(1,N+1))/rho for i in range(6)]
        Y.append(np.array([f0[0],f1[0],f0[1],f0[2],f1[2],f0[3],f0[4],f1[4],f0[5],f1[5]]))
    return np.array(Y).T, np.array(res), rh+t*rho
