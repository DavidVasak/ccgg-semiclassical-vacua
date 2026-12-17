# === CCGG semiclassical vacua, draft V12 ===
# bh/bhL.py
# Core module: residuals, series and frame conversion
# Paper:  Sec. 5.5, App. F
# Method: Lambdified residuals of ef_EL_lam.pkl; Series (Taylor coefficients on a circle by FFT); derivs
#         (least squares for the highest derivatives); conv_out_to_in (frame conversion of App. G); vacB
#         (vacuum B).
# Run:    python3 bhL.py   (from code/bh/)
# ============================================================
import sympy as sp, pickle, numpy as np, mpmath as mp
from scipy.integrate import solve_ivp
r=sp.Symbol('r'); LS=sp.Symbol('lam')
D=pickle.load(open('../bh/ef_EL_lam.pkl','rb')); EL=D['EL']
E00,E01,E10,E11,rho=[sp.Function(n)(r) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[sp.Function(n)(r) for n in ('a1','a2','P','Q')]
h,sg=sp.Function('h')(r),sp.Function('sigma')(r)
# Horizon-regular gauge of Sec. 5.5: ds^2 = h dv^2 - 2 sigma dv dr - r^2 dOmega^2, eq. (EFframe).
gauge={E00:(1+h)/2,E01:-sg,E10:(h-1)/2,E11:-sg,rho:r}
funcs=[h,sg,a1,a2,P,Q]
Y=sp.symbols('y0:6'); Y1=sp.symbols('yp0:6'); Y2=sp.symbols('ypp0:6')
def _prep(ex):
    ex=ex.subs(gauge).doit()
    ex=ex.subs({sp.Derivative(f,(r,2)):s for f,s in zip(funcs,Y2)}).subs({sp.Derivative(f,r):s for f,s in zip(funcs,Y1)}).subs({f:s for f,s in zip(funcs,Y)})
    return ex
names=('E00','E01','E10','E11','rho','a1','a2','P','Q')
# Nine residuals (one per reduced field equation) as numerical functions of r, y, y', y'' and lambda.
_RES=sp.lambdify([r,Y,Y1,Y2,LS],[_prep(EL[k]) for k in names],'numpy',cse=True)
LAM=[0.0]
def RES(rr,y,yp,ypp): return _RES(rr,y,yp,ypp,LAM[0])
G1,G3=7/3,5/7
lam_c=3*(4+G3)/(16*G1)
# Vacuum B: H^2 = kappa (eq. kappa) and H_omega from eq. (Hc); beta = H_omega - H.
def vacB(lam):
    kap=(3*(4+G3)**2-64*G1*lam)/(48*G1*G3); H=np.sqrt(kap); Hw=-H/2+np.sqrt(H**2/4+(4+G3)/(8*G1)); return H,Hw,Hw-H
# h, a1, P, Q are second order; sigma and a2 enter with first derivatives only (constraint-like).
DYN=[0,2,4,5,7,8]; UNK=[('pp',0),('p',1),('pp',2),('p',3),('pp',4),('pp',5)]
# Right-hand side of the first-order radial system: the nine equations are linear in the six highest
# derivatives; they are solved by least squares, and the residual of this solve measures the consistency of all
# nine (lsqres.py).
def derivs(x,X):
    h_,hp,s,A1,A1p,A2,P_,Pp,Q_,Qp=X; y=[h_,s,A1,A2,P_,Q_]; yp=[hp,0.0,A1p,0.0,Pp,Qp]; ypp=[0.0]*6
    def ev(z):
        yp2=list(yp); ypp2=list(ypp)
        for (kind,i),zz in zip(UNK,z):
            if kind=='pp': ypp2[i]=zz
            else: yp2[i]=zz
        return np.array(RES(x,y,yp2,ypp2),dtype=float)
    b=ev(np.zeros(6)); A=np.zeros((9,6))
    for j in range(6):
        e=np.zeros(6); e[j]=1.0; A[:,j]=ev(e)-b
    z=np.linalg.lstsq(A,-b,rcond=None)[0]
    return np.array([hp,z[0],z[1],A1p,z[2],z[3],Pp,z[4],Qp,z[5]])
# Taylor coefficients of the residuals of a truncated power series around r0: evaluate on K points of the circle
# |r - r0| = rho and take the FFT (exact for polynomials of degree < K).
def residual_coeffs(d,r0,rho_,M=None,K=None):
    N=d.shape[1]-1; M=M if M is not None else N-1; K=K or 4*(N+1)
    w=np.exp(2j*np.pi*np.arange(K)/K); rr=r0+rho_*w
    n=np.arange(N+1); pw=w[None,:]**n[:,None]
    y=d@pw; yp=(d[:,1:]*n[1:])@pw[:-1]/rho_; ypp=(d[:,2:]*(n[2:]*(n[2:]-1)))@pw[:-2]/rho_**2
    R=np.array(RES(rr,list(y),list(yp),list(ypp)),dtype=complex)
    return (np.fft.fft(R,axis=1)/K)[:,:M]
# Power-series solution at a horizon (regular singular point): Newton with line search on the scaled
# coefficients d_n = c_n rho^n, some of them fixed (the free data of the horizon, Sec. 5.5 parameter count).
class Series:
    def __init__(s,r0,rho_,N): s.r0,s.rho,s.N=r0,rho_,N
    def F(s,d): R=residual_coeffs(d,s.r0,s.rho); return np.concatenate([R.real.ravel(),R.imag.ravel()])
    def solve(s,d0,fixed,iters=40,tol=1e-11):
        d=np.array(d0,dtype=float)
        free=[(f,n) for f in range(6) for n in range(s.N+1) if (f,n) not in fixed]
        for it in range(iters):
            R=s.F(d)
            if np.abs(R).max()<tol: break
            J=np.zeros((len(R),len(free)))
            for j,(f,n) in enumerate(free):
                dd=d.copy(); ep=1e-7*max(1,abs(d[f,n])); dd[f,n]+=ep; J[:,j]=(s.F(dd)-R)/ep
            step=np.linalg.lstsq(J,-R,rcond=1e-13)[0]; lamb=1.0
            for _ in range(25):
                dn=d.copy()
                for (f,n),st in zip(free,step): dn[f,n]+=lamb*st
                if np.abs(s.F(dn)).max()<np.abs(R).max(): break
                lamb/=2
            d=dn
        return d,np.abs(s.F(d)).max()
def series_state(ser,d,x):
    w=(x-ser.r0)/ser.rho; n=np.arange(d.shape[1])
    y=d@(w**n); yp=(d[:,1:]*n[1:])@(w**(n[1:]-1))/ser.rho
    return np.array([y[0],yp[0],y[1],y[2],yp[2],y[3],y[4],yp[4],y[5],yp[5]])
# Frame conversion of App. G: data computed in the outgoing frame (sigma < 0) near r_c are converted to the
# ingoing frame by a local boost with rapidity ln h; P and Q mix with cosh and sinh, a2 picks up the boost
# gradient.
def conv_out_to_in(X):
    h_,hp,s,A1,A1p,A2,P_,Pp,Q_,Qp=X; S=-s
    ch,sh=(h_+1/h_)/2,(h_-1/h_)/2
    Pi=P_*ch+Q_*sh; Qi=-P_*sh-Q_*ch; dch,dsh=sh*hp/h_,ch*hp/h_
    return np.array([h_,hp,S,-A1,-A1p,(2*A1*S-A2*h_-hp)/h_,Pi,Pp*ch+Qp*sh+P_*dch+Q_*dsh,Qi,-Pp*sh-Qp*ch-P_*dsh-Q_*dch])
# guesses: SdS with K=H^2 plus B torsion (exact SdS if beta=0, exact B if M=0)
_G=pickle.load(open('../bh/guess.pkl','rb')); _Hs,_bs,_Ms=sp.symbols('H_s beta_s M_s')
_gf={w:{k:sp.lambdify((r,_Hs,_bs,_Ms),v,'mpmath') for k,v in _G[w].items()} for w in ('in','out')}
_hf=sp.lambdify((r,_Hs,_bs,_Ms),_G['h'],'mpmath')
# Taylor data of the initial guess (Schwarzschild-de Sitter metric plus torsion of B) at x0.
def guess_taylor(which,x0,rho_,N,H,beta,M):
    sgn=1 if which=='in' else -1; g=_gf[which]
    fs=[lambda x:_hf(x,H,beta,M),lambda x:sgn+0*x,lambda x:g['a1'](x,H,beta,M),lambda x:g['a2'](x,H,beta,M),lambda x:g['P'](x,H,beta,M),lambda x:g['Q'](x,H,beta,M)]
    return np.array([[float(c)*rho_**k for k,c in enumerate(mp.taylor(f,x0,N))] for f in fs])
