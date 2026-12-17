# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_cx.py
# Smooth determinant (complex Omega)
# Paper:  App. F
# Method: Analytic basis and projections; Muller root finding; pivot_c, det_c, RHO_F.
# Run:    python3 tdep_cx.py   (from code/tdep/)
# ============================================================
# complex-Omega version: analytic basis and projections, Muller root finding
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
import tdep_det
Cf=tdep_det.Cf
def rhs_c(x,Om,lam,bvals,y):
    C=np.array(Cf(x,Om,lam,*bvals),dtype=complex)
    A=C[:,[idx(k,n) for k,n in HIGH]]; Bm=C[:,[idx(k,n) for k,n in STATE]]
    z=np.linalg.lstsq(A,-Bm@y,rcond=None)[0]
    d=dict(zip(STATE,y)); d.update(dict(zip(HIGH,z)))
    return np.array([d[('h',1)],d[('h',2)],d[('s',1)],d[('a1',1)],d[('a1',2)],d[('a2',1)],d[('P',1)],d[('P',2)],d[('Q',1)],d[('Q',2)]])
RHO_F=[0.4]
def pivot_c(rh,Om,lam,bgf,pivots=(('a1',1),('a2',1),('Q',1)),zero=(('s',0),),N=20,start=0.2):
    rho=RHO_F[0]*rh; K=4*(N+1); th=2*np.pi*np.arange(K)/K; w=np.exp(1j*th); xs=rh+rho*w; bv=bgf(xs)
    C=np.array([np.array(Cf(x,Om,lam,*[b[j] for b in bv]),dtype=complex) for j,x in enumerate(xs)])
    cols=[]; labels=[]
    for k in KEYS:
        for n in range(N+1):
            u=w**n; up=n*w**(n-1)/rho if n>=1 else 0*w; upp=n*(n-1)*w**(n-2)/rho**2 if n>=2 else 0*w
            vals=np.zeros((K,18),dtype=complex); vals[:,idx(k,0)]=u; vals[:,idx(k,1)]=up; vals[:,idx(k,2)]=upp
            tc=np.fft.fft(np.einsum('kel,kl->ke',C,vals),axis=0)/K; cols.append(tc[:N,:].ravel()); labels.append((k,n))
    Mm=np.array(cols).T; fixed=[labels.index(p) for p in pivots]+[labels.index(z) for z in zero]
    free=[i for i in range(len(labels)) if i not in fixed]; Y=[]
    for j in range(len(pivots)):
        c=np.zeros(len(labels),dtype=complex); c[fixed[j]]=1.0
        c[free]=np.linalg.lstsq(Mm[:,free],-Mm[:,fixed]@c[fixed],rcond=None)[0]
        cc=c.reshape(6,N+1); t=start
        f0=[sum(cc[i,n]*t**n for n in range(N+1)) for i in range(6)]; f1=[sum(cc[i,n]*n*t**(n-1) for n in range(1,N+1))/rho for i in range(6)]
        Y.append(np.array([f0[0],f1[0],f0[1],f0[2],f1[2],f0[3],f0[4],f1[4],f0[5],f1[5]]))
    return np.array(Y).T, rh+start*rho
REFC={}
def det_c(rh,Om,L=30.0,lam=0.0,key='fam'):
    bgf=lambda x: bg_sds(x,rh,lam); Bp,r0=pivot_c(rh,Om,lam,bgf); R=rh+L
    f=lambda x,y: np.column_stack([rhs_c(x,Om,lam,bgf(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel()
    sol=solve_ivp(f,[r0,R],Bp.ravel().astype(complex),method='DOP853',rtol=1e-10,atol=1e-14)
    YR=sol.y[:,-1].reshape(10,3)
    A=np.zeros((10,10),dtype=complex)
    for j in range(10):
        e=np.zeros(10,dtype=complex); e[j]=1.0; A[:,j]=rhs_c(R,Om,lam,bgf(R),e)
    ev,V=np.linalg.eig(A); Wl=np.linalg.inv(V); o=np.argsort(-ev.real)[:3]
    # analytic normalisation: order growing modes by real part, normalise each row by a fixed component
    o=sorted(o,key=lambda i:-ev[i].real); W=Wl[o]
    if key not in REFC: REFC[key]=[int(np.argmax(np.abs(W[i]))) for i in range(3)]
    W=np.array([W[i]/W[i][REFC[key][i]] for i in range(3)])
    return np.linalg.det(W@YR)*np.exp(-np.sum(ev[o])*(R-r0))
def muller(f,x0,x1,x2,tol=1e-9,maxit=40):
    f0,f1,f2=f(x0),f(x1),f(x2)
    for it in range(maxit):
        h1=x1-x0; h2=x2-x1; d1=(f1-f0)/h1; d2=(f2-f1)/h2; a=(d2-d1)/(h2+h1); b=a*h2+d2; c=f2
        disc=np.sqrt(b*b-4*a*c); den=b+disc if abs(b+disc)>abs(b-disc) else b-disc
        dx=-2*c/den; x3=x2+dx
        x0,x1,x2=x1,x2,x3; f0,f1,f2=f1,f2,f(x3)
        if abs(dx)<tol*max(1,abs(x3)): break
    return x2,abs(f2)
if __name__=='__main__':
    # sanity: real roots reproduced?
    for rh,Om0 in ((0.7,0.04251),(1.2,0.2682)):
        g=lambda Om: det_c(rh,Om,key='s%.1f'%rh)
        root,res=muller(g,Om0*0.97,Om0*1.02,Om0*1.0+0.001j)
        print('r_h=%.1f: Muller from real root %.5f -> %s (|det| %.1e)'%(rh,Om0,np.round(root,6),res),flush=True)
