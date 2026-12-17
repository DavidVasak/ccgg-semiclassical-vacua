# === CCGG semiclassical vacua, draft V12 ===
# bh/branch.py
# Schwarzschild-de Sitter reference and bifurcation vector
# Paper:  Sec. 5.5, App. F
# Method: sds(lam); SVD of the matching Jacobian. Output: bif.pkl.
# Run:    python3 branch.py   (from code/bh/)
# ============================================================
import sys, pickle, time; sys.path.insert(0,'../bh')
from contL import *
from scipy.optimize import least_squares
rh,rm=0.3,1.0
ROWS=[0,1,3,4,6,7,8,9]; COLS=[1,2,3,4,5,6,7,8]
def sds(lam):
    LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
    u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]])
    return u0,dh,dc
def jac(sh,u):
    J=np.zeros((10,9))
    for j in range(9):
        du=np.zeros(9); du[j]=1e-4*max(1,abs(u[j])); J[:,j]=(sh.residual(u+du)-sh.residual(u-du))/(2*du[j])
    return J
def det(lam):
    u0,dh,dc=sds(lam); sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); J=jac(sh,u0)
    return np.linalg.det(J[np.ix_(ROWS,COLS)]),J,u0,dh,dc
if __name__=='__main__':
    a,b=0.25,0.26; da=det(a)[0]
    for it in range(4):
        m=(a+b)/2; dm=det(m)[0]
        if np.sign(dm)==np.sign(da): a,da=m,dm
        else: b=m
        print('bracket [%.5f, %.5f]'%(a,b),flush=True)
    lam_s=(a+b)/2; d_,J,u0,dh,dc=det(lam_s)
    Js=J[np.ix_(ROWS,COLS)]; U,S,Vt=np.linalg.svd(Js); v=np.zeros(9); v[COLS]=Vt[-1]
    print('lambda* = %.5f, smallest sv %.2e, next %.2e'%(lam_s,S[-1],S[-2]))
    print('zero mode (sigma1,a1_1,a2_1,Q1 | rc | h1,a2_1,a1_1,P0):',np.round(v,4))
    pickle.dump({'lam_s':lam_s,'v':v,'u0':u0,'dh':dh,'dc':dc},open('bif.pkl','wb'))
