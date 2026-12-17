# === CCGG semiclassical vacua, draft V12 ===
# mod/shoot2.py
# Shooting from a regular centre
# Paper:  Sec. 7.4
# Method: Final shooting code used for the scan.
# Run:    python3 shoot2.py   (from code/mod/)
# ============================================================
import numpy as np, dill, sys, time
from scipy.integrate import solve_ivp
import os
fA,fb,fc=dill.load(open(os.environ.get('ODEFUN','odefun_1_3_-2.pkl'),'rb'))
fs1,sA,sb=dill.load(open('series_fun.pkl','rb'))
def coeffs(k0,q0):
    f1,h1=fs1(k0,q0)
    x=np.linalg.solve(np.array(sA(k0,q0,f1,h1),dtype=float),np.array(sb(k0,q0,f1,h1),dtype=float).flatten())
    h2,q1,f2,k1=x
    return f1,h1,f2,h2,k1,q1
def init(k0,q0,r0):
    f1,h1,f2,h2,k1,q1=coeffs(k0,q0)
    F=1+f1*r0**2+f2*r0**4; Fp=2*f1*r0+4*f2*r0**3; Fpp=2*f1+12*f2*r0**2
    G=1+h1*r0**2+h2*r0**4; Gp=2*h1*r0+4*h2*r0**3
    K=k0+k1*r0**2; Kp=2*k1*r0; Q=q0+q1*r0**2; Qp=2*q1*r0
    w1=Fp/G+F*r0*K
    w1p=Fpp/G-Fp*Gp/G**2+Fp*r0*K+F*K+F*r0*Kp
    w5=1/G-r0**2*Q
    w5p=-Gp/G**2-2*r0*Q-r0**2*Qp
    return np.array([F,Fp,w1,w1p,w5,w5p,G],dtype=float)
def rhs(rr,y):
    A=np.array(fA(rr,*y),dtype=float); b=np.array(fb(rr,*y),dtype=float).flatten()
    u=np.linalg.solve(A,b)
    return [y[1],u[0],y[3],u[1],y[5],u[2],u[3]]
def torsion(rr,y):
    F,Fp,w1,w1p,w5,w5p,G=y
    return (w1-Fp/G), (w5-1/G)/rr      # deviations of the connection from Levi-Civita (frame-like)
def run(k0,q0,R=25.0,r0=1e-2,cap=5.0):
    y0=init(k0,q0,r0)
    def blow(rr,y):
        a,b=torsion(rr,y); return cap-max(abs(a),abs(b))
    blow.terminal=True
    def degen(rr,y): return y[6]-0.05
    degen.terminal=True
    return solve_ivp(rhs,[r0,R],y0,method='LSODA',rtol=1e-10,atol=1e-12,events=[blow,degen],max_step=0.02)
if __name__=='__main__':
    T0=time.time()
    for k0,q0 in ((0.0,0.0),(1e-3,0.0),(0.0,1e-3),(0.05,0.02)):
        s=run(k0,q0)
        y=s.y[:,-1]; a,b=torsion(s.t[-1],y)
        print('k0=%g q0=%g  reached r=%.3f  F=%.5g G=%.5g  T1=%.3g T5=%.3g  constraint=%.1e  (%.1fs)'%(k0,q0,s.t[-1],y[0],y[6],a,b,fc(s.t[-1],*y),time.time()-T0),flush=True)
