# === CCGG semiclassical vacua, draft V12 ===
# mod/shoot.py
# Shooting from a regular centre (first version)
# Paper:  Sec. 7.4
# Method: Integrates from the series start for given (k0, q0).
# Run:    python3 shoot.py   (from code/mod/)
# ============================================================
import sympy as sp, pickle, numpy as np, sys
from scipy.integrate import solve_ivp
from ode import build, g1,c1,c2,c3,Mp,lam
r=sp.Symbol('r')
cpl={g1:1,c1:sp.Rational(3,2),c2:0,c3:-2,Mp:1,lam:0}
fA,fb,fc=build(cpl)
eqs=pickle.load(open('centre_series.pkl','rb'))
f=sp.symbols('f1:5'); h=sp.symbols('h1:5'); k=sp.symbols('k0:4'); q=sp.symbols('q0:4')
K0,Q0=sp.symbols('K0 Q0')
# symbolic order-by-order solution in terms of k0,q0
s1=sp.solve([eqs['F'].coeff(r,2),eqs['G'].coeff(r,2)],[f[0],h[0]],dict=True)[0]
o2=[eqs[nm].coeff(r,p).subs(s1) for nm,p in (('w5',2),('w1',3),('F',4),('G',4))]
s2=sp.solve(o2,[h[1],q[1],f[1],k[1]],dict=True)
print('next order solvable:',len(s2))
s2=s2[0]
sol={**s1,**{kk:v for kk,v in s2.items()}}
fsol=sp.lambdify([k[0],q[0]],[sol[f[0]],sol[h[0]],sol[f[1]],sol[h[1]],sol[k[1]],sol[q[1]]],'numpy')
def init(k0,q0,r0):
    f1,h1,f2,h2,k1,q1=fsol(k0,q0)
    F=1+f1*r0**2+f2*r0**4; Fp=2*f1*r0+4*f2*r0**3
    G=1+h1*r0**2+h2*r0**4; Gp=2*h1*r0+4*h2*r0**3
    K=k0+k1*r0**2; Kp=2*k1*r0; Q=q0+q1*r0**2; Qp=2*q1*r0
    Fpp=2*f1+12*f2*r0**2
    w1=Fp/G+F*r0*K
    w1p=Fpp/G-Fp*Gp/G**2+Fp*r0*K+F*K+F*r0*Kp
    w5=1/G-r0**2*Q
    w5p=-Gp/G**2-2*r0*Q-r0**2*Qp
    return np.array([F,Fp,w1,w1p,w5,w5p,G],dtype=float)
def rhs(rr,y):
    A=np.array(fA(rr,*y),dtype=float); b=np.array(fb(rr,*y),dtype=float).flatten()
    u=np.linalg.solve(A,b)
    Fpp,w1pp,w5pp,Gp=u
    return [y[1],Fpp,y[3],w1pp,y[5],w5pp,Gp]
def run(k0,q0,R=30.0,r0=0.02):
    y0=init(k0,q0,r0)
    def blow(rr,y): return 50-max(abs(y[2]),abs(y[4]-1/max(y[6],1e-9)),abs(y[0]-1)*0.2)
    blow.terminal=True
    s=solve_ivp(rhs,[r0,R],y0,method='LSODA',rtol=1e-9,atol=1e-11,events=blow,dense_output=False,max_step=0.05)
    return s
if __name__=='__main__':
    for k0,q0 in ((0.0,0.0),(0.01,0.0),(0.0,0.01),(0.1,0.05)):
        s=run(k0,q0)
        y=s.y[:,-1]
        print(k0,q0,'reached r=%.2f'%s.t[-1],'F=%.4g G=%.4g w1=%.4g w5=%.4g con=%.2e'%(y[0],y[6],y[2],y[4],fc(s.t[-1],*y)))
