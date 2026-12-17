# === CCGG semiclassical vacua, draft V12 ===
# evol/bianchi_run.py
# Integrator for bianchi_EL.pkl
# Paper:  Sec. 4.2
# Method: Solves the Euler-Lagrange equations for the accelerations and integrates (solve_ivp).
# Run:    python3 bianchi_run.py   (from code/evol/)
# ============================================================
import sympy as sp, pickle, numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
EL=pickle.load(open('bianchi_EL.pkl','rb'))
t=sp.Symbol('t'); g1,c1,lam=sp.symbols('g1 c1 lam')
a,b,U,V=[sp.Function(s)(t) for s in ('a','b','U','V')]
F=[a,b,U,V]
s0=sp.symbols('q0:4'); s1=sp.symbols('qd0:4'); s2=sp.symbols('qdd0:4')
rep={}
for f,x in zip(F,s2): rep[sp.Derivative(f,(t,2))]=x
rep1={sp.Derivative(f,t):x for f,x in zip(F,s1)}; rep0={f:x for f,x in zip(F,s0)}
ex=[EL[k].subs(rep).subs(rep1).subs(rep0) for k in ('a','b','U','V')]
cons=EL['n'].subs(rep).subs(rep1).subs(rep0)
Mlin=sp.Matrix([[sp.diff(e_,x) for x in s2] for e_ in ex]); rest=sp.Matrix([e_.subs({x:0 for x in s2}) for e_ in ex])
fM=sp.lambdify([s0,s1,g1,c1,lam],Mlin,'numpy'); fr=sp.lambdify([s0,s1,g1,c1,lam],rest,'numpy'); fc=sp.lambdify([s0,s1,g1,c1,lam],cons,'numpy')
def run(G1,G3,LAM,q0,qd0,tmax,solve_idx=2):
    C1=G3/2
    # fix the velocity qd[solve_idx] by the constraint
    def cfun(x):
        qd=list(qd0); qd[solve_idx]=x; return fc(q0,qd,G1,C1,LAM)
    xs=np.linspace(-2,2,4001); vals=[cfun(x) for x in xs]
    roots=[brentq(cfun,xs[i],xs[i+1]) for i in range(len(xs)-1) if vals[i]*vals[i+1]<0]
    x0=min(roots,key=abs); qd=list(qd0); qd[solve_idx]=x0
    def rhs(tt,Y):
        q,qd=Y[:4],Y[4:]
        qdd=np.linalg.solve(np.array(fM(q,qd,G1,C1,LAM),dtype=float),-np.array(fr(q,qd,G1,C1,LAM),dtype=float).ravel())
        return np.concatenate([qd,qdd])
    ev=lambda tt,Y: min(Y[0],Y[1])-1e-6; ev.terminal=True
    ev2=lambda tt,Y: 1e150-np.abs(Y).max(); ev2.terminal=True
    sol=solve_ivp(rhs,[0,tmax],np.array(list(q0)+qd,dtype=float),method='DOP853',rtol=1e-10,atol=1e-13,dense_output=True,events=[ev,ev2])
    return sol,(lambda Y: fc(Y[:4],Y[4:],G1,C1,LAM))
if __name__=='__main__':
    # check: isotropic data at the sample couplings must reach vacuum B
    sol,cf=run(7/3,5/7,0,[1,1,1e-3,1e-3],[2.6e-3,2.6e-3,0,0],60)
    Y=sol.y[:,-1]; a_,b_,U_,V_=Y[:4]; ad,bd=Y[4],Y[5]
    print('isotropic check: H=%.5f Hw=%.5f (vacuum B: 0.912918, 0.222442)  status %d'%(ad/a_,U_/a_,sol.status))
