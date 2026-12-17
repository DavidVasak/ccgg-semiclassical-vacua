# === CCGG semiclassical vacua, draft V12 ===
# mod/scan.py
# Scan of regular-centre data (k0, q0)
# Paper:  Sec. 7.4 (no asymptotically flat regular solution, 31 x 31 grid)
# Method: Shoots on a grid, classifies the outcome by the growing amplitudes. Output: scan_<part>.pkl.
# Run:    python3 scan.py part k0min k0max q0min q0max   (from code/mod/)
# ============================================================
import numpy as np, sys, time, pickle
from shoot2 import init, rhs, torsion, fA
import time as _time
class Budget(Exception): pass
from scipy.integrate import solve_ivp
def jac(rr,y):
    J=np.zeros((7,7)); h=1e-7
    for j in range(7):
        yp=y.copy(); yp[j]+=h; ym=y.copy(); ym[j]-=h
        J[:,j]=(np.array(rhs(rr,yp))-np.array(rhs(rr,ym)))/(2*h)
    return J
def growing_amps(rr,y):
    flat=np.array([y[0],0,0,0,1,0,1.0])
    J=jac(rr,flat)
    w,vl=np.linalg.eig(J.T)       # left eigenvectors
    idx=[i for i in np.argsort(-w.real) if w[i].real>0.2][:2]
    d=y-flat
    return [float(np.real(vl[:,i]@d)) for i in idx],[float(w[i].real) for i in idx]
def shoot(k0,q0,R=14.0,cap=0.3,budget=4.0):
    y0=init(k0,q0,1e-2)
    t0=_time.time()
    def f(rr,y):
        if _time.time()-t0>budget: raise Budget()
        return rhs(rr,y)
    def evd(rr,y): return np.linalg.det(np.array(fA(rr,*y),dtype=float))
    evd.terminal=True
    def evg(rr,y): return 50.0-y[6]
    evg.terminal=True
    def ev(rr,y):
        a,b=torsion(rr,y); return cap-max(abs(a),abs(b),abs(y[1])*rr)
    ev.terminal=True
    # only trigger the cap beyond the core
    def evc(rr,y): return ev(rr,y) if rr>6 else 1.0
    evc.terminal=True
    try:
        s=solve_ivp(f,[1e-2,R],y0,method='DOP853',rtol=1e-9,atol=1e-12,max_step=0.05,events=[evc,evd,evg])
    except Exception as e:
        return ('fail',str(type(e).__name__))
    if s.status==-1: return ('fail',s.message)
    if len(s.t_events[1])>0: return ('singular',float(s.t_events[1][0]))
    if len(s.t_events[2])>0: return ('closes',float(s.t_events[2][0]))
    y=s.y[:,-1]; rr=s.t[-1]
    if not np.all(np.isfinite(y)) or y[6]<=0: return ('fail','nonfinite')
    amps,rates=growing_amps(rr,y)
    return ('ok',rr,amps,y)
if __name__=='__main__':
    lo,hi,n=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3])
    ks=np.linspace(lo,hi,n); qs=np.linspace(lo,hi,n)
    out={}
    T0=time.time()
    part=int(sys.argv[4]); npart=int(sys.argv[5])
    for i,k0 in enumerate(ks):
        if i%npart!=part: continue
        for q0 in qs:
            res=shoot(k0,q0)
            out[(k0,q0)]=res
    pickle.dump(out,open('scan_%d.pkl'%part,'wb'))
    print('done part',part,'%.0fs'%(time.time()-T0))
