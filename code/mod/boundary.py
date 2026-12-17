# === CCGG semiclassical vacua, draft V12 ===
# mod/boundary.py
# Boundaries between outcome classes
# Paper:  Sec. 7.4
# Method: Bisection in q0 at fixed k0 between the classes found by scan.py.
# Run:    python3 boundary.py   (from code/mod/)
# ============================================================
import numpy as np, time, sys
from shoot2 import init, rhs, torsion
from scipy.integrate import solve_ivp
def outcome(k0,q0,R=20.0,budget=8.0):
    y0=init(k0,q0,1e-2); t0=time.time()
    def f(rr,y):
        if time.time()-t0>budget: raise RuntimeError
        return rhs(rr,y)
    def evC(rr,y): return 20.0-y[6]
    evC.terminal=True
    def evD(rr,y): return min(y[6],y[0])-0.02
    evD.terminal=True
    try: s=solve_ivp(f,[1e-2,R],y0,method='DOP853',rtol=1e-10,atol=1e-12,max_step=0.05,events=[evC,evD])
    except RuntimeError: return 'X',None
    if len(s.t_events[0]): return 'C',s
    if len(s.t_events[1]): return 'D',s
    return 'R',s
def flat_extent(s):
    # largest r up to which |G-1|<0.05, |F-F_end| small and torsion < 0.05, beyond r=2
    rr=s.t; y=s.y
    T1=y[2]-y[1]/y[6]; T5=(y[4]-1/y[6])/rr
    good=(abs(y[6]-1)<0.1)&(abs(T1)<0.05)&(abs(T5)<0.05)
    idx=np.where(~good)[0]
    return rr[idx[0]] if len(idx) else rr[-1]
for k0 in [float(x) for x in sys.argv[1:]]:
    # find q0 interval with C at low q0 and D at higher q0
    qs=np.linspace(-0.1,1.0,23); prev=None; found=False
    for q in qs:
        o,_=outcome(k0,q)
        if prev is not None and prev[0]=='C' and o=='D':
            lo,hi=prev[1],q; found=True; break
        prev=(o,q)
    if not found: print('k0=%.3f no C->D transition'%k0,flush=True); continue
    for it in range(40):
        mid=0.5*(lo+hi); o,s=outcome(k0,mid)
        if o=='C': lo=mid
        elif o=='D': hi=mid
        else: break
    o,s=outcome(k0,0.5*(lo+hi),R=30)
    if s is None: print('k0=%.3f boundary q0=%.10f outcome %s'%(k0,0.5*(lo+hi),o)); continue
    y=s.y[:,-1]
    print('k0=%.3f boundary q0=%.10f width %.1e outcome %s r_end=%.2f F_end=%.4f G_end=%.4f  min|G-1| region extends to r=%.2f'%(k0,0.5*(lo+hi),hi-lo,o,s.t[-1],y[0],y[6],flat_extent(s)),flush=True)
