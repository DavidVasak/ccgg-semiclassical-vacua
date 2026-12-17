# === CCGG semiclassical vacua, draft V12 ===
# interior/interior_seg.py
# Interior segments
# Paper:  Sec. 7.5
# Method: Integration in segments for selected branch points.
# Run:    python3 interior_seg.py   (from code/interior/)
# ============================================================
import sys, pickle, time, numpy as np
sys.path.insert(0,'../bhm'); from nonlin0 import *
cases=[]
for p in pickle.load(open('../bhm/nl_neg.pkl','rb')):
    if abs(p['A']+0.08)<1e-6: cases.append(('A=-0.08',p['z']))
p0,_=pS(rb); cases.append(('Schwarzschild',np.concatenate([p0,[rb]])))
for name,z in cases:
    rh=z[4]; rho=0.4*rh; ser=Series(rh,rho,N); _,d0=pS(rh); d=d0.copy(); d[0,0]=0
    for (f,n),v_ in zip(PH,z[:4]): d[f,n]=v_
    d,err=ser.solve(d,[(0,0)]+PH); x=rh-0.2*rho; y=series_state(ser,d,x).real
    print(name,'start r=%.4f h=%.3e |torsion-like| a2=%.2e'%(x,y[0],y[5]),flush=True)
    for xn in rh*np.array([0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1]):
        t0=time.time(); stop=[False]
        def rhs(xx,yy):
            if time.time()-t0>40: stop[0]=True; raise RuntimeError
            return derivs(xx,yy)
        try:
            sol=solve_ivp(rhs,[x,xn],y,method='DOP853',rtol=1e-9,atol=1e-11)
            x,y=sol.t[-1],sol.y[:,-1]
            # conditioning of the 9x6 system for the highest derivatives
            print('  r/r_h=%.2f h=%+.4e sigma=%.4f a2=%+.3e  steps=%d %.0fs'%(x/rh,y[0],y[2],y[5],len(sol.t),time.time()-t0),flush=True)
        except RuntimeError:
            print('  stalled between r/r_h=%.3f and %.2f'%(x/rh,xn/rh),flush=True); break
