# === CCGG semiclassical vacua, draft V12 ===
# interior/interior.py
# Interiors of the black holes
# Paper:  Sec. 7.5 (no regular core)
# Method: Inward integration from the horizon towards r = 0.
# Run:    python3 interior.py mod|ccgg   (from code/interior/)
# ============================================================
# integrate static black holes inward from the horizon towards r = 0 and classify the interior
# usage: python3 interior.py mod|ccgg
import sys, pickle, numpy as np
which=sys.argv[1]
if which=='mod':
    sys.path.insert(0,'../bhm'); from nonlin0 import *
    cases=[]
    for f in ('../bhm/nl_pos.pkl','../bhm/nl_neg.pkl'):
        for p in pickle.load(open(f,'rb')):
            if abs(abs(p['A'])-0.08)<1e-6 or abs(p['A']-0.09)<1e-6: cases.append(('A=%+.2f'%p['A'],p['z'],0.0))
    p0,_=pS(rb); cases.append(('Schwarzschild',np.concatenate([p0,[rb]]),0.0))
    def horizon_series(z,lam):
        rh=z[4]; rho=0.4*rh; ser=Series(rh,rho,N); _,d0=pS(rh); d=d0.copy(); d[0,0]=0
        for (f,n),v_ in zip(PH,z[:4]): d[f,n]=v_
        d,err=ser.solve(d,[(0,0)]+PH); return ser,d,rh
else:
    sys.path.insert(0,'../bh'); import branch
    from branch import *
    cases=[]
    for p in pickle.load(open('../bh/pol_A.pkl','rb'))['pts']:
        if abs(p['A']+0.37)<1e-6 or abs(p['A']-0.072)<1e-6: cases.append(('A=%+.3f'%p['A'],p,p['lam']))
    cases.append(('SdS',None,0.3667))
    def horizon_series(p,lam):
        LAM[0]=lam; us,dh0,_=sds(lam); u=us+(p['w'] if p is not None else 0*us)
        ser=Series(rh,0.4*rh,N); d=(p['dh'] if p is not None else dh0).copy(); d[0,0]=0
        for (f,n),v_ in zip(PH,u[:4]): d[f,n]=v_
        d,err=ser.solve(d,[(0,0)]+PH); return ser,d,rh
out={}
for name,z,lam in cases:
    LAM[0]=lam; ser,d,rh_=horizon_series(z,lam); x0=rh_-0.2*ser.rho
    y0=series_state(ser,d,x0).real
    ev=lambda x,y: np.abs(y).max()-1e5; ev.terminal=True
    import time; t0=time.time()
    def rhs(x,y):
        if time.time()-t0>150: raise RuntimeError('time')
        return derivs(x,y)
    try: sol=solve_ivp(rhs,[x0,0.01*rh_],y0,method='DOP853',rtol=1e-9,atol=1e-11,dense_output=True,events=ev)
    except RuntimeError: print(name,'timed out'); continue
    rs=sol.t; Y=sol.y
    h_,hp,s_,a1,a1p,a2,P_,Pp,Q_,Qp=Y
    R0101=a1p/s_; dP=P_-(h_-1)/(2*s_); dQ=Q_-(-h_-1)/(2*s_); da1=a1+hp/(2*s_)
    print('%-14s lam=%.4f r_h=%.4f: integration %s at r=%.4e (r/r_h=%.2e), %d steps'%(name,lam,rh_,'stopped' if sol.status!=0 or sol.t_events[0].size else 'reached end',rs[-1],rs[-1]/rh_,len(rs)),flush=True)
    for frac in (0.5,0.2,0.1,0.05,0.02,0.01,0.001):
        x=frac*rh_
        if x<rs[-1]: break
        y=sol.sol(x); R=y[4]/y[2]; da=y[3]+y[1]/(2*y[2]); dp=y[6]-(y[0]-1)/(2*y[2]); dq=y[8]-(-y[0]-1)/(2*y[2])
        print('    r/r_h=%.3f  h=%+.3e  sigma=%+.4f  R0101*r^3/r_h=%+.4f  contortion: da1=%+.2e a2=%+.2e dP=%+.2e dQ=%+.2e'%(frac,y[0],y[2],R*x**3/rh_,da,y[5],dp,dq),flush=True)
    out[name]=dict(r=rs,Y=Y,rh=rh_,lam=lam)
pickle.dump(out,open('interior_%s.pkl'%which,'wb'))
