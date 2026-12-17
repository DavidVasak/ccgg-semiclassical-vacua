# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/cont_amp.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/cont_amp.py).
# ============================================================
# continuation in the zero-mode amplitude A = vhat.w (time-scale gauge fixed by sigma(r_h)=1); unknowns w, lambda
import sys, pickle, time, os; sys.path.insert(0,'../bhm')
from branch import *
from scipy.optimize import least_squares
ST='../bhm/branch_state_amp.pkl'
B=pickle.load(open('../bhm/bif.pkl','rb')); vh=B['v']/np.linalg.norm(B['v'])
if os.path.exists(ST): S=pickle.load(open(ST,'rb'))
else: S={'pts':[{'A':0.0,'lam':B['lam_s'],'w':np.zeros(9),'dh':B['dh'],'dc':B['dc'],'R':0.0}],'dA':0.01,'done':False,'log':[]}
while not S['done']:
    P=S['pts']; A=P[-1]['A']+S['dA']
    if len(P)==1: w_p=A*vh; l_p=P[-1]['lam']
    else:
        k=min(2,len(P)); As=np.array([p['A'] for p in P[-k:]])
        def ext(vals): return sum(vals[i]*np.prod([(A-As[j])/(As[i]-As[j]) for j in range(k) if j!=i]) for i in range(k))
        w_p=ext([p['w'] for p in P[-k:]]); l_p=ext([p['lam'] for p in P[-k:]])
    z0=np.concatenate([w_p,[10*l_p]]); best=[1e9,None,None]; pl=P[-1]
    def fun(z):
        lam=z[-1]/10
        if lam<-0.05 or lam>0.55: return np.full(12,10.)
        try:
            u_s,_,_=sds(lam); LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,pl['dh'],pl['dc']); R=sh.residual(u_s+z[:-1])
        except Exception: return np.full(12,10.)
        g=sh.dh_new[1,0]-1.0; F=np.concatenate([R,[g,vh@z[:-1]-A]]); n=max(np.abs(R).max(),abs(g))
        if n<best[0]: best[:]=[n,z.copy(),(sh.dh.copy(),sh.dc.copy())]
        return F
    T0=time.time(); least_squares(fun,z0,method='lm',xtol=1e-15,ftol=1e-15,max_nfev=40)
    n,z,dd=best; ok=z is not None and n<1e-4
    lam=z[-1]/10 if z is not None else np.nan
    msg='amp: A=%.4f lambda=%.5f |R|=%.1e %s |w|=%.3f %.0fs'%(A,lam,n,'ok' if ok else 'reject',np.linalg.norm(z[:-1]) if z is not None else -1,time.time()-T0)
    print(msg,flush=True); S['log'].append(msg)
    if ok:
        S['pts'].append({'A':A,'lam':lam,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n}); S['dA']=min(S['dA']*1.3,0.1)
        if lam<=0: S['done']=True
    else:
        S['dA']/=2
        if S['dA']<5e-4: S['log'].append('amplitude step too small'); S['done']=True
    pickle.dump(S,open(ST,'wb'))
