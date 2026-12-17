# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/cont_newton.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/cont_newton.py).
# ============================================================
# amplitude continuation of the hairy branch with a proper Newton/Broyden corrector
# usage: python3 cont_newton.py <state.pkl> <sign> [lam_stop]
import sys, pickle, time, os; sys.path.insert(0,'../bhm')
from branch import *
ST=sys.argv[1]; SGN=float(sys.argv[2]); LSTOP=float(sys.argv[3]) if len(sys.argv)>3 else (0.0 if SGN<0 else 0.47)
B=pickle.load(open('../bhm/bif.pkl','rb')); vh=B['v']/np.linalg.norm(B['v'])
if os.path.exists(ST): S=pickle.load(open(ST,'rb'))
else:
    S0=pickle.load(open('../bhm/branch_state_amp.pkl','rb'))
    pts=S0['pts'] if SGN>0 else S0['pts'][:1]
    S={'pts':pts,'dA':SGN*(0.004 if SGN>0 else 0.006),'done':False,'log':[]}
def Ffun(z,A,pl,fixlam=None):
    lam=z[-1]/10
    if lam<-0.3 or lam>0.8: return None
    try:
        u_s,_,_=sds(max(lam,1e-3)) if lam>1e-3 else sds(1e-3)
        LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,pl['dh'],pl['dc']); R=sh.residual(u_s+z[:-1])
    except Exception as ex:
        return None
    last=(vh@z[:-1]-A) if fixlam is None else (lam-fixlam)
    return np.concatenate([R,[sh.dh_new[1,0]-1.0,last]]),(sh.dh.copy(),sh.dc.copy())
def correct(z0,A,pl,fixlam=None,tol=1e-8,maxit=14):
    out=Ffun(z0,A,pl,fixlam)
    if out is None: return None
    F,dd=out; z=z0.copy(); J=np.zeros((12,10))
    def fdjac(z,F):
        J=np.zeros((12,10))
        for j in range(10):
            dz=np.zeros(10); dz[j]=1e-6*max(1,abs(z[j])); o=Ffun(z+dz,A,pl,fixlam)
            if o is None: return None
            J[:,j]=(o[0]-F)/dz[j]
        return J
    J=fdjac(z,F); fresh=True
    if J is None: return None
    for it in range(maxit):
        n=np.abs(F).max()
        if n<tol: break
        dz=np.linalg.lstsq(J,-F,rcond=None)[0]; acc=False
        for a in (1.0,0.5,0.25,0.1):
            o=Ffun(z+a*dz,A,pl,fixlam)
            if o is not None and np.abs(o[0]).max()<n:
                Fn,ddn=o; J=J+np.outer(Fn-F-J@(a*dz),a*dz)/((a*dz)@(a*dz)); z=z+a*dz; F,dd=Fn,ddn; acc=True; fresh=False; break
        if not acc:
            if fresh: break
            J=fdjac(z,F); fresh=True
            if J is None: return None
    return z,np.abs(F).max(),dd
LOG=open(ST.replace('.pkl','.log'),'a')
def say(m): print(m,flush=True); LOG.write(m+'\n'); LOG.flush(); S['log'].append(m)
while not S['done']:
    P=S['pts']; A=P[-1]['A']+S['dA']
    if len(P)==1: w_p=A*vh; l_p=P[-1]['lam']
    else:
        k=min(3,len(P)); As=np.array([p['A'] for p in P[-k:]])
        def ext(vals): return sum(vals[i]*np.prod([(A-As[j])/(As[i]-As[j]) for j in range(k) if j!=i]) for i in range(k))
        w_p=ext([p['w'] for p in P[-k:]]); l_p=ext([p['lam'] for p in P[-k:]])
    T0=time.time(); res=correct(np.concatenate([w_p,[10*l_p]]),A,P[-1])
    if res is None: ok=False; n=np.nan; lam=np.nan
    else:
        z,n,dd=res; lam=z[-1]/10; ok=n<1e-7
    say('newton: A=%.5f lambda=%.6f |F|=%.1e %s %.0fs'%(A,lam,n,'ok' if ok else 'reject',time.time()-T0))
    if ok:
        S['pts'].append({'A':A,'lam':lam,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n}); S['dA']=SGN*min(abs(S['dA'])*1.4,0.02)
        if (SGN<0 and lam<=LSTOP) or (SGN>0 and lam>=LSTOP) or abs(A)>0.3: S['done']=True
    else:
        S['dA']/=2
        if abs(S['dA'])<2e-4: say('step too small'); S['done']=True
    pickle.dump(S,open(ST,'wb'))
# final point exactly at lam_stop (if crossed)
P=S['pts']
if len(P)>1 and ((SGN<0 and P[-1]['lam']<=LSTOP) or (SGN>0 and P[-1]['lam']>=LSTOP)):
    p0,p1=P[-2],P[-1]; t=(LSTOP-p0['lam'])/(p1['lam']-p0['lam']); A=p0['A']+t*(p1['A']-p0['A'])
    z0=np.concatenate([p0['w']+t*(p1['w']-p0['w']),[10*LSTOP]])
    res=correct(z0,A,p1,fixlam=LSTOP)
    if res is not None:
        z,n,dd=res; say('final at lambda=%.4f: A=%.5f |F|=%.1e'%(LSTOP,vh@z[:-1],n)); S['final']={'A':vh@z[:-1],'lam':LSTOP,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n}
        pickle.dump(S,open(ST,'wb'))
say('done')
