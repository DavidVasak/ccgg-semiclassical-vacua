# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/diag_amp.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/diag_amp.py).
# ============================================================
import sys, pickle, time; sys.path.insert(0,'../bhm')
from branch import *
S=pickle.load(open('branch_state_amp.pkl','rb')); p=S['pts'][-1]
lam=p['lam']; u_s,_,_=sds(lam); LAM[0]=lam
for trial in range(3):
    sh=Shooter(rh,rm,0.4*rh,0.12,p['dh'],p['dc'])
    t=time.time(); R=sh.residual(u_s+p['w']); 
    ser=Series(rh,0.4*rh,N); eh=np.abs(ser.F(sh.dh_new)).max(); ser2=Series(u_s[4]+p['w'][4],0.12,N); ec=np.abs(ser2.F(sh.dc_new)).max()
    print('t=%.2fs |R|=%.3e g=%.2e series err h %.1e c %.1e'%(time.time()-t,np.abs(R).max(),sh.dh_new[1,0]-1,eh,ec)); print(np.array2string(R,precision=2))
# tail of Taylor coefficients (convergence of series)
print('h-side coeff magnitudes by order:',np.round(np.log10(np.abs(sh.dh_new).max(0)+1e-30),1))
print('c-side coeff magnitudes by order:',np.round(np.log10(np.abs(sh.dc_new).max(0)+1e-30),1))
