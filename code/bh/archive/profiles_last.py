# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bh/profiles_last.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bh/ if at all (python3 archive/profiles_last.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bh')
from branch import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':10,'axes.linewidth':0.6})
S=pickle.load(open('hairy_sol.pkl','rb')); lam=S['lam']; u=S['u']; LAM[0]=lam
def run_side(which,u):
    if which=='h':
        ser=Series(rh,0.4*rh,N); d=S['dh'].copy(); d[0,0]=0
        for (f,n),vv in zip(PH,u[:4]): d[f,n]=vv
        d,_=ser.solve(d,[(0,0)]+PH); x0=rh+0.2*ser.rho; x1=rm
    else:
        rc=u[4]; ser=Series(rc,0.12,N); d=S['dc'].copy(); d[0,0]=0
        for (f,n),vv in zip(PC,u[5:]): d[f,n]=vv
        d,_=ser.solve(d,[(0,0)]+PC); x0=rc-0.2*0.12; x1=rm
    sol=solve_ivp(derivs,[x0,x1],series_state(ser,d,x0).real,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
    xs=np.linspace(x0,x1,300); Xs=np.array([sol.sol(x) for x in xs])
    if which=='c': Xs=np.array([conv_out_to_in(X) for X in Xs])
    return xs,Xs,d
xh,Xh,dh=run_side('h',u); xc,Xc,dc=run_side('c',u)
r_=np.concatenate([xh,xc[::-1]]); X=np.concatenate([Xh,Xc[::-1]])
h_,hp,s_,a1_,a1p,a2_,P_,Pp,Q_,Qp=X.T
# sigma' from the ODE
sp_=np.array([derivs(rr,XX)[2] for rr,XX in zip(r_,X)])
a1L=-hp/(2*s_); PL=(h_-1)/(2*s_); QL=(-h_-1)/(2*s_)
K=lam/3; M=rh*(1-K*rh**2)/2; hS=1-2*M/r_-K*r_**2
kap_h=Xh[0,1]/(2*Xh[0,2]) if False else None
# surface gravity from series coefficients at r_h: h1/(2 sigma0)
ser=Series(rh,0.4*rh,N); kh=(dh[0,1]/ser.rho)/(2*dh[1,0]); kS=(2*M/rh**2-2*K*rh)/2
rcS=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K)); u=np.array(u)
print('lambda=%.5f  r_c: hairy %.5f vs SdS %.5f ; surface gravity at r_h: hairy %.5f vs SdS %.5f'%(lam,u[4],rcS,kh,kS))
fig,ax=plt.subplots(1,2,figsize=(7.4,2.9))
ax[0].plot(r_,hS,color='0.5',lw=1.2,ls='--',label='Schwarzschild-de Sitter')
ax[0].plot(r_,h_/s_**2*1.0,color='#1f5fa8',lw=1.5,label=r'hairy black hole, $h/\sigma^2$')
ax[0].axvline(rh,color='k',lw=0.4,ls=':'); ax[0].axvline(u[4],color='k',lw=0.4,ls=':')
ax[0].set_xlabel(r'$r\;[M_{\mathrm{p}}^{-1}]$'); ax[0].set_ylabel(r'$g_{tt}$-type function'); ax[0].legend(fontsize=7,frameon=False,loc='lower center')
ax[0].set_title('(a) metric',fontsize=10)
ax[1].plot(r_,a1_-a1L,color='#c8641e',lw=1.4,label=r'$\Delta a_1$')
ax[1].plot(r_,a2_,color='#6a3d9a',lw=1.4,label=r'$\Delta a_2$')
ax[1].plot(r_,P_-PL,color='#2e7d32',lw=1.2,label=r'$\Delta P$'); ax[1].plot(r_,Q_-QL,color='#1f5fa8',lw=1.2,label=r'$\Delta Q$')
ax[1].axvline(rh,color='k',lw=0.4,ls=':'); ax[1].axvline(u[4],color='k',lw=0.4,ls=':'); ax[1].axhline(0,color='k',lw=0.4)
ax[1].set_xlabel(r'$r\;[M_{\mathrm{p}}^{-1}]$'); ax[1].set_ylabel('contortion components'); ax[1].legend(fontsize=7,frameon=False)
ax[1].set_title('(b) torsion hair',fontsize=10)
fig.tight_layout(); fig.savefig('../../paper/fig_hairy.pdf',bbox_inches='tight')
pickle.dump({'r':r_,'X':X,'hS':hS},open('hairy_profiles_last.pkl','wb')); print('max |h/sigma^2 - h_SdS| = %.2e'%np.max(np.abs(h_/s_**2-hS)), ' max |contortion| = %.3f'%max(np.abs(a1_-a1L).max(),np.abs(a2_).max(),np.abs(P_-PL).max(),np.abs(Q_-QL).max()))
