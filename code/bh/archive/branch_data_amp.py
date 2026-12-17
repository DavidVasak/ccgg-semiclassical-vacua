# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bh/branch_data_amp.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bh/ if at all (python3 archive/branch_data_amp.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bh')
from branch import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':10,'axes.linewidth':0.6})
S=pickle.load(open('branch_state_amp.pkl','rb')); rows=[]
for p in S['pts']:
    lam=p['lam']; K=lam/3; M=rh*(1-K*rh**2)/2; rcS=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh,dc=p['dh'],p['dc']; kh=(dh[0,1]/(0.4*rh))/(2*dh[1,0]); kc=abs(dc[0,1]/0.12)/(2*abs(dc[1,0]))
    khS=(2*M/rh**2-2*K*rh)/2; kcS=abs(2*M/rcS**2-2*K*rcS)/2
    rows.append((p['A'],lam,(kh/kc)/(khS/kcS)-1,p['w'][4]))
    print('A=%.4f lambda=%.5f d(kh/kc)/(kh/kc)=%+.2e  d r_c=%+.2e'%rows[-1])
R=np.array(rows)
fig,ax=plt.subplots(1,2,figsize=(7.4,2.8))
ax[0].plot(R[:,1],R[:,0],'o-',color='#c8641e',ms=4,lw=1.2,label='torsion-hair branch')
ax[0].plot([0.2,0.45],[0,0],color='0.4',lw=1.5,label='Schwarzschild-de Sitter')
lc=3*(4+5/7)/(16*7/3); ax[0].axvline(lc,color='k',lw=0.6,ls=':'); ax[0].text(lc+0.003,0.036,r'$\lambda_c$',fontsize=10)
ax[0].axvline(R[0,1],color='k',lw=0.6,ls=':'); ax[0].text(R[0,1]+0.003,0.036,r'$\lambda_*$',fontsize=10)
ax[0].set_xlim(0.24,0.41); ax[0].set_ylim(-0.003,0.042)
ax[0].set_xlabel(r'$\lambda\;[M_{\mathrm{p}}^2]$'); ax[0].set_ylabel(r'torsion amplitude $A$'); ax[0].legend(fontsize=7,frameon=False,loc='lower right')
ax[0].set_title('(a) branch of black holes with torsion hair',fontsize=10)
ax[1].semilogy(R[1:,0],np.abs(R[1:,2])+1e-16,'s-',color='#1f5fa8',ms=4,lw=1.0,label=r'$|\delta(\kappa_h/\kappa_c)|$ relative')
ax[1].semilogy(R[1:,0],np.abs(R[1:,3])+1e-16,'o-',color='#6a3d9a',ms=4,lw=1.0,label=r'$|\delta r_c|$')
ax[1].set_xlabel(r'torsion amplitude $A$'); ax[1].legend(fontsize=7,frameon=False); ax[1].set_title('(b) deviation from Schwarzschild-de Sitter',fontsize=10)
fig.tight_layout(); fig.savefig('../../paper/fig_branch.pdf',bbox_inches='tight')
last=S['pts'][-1]; u_s,_,_=sds(last['lam'])
pickle.dump({'lam':last['lam'],'u':u_s+last['w'],'u_sds':u_s,'dh':last['dh'],'dc':last['dc'],'R':np.array([last['R']])},open('hairy_sol.pkl','wb'))
