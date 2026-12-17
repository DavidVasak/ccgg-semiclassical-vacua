# === CCGG semiclassical vacua, draft V12 ===
# evol/figs_new.py
# Figures of the nonlinear decays
# Paper:  Figures of earlier drafts (decays of flat space and of the q = 0 state, kinetic matrix); not used
#         in V09
# Method: Matplotlib; writes into paper/.
# Run:    python3 figs_new.py   (from code/evol/)
# ============================================================
import numpy as np, pickle, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':10,'axes.linewidth':0.6})
cTF,cB,cA,cR='#1f5fa8','#c8641e','#7a7a7a','#b22222'
# ---- Fig: decays of flat spacetime
iso=pickle.load(open('flat_iso.pkl','rb')); b6=pickle.load(open('b6_res.pkl','rb'))
fig,ax=plt.subplots(1,2,figsize=(7.4,2.9))
tt,Y=iso['expanding seed']; ax[0].plot(tt,Y[0],color=cTF,lw=1.5,label=r'$H$, expanding seed'); ax[0].plot(tt,Y[1],color=cB,lw=1.5,label=r'$H_\omega$, expanding seed')
tt,Y=iso['contracting seed']; m=tt<4.15; ax[0].plot(tt[m],Y[0][m],color=cTF,lw=1.2,ls='--',label=r'$H$, contracting seed'); ax[0].plot(tt[m],Y[1][m],color=cB,lw=1.2,ls='--',label=r'$H_\omega$, contracting seed')
ax[0].axhline(0.912918,color=cTF,lw=0.5,ls=':'); ax[0].set_ylim(-2,1.3); ax[0].set_xlim(0,15)
ax[0].text(14.5,1.0,'vacuum B',ha='right',fontsize=9,color=cTF); ax[0].text(4.5,-1.8,'crunch',fontsize=9,color=cR)
ax[0].set_xlabel(r'$t\;[M_{\mathrm{p}}^{-1}]$'); ax[0].set_ylabel(r'rate $[M_{\mathrm{p}}]$'); ax[0].legend(fontsize=7,frameon=False,loc='center right')
ax[0].set_title(r'(a) $g_3=\frac{5}{7}M_{\mathrm{p}}^2$: isotropic seeds',fontsize=10)
tt,H1,H3,U1,U3,W1,W3=b6['window: spin-2 rotation torsion']
ax[1].plot(tt,H1,color=cTF,lw=1.5,label=r'$H_\perp$ ($x,y$)'); ax[1].plot(tt,H3,color=cTF,lw=1.5,ls='--',label=r'$H_\parallel$ ($z$)')
ax[1].plot(tt,U1,color=cB,lw=1.2,label=r'$H_{\omega\perp}$'); ax[1].plot(tt,W1,color='#6a3d9a',lw=1.2,label=r'$W_\perp$'); ax[1].plot(tt,W3,color='#6a3d9a',lw=1.2,ls='--',label=r'$W_\parallel$')
ax[1].set_xlabel(r'$t\;[M_{\mathrm{p}}^{-1}]$'); ax[1].set_xlim(0,tt[-1]); ax[1].legend(fontsize=7,frameon=False,loc='center left')
ax[1].set_title(r'(b) $g_3=-\frac{1}{2}M_{\mathrm{p}}^2$: spin-2 seed $\to$ vacuum C',fontsize=10)
fig.tight_layout(); fig.savefig('fig_flat_decay.pdf',bbox_inches='tight'); plt.close(fig)
# ---- Fig: q=0 axial decay
q=pickle.load(open('q0_axial.pkl','rb')); tt,Y=q[1e-3]
fig,ax=plt.subplots(1,2,figsize=(7.4,2.8))
ax[0].semilogy(tt,np.abs(Y[3])+1e-12,color='#6a3d9a',lw=1.2,label=r'$|y|$ (axial torsion)')
ax[0].semilogy(tt,1e-3*np.exp(0.0832*tt),color='k',lw=0.6,ls=':',label=r'linear rate $\sigma=0.083\,M_{\mathrm{p}}$')
ax[0].set_xlabel(r'$t\;[M_{\mathrm{p}}^{-1}]$'); ax[0].set_ylim(1e-4,10); ax[0].legend(fontsize=7,frameon=False,loc='upper left'); ax[0].set_title('(a) growth of the axial torsion',fontsize=10)
m=(tt>40)&(tt<54.2)
ax[1].plot(tt[m],Y[0][m],color=cTF,lw=1.5,label=r'$H$'); ax[1].plot(tt[m],Y[1][m],color=cB,lw=1.5,label=r'$H_\omega$'); ax[1].plot(tt[m],Y[3][m],color='#6a3d9a',lw=1.0,label=r'$y$')
ax[1].set_ylim(-3,3); ax[1].axhline(0,color='k',lw=0.4); ax[1].set_xlabel(r'$t\;[M_{\mathrm{p}}^{-1}]$'); ax[1].legend(fontsize=7,frameon=False,loc='lower left'); ax[1].set_title('(b) reversal and collapse',fontsize=10)
fig.tight_layout(); fig.savefig('fig_q0_decay.pdf',bbox_inches='tight'); plt.close(fig)
# ---- Fig: kinetic signs of the multiplets
rows=[r'$0^+$',r'$0^-$',r'spin 1',r'spin 1',r'spin 2',r'spin 2']
cols=['flat, modified\n(example point)','vacuum B\n(sample couplings)','$q=0$ state\n($g_3=3M_{\mathrm{p}}^2$)']
S=np.array([[-1,-1,0],[1,1,1],[-1,-1,-1],[1,1,1],[-1,-1,0],[1,1,1]])
fig,ax=plt.subplots(figsize=(5.0,3.0))
for i in range(6):
    for j in range(3):
        s=S[i,j]; col={1:'#2e7d32',-1:cR,0:'#bbbbbb'}[s]; txt={1:'+',-1:'−',0:'±'}[s]
        ax.add_patch(plt.Rectangle((j+0.05,5-i+0.05),0.9,0.9,color=col,alpha=0.85)); ax.text(j+0.5,5-i+0.5,txt,ha='center',va='center',color='white',fontsize=14)
ax.set_xlim(0,3); ax.set_ylim(0,6); ax.set_xticks([0.5,1.5,2.5]); ax.set_xticklabels(cols,fontsize=8); ax.set_yticks([5.5-i for i in range(6)]); ax.set_yticklabels(rows,fontsize=9)
ax.tick_params(length=0); [s_.set_visible(False) for s_ in ax.spines.values()]; ax.xaxis.tick_top()
fig.savefig('fig_kinetic.pdf',bbox_inches='tight'); plt.close(fig)
print('ok')
