# === CCGG semiclassical vacua, draft V12 ===
# bhm/fig_mod.py
# Figure of the modified-theory branch (V06 layout)
# Paper:  Fig. 28 (earlier layout)
# Method: Matplotlib.
# Run:    python3 fig_mod.py   (from code/bhm/)
# ============================================================
import pickle, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.linewidth':0.6,
  'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']; MUT='#898781'; INK='#0b0b0b'
lam_c=3*(4-3)/16
zb=[(0.0,0.8038),(0.05,0.859),(0.10,0.929),(0.17,1.102)]
O=np.array(pickle.load(open('obs0.pkl','rb')))   # A, rh, M, kappa, rph, a2h
fig,ax=plt.subplots(1,2,figsize=(7.4,2.8))
a=ax[0]; a.axvspan(0,lam_c,color='#e8f1e8',lw=0); a.text(lam_c/2,1.16,'torsion-free de Sitter stable',ha='center',fontsize=7.5,color='#2e7d32')
x,y=np.array(zb).T; a.plot(x,y,'-',color=C[0],lw=1.4); a.plot(x[:1],y[:1],'s',color=C[0],ms=4.5); a.plot(x[1:],y[1:],'o',color=C[0],ms=4)
a.axvline(lam_c,color=INK,lw=0.6,ls='--'); a.text(lam_c+0.003,0.83,r'$\lambda_c$',fontsize=8)
a.text(0.012,0.80,'flat',fontsize=7,color=C[0])
a.set_xlim(-0.005,0.21); a.set_ylim(0.76,1.2); a.set_xlabel(r'$\lambda\;[M_{\rm p}^2]$'); a.set_ylabel(r'$r_b\;[M_{\rm p}^{-1}]$')
a.set_title('(a) where hair branches off',fontsize=9)
a=ax[1]; A=O[:,0]; rh=O[:,1]; M=O[:,2]; kap=O[:,3]; rph=O[:,4]
a.axhline(0,color=MUT,lw=0.6)
a.plot(A,100*(rh/(2*M)-1),'-o',color=C[0],lw=1.3,ms=3,label=r'horizon, $r_h/2M-1$')
a.plot(A,100*(rph/(3*M)-1),'--s',color=C[1],lw=1.3,ms=3,label=r'photon sphere, $r_{\rm ph}/3M-1$')
a.plot(A,100*(4*M*kap-1),'-.^',color=C[2],lw=1.3,ms=3,label=r'temperature, $8\pi M T_H-1$')
a.set_xlabel(r'hair amplitude $A$'); a.set_ylabel(r'deviation from Schwarzschild $[\%]$'); a.legend(fontsize=7,frameon=False,loc='upper left')
a.set_title(r'(b) $\lambda=0$, mass $M\approx0.402\,M_{\rm p}$',fontsize=9)
for a in ax: a.tick_params(labelsize=7.5)
fig.tight_layout(); fig.savefig('../../paper/fig_modbh.pdf',bbox_inches='tight'); fig.savefig('../../paper/fig_modbh.png',dpi=160,bbox_inches='tight')
print('M range %.5f..%.5f'%(M.min(),M.max()))
