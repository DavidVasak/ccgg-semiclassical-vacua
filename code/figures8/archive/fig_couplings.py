# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: figures8/fig_couplings.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/figures8/ if at all (python3 archive/fig_couplings.py).
# ============================================================
# thresholds of the homogeneous vacua against g3, in the scale-invariant combination g1*lambda (CCGG, c1 = g3/2)
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.linewidth':0.6,
  'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']; MUT='#898781'; INK='#0b0b0b'; GRID='#e6e5e1'
g=np.linspace(0.02,6,600)
lc=3*(4+g)/16; lax=3*(1+g)/4; lk=3*(4+g)**2/64; l0=1.5+0*g
fig,a=plt.subplots(figsize=(4.6,3.2))
a.fill_between(g,lc,lax,color='#e8f1e8',lw=0); a.fill_between(g,0,np.minimum(lc,lk),color='#e8eef7',lw=0)
a.plot(g,lc,'-',color=C[3],lw=1.5); a.plot(g,lax,'-',color=C[1],lw=1.5); a.plot(g,lk,'--',color=C[0],lw=1.2); a.plot(g,l0,':',color=INK,lw=1.0)
a.text(4.6,2.3,'de Sitter stable',color=C[3],fontsize=8,ha='center'); a.text(4.6,0.75,'vacuum B stable',color=C[0],fontsize=8,ha='center')
a.text(3.55,3.85,r'$g_1\lambda_{\rm ax}$',color=C[1],fontsize=8,ha='right'); a.text(5.95,lc[-1]+0.05,r'$g_1\lambda_c$',color=C[3],fontsize=8,ha='right',va='bottom')
a.text(1.75,lk[np.argmin(abs(g-1.75))]+0.2,r'$g_1\lambda_\kappa$',color=C[0],fontsize=8); a.text(0.15,1.55,r'$g_1\lambda_0$ (q = 0 state)',fontsize=7.5)
for gv,lab in ((5/7,'sample'),(3.0,r'$g_3=3$')):
    a.axvline(gv,color=MUT,lw=0.7,ls='-.'); a.text(gv+0.06,4.25,lab,fontsize=7.5,color=MUT)
a.set_xlim(0,6); a.set_ylim(0,4.5); a.set_xlabel(r'$g_3/M_{\rm p}^2$'); a.set_ylabel(r'$g_1\lambda/M_{\rm p}^2$')
a.tick_params(labelsize=7.5); a.grid(True,color=GRID,lw=0.5); a.set_axisbelow(True)
fig.tight_layout(); fig.savefig('../../paper/fig_couplings.pdf',bbox_inches='tight'); fig.savefig('../../paper/fig_couplings.png',dpi=150,bbox_inches='tight'); print('ok')
