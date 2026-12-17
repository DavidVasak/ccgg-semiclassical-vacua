# === CCGG semiclassical vacua, draft V12 ===
# figures7/fig_ccggstab.py
# Radial stability of CCGG black holes
# Paper:  Fig. 22
# Method: Data from ccgg_modes.pkl.
# Run:    python3 fig_ccggstab.py   (from code/figures7/)
# ============================================================
import pickle, numpy as np, sys
sys.path.insert(0,'../sds')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.linewidth':0.6,
  'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']; MUT='#898781'; INK='#0b0b0b'; GRID='#e6e5e1'
def horizons(rh,lam):
    M=rh*(1-lam*rh**2/3)/2; ro=np.roots([-lam/3,0,1,-2*M]); ro=np.sort(ro[np.abs(ro.imag)<1e-12].real); ro=ro[ro>0]
    rc=ro[-1]; kh=(2*M/rh**2-2*lam*rh/3)/2; return rc,kh
D=pickle.load(open('ccgg_modes.pkl','rb'))
lamc,lamax=0.379,3*(1+5/7)/(4*7/3)
fig,ax=plt.subplots(1,3,figsize=(7.6,2.7))
# (a) map
a=ax[0]; P=pickle.load(open('../bh/pol_R2.pkl','rb'))['pts']
rb=np.array([p['rh'] for p in P]); lb=np.array([p['lam'] for p in P])+0.0124*0.03
a.axhspan(lamc,lamax,color='#e8f1e8',lw=0); a.text(0.08,0.535,'de Sitter stable',fontsize=7,color=C[3])
rr=np.linspace(0.05,1.75,200); a.plot(rr,1/rr**2,'-',color=MUT,lw=0.9); a.text(1.52,0.47,'Nariai',fontsize=7,color=MUT,rotation=-72)
a.plot(rb,lb,'-',color=C[2],lw=1.4); a.text(0.47,0.338,r'$\lambda_b(r_h)$',fontsize=7.5,color=C[2])
for (rh,lam),modes in D['sds'].items():
    a.plot(rh,lam,'o',color=C[1],ms=4.2,mfc='white',mew=1.0); a.text(rh+0.03,lam+0.004,str(len(modes)),fontsize=6.5,color=C[1])
a.axhline(lamc,color=INK,lw=0.5,ls='--'); a.text(1.45,lamc-0.016,r'$\lambda_c$',fontsize=7.5)
a.set_xlim(0,1.75); a.set_ylim(0.33,0.56); a.set_xlabel(r'$r_h\;[M_{\rm p}^{-1}]$'); a.set_ylabel(r'$\lambda\;[M_{\rm p}^2]$')
a.set_title('(a) where growing modes were found',fontsize=9)
# (b) Omega/kappa_h vs r_h at lambda=0.40
a=ax[1]
for g in (0.92,1.93): a.axhline(g,color=MUT,lw=0.6,ls=':')
for (rh,lam),modes in D['sds'].items():
    if abs(lam-0.40)>1e-9: continue
    rc,kh=horizons(rh,lam); a.plot([rh]*len(modes),np.array(modes)/kh,'o',color=C[0],ms=3.6)
a.set_xlim(0,1.5); a.set_ylim(0,2.2); a.set_xlabel(r'$r_h\;[M_{\rm p}^{-1}]$'); a.set_ylabel(r'$\Omega/\kappa_h$'); a.set_title(r'(b) growth rates, $\lambda=0.40\,M_{\rm p}^2$',fontsize=9)
# (c) Omega vs lambda at r_h=0.3
a=ax[2]
pts=sorted([(lam,m) for (rh,lam),modes in D['sds'].items() if abs(rh-0.3)<1e-9 for m in modes])
L=np.array(pts); lo=L[L[:,1]<2.2]; hi=L[L[:,1]>2.2]
a.plot(lo[:,0],lo[:,1],'-o',color=C[0],ms=3.4,lw=1.1); a.plot(hi[:,0],hi[:,1],'-s',color=C[1],ms=3.4,lw=1.1)
a.axvspan(lamc,lamax,color='#e8f1e8',lw=0); a.axvline(0.3667+0.0124*0.03-0.0124*0.03,color=C[2],lw=0.8,ls='--'); a.text(0.3685,2.25,r'$\lambda_b$',fontsize=7.5,color=C[2])
a.set_ylim(0,3.6); a.set_xlabel(r'$\lambda\;[M_{\rm p}^2]$'); a.set_ylabel(r'$\Omega\;[M_{\rm p}]$'); a.set_title(r'(c) $r_h=0.3\,M_{\rm p}^{-1}$',fontsize=9)

fig.tight_layout(); fig.savefig('../../paper/fig_ccggstab.pdf',bbox_inches='tight'); fig.savefig('../../paper/fig_ccggstab.png',dpi=150,bbox_inches='tight'); print('ok')
