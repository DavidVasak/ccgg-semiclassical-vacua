# === CCGG semiclassical vacua, draft V12 ===
# figures10/fig_rz_profile.py
# Hair of the strongest black hole in Rezzolla-Zhidenko form
# Paper:  Fig. 32 (Sec. 8.3)
# Method: A~(x) exact, from the horizon expansion and from the fits; N^2 - (1 - 2M/r) against r/r_h.
# Run:    python3 ../figures10/fig_rz_profile.py   (run from code/bhm)   (from code/figures10/)
# ============================================================
# Fig. (RZ profile): the metric deviation of the most strongly haired black hole of the modified theory (chi = -0.256 Mp)
# in the Rezzolla-Zhidenko form. (a) the function A~(x) that carries the hair, exact and as continued fractions:
# from the horizon expansion (two terms, pole), and from least-squares fits with one and two terms.
# (b) N^2 - (1 - 2M/r) against r/r_h, exact and from the fits, with the photon sphere marked.
# Run from code/bhm (imports rz_map and nonlin0 there): python3 ../figures10/fig_rz_profile.py
import pickle, numpy as np, sys
sys.path.insert(0,'.')
from rz_map import P, background, rz_funcs, cf
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,
  'axes.linewidth':0.6,'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']; INK='#0b0b0b'; MUT='#898781'; GRID='#e6e5e1'
p=min(P,key=lambda q:q['A'])                                   # strongest hair with chi < 0 (A = -0.333)
F={round(f['A'],3):f for f in pickle.load(open('rz_fit.pkl','rb'))}[round(p['A'],3)]
T={round(f['A'],3):f for f in pickle.load(open('rz_map.pkl','rb'))}[round(p['A'],3)]
rh,M,NB,d,ser,sinf=background(p)
x=np.linspace(2e-3,0.95,500); eps,At,Bt=rz_funcs(rh,M,NB,x)
fig,ax=plt.subplots(1,2,figsize=(7.4,2.8))
a=ax[0]
a.plot(x,At,color=INK,lw=1.6,label='exact')
xt=np.linspace(0,0.95,800); tay=T['a1']/(1+T['a2']*xt); tay[np.abs(tay)>1]=np.nan
a.plot(xt,tay,':',color=C[1],lw=1.3,label='horizon expansion, two terms')
a.plot(x,cf(np.array(F['n1']['a']),x),'--',color=C[0],lw=1.1,label='fit, one term')
a.plot(x,cf(np.array(F['n2']['a']),x),'-',color=C[2],lw=1.0,label='fit, two terms')
a.axvline(-1/T['a2'],color=C[1],lw=0.5,ls=':'); a.text(-1/T['a2']+0.01,0.75,'pole',color=C[1],fontsize=7)
a.axhline(0,color=MUT,lw=0.5)
a.set_xlim(0,0.95); a.set_ylim(-0.3,0.9); a.set_xlabel(r'$x = 1 - r_h/r$'); a.set_ylabel(r'$\tilde A(x)$')
a.set_title(r'(a) the function carrying the hair',fontsize=9); a.legend(fontsize=6.8,frameon=False,loc='lower center')
a=ax[1]
r=np.linspace(rh*1.001,6*rh,500); xx=1-rh/r; N2ex,_=NB(r); base=1-2*M/r
def N2fit(c): return xx*(1-eps*(1-xx)-eps*(1-xx)**2+cf(np.array(c),xx)*(1-xx)**3)
a.plot(r/rh,N2ex-base,color=INK,lw=1.6,label='exact')
a.plot(r/rh,N2fit(F['n1']['a'])-base,'--',color=C[0],lw=1.1,label='fit, one term')
a.plot(r/rh,N2fit(F['n2']['a'])-base,'-',color=C[2],lw=1.0,label='fit, two terms')
rph=T['rph']; a.axvline(rph/rh,color=MUT,lw=0.6,ls='--'); a.text(rph/rh+0.08,0.012,'photon\nsphere',fontsize=7,color=MUT)
a.axhline(0,color=MUT,lw=0.5)
a.set_xlabel(r'$r/r_h$'); a.set_ylabel(r'$N^2 - (1 - 2M/r)$'); a.set_xlim(1,6)
a.set_title(r'(b) deviation from Schwarzschild of equal mass',fontsize=9); a.legend(fontsize=6.8,frameon=False,loc='upper right')
fig.tight_layout(); fig.savefig('../../paper/fig_rz_profile.pdf'); fig.savefig('../../paper/fig_rz_profile.png',dpi=160)
print('chi check A=',p['A'],'eps',eps,'rph/rh',rph/rh,'Taylor a1 a2',T['a1'],T['a2'])
