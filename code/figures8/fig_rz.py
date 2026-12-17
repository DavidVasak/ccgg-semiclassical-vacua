# === CCGG semiclassical vacua, draft V12 ===
# figures8/fig_rz.py
# Rezzolla-Zhidenko figure
# Paper:  Fig. 31
# Method: Reads rz_map.pkl.
# Run:    python3 fig_rz.py   (from code/figures8/)
# ============================================================
# Rezzolla-Zhidenko coefficients and shadow of the asymptotically flat hairy black holes (modified theory)
import pickle, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.linewidth':0.6,
  'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']; MUT='#898781'; INK='#0b0b0b'; GRID='#e6e5e1'
RZ=sorted(pickle.load(open('../bhm/rz_map.pkl','rb')),key=lambda o:o['A'])
O={round(o['A'],4):o for o in pickle.load(open('../bhm/obs1.pkl','rb'))}
chi=np.array([O[round(o['A'],4)]['a2h'] for o in RZ])
eps=np.array([o['eps'] for o in RZ]); a1=np.array([o['a1'] for o in RZ]); b1=np.array([o['b1'] for o in RZ]); dl=np.array([o['delta'] for o in RZ])
x=np.r_[chi[chi<0],0,chi[chi>0]]
def ins(v): return np.r_[v[chi<0],0,v[chi>0]]
fig,ax=plt.subplots(1,2,figsize=(7.4,2.8))
a=ax[0]; a.axhline(0,color=MUT,lw=0.8); a.axvline(0,color=MUT,lw=0.5,ls=':')
for v,col,lab,ls in ((eps,C[0],r'$\epsilon=2M/r_h-1$','-'),(a1,C[1],r'$a_1$','--'),(b1,C[2],r'$b_1$','-.')):
    a.plot(x,ins(v),ls,color=col,lw=1.4,label=lab)
a.set_xlabel(r'hair $\chi=\Delta a_2(r_h)\;[M_{\rm p}]$'); a.set_ylabel('RZ coefficient'); a.legend(fontsize=7.5,frameon=False,loc='upper left')
a.text(-0.255,-0.05,r'$a_0=b_0=0$ (Yukawa tails)',fontsize=7,color=MUT); a.set_title('(a) Rezzolla-Zhidenko parameters',fontsize=9)
a=ax[1]
for lo,hi,col,lab in ((-0.17,0.01,'#c9d9ee','Sgr A*, VLTI'),(-0.14,0.05,'#f0dcc8','Sgr A*, Keck')):
    a.axhspan(lo,hi,color=col,lw=0,alpha=0.55)
a.axhline(-0.17,color=C[0],lw=0.5,ls=':'); a.axhline(0.01,color=C[0],lw=0.5,ls=':'); a.axhline(-0.14,color=C[1],lw=0.5,ls=':'); a.axhline(0.05,color=C[1],lw=0.5,ls=':')
a.text(0.09,-0.163,r'Sgr A$^*$, VLTI prior, $1\sigma$',fontsize=6.8,color=C[0],ha='right'); a.text(0.09,0.055,r'Sgr A$^*$, Keck prior, $1\sigma$',fontsize=6.8,color=C[1],ha='right')
a.axhline(0,color=MUT,lw=0.8); a.plot(x,ins(dl),'-',color=INK,lw=1.5); a.plot(chi,dl,'o',color=INK,ms=2.4)
a.set_xlabel(r'hair $\chi=\Delta a_2(r_h)\;[M_{\rm p}]$'); a.set_ylabel(r'shadow deviation $\delta=b_c/3\sqrt{3}GM-1$'); a.set_ylim(-0.19,0.08)
a.set_title('(b) shadow against EHT bounds',fontsize=9)

fig.tight_layout(); fig.savefig('../../paper/fig_rz.pdf',bbox_inches='tight'); fig.savefig('../../paper/fig_rz.png',dpi=150,bbox_inches='tight')
print('chi range %.3f..%.3f, eps %.4f..%.4f, delta %.4f..%.4f; a1/eps %.2f..%.2f, b1/eps %.2f..%.2f'%(chi.min(),chi.max(),eps.min(),eps.max(),dl.min(),dl.max(),(a1/eps).min(),(a1/eps).max(),(b1/eps).min(),(b1/eps).max()))
