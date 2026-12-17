# === CCGG semiclassical vacua, draft V12 ===
# figures9/fig_ghost.py
# Figure of the nonlinear ghost test
# Paper:  Fig. 14
# Method: Panel (a) from ghost_series.pkl, panel (b) from gr_*.pkl; writes into paper/.
# Run:    python3 fig_ghost.py   (from code/figures9/)
# ============================================================
# Fig. (ghost): nonlinear homogeneous evolution of vacuum B with the spin-1 ghost excited (lambda = 0) and the basin of B.
# (a) decay of the torsion deviation |d(S.S)|/|S.S| (solid) and of the shear sigma/H (dashed) for five amplitudes;
# (b) initial size of every perturbation of the battery at lambda = 0 and 0.2, returned (filled) or left (open).
import pickle, glob, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.linewidth':0.6,
  'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']; MUT='#898781'; INK='#0b0b0b'; GRID='#e6e5e1'
BLUES=['#c9d9ee','#93b4dc','#5f8fc8','#2f6aaf','#163f74']          # sequential ramp for the amplitude
S=pickle.load(open('../ghost/ghost_series.pkl','rb')); H=S['H']
fig,ax=plt.subplots(1,2,figsize=(7.4,2.9))
a=ax[0]
for (eps,r),col in zip(S['runs'],BLUES):
    t=r[:,0]*H
    # cut each curve where it first reaches the round-off floor (1e-9 for S.S, 1e-7 for sigma = sqrt of a 1e-14 quantity)
    k1=np.argmax(r[:,3]<1e-9) if np.any(r[:,3]<1e-9) else len(t); k2=np.argmax(r[:,2]<1e-7) if np.any(r[:,2]<1e-7) else len(t)
    a.semilogy(t[:k1],r[:k1,3],'-',color=col,lw=1.4,label=r'$\varepsilon=%g$'%eps)
    a.semilogy(t[:k2],np.maximum(r[:k2,2],1e-12),'--',color=col,lw=0.9)
a.set_xlim(0,20); a.set_ylim(1e-9,30); a.set_xlabel(r'Hubble times $Ht$'); a.set_ylabel('deviation from B')
a.legend(fontsize=7,frameon=False,loc='upper right',title=r'ghost amplitude',title_fontsize=7)
a.set_title(r'(a) ghost excited, $\lambda=0$',fontsize=9)
a=ax[1]
mk={'ghost':'o','ghost+pos':'s','random':'^'}; lab={'ghost':'ghost','ghost+pos':'ghost + positive mode','random':'random'}
seen=set()
for lam,col in ((0.0,C[0]),(0.2,C[1])):
    for f in sorted(glob.glob('../ghost/gr_*_%g_s*.pkl'%lam)):
        kind=f.split('/')[-1].split('_')[1]
        for rec in pickle.load(open(f,'rb')):
            eps,d0,dE,ok,tend=rec[:5]
            if len(rec)>5 and rec[5]=='wall time': continue
            if not np.isfinite(d0['dH']): continue
            from math import sqrt
            Hh={0.0:0.9129175,0.2:0.6783}[lam]; SS={0.0:0.7151,0.2:0.2536}[lam]
            x=abs(d0['dH'])/Hh; y=abs(d0['dSS'])/SS
            okk=ok or (tend>=59.9 and max(abs(dE['dH']),abs(dE['sh2']),abs(dE['dSS']))<1e-3)
            key=(lam,okk)
            a.loglog(max(x,1e-4),max(y,1e-4),mk[kind],ms=4.5,mfc=col if okk else 'white',mec=col,mew=0.9,
                     label=(r'$\lambda=%g$, %s'%(lam,'returned' if okk else 'left')) if key not in seen else None)
            seen.add(key)
a.axvline(1,color=MUT,lw=0.6,ls=':'); a.axhline(1,color=MUT,lw=0.6,ls=':')
a.set_xlabel(r'initial $|\delta H|/H$'); a.set_ylabel(r'initial $|\delta(S\!\cdot\!S)|/|S\!\cdot\!S|$')
a.set_title('(b) basin of vacuum B',fontsize=9); a.legend(fontsize=7,frameon=False,loc='upper left')
fig.tight_layout(); fig.savefig('../../paper/fig_ghost.pdf'); fig.savefig('../../paper/fig_ghost.png',dpi=160)
