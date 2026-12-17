# === CCGG semiclassical vacua, draft V12 ===
# bh/figs_v04.py
# Figures of the CCGG hairy branch (V04 layout)
# Paper:  Fig. 9 (de Sitter masses); earlier layout of Figs. 18 and 19
# Method: Matplotlib; writes into paper/.
# Run:    python3 figs_v04.py   (from code/bh/)
# ============================================================
import sys, pickle, numpy as np; sys.path.insert(0,'../bh')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.linewidth':0.6,
  'xtick.major.width':0.6,'ytick.major.width':0.6,'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
INK='#0b0b0b'; MUT='#898781'; GRID='#e1e0d9'
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']        # validated order: blue, orange, purple, green
OUT='../../paper/'
lam_c=3*(4+5/7)/(16*7/3); lam_1a=3*(2-5/7)*(1+5/7)/(8*7/3)
def load(f):
    try: return pickle.load(open(f,'rb'))['pts']
    except Exception: return []
# ---------- branch figure
P=load('pol_A.pkl'); P=[p for p in P if p['R']<=3e-9]; P=sorted(P,key=lambda p:p['A'])
A=np.array([p['A'] for p in P]); L=np.array([p['lam'] for p in P])
R=load('pol_R2.pkl')+[p for p in load('pol_A.pkl') if abs(p['A']-0.03)<1e-9]; R=[p for p in R if p['R']<=5e-8]
seen={}; 
for p in R: seen[round(p['rh'],4)]=p
R=sorted(seen.values(),key=lambda p:p['rh']); rhs=np.array([p['rh'] for p in R]); Lr=np.array([p['lam'] for p in R])
FF=pickle.load(open('farfield2.pkl','rb'))
fig,ax=plt.subplots(1,3,figsize=(7.6,2.55),gridspec_kw={'width_ratios':[1,1,1.05]})
a=ax[0]
a.axhline(0,color=MUT,lw=1.0); a.text(0.3735,0.012,'SdS',fontsize=7,color=MUT)
a.plot(L[A<0],A[A<0],'-',color=C[0],lw=1.4,marker='o',ms=2.6); a.plot(L[A>0],A[A>0],'-',color=C[1],lw=1.4,marker='s',ms=2.6)
a.axvline(lam_c,color=INK,lw=0.6,ls='--'); a.text(lam_c-0.0004,A.min()*0.97,r'$\lambda_c$',ha='right',va='bottom',fontsize=8)
a.text(0.3595,A.min()*0.6,'far field\ntowards B',color=C[0],fontsize=7,ha='left')
a.text(0.3595,0.012,'far field\naway from B',color=C[1],fontsize=7,ha='left',va='bottom')
a.set_xlim(0.358,0.381); a.set_xlabel(r'$\lambda\;[M_{\rm p}^2]$'); a.set_ylabel(r'hair amplitude $A$'); a.set_title(r'(a) branch at $r_h=0.3\,M_{\rm p}^{-1}$',fontsize=9)
a=ax[1]
a.plot(rhs,Lr+0.0124*0.03,'-',color=C[2],lw=1.4,marker='o',ms=2.6,label=r'$\lambda_b(r_h)$')
a.axhline(lam_c,color=INK,lw=0.6,ls='--'); a.text(rhs.max(),lam_c+0.0005,r'$\lambda_c$ (vector torsion)',ha='right',va='bottom',fontsize=7)
a.axhline(lam_1a,color=INK,lw=0.6,ls=':'); a.text(rhs.min(),lam_1a+0.0005,r'$\lambda_{1a}$ (spin 1)',ha='left',va='bottom',fontsize=7)
a.set_xlabel(r'$r_h\;[M_{\rm p}^{-1}]$'); a.set_ylabel(r'$\lambda\;[M_{\rm p}^2]$'); a.set_title('(b) bifurcation point',fontsize=9)
a=ax[2]
for k,(key,col,lab) in enumerate([(min(FF),C[0],r'$A<0$, sign of B'),(max(FF),C[1],r'$A>0$, opposite sign')]):
    d=FF[key]; rows=d['rows']; m=rows[:,0]>d['rc']*1.5
    a.loglog(rows[m,0]/d['rc'],np.abs(rows[m,3]),color=col,lw=1.4,label=lab,ls='-' if k==0 else '--')
d=FF[min(FF)]; x=np.geomspace(4,150,10); a.loglog(x,2.2e-5*x**(d['sig']/d['H']),':',color=MUT,lw=1.0); a.text(60,3.4e-5,r'$\propto r^{\sigma_{\rm v}/H}$',color=MUT,fontsize=7.5)
a.set_xlabel(r'$r/r_c$ (beyond the cosmological horizon)'); a.set_ylabel(r'$|\beta_{\rm eff}|\;[M_{\rm p}]$'); a.legend(fontsize=7,frameon=False,loc='upper left'); a.set_title('(c) torsion beyond $r_c$',fontsize=9)
pass
fig.tight_layout(w_pad=0.8); fig.savefig(OUT+'fig_branch.pdf',bbox_inches='tight'); fig.savefig(OUT+'fig_branch.png',dpi=160,bbox_inches='tight'); plt.close(fig)
print('branch fig: %d A-points (A %.3f..%.3f, lam %.5f..%.5f); %d rh-points (rh %.3f..%.3f, lam %.5f..%.5f)'%(len(A),A.min(),A.max(),L.min(),L.max(),len(rhs),rhs.min(),rhs.max(),Lr.min(),Lr.max()))
# ---------- profiles
from prof_acc import profile
pn=P[0]; pp=P[-1]; Kn=profile(pn); Kp=profile(pp)
fig,ax=plt.subplots(1,2,figsize=(7.4,2.7))
TP=pickle.load(open('testpart.pkl','rb'))
for (key,col,ls) in ((min(TP),C[0],'-'),(max(TP),C[1],'--')):
    d=TP[key]; ax[0].plot(d['r'],100*(d['m']/d['M']-1),color=col,lw=1.3,ls=ls,label=r'$A=%+.2f$'%key)
ax[0].axhline(0,color=MUT,lw=0.6); ax[0].set_xlabel(r'$r\;[M_{\rm p}^{-1}]$'); ax[0].set_ylabel(r'$m(r)/M-1\;[\%]$'); ax[0].legend(fontsize=7,frameon=False,loc='lower left')
ax[0].set_title('(a) mass function',fontsize=9)
names=[('da1',r'$\Delta a_1$'),('da2',r'$\Delta a_2$'),('dP',r'$\Delta P$'),('dQ',r'$\Delta Q$')]
for (k,lab),col,ls in zip(names,C,['-','--','-.',':']): ax[1].plot(Kn['r'],Kn[k],color=col,lw=1.3,ls=ls,label=lab)
ax[1].axhline(0,color=MUT,lw=0.6); ax[1].set_xlabel(r'$r\;[M_{\rm p}^{-1}]$'); ax[1].set_ylabel(r'contortion $[M_{\rm p}]$'); ax[1].legend(fontsize=7,frameon=False,ncol=2)
ax[1].set_title(r'(b) torsion hair, $A=%+.2f$'%pn['A'],fontsize=9)
for a in ax:
    for K in (Kn,):
        a.axvline(0.3,color=INK,lw=0.4,ls=':'); a.axvline(K['rc'],color=INK,lw=0.4,ls=':')
    pass
fig.tight_layout(); fig.savefig(OUT+'fig_hairy.pdf',bbox_inches='tight'); fig.savefig(OUT+'fig_hairy.png',dpi=160,bbox_inches='tight'); plt.close(fig)
print('profiles: A=%.3f lam=%.5f max metric dev %.2e, max |contortion| %.3f ; A=%.3f lam=%.5f max metric dev %.2e'%(pn['A'],pn['lam'],np.abs(Kn['h']/Kn['s']**2-Kn['hS']).max(),max(np.abs(Kn[k]).max() for k,_ in names),pp['A'],pp['lam'],np.abs(Kp['h']/Kp['s']**2-Kp['hS']).max()))
pickle.dump({'Kn':Kn,'Kp':Kp},open('prof_v04.pkl','wb'))
# ---------- de Sitter masses
g1,g3=7/3,5/7
flat={'0^+':-(4+g3)/(g1*g3),'1a':(g3-2)*(g3+1)/(2*g1*g3),'1b':(g3+4)*(g3-2)/(4*g1*g3),'2a':(g3-2)/(4*g1),'2b':(g3-2)/(2*g1*g3),'0^-':(1+g3)/g1}
slope={'0^+':16/g3,'1a':4/g3,'1b':8/g3-2,'2a':2.0,'2b':4/g3,'0^-':-4.0}   # exact (code/cosmo/ds_aniso_masses.mpl)
CC=['#2a78d6','#eb6834','#1baf7a','#eda100','#e87ba4','#008300']; LS=['-','--','-.',':',(0,(5,1,1,1)),(0,(1,1))]
D=pickle.load(open('../review/ds_thresh.pkl','rb'))
fig,a=plt.subplots(figsize=(5.4,3.1)); lam=np.linspace(0,0.62,200)
a.axvspan(lam_c,3*(1+g3)/(4*g1),color='#e8f1e8',lw=0); a.text((lam_c+0.551)/2,-0.75,'stability window\nof de Sitter',ha='center',fontsize=7.5,color='#2e7d32')
a.axhline(0,color=MUT,lw=0.7)
for (k,m0),col,ls in zip(flat.items(),CC,LS):
    y=m0+slope[k]*lam/3; a.plot(lam,y,color=col,lw=1.4,ls=ls)
    lz=-3*m0/slope[k]
    if 0<lz<0.62: a.plot([lz],[0],'o',color=col,ms=3.5,mec='white',mew=0.6)
    lab=r'$%s$'%(k if '^' in k else k[0]+'_{\\rm '+k[1]+'}')
    xl=0.60; yl=m0+slope[k]*xl/3
    if yl>0.95: xl=3*(0.93-m0)/slope[k]; yl=0.93; a.text(xl-0.008,yl,lab,color=INK,fontsize=7.5,va='center',ha='right')
    else: a.text(xl+0.006,yl,lab,color=INK,fontsize=7.5,va='center')
for L_,ms in zip(D['lams'],D['rows']): a.plot([L_]*len(ms),ms,'k.',ms=2.0,zorder=5)
a.set_xlim(0,0.65); a.set_ylim(-1.2,1.0); a.set_xlabel(r'$\lambda\;[M_{\rm p}^2]$'); a.set_ylabel(r'$m^2\;[M_{\rm p}^2]$ on de Sitter')
lam_2=3*(2-g3)/(8*g1); lam_1b=3*(4+g3)*(2-g3)/(8*g1*(4-g3))
for lz,lab in ((lam_2,r'$\lambda_{2}$'),(lam_1b,r'$\lambda_{1b}$'),(lam_1a,r'$\lambda_{1a}$'),(lam_c,r'$\lambda_c$'),(0.551,r'$\lambda_{\rm ax}$')):
    a.text(lz,-1.17,lab,ha='center',fontsize=7)
fig.tight_layout(); fig.savefig(OUT+'fig_dsmasses.pdf',bbox_inches='tight'); fig.savefig(OUT+'fig_dsmasses.png',dpi=160,bbox_inches='tight'); plt.close(fig)
print('ds masses fig done')
