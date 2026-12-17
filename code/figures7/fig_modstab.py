# === CCGG semiclassical vacua, draft V12 ===
# figures7/fig_modstab.py
# Radial stability of the modified-theory black holes
# Paper:  Fig. 29
# Method: Run from code/bhm.
# Run:    python3 fig_modstab.py   (from code/figures7/)
# ============================================================
import sys, pickle, numpy as np
sys.path.insert(0,'../bhm')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.linewidth':0.6,
  'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
C=['#1f5fa8','#c8641e','#6a3d9a','#2e7d32']; MUT='#898781'; INK='#0b0b0b'; GRID='#e6e5e1'
D=pickle.load(open('../figures7/modes_mod.pkl','rb')); rb=D['rb']; Mb=D['Mb']
O=pickle.load(open('../bhm/obs1.pkl','rb')); TH=pickle.load(open('../bhm/thermo1.pkl','rb'))
O=sorted(O,key=lambda o:o['A'])
A=np.array([o['A'] for o in O]); M=np.array([o['M'] for o in O])/Mb; rh=np.array([o['rh'] for o in O]); Mg=np.array([o['Mg'] for o in O])
x=np.r_[M[A<0],1.0,M[A>0]]; Aa=np.r_[A[A<0],0,A[A>0]]
def ins(v,v0): return np.r_[v[A<0],v0,v[A>0]]
drh=ins(100*(rh/(2*Mg)-1),0); drph=ins(100*np.array([o['rph']/(3*o['Mg'])-1 for o in O]),0)
dT=ins(100*np.array([o['T']*o['M']-1 for o in O]),0)
TR=np.array(TH['rows']); dS=np.interp(Aa,TR[:,0],TR[:,3])
a2h=ins(np.array([o['a2h'] for o in O]),0); eta=ins(np.array([o['eta'] for o in O]),0)
iF=np.argmin(np.abs(Aa-TH['Af'])); xf=TH['Mmax']/Mb
fig,ax=plt.subplots(3,2,figsize=(7.4,7.6))
def deco(a):
    pass
# (a) growth rates
a=ax[0,0]; f1=np.array(D['fam1']); f2=np.array(D['fam2']); H=np.array(D['hairy'])
a.axvspan(0.3,1,color='#f6ece6',lw=0); a.axvspan(1,D['rstar']/rb,color='#f7f2e8',lw=0); a.axvspan(D['rstar']/rb,6,color='#e8f1e8',lw=0)
a.plot(f1[:,0]/rb,f1[:,1],'-',color=C[0],lw=1.4); a.plot(f2[:,0]/rb,f2[:,1],'-',color=C[1],lw=1.4)
a.plot(f1[:-1,0]/rb,f1[:-1,1],'o',color=C[0],ms=2.6); a.plot(f2[:-1,0]/rb,f2[:-1,1],'o',color=C[1],ms=2.6)
Mh=np.interp(H[:,0],A,M); a.plot(Mh,H[:,2],'D',color=C[2],ms=3.2,mfc='white',mew=0.9)
a.set_xscale('log'); a.set_xlim(0.35,6); a.set_ylim(0,1.35)
a.text(0.46,1.05,'family 2',color=C[1],fontsize=7.5); a.text(0.40,0.47,'family 1',color=C[0],fontsize=7.5)
a.text(1.08,0.52,'hairy',color=C[2],fontsize=7.5)
a.text(0.6,1.25,'2 modes',fontsize=7,color=MUT,ha='center'); a.text(2.0,1.25,'1 mode',fontsize=7,color=MUT,ha='center'); a.text(4.95,1.25,'stable',fontsize=7,color=C[3],ha='center')
a.set_xticks([0.5,1,2,4.11]); a.set_xticklabels(['0.5','1','2','4.11']); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_xlabel(r'$M/M_b$'); a.set_ylabel(r'growth rate $\Omega\;[M_{\rm p}]$'); a.set_title('(a) radial instabilities',fontsize=9); deco(a)
# common for hairy panels
def hp(a,y,lab,title,col=C[2]):
    a.axhline(0,color=MUT,lw=0.8); a.plot(x,y,'-',color=col,lw=1.4); a.plot(x[Aa<0],y[Aa<0],'o',color=col,ms=2.4); a.plot(x[Aa>0],y[Aa>0],'s',color=col,ms=2.4,mfc='white',mew=0.8)
    a.plot([1],[np.interp(0,Aa,y)],'s',color=INK,ms=4); a.plot([x[iF]],[y[iF]],'^',color=INK,ms=4.5)
    a.set_xlim(0.9875,1.0015); a.set_xlabel(r'$M/M_b$'); a.set_ylabel(lab); a.set_title(title,fontsize=9); deco(a)
    a.ticklabel_format(axis='x',useOffset=False)
a=ax[0,1]; hp(a,drh,r'$r_h/2GM-1\;[\%]$','(b) horizon radius')
a.plot(x,drph,'--',color=C[1],lw=1.1); a.text(0.9925,-7.6,r'dashed: photon sphere, $r_{\rm ph}/3GM-1$',color=C[1],fontsize=7)
a.text(0.9885,2.4,r'$\chi>0$',fontsize=7,color=C[2]); a.text(0.9885,-3.8,r'$\chi<0$',fontsize=7,color=C[2])
a=ax[1,0]; hp(a,dT,r'$T/T_{\rm S}(M)-1\;[\%]$','(c) Hawking temperature')
a=ax[1,1]; hp(a,1e4*dS,r'$[S_{\rm W}-S_{\rm W,S}(M)]\times10^{4}$','(d) Wald entropy at equal mass')
a.text(0.9935,-30,r'for scale: $S_{\rm W,S}(M_b)=-106.9$',fontsize=7,color=MUT)
a=ax[2,0]; hp(a,a2h,r'$\chi=\Delta a_2(r_h)\;[M_{\rm p}]$','(e) hair and total boost')
a.plot(x,eta,'--',color=C[3],lw=1.1); a.text(0.9885,-0.115,r'total boost $\eta_\infty$ (dashed)',fontsize=7,color=C[3])
# (f) aura profiles
from nonlin0 import solve_out, L
a=ax[2,1]
for Av,col,ls in ((-0.3327,C[2],'-'),(-0.1162,C[0],'--'),(0.0861,C[1],'-.')):
    z=[o for o in O if abs(o['A']-Av)<1e-4]
    P={round(p['A'],4):p for f in ('nlB_pos.pkl','nlB_neg.pkl') for p in pickle.load(open('../bhm/'+f,'rb'))}
    sol,d,ser=solve_out(P[Av]['z'],dense=True); r0=P[Av]['z'][4]; rr=np.linspace(r0+0.08*r0,r0+L,600); a2=np.array([sol.sol(t)[5] for t in rr])
    a.semilogy(rr-r0,np.abs(a2/d[3,0]),ls,color=col,lw=1.2,label=r'$\chi=%+.3f$'%z[0]['a2h'])
rr=np.linspace(3,10,10); a.semilogy(rr,0.03*np.exp(-0.408*(rr-3))*3/rr,':',color=MUT,lw=1)
a.text(6.2,0.006,r'$\propto e^{-m_{2b}r}/r$',fontsize=7.5,color=MUT)
a.set_xlim(0,10); a.set_ylim(1e-4,1.2); a.set_xlabel(r'$r-r_h\;[M_{\rm p}^{-1}]$'); a.set_ylabel(r'$|\Delta a_2(r)/\Delta a_2(r_h)|$')
a.legend(fontsize=7,frameon=False,loc='upper right'); a.set_title('(f) torsion aura',fontsize=9); deco(a)
fig.tight_layout(h_pad=1.0); fig.savefig('../../paper/fig_modstab.pdf',bbox_inches='tight'); fig.savefig('../../paper/fig_modstab.png',dpi=150,bbox_inches='tight')
print('done; fold at M/M_b=%.6f'%xf)
