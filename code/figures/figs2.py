# === CCGG semiclassical vacua, draft V12 ===
# figures/figs2.py
# Figures of masses, evolution and window
# Paper:  Figs. 6 (masses), 7 (nonlinear evolution), 26 (stable window)
# Method: Matplotlib.
# Run:    python3 figs2.py   (from code/figures/)
# ============================================================
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm',
                     'font.size':10,'axes.linewidth':0.6})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
cTF,cB,cA='#1f5fa8','#c8641e','#7a7a7a'; pos,neg='#2e7d32','#b22222'
# ---------- sign chart of the six squared masses around flat spacetime (g1>0)
x=np.linspace(-6,6,4801); x=x[np.abs(x)>1e-6]
m={r'$0^-$':(1+x),r'$0^+$':-(4+x)/x,r'$1a$':(x-2)*(x+1)/(2*x),r'$1b$':(x+4)*(x-2)/(4*x),r'$2a$':(x-2)/4,r'$2b$':(x-2)/(2*x)}
fig,ax=plt.subplots(figsize=(5.8,2.6))
for k,(lab,val) in enumerate(m.items()):
    yk=len(m)-1-k
    for sgn,col in ((1,pos),(-1,neg)):
        mask=np.sign(val)==sgn
        xs=np.where(mask,x,np.nan)
        ax.plot(xs,np.full_like(xs,yk),color=col,lw=9,solid_capstyle='butt')
    ax.text(-6.25,yk,lab,ha='right',va='center',fontsize=11)
for xv in (-4,-1,0,2):
    ax.axvline(xv,color='0.5',lw=0.5,ls=':')
ax.set_yticks([]); ax.set_xlim(-6,6); ax.set_ylim(-0.7,len(m)-0.3)
ax.set_xticks([-6,-4,-2,-1,0,2,4,6])
ax.set_xlabel(r'$g_3/M_{\mathrm{p}}^2$')
for s in ('left','right','top'): ax.spines[s].set_visible(False)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=pos,label=r'$m^2>0$'),Patch(color=neg,label=r'$m^2<0$ (tachyon)')],loc='upper center',bbox_to_anchor=(0.5,1.2),ncol=2,frameon=False,fontsize=9)
fig.savefig('../../paper/fig_masses.pdf',bbox_inches='tight'); plt.close(fig)
# ---------- isotropic evolution from near-flat initial data to vacuum B (sample couplings)
g1,g3,Mp,lam=7/3,5/7,1.0,0.0
def rhs(t,Y):
    H,c,cd=Y
    X=cd+H*c
    # eq (a): solve for Hdot
    br=X**2-c**4
    Ea_rest=-g1*br+Mp**2*(2*cd+2*H*c+c**2-lam)-g3/4*(3*H**2-2*cd-2*H*c-c**2)
    Hd=Ea_rest/(g3/2)
    # eq (P): solve for cdd
    cdd=(-(Mp**2+g3/4)*(c-H)/g1)-3*H*cd-(Hd+2*H**2)*c+2*c**3
    return [Hd,cd,cdd]
H0,c0=2.6e-3,1e-3
X2=((g3/4)*(H0**2-c0**2)-Mp**2*(c0**2-lam/3))/g1
cd0=np.sqrt(X2)-H0*c0
sol=solve_ivp(rhs,[0,60],[H0,c0,cd0],method='DOP853',rtol=1e-10,atol=1e-13,dense_output=True)
t=np.linspace(0,sol.t[-1],3000); H,c,cd=sol.sol(t)
cons=g1*((cd+H*c)**2-c**4)+Mp**2*(c**2-lam/3)-g3/4*(H**2-c**2)
print('end',sol.t[-1],H[-1],c[-1],' max |constraint|',np.abs(cons).max())
fig,ax=plt.subplots(figsize=(5.6,2.8))
ax.plot(t,H,color=cTF,lw=1.6,label=r'$H$ (metric)')
ax.plot(t,c,color=cB,lw=1.6,label=r'$H_\omega$ (connection)')
ax.axhline(0.912918,color=cTF,lw=0.6,ls=':'); ax.axhline(0.222442,color=cB,lw=0.6,ls=':')
ax.text(0.97*t[-1],0.912918-0.04,r'vacuum B: $H=0.913$',ha='right',va='top',fontsize=9,color=cTF); ax.text(0.97*t[-1],0.222442+0.04,r'$H_\omega=0.222$',ha='right',va='bottom',fontsize=9,color=cB)
ax.set_xlabel(r'$t\;[M_{\mathrm{p}}^{-1}]$'); ax.set_ylabel(r'rate $[M_{\mathrm{p}}]$'); ax.set_xlim(0,t[-1])
ax.legend(frameon=False,loc='center right',fontsize=9)
fig.savefig('../../paper/fig_evolution.pdf',bbox_inches='tight'); plt.close(fig)
# ---------- tachyon-free window of the modified theory in the (g3, c3) plane
fig,ax=plt.subplots(figsize=(4.6,3.4))
g=np.linspace(0,8,400)
ax.fill_between(g,np.where(g>2,-(4+g)/3,np.nan),np.where(g>2,-g/3,np.nan),color='#c9daf0',lw=0)
ax.plot(g,-(4+g)/3,color=cTF,lw=0.9); ax.plot(g,-g/3,color=cTF,lw=0.9); ax.axvline(2,color=cTF,lw=0.9,ls='--')
ax.axhline(0,color='k',lw=0.5)
ax.plot([3],[-2],'o',ms=5,mfc=cB,mec='k',mew=0.4); ax.text(3.15,-2.0,r'example',fontsize=9,va='center')
ax.text(5.2,-2.75,'no tachyons',fontsize=10,color='#123e70',ha='center',rotation=-17)
ax.text(5.0,0.35,r'CCGG ($\alpha_3=0$)',fontsize=9,ha='center')
ax.text(2.1,-4.6,r'$g_3=2M_{\mathrm{p}}^2$',fontsize=9)
ax.set_xlim(0,8); ax.set_ylim(-5,1)
ax.set_xlabel(r'$g_3/M_{\mathrm{p}}^2$'); ax.set_ylabel(r'$\alpha_3/M_{\mathrm{p}}^2$')
fig.savefig('../../paper/fig_window.pdf',bbox_inches='tight'); plt.close(fig)
