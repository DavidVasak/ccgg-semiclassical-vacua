# === CCGG semiclassical vacua, draft V12 ===
# figures10/fig_ghost_toy.py
# Toy model of a ghost: runaway without expansion, decay with expansion
# Paper:  Fig. 12 (Sec. 4.4)
# Method: Ordinary oscillator x (frequency w) and ghost y (2w) coupled by g x^2 y; integrated with and
#         without the friction 3H d/dt.
# Run:    python3 fig_ghost_toy.py   (from code/figures10/)
# ============================================================
# Fig. (ghost toy model): an ordinary oscillator x and a ghost y with a cubic coupling,
#   L = (1/2) x'^2 - (1/2) w^2 x^2 - (1/2) y'^2 + (1/2) (2w)^2 y^2 - g x^2 y ,
# which conserves E = (1/2)(x'^2 + w^2 x^2) - (1/2)(y'^2 + 4 w^2 y^2) + g x^2 y. Because the ghost frequency is
# twice the ordinary one, energy flows resonantly and both amplitudes grow together (runaway) although E stays fixed.
# In an expanding universe both fields obey the same equations with the friction term 3H d/dt; then both decay.
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,
  'axes.linewidth':0.6,'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
C=['#1f5fa8','#c8641e']; MUT='#898781'; GRID='#e6e5e1'
w=1.0; g=0.2
def rhs(t,u,H):
    x,xd,y,yd=u
    return [xd, -3*H*xd - w**2*x - 2*g*x*y, yd, -3*H*yd - 4*w**2*y + g*x**2]
def blow(t,u,H): return 50-max(abs(u[0]),abs(u[2]))
blow.terminal=True
u0=[0.3,0.0,0.05,0.0]
fig,ax=plt.subplots(1,2,figsize=(7.4,2.6),sharey=True)
for a,H,title in ((ax[0],0.0,r'(a) no expansion, $H=0$'),(ax[1],0.05,r'(b) expanding, $H=0.05\,\omega$')):
    s=solve_ivp(rhs,(0,150),u0,args=(H,),rtol=1e-10,atol=1e-12,max_step=0.05,events=blow)
    t=s.t; x,xd,y,yd=s.y
    Ex=0.5*(xd**2+w**2*x**2); Ey=0.5*(yd**2+4*w**2*y**2)          # energies of the two oscillators (y enters E with a minus sign)
    a.semilogy(t,np.sqrt(2*Ex)/w,color=C[0],lw=1.3,label=r'ordinary mode $x$')
    a.semilogy(t,np.sqrt(2*Ey)/(2*w),color=C[1],lw=1.3,label=r'ghost $y$')
    a.set_title(title,fontsize=9); a.set_xlabel(r'time $\omega t$'); a.set_xlim(0,150)
    if H==0.0: a.annotate('runaway',xy=(t[-1],8),xytext=(t[-1]-55,15),fontsize=8,color=MUT,arrowprops=dict(arrowstyle='->',color=MUT,lw=0.7))
ax[0].set_ylabel('amplitude'); ax[0].set_ylim(1e-4,60); ax[1].legend(fontsize=7.5,frameon=False,loc='upper right')
fig.tight_layout(); fig.savefig('../../paper/fig_ghost_toy.pdf'); fig.savefig('../../paper/fig_ghost_toy.png',dpi=160)
print('runaway time', s.t[-1] if False else '')
