# === CCGG semiclassical vacua, draft V12 ===
# figures/figs.py
# Figures of the homogeneous vacua
# Paper:  Figs. 8 (bifurcation diagram of CCGG), 10 (stability chart), 27 (modified theory)
# Method: Matplotlib; writes into paper/.
# Run:    python3 figs.py   (from code/figures/)
# ============================================================
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm',
                     'font.size':10,'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
cTF,cB,cA,cF='#1f5fa8','#c8641e','#2a9d8f','#b22222'
def vac(g1,Z,lam):
    """torsionful vacua: returns H, c_B, c_A (Mp=1), Z plays the role of g3 in vector/metric terms"""
    kap=(3*(4+Z)**2-64*g1*lam)/(48*g1*Z)
    H=np.where(kap>0,np.sqrt(np.abs(kap)),np.nan)
    disc=np.sqrt(64*g1**2*H**2+32*g1*(4+Z))
    return H,(-8*g1*H+disc)/(16*g1),(-8*g1*H-disc)/(16*g1)
def mixed_branch(g1,g3,Mp=1.0):
    """Vacua with vector AND axial torsion (CCGG): points (lambda, H, H-Hw) with y^2 > 0 on the curve
    64 g1 w^3 - 16 g1 h^2 w - (8Mp^2+11g3) w - (4Mp^2+g3) h = 0, y^2 = 3w^2 - h^2 - (Mp^2+g3)/(2g1)
    (derived in code/cosmo/flrw_vacua.mpl, traced in code/cosmo/mixed_vacua.mpl)."""
    out=[]
    for w in np.linspace(1e-4,3,60000):
        # quadratic in h: -16 g1 w h^2 - (4Mp^2+g3) h + 64 g1 w^3 - (8Mp^2+11 g3) w = 0
        for h in np.roots([-16*g1*w,-(4*Mp**2+g3),64*g1*w**3-(8*Mp**2+11*g3)*w]):
            if abs(h.imag)>1e-12 or h.real<=0: continue
            h=h.real; y2=3*w**2-h**2-(Mp**2+g3)/(2*g1)
            if y2<=0: continue
            lam=3/(4*g1*Mp**2)*(8*g1**2*(4*w**4-h**2*w**2)+g1*(2*Mp**2*(h**2-4*w**2)+g3*(h**2-11*w**2))+(Mp**2+g3)**2)
            out.append((lam,h,h-w))
    out.sort(); return np.array(out)
def bif(g1,g3,c3,lams,thr,labels,stabTF,stabB,pts,fname,xl,legax=1,legloc='upper right',stagger=(0,0,0,0),mixed=False):
    Z=g3+3*c3; W=g3
    fig,ax=plt.subplots(2,1,figsize=(5.6,5.2),sharex=True,gridspec_kw={'hspace':0.08})
    H,cBv,cAv=vac(g1,Z,lams)
    HT=np.where(lams>=0,np.sqrt(np.clip(lams,0,None)/3),np.nan)
    def seg(a,x,y,mask,col,lw,ls,**kw):
        y2=np.where(mask,y,np.nan); a.plot(x,y2,color=col,lw=lw,ls=ls,**kw)
    sT=stabTF(lams); sB=stabB(lams)
    for a,yT,yB,yA in ((ax[0],HT,H,H),(ax[1],0*HT,H-cBv,H-cAv)):
        seg(a,lams,yT,sT,cTF,2.2,'-'); seg(a,lams,yT,~sT,cTF,1.1,'--')
        seg(a,lams,yA,np.ones_like(lams,bool),cA,1.2,'-.')
        seg(a,lams,yB,sB,cB,2.2,'-'); seg(a,lams,yB,~sB,cB,1.1,'--')
        for x,lab in zip(thr,labels):
            a.axvline(x,color='0.55',lw=0.5,ls=':')
    for x,lab,st in zip(thr,labels,stagger):
        ax[0].text(x,1.02+0.07*st,lab,transform=ax[0].get_xaxis_transform(),ha='center',va='bottom',fontsize=10)
    # flat spacetime
    flat_stable=stabTF(np.array([0.0]))[0]
    for a in ax:
        a.plot([0],[0],'o',ms=6,mfc=(cF if not flat_stable else cTF),mec='k',mew=0.5,zorder=5)
    # verified points
    for (state,lam,stable) in pts:
        Hs,cb,ca=vac(g1,Z,np.array([lam]))
        if state=='T': y0,y1,col=np.sqrt(max(lam,0)/3),0.0,cTF
        else: y0,y1,col=Hs[0],Hs[0]-cb[0],cB
        for a,y in ((ax[0],y0),(ax[1],y1)):
            a.plot([lam],[y],'s' if state=='B' else 'o',ms=5,mfc=(col if stable else 'white'),mec=col,mew=1.0,zorder=6)
    if mixed:
        mb=mixed_branch(g1,g3)
        for a,col in ((ax[0],1),(ax[1],2)):
            a.plot(mb[:,0],mb[:,col],color='#7b3294',lw=1.1,ls=(0,(1,1.2)))
    ax[0].set_ylabel(r'$H\;[M_{\mathrm{p}}]$'); ax[1].set_ylabel(r'$H-H_\omega\;[M_{\mathrm{p}}]$')
    ax[1].set_xlabel(r'$\lambda\;[M_{\mathrm{p}}^2]$'); ax[1].set_xlim(*xl); ax[0].set_ylim(bottom=0)
    from matplotlib.lines import Line2D
    hl=[Line2D([],[],color=cTF,lw=2.2,label='torsion-free de Sitter'),Line2D([],[],color=cB,lw=2.2,label='vacuum B'),
        Line2D([],[],color=cA,lw=1.2,ls='-.',label='vacuum A'),Line2D([],[],color='k',lw=2.2,label='stable'),Line2D([],[],color='k',lw=1.1,ls='--',label='unstable')]
    if mixed: hl.insert(3,Line2D([],[],color='#7b3294',lw=1.1,ls=(0,(1,1.2)),label='vector + axial (unstable)'))
    ax[legax].legend(handles=hl,fontsize=8,frameon=False,loc=legloc,ncol=1)
    fig.savefig('../../paper/'+fname,bbox_inches='tight'); plt.close(fig)
# ---- CCGG, g1=7/3, g3=3
g1,g3=7/3,3.0
lc=3*(4+g3)/(16*g1); lax=3*(1+g3)/(4*g1); lk=3*(4+g3)**2/(64*g1); l0=3/(2*g1)
lams=np.linspace(-0.45,1.6,2000)
def maxB(l):
    H,cb,ca=vac(g1,g3,l); return 2*H**2-6*cb**2+(1+g3)/g1
print('CCGG thresholds',lc,l0,lk,lax,' min axial mass^2 of B for lambda<lambda_c:',np.nanmin(np.where(lams<lc,maxB(lams),np.nan)))
ptsC=[('B',-0.3,True),('B',0.0,True),('B',0.5,True),('T',0.5,False),('B',l0,False),('T',l0,True),('T',1.2,True),('T',1.4,False)]
bif(g1,g3,0,lams,[lc,l0,lk,lax],[r'$\lambda_c$',r'$\lambda_0$',r'$\lambda_\kappa$',r'$\lambda_{\mathrm{ax}}$'],
    lambda l:(l>lc)&(l<lax),lambda l:l<lc,ptsC,'fig_bif_ccgg.pdf',(-0.45,1.6),mixed=True)
# ---- modified theory g1=1, g3=3, c3=-2
g1m,g3m,c3m=1.0,3.0,-2.0; Zm=g3m+3*c3m
lcm=3*(4+Zm)/(16*g1m); lkm=3*(4+Zm)**2/(64*g1m); l0m=3/(2*g1m); laxm=3*(1+g3m)/(4*g1m)
print('modified thresholds',lkm,lcm,l0m,laxm)
lams2=np.linspace(-0.05,4.0,3000)
ptsM=[('T',0.1,True),('T',0.15,True),('T',0.25,False),('T',0.5,False),('T',2.0,False),('T',4.0,False),
      ('B',0.1,False),('B',0.15,False),('B',0.25,True),('B',0.5,True),('B',2.0,True),('B',3.95,True)]
bif(g1m,g3m,c3m,lams2,[lkm,lcm,l0m,laxm],[r'$\lambda_\kappa$',r'$\lambda_c$',r'$\lambda_0$',r'$\lambda_{\mathrm{ax}}$'],
    lambda l:(l>=0)&(l<lcm),lambda l:l>lcm,ptsM,'fig_bif_mod.pdf',(-0.05,4.0),legax=0,legloc='upper left',stagger=(0,1,0,0))
# ---- stability chart in (g3/Mp^2, g1 lambda/Mp^2), CCGG
x=np.linspace(0.02,12,900); y=np.linspace(-1,9,1000); X,Y=np.meshgrid(x,y)
def regions(X,Y):
    """stable homogeneous state from the closed-form spectrum (units g1 = Mp = 1, Y = g1*lambda)"""
    kap=(3*(4+X)**2-64*Y)/(48*X); h=np.sqrt(np.where(kap>0,kap,np.nan))
    C=(-8*h+np.sqrt(64*h**2+32*(4+X)))/16                       # Hw of vacuum B
    Bst=((kap>0)&(C<h)&(C>-h/2)&(2*h**2-6*C**2+(1+X)>0)          # isotropic: sigma_1, sigma_2, axial
         &((8*h**2+6*h*C-18*C**2)+2*h*X*(h+3*C)>0)                # spin 1 (the other spin-1 mass is 2H^2)
         &((8*h**2+2*h*C+2*C**2)+2*(h-C)*X*(h+C/2)>0)             # spin 2
         &((8*h**2-4*h*C-4*C**2)+2*X*(h**2+h*C+C**2)>0))
    H2=Y/3                                                       # torsion-free de Sitter
    m=[ (1+X)-4*H2, (16*H2-4-X)/X,                               # 0-, 0+
        (X-2)*(X+1)/(2*X)+4*H2/X, (X+4)*(X-2)/(4*X)+(8/X-2)*H2,  # 1a, 1b
        (X-2)/4+2*H2, (X-2)/(2*X)+4*H2/X ]                       # 2a, 2b
    Tst=(Y>0)&np.all([mi>0 for mi in m],axis=0)
    return np.where(Bst,1,np.where(Tst,2,0))
reg=regions(X,Y)
yc=3*(4+X)/16; yax=3*(1+X)/4
fig,a=plt.subplots(figsize=(5.4,4.0))
from matplotlib.colors import ListedColormap
a.contourf(X,Y,reg,levels=[-0.5,0.5,1.5,2.5],colors=['#f2f2f2','#f6d7bf','#c9daf0'])
a.plot(x,3*(4+x)/16,color=cB,lw=1.0); a.plot(x,3*(1+x)/4,color=cTF,lw=1.0)
xb=x[x>8]; a.plot(xb,3*(xb+4)*(xb-2)/(8*(xb-4)),color=cTF,lw=1.0,ls='-.')
a.plot(x,3*(4+x)**2/64,color='0.4',lw=0.8,ls='--')
a.axhline(1.5,color='k',lw=0.8,ls='-.'); a.axhline(0,color='k',lw=0.5)
a.text(11.9,1.5+0.08,r'$\lambda=\lambda_0$',ha='right',va='bottom',fontsize=9)
a.text(11.9,0.08,r'$\lambda=0$',ha='right',va='bottom',fontsize=9)
a.text(8.6,0.75,'B stable',fontsize=10,color='#7a3a0c'); a.text(8.0,4.3,'torsion-free\nde Sitter stable',fontsize=10,color='#123e70',ha='center')
a.text(6.6,7.9,'no stable\nhomogeneous state',fontsize=9,color='0.3',ha='center')
a.text(11.95,3*(4+11.95)/16-0.32,r'$\lambda_c$',color=cB,ha='right',fontsize=10)
a.text(11.9,3*(16)*(10)/(8*8)-0.45,r'$\lambda_{1b}$',color=cTF,ha='right',fontsize=10)
a.text(6.3,3*(1+6.3)/4+0.15,r'$\lambda_{\mathrm{ax}}$',color=cTF,ha='right',fontsize=10)
a.text(2.9,3*(4+2.9)**2/64+0.12,r'$\lambda_\kappa$',color='0.3',ha='right',fontsize=10)
P=[(5/7,0,'B'),(1.5,0,'B'),(3,0,'B'),(0.5,0,'B'),(3,-0.7,'B'),(3,7/6,'B'),(6,1.5,'B'),
   (1.5,1.5,'T'),(3,1.5,'T'),(3,2.8,'T'),(5/7,1.5,'X'),(0.5,1.5,'X'),(3,3.2667,'X')]
for (px,py,s) in P:
    if s=='B': a.plot(px,py,'s',ms=5,mfc=cB,mec='k',mew=0.4)
    elif s=='T': a.plot(px,py,'o',ms=5,mfc=cTF,mec='k',mew=0.4)
    else: a.plot(px,py,'x',ms=6,color='k',mew=1.0)
a.set_xlim(0,12); a.set_ylim(-1,9)
# inset: the gap near lambda_c for g3 < Mp^2/2
ins=a.inset_axes([0.06,0.66,0.25,0.25]); xi=np.linspace(0.005,0.7,400); yi=np.linspace(0.72,0.90,400); XI,YI=np.meshgrid(xi,yi)
ins.contourf(XI,YI,regions(XI,YI),levels=[-0.5,0.5,1.5,2.5],colors=['#f2f2f2','#f6d7bf','#c9daf0'])
ins.plot(xi,3*(4+xi)/16,color=cB,lw=0.8); ins.set_xlim(0,0.7); ins.set_ylim(0.72,0.90)
ins.tick_params(labelsize=6); ins.set_title(r'near $\lambda_c$, $g_3<M_{\mathrm{p}}^2/2$',fontsize=7)
a.set_xlabel(r'$g_3/M_{\mathrm{p}}^2$'); a.set_ylabel(r'$g_1\lambda/M_{\mathrm{p}}^2$')
fig.savefig('../../paper/fig_chart.pdf',bbox_inches='tight'); plt.close(fig)
print('done')
