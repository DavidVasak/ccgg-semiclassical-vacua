# === CCGG semiclassical vacua, draft V12 ===
# tdep/hairy_det.py
# Radial modes of the hairy black holes (determinant)
# Paper:  Sec. 7.5
# Method: Sign changes of the pivot-basis determinant.
# Run:    python3 hairy_det.py A   (from code/tdep/)
# ============================================================
# radial modes of lambda=0 hairy black holes: sign changes of the pivot-basis determinant, L = 10 (computed range of the background)
import sys, pickle, time, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
from tdep_cx import rhs_c, pivot_c, Cf
from tdep_num import bg_sds, solve_ivp
from hairy_modes import make_bg
def det_bg(bgf,rh,Om,L=10.0,REF=None):
    Bp,r0=pivot_c(rh,Om,0.0,bgf); R=rh+L
    f=lambda x,y: np.column_stack([rhs_c(x,Om,0.0,bgf(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel()
    sol=solve_ivp(f,[r0,R],Bp.ravel().astype(complex),method='DOP853',rtol=1e-10,atol=1e-14); YR=sol.y[:,-1].reshape(10,3)
    A=np.array([rhs_c(R,Om,0.0,bgf(R),e) for e in np.eye(10)]).T
    ev,V=np.linalg.eig(A); Wl=np.linalg.inv(V); o=sorted(np.argsort(-ev.real)[:3],key=lambda i:-ev[i].real); W=Wl[o]
    W=np.array([W[i]/W[i][REF[i]] for i in range(3)]) if REF is not None else W
    return (np.linalg.det(W@YR)*np.exp(-np.sum(ev[o])*(R-r0))).real, [int(np.argmax(np.abs(W[i]))) for i in range(3)]
def scan(bgf,rh,grid):
    _,REF=det_bg(bgf,rh,grid[0]); d=[det_bg(bgf,rh,Om,REF=REF)[0] for Om in grid]; roots=[]
    for i in range(len(grid)-1):
        if np.sign(d[i])!=np.sign(d[i+1]):
            a,b,fa=grid[i],grid[i+1],d[i]
            for it in range(14):
                m=(a+b)/2; fm=det_bg(bgf,rh,m,REF=REF)[0]
                if np.sign(fm)==np.sign(fa): a,fa=m,fm
                else: b=m
            # pole or root: a root has small |det| relative to neighbours
            roots.append(((a+b)/2, abs(fm)/max(abs(d[i]),abs(d[i+1]))))
    return d,roots
G1=[0.0015,0.003,0.005,0.008,0.012,0.018,0.026,0.036,0.05]
G2=[0.30,0.34,0.38,0.41,0.44,0.47,0.50,0.54,0.58]
if __name__=='__main__':
    which=sys.argv[1]
    if which=='schw':
        cases=[('S',rh,None) for rh in (0.78,0.75)]
    else:
        P={round(p['A'],4):p for f in ('nlB_pos.pkl','nlB_neg.pkl') for p in pickle.load(open('../bhm/'+f,'rb'))}
        cases=[('H',A,P[A]['z']) for A in map(float,sys.argv[2:])]
    for kind,par,z in cases:
        t=time.time()
        if kind=='S': rh=par; bgf=lambda x,rh=rh: bg_sds(x,rh)
        else: bgf,rh=make_bg(z)
        out=[]
        for G in (G1,G2):
            d,roots=scan(bgf,rh,G); out.append((''.join('+' if x>0 else '-' for x in d),[(round(r,5),'%.0e'%q) for r,q in roots]))
        print('%s %s r_h=%.5f  fam1 grid %s roots %s | fam2 grid %s roots %s  (%.0fs)'%(kind,par,rh,out[0][0],out[0][1],out[1][0],out[1][1],time.time()-t),flush=True)
