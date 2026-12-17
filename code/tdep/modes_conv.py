# === CCGG semiclassical vacua, draft V12 ===
# tdep/modes_conv.py
# Converged radial-mode scans
# Paper:  Sec. 7.5, Fig. 29
# Method: Pivot circle 0.1 r_h, N = 24; families 1 and 2.
# Run:    python3 modes_conv.py schw | hairy A1 A2 ...   (from code/tdep/)
# ============================================================
# converged radial-mode scans (pivot circle 0.1 r_h, N = 24): Schwarzschild and hairy black holes, lambda = 0, modified theory
import sys, pickle, time, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
import tdep_cx; tdep_cx.RHO_F[0]=0.1
tdep_cx.pivot_c.__defaults__=((('a1',1),('a2',1),('Q',1)),(('s',0),),24,0.2)
import hairy_det as H
from hairy_modes import make_bg
from tdep_num import bg_sds
G1=[0.0005,0.001,0.002,0.004,0.007,0.011,0.016,0.023,0.032,0.045,0.06,0.08,0.1,0.13,0.17,0.22,0.28,0.35,0.42]
G2=[0.25,0.30,0.34,0.38,0.41,0.44,0.47,0.50,0.54,0.58,0.63,0.70]
def run(lab,bgf,rh,grids):
    t=time.time(); res=[]
    for G in grids:
        d,roots=H.scan(bgf,rh,G); res.append([round(r,6) for r,q in roots if q<1e-2])
    print('%s r_h=%.5f roots: low grid %s | high grid %s (%.0fs)'%(lab,rh,res[0],res[1] if len(res)>1 else '-',time.time()-t),flush=True)
    return res
out={}
if sys.argv[1]=='schw':
    for rh in (0.3,0.4,0.5,0.6,0.7,0.75,0.78,0.79,0.80,0.803,0.81,1.2,2.0,3.0,3.2,3.4):
        out[rh]=run('S',lambda x,rh=rh: bg_sds(x,rh),rh,(G1,G2))
else:
    P={round(p['A'],4):p for f in ('nlB_pos.pkl','nlB_neg.pkl') for p in pickle.load(open('../bhm/'+f,'rb'))}
    for A in map(float,sys.argv[2:]):
        bgf,rh=make_bg(P[A]['z']); out[A]=(rh,run('H A=%+.4f'%A,bgf,rh,(G1,G2)))
pickle.dump(out,open('modes_conv_%s.pkl'%('_'.join(sys.argv[1:])[:40]),'wb'))
