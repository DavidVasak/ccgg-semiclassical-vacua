# === CCGG semiclassical vacua, draft V12 ===
# review/ds_tors.py
# H and H_omega of the torsionful vacua
# Paper:  Sec. 3.4, eq. (kappa)
# Method: Closed-form background values for given couplings (mpmath).
# Run:    python3 ds_tors.py   (from code/review/)
# ============================================================
import mpmath as mp

def tors(G1,G3,L):
    G1,G3,L=mp.mpf(G1),mp.mpf(G3),mp.mpf(L)
    kap=(3*(4+G3)**2-64*G1*L)/(48*G1*G3)
    if kap<=0: return []
    Hb=mp.sqrt(kap); out=[]
    for s in (1,-1):
        c=(-8*G1*Hb+s*mp.sqrt(64*G1**2*Hb**2+32*G1*(4+G3)))/(16*G1)
        out.append((Hb,c))
    return out
