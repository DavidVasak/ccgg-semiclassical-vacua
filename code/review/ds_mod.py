# === CCGG semiclassical vacua, draft V12 ===
# review/ds_mod.py
# Homogeneous spectrum of the modified theory
# Paper:  Sec. 7.2-7.3
# Method: ds_eigs at the example point g1 = 1, g3 = 3, c3 = -2.
# Run:    python3 ds_mod.py   (from code/review/)
# ============================================================
import sympy as sp, mpmath as mp, sys
src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]
exec(src)
G1,G3,C3=1,3,-2; Z=G3+3*C3
def run(L):
    L=sp.nsimplify(L)
    Hq=mp.sqrt(mp.mpf(L)/3)
    if L>0: analyse('modified, torsion-free dS lambda=%s H=%.4f'%(L,float(Hq)),{H:Hq,cc:Hq,g1:G1,c1:sp.Rational(G3,2),c3:C3,lam:L})
    kap=(3*(4+Z)**2-64*G1*mp.mpf(L))/(48*G1*Z)
    if kap>0:
        Hb=mp.sqrt(kap)
        for s in (1,-1):
            c=(-8*G1*Hb+s*mp.sqrt(64*G1**2*Hb**2+32*G1*(4+Z)))/(16*G1)
            if mp.im(c)!=0: continue
            analyse('modified, torsionful lambda=%s c=%.4f H=%.4f'%(L,float(c),float(Hb)),{H:Hb,cc:c,g1:G1,c1:sp.Rational(G3,2),c3:C3,lam:L})
#analyse('modified, flat',{H:0,cc:0,g1:G1,c1:sp.Rational(G3,2),c3:C3,lam:0})
for L in sys.argv[1:]: run(sp.Rational(L))
