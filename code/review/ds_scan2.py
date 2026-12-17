# === CCGG semiclassical vacua, draft V12 ===
# review/ds_scan2.py
# Stability scan of torsion-free de Sitter and of B
# Paper:  Sec. 4.3, Fig. 10
# Method: As ds_scan.py for both families.
# Run:    python3 ds_scan2.py   (from code/review/)
# ============================================================
import sympy as sp, mpmath as mp, time, sys
src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]
exec(src)
from ds_tors import tors
def tfree(G1,G3,L,tag):
    Hq=mp.sqrt(mp.mpf(L)/3)
    analyse('torsion-free dS %s g1=%s g3=%s lambda=%s H=%.4f'%(tag,G1,G3,L,float(Hq)),{H:Hq,cc:Hq,g1:G1,c1:sp.Rational(1,2)*G3,c3:0,lam:L})
def torsB(G1,G3,L,tag):
    for (Hb,c) in tors(G1,G3,L):
        analyse('torsionful %s g1=%s g3=%s lambda=%s c=%.4f H=%.4f c/H=%.3f'%(tag,G1,G3,L,float(c),float(Hb),float(c/Hb)),{H:Hb,cc:c,g1:G1,c1:sp.Rational(1,2)*G3,c3:0,lam:L})
G1=sp.Rational(7,3)
tfree(G1,6,sp.Rational(3,2)/G1,'(q=0)'); torsB(G1,6,sp.Rational(3,2)/G1,'at lambda0')
for L in [sp.Rational(1,2),sp.Rational(6,5),sp.Rational(7,5)]: tfree(G1,3,L,'')
for L in [sp.Rational(1,2),sp.Rational(-3,10)]: torsB(G1,3,L,'')
