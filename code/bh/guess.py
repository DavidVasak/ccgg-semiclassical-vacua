# === CCGG semiclassical vacua, draft V12 ===
# bh/guess.py
# Initial guesses for the black-hole search
# Paper:  Sec. 5.5
# Method: Schwarzschild-de Sitter metric with K = H^2 plus the torsion of B. Output: guess.pkl.
# Run:    python3 guess.py   (from code/bh/)
# ============================================================
# initial guesses: Schwarzschild-de Sitter metric with K=H^2 plus the torsion of vacuum B (connection difference B - dS)
import sympy as sp, pickle, numpy as np, mpmath as mp
src=open('../bh/ef_check.py').read(); exec(src.split("M=sp.Rational(1,10)")[0])
Hs_,bs_,Ms_=sp.symbols('H_s beta_s M_s')
def build(sgn):
    hS=1-2*Ms_/r-Hs_**2*r**2; hdS=1-Hs_**2*r**2
    dr_tc=(-1/(1-Hs_*r)) if sgn==1 else 1/(1+Hs_*r)
    cS=lc_conn(hS,sp.Integer(sgn),0,0); cdS=lc_conn(hdS,sp.Integer(sgn),0,0); cB=lc_conn(hdS,sp.Integer(sgn),bs_,bs_*dr_tc)
    return {str(k.func):sp.simplify(cS[k]+cB[k]-cdS[k]) for k in cS}, hS
gin,hS=build(1); gout,_=build(-1)
pickle.dump({'in':gin,'out':gout,'h':hS},open('../bh/guess.pkl','wb'))
print(gin); print(gout)
