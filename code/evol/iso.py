# === CCGG semiclassical vacua, draft V12 ===
# evol/iso.py
# Isotropic homogeneous evolution (H, H_omega, axial y)
# Paper:  Sec. 4.2 (nonlinear decay of flat space into B, Fig. 7)
# Method: First-order system for H, c = H_omega, dc/dt, y, dy/dt from eqs. (a), (P), (Q) of Sec. 3; the
#         Friedmann constraint fixes dc/dt initially and is monitored.
# Run:    python3 iso.py   (from code/evol/)
# ============================================================
import numpy as np
from scipy.integrate import solve_ivp
# Isotropic homogeneous equations (a), (P), (Q) of Sec. 3 with c = H_omega and y the axial torsion. H is evolved
# by eq. (a); the Friedmann constraint (n) is not used in the evolution, only to set initial data and to
# monitor.
def make(g1,g3,lam,Mp=1.0):
    def rhs(t,Y):
        H,c,cd,y,yd=Y
        X=cd+H*c; Yy=yd+H*y
        br=X**2-Yy**2-c**4+6*c**2*y**2-y**4
        rest=-g1*br+Mp**2*(2*cd+2*H*c+c**2-y**2-lam)-g3/4*(3*H**2-2*cd-2*H*c-c**2+4*y**2)
        Hd=rest/(g3/2)
        cdd=-(Mp**2+g3/4)*(c-H)/g1-3*H*cd-(Hd+2*H**2)*c+2*c**3-6*c*y**2
        ydd=-(Mp**2+g3)*y/g1-3*H*yd-(Hd+2*H**2)*y+6*c**2*y-2*y**3
        return [Hd,cd,cdd,yd,ydd]
    def constraint(Y):
        H,c,cd,y,yd=Y
        return g1*((cd+H*c)**2-(yd+H*y)**2-c**4+6*c**2*y**2-y**4)+Mp**2*(c**2-y**2-lam/3)-g3/4*(H**2-c**2+4*y**2)
    return rhs,constraint
# Initial data on the constraint surface: solve the Friedmann constraint for dc/dt.
def initial(g1,g3,lam,H,c,y,yd,Mp=1.0,branch=1):
    # solve the constraint for cd
    A=g1; Yy=yd+H*y
    rest=-g1*Yy**2-g1*(c**4-6*c**2*y**2+y**4)+Mp**2*(c**2-y**2-lam/3)-g3/4*(H**2-c**2+4*y**2)
    X=branch*np.sqrt(max(-rest/A,0)); return [H,c,X-H*c,y,yd]
