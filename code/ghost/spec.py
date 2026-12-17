# === CCGG semiclassical vacua, draft V12 ===
# ghost/spec.py
# Linear spectrum of the full homogeneous system on vacuum B
# Paper:  Sec. 4.4 (reproduces the exponents of Table 3)
# Method: Jacobian at the fixed point restricted to the kernel of the linearised constraints; eigenvalues
#         grouped into multiplets.
# Run:    python3 spec.py   (from code/ghost/)
# ============================================================
import numpy as np, jax.numpy as jnp, sys
from hom import *
def Bstate(g1,g3,lam):
    kap=(3*(4+g3)**2-64*g1*lam)/(48*g1*g3); H=np.sqrt(kap); Hw=-H/2+np.sqrt(H**2/4+(4+g3)/(8*g1)); return H,Hw
def spectrum(g1,g3,lam,H,Hw,label):
    pars=(g1,g3/2,0.0,0.0,lam); rhs,cons,jac,jcons=make_system(pars,H)
    Z=jnp.array(flrw_point(Hw)); J=np.array(jac(Z)); Jc=np.array(jcons(Z))
    w,V=np.linalg.eig(J)
    print('==',label,'H=%.4f Hw=%.4f  |rhs|=%.1e'%(H,Hw,float(jnp.max(jnp.abs(rhs(Z))))))
    # physical subspace: kernel of Jc; restrict J there
    U,S,Vt=np.linalg.svd(Jc); r=int(np.sum(S>1e-9*S[0])); Ker=Vt[r:].T      # 60 x (60-r)
    # J should map Ker into Ker (constraints preserved); check
    leak=np.linalg.norm(Jc@J@Ker)/np.linalg.norm(J@Ker)
    Jr=np.linalg.lstsq(Ker,J@Ker,rcond=None)[0]
    wr=np.linalg.eigvals(Jr)
    print('  rank of constraint Jacobian',r,' leak %.1e'%leak)
    vals=sorted(wr,key=lambda z:(round(z.real,4),round(z.imag,4)))
    # group
    groups=[]
    for z in vals:
        for g in groups:
            if abs(g[0]-z)<1e-5: g[1]+=1; break
        else: groups.append([z,1])
    for z,m in groups: print('   sigma = %-24s x%d'%(np.round(z,4),m))
    return J,Jc,Ker,Jr
if __name__=='__main__':
    g1=7/3; g3=5/7
    for lam in (0.0,0.2,0.35):
        H,Hw=Bstate(g1,g3,lam); spectrum(g1,g3,lam,H,Hw,'B lam=%g'%lam)
