# === CCGG semiclassical vacua, draft V12 ===
# ghost/gauge_check.py
# The zero eigenvalues are coordinate gauge
# Paper:  Sec. 4.4
# Method: Shows that the nine zero modes are spanned by the constant coordinate transformations x^a -> M^a_b
#         x^b.
# Run:    python3 gauge_check.py   (from code/ghost/)
# ============================================================
import numpy as np, jax.numpy as jnp
from evolve import Run
from spec import Bstate
g1=7/3; g3=5/7
for lam in (0.0,0.2,0.35):
    H,Hw=Bstate(g1,g3,lam); R=Run(g1,g3,lam,H,Hw)
    Z0=R.Z0; J=np.array(R.jac(jnp.array(Z0)))
    E=Z0[:12].reshape(4,3); W=Z0[12:30].reshape(6,3)
    G=[]
    for c in range(3):
        for a in range(3):
            M=np.zeros((3,3)); M[c,a]=1
            G.append(np.r_[(E@M).ravel(),(W@M).ravel(),np.zeros(30)])
    G=np.array(G).T
    zero=[k for k in range(len(R.w)) if abs(R.w[k])<1e-8]; Vz=np.real_if_close(R.V[:,zero])
    # is span(G) = zero eigenspace?
    rG=np.linalg.matrix_rank(G,1e-10); rZ=np.linalg.matrix_rank(Vz,1e-8); rGZ=np.linalg.matrix_rank(np.c_[G,Vz],1e-8)
    print('lam=%g: |J G|=%.1e  rank G=%d  zero modes=%d  rank[G,zero]=%d  max Re sigma (nonzero)=%.4f'%(lam,np.abs(J@G).max(),rG,rZ,rGZ,max(w.real for w in R.w if abs(w)>1e-8)))
