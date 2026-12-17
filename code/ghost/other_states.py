# === CCGG semiclassical vacua, draft V12 ===
# ghost/other_states.py
# Same test for torsion-free de Sitter and the q = 0 state
# Paper:  Sec. 4.4
# Method: Ghost and random perturbations.
# Run:    python3 other_states.py dS0.40|q0g3=3 seed   (from code/ghost/)
# ============================================================
# Nonlinear homogeneous evolution of the other linearly stable states with their spin-1 ghost excited:
# torsion-free de Sitter inside the window and the q = 0 state at g3 = 3 (both CCGG, g1 = 7/3).
import numpy as np, sys, time, pickle
from evolve import Run
g1=7/3
def state(name):
    if name.startswith('dS'):                      # torsion-free de Sitter, H^2 = lam/3, Hw = H
        lam=float(name[2:]); H=np.sqrt(lam/3); return dict(g3=5/7,lam=lam,H=H,Hw=H)
    if name.startswith('q0g3='):                   # q = 0 state: lam0 = 3/(2 g1), H^2 = lam0/3, torsion-free
        g3=float(name[5:]); lam=3/(2*g1); H=np.sqrt(lam/3); return dict(g3=g3,lam=lam,H=H,Hw=H)
name=sys.argv[1]; st=state(name); R=Run(g1,st['g3'],st['lam'],st['H'],st['Hw'])
print('==',name,'H=%.4f  max Re sigma (non-gauge) = %.4f'%(st['H'],max(w.real for w in R.w if abs(w)>1e-8)))
groups=[]
for w in R.w:
    if abs(w)<1e-8: continue
    for g in groups:
        if abs(g[0]-w)<1e-5: g[1]+=1; break
    else: groups.append([w,1])
osc3=[g[0] for g in groups if g[1]==3 and g[0].imag>1e-4]
print('   spin-1 oscillating sigma:',np.round(osc3,4))
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 1)
def unit(v): v=np.real(v); return v/np.max(np.abs(v[:30]))
for kind in (('ghost','random') if osc3 else ('random',)):
    for eps in (0.1,0.3,1,2,3):
        if kind=='ghost':
            V=R.modes(osc3[0]); v=unit(V@(rng.normal(size=V.shape[1])+1j*rng.normal(size=V.shape[1])))
        else: v=unit(R.Ker@rng.normal(size=R.Ker.shape[1]))
        Z,cerr=R.project(R.Z0+eps*v); d0=R.diag(Z); t0=time.time(); sol=R.evolve(Z,80.0); dE=R.diag(sol.y[:,-1])
        ok=sol.status==0 and max(abs(dE['dH']),abs(dE['sh2']),abs(dE['dSS']),abs(dE['dRR'])/max(1,abs(R.sc0['RR'])))<1e-5
        print('  %-6s eps=%-4g start dH=%+.2e sh2=%.2e dSS=%+.2e | end t=%.0f dH=%+.1e sh2=%.1e dSS=%+.1e cons=%.0e -> %s'%(kind,eps,d0['dH'],d0['sh2'],d0['dSS'],sol.t[-1],dE['dH'],dE['sh2'],dE['dSS'],dE['cons'],'back' if ok else 'LEAVES ('+sol.why+')'),flush=True)
