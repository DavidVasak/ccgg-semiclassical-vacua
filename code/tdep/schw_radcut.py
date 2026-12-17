# === CCGG semiclassical vacua, draft V12 ===
# tdep/schw_radcut.py
# Residual of the radial matching along a cut in the complex Omega plane, for long matching radii
# Paper:  Sec. 7.5, 7.6 (complex rates of Schwarzschild; candidates near the lightest mass)
# Task:   V11-T9 (notes/V11_tasks.md): are the oscillating candidates box modes of the finite matching radius?
# Method: schw_cplx_track.matching with SC_CHUNK = 2 and SC_QR = 1: the span of the three regular solutions is
#         integrated to R = r_h + L with QR after each chunk, so it is kept exactly however long L is; the residual is
#         the smallest normalised singular value of W.Q (W: the three growing directions of the frozen system at R).
#         For a wave that radiates (frequency above the lightest mass) the frozen condition at R errs by
#         O(1/(R q)), q the radial wavenumber, so only long L resolve it. A genuine mode is a dip whose position
#         converges as L grows; a box mode of the finite R moves with L.
# Run:    python3 schw_radcut.py NAME RH L OMRE IM0 IM1 N   (from code/tdep/) -> prints resid along Omega = OMRE + i Im
import sys, os
os.environ['SC_CHUNK'] = '2'; os.environ['SC_QR'] = '1'
NAME, RH, L = sys.argv[1], float(sys.argv[2]), sys.argv[3]
OMRE, IM0, IM1, N = float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
sys.argv = ['schw_cplx_track.py', NAME, L, '1', '1', '1', '0', '0', 'cut']
src = open('schw_cplx_track.py').read().split("if __name__ == '__main__':")[0]
g = {'__name__': 'cut'}; exec(src, g)
import numpy as np, time
t0 = time.time()
for im in np.linspace(IM0, IM1, N):
    Om = complex(OMRE, im)
    print('%s r_h=%.3f L=%s Omega = %.5f %+.5fi  resid %.3e  (%.0f s)' % (NAME, RH, L, Om.real, Om.imag, g['resid'](RH, Om), time.time() - t0), flush=True)
