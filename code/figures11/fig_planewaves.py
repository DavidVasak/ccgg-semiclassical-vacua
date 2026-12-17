# === CCGG semiclassical vacua, draft V12 ===
# figures11/fig_planewaves.py
# Plane waves on torsion-free de Sitter space: amplitudes of every wave mode from deep inside to far outside the
# Hubble radius, for all helicity sectors
# Paper:  Sec. 4.5 (Late times and inhomogeneous perturbations), Fig. planewaves; Appendix planewaves
# Method: Reads the histories written by code/cosmo/planewave_modes.py (exact time dependence, see there) for
#         torsion-free de Sitter space with H = 3/8 Mp (lambda = 27/64 Mp^2), g1 = 7/3, g3 = 5/7, waves started at
#         x0 = 1000. Each curve is the total amplitude (|h|^2 + |w|^2)^(1/2) of one wave mode, divided by its
#         initial value; x = p/H decreases with time (time runs to the right). Helicity 0, parity-even block:
#         longitudinal gauge for x >= 0.3 (solid), flat gauge started at x = 3 (dotted, scaled to the largest
#         solid curve at x = 3). Grey line: 1/a = x/x0, the decay of a wave of a massless field in general relativity.
# Run:    python3 fig_planewaves.py   (from code/figures11/; writes ../../paper/fig_planewaves.pdf)
#         Needs code/cosmo/planewave_modes_<tag>_x1000.pkl for hel2_b1, hel1_b1, hel0long_b1, hel0long_b3 and
#         planewave_modes_hel0flat_b1_dS_H0.375_x3.pkl:
#         cd ../cosmo && python planewave_modes.py 1000 0.01 hel2_b1_dS_H0.375 hel1_b1_dS_H0.375 hel0long_b3_dS_H0.375
#                     && python planewave_modes.py 1000 0.3 hel0long_b1_dS_H0.375
#                     && python planewave_modes.py 3 0.01 hel0flat_b1_dS_H0.375
import pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Latin Modern Roman', 'DejaVu Serif'],
                     'mathtext.fontset': 'cm', 'font.size': 10, 'axes.linewidth': 0.6})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures

bg = 'dS_H0.375'
panels = [('hel2_b1', r'helicity $\pm2$'), ('hel1_b1', r'helicity $\pm1$'),
          ('hel0long_b1', r'helicity 0, parity even'), ('hel0long_b3', r'helicity 0, parity odd')]
cols = ['#1f4e79', '#c0504d', '#4f8f3a', '#8064a2']
fig, axs = plt.subplots(2, 2, figsize=(6.6, 4.8), sharex=True, sharey=True)
for ax, (blk, title) in zip(axs.ravel(), panels):
    d = pickle.load(open('../cosmo/planewave_modes_%s_%s_x1000.pkl' % (blk, bg), 'rb'))
    for c, md in zip(cols, d['modes']):
        tot = np.hypot(md['h'] if md['h'] is not None else 0 * md['w'], md['w'])
        ax.plot(md['x'], tot / tot[0], color=c, lw=1.0,
                label=r'$\sigma/H = %+.1f %+.0f\,\mathrm{i}$' % (md['sigma'].real, md['sigma'].imag))
    if blk == 'hel0long_b1':
        # flat gauge from x = 3, scaled to the largest solid curve at x = 3 (amplitudes of different gauges are
        # not comparable mode by mode; the dotted curves show the shape of the evolution after x = 3)
        s3 = max(np.interp(np.log(3.0), np.log(md['x'][::-1]),
                           (np.hypot(md['h'], md['w']) / np.hypot(md['h'][0], md['w'][0]))[::-1]) for md in d['modes'])
        f = pickle.load(open('../cosmo/planewave_modes_hel0flat_b1_%s_x3.pkl' % bg, 'rb'))
        for c, md in zip(cols, f['modes']):
            tot = np.hypot(md['h'], md['w'])
            ax.plot(md['x'], s3 * tot / tot[0], color=c, lw=0.9, ls=':')
    xx = np.logspace(-2, 3, 50)
    ax.plot(xx, xx / 1000, color='0.6', lw=0.7, ls='--')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(1000, 0.01); ax.set_ylim(1e-5, 30)
    ax.axvline(1, color='0.8', lw=0.6)
    ax.set_title(title, fontsize=9)
    ax.legend(fontsize=6, frameon=False, loc='lower left')
for ax in axs[1]:
    ax.set_xlabel(r'$x = p/H$  (time $\rightarrow$)')
for ax in axs[:, 0]:
    ax.set_ylabel('amplitude / initial')
fig.tight_layout()
fig.savefig('../../paper/fig_planewaves.pdf')
print('written ../../paper/fig_planewaves.pdf')
