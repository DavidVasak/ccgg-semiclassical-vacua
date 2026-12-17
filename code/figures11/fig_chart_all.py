# === CCGG semiclassical vacua, draft V12 ===
# figures11/fig_chart_all.py
# Stable homogeneous states of CCGG for all signs of the couplings
# Paper:  Sec. 4.3 (Results), Fig. chartall; programme step B1 (scan of the couplings, including g1 g3 < 0 and
#         lambda < 0)
# Method: The closed-form spectrum of all homogeneous perturbations (code/cosmo/iso_perturbations.mpl,
#         code/cosmo/ds_aniso_masses.mpl), evaluated on a grid in (g3/Mp^2, g1 lambda/Mp^2) for g1 = +1 and -1
#         (by the scaling symmetry every |g1| is equivalent; Mp = 1). A state is stable if every squared mass of
#         sigma^2 + 3H sigma + m^2 = 0 is positive and the vector-metric exponents sigma_1, sigma_2 are negative.
#         Torsion-free de Sitter space: lambda > 0, H^2 = lambda/3, the six masses of Eq. (dSlines) and (dSmasses).
#         Torsionful vacua: H^2 = kappa > 0, both roots Hw of Eq. (Hc) (A and B), the isotropic exponents and the
#         masses of Eq. (ABaniso). Torsion-free anti-de Sitter space (lambda < 0) has no spatially flat slicing with
#         real H and is not covered.
# Run:    python3 fig_chart_all.py   (from code/figures11/; writes ../../paper/fig_chart_all.pdf)
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm',
                     'font.size':10,'axes.linewidth':0.6})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures


def regions(X, Y, g1):
    """0 none, 1 torsionful vacuum (B or A) stable, 2 torsion-free de Sitter stable, 3 both"""
    lam = Y/g1
    with np.errstate(all='ignore'):
        # torsion-free de Sitter
        H2 = lam/3
        m = [(1 + X)/g1 - 4*H2, (16*g1*H2 - 4 - X)/(g1*X),
             (-2 + (8*H2*g1 - X) + X**2)/(2*g1*X), (X**2 + 2*(1 - 4*H2*g1)*X + 32*H2*g1 - 8)/(4*g1*X),
             (8*H2*g1 - 2 + X)/(4*g1), (8*H2*g1 - 2 + X)/(2*g1*X)]
        T = (lam > 0) & np.all([mi > 0 for mi in m], axis=0)
        # torsionful vacua
        kap = (3*(4 + X)**2 - 64*g1*lam)/(48*g1*X)
        h = np.sqrt(np.where(kap > 0, kap, np.nan))
        disc = np.sqrt(64*g1**2*h**2 + 32*g1*(4 + X) + 0j)
        Bst = np.zeros_like(X, dtype=bool)
        for sgn in (+1, -1):
            w = ((-8*g1*h + sgn*disc)/(16*g1))
            ok = (kap > 0) & (np.abs(w.imag) < 1e-12); w = w.real
            iso = (2*(w - h) < 0) & (-(h + 2*w) < 0) & (2*h**2 - 6*w**2 + (1 + X)/g1 > 0)
            s1 = ((8*h**2 + 6*h*w - 18*w**2) + 2*X*h*(h + 3*w))/(4 + X) > 0
            s2 = ((8*h**2 + 2*h*w + 2*w**2) + X*(h - w)*(2*h + w))/(4 + X) > 0
            s2b = (4*(2*h**2 - h*w - w**2) + 2*X*(h**2 + h*w + w**2))/(4 + X) > 0
            Bst |= ok & iso & s1 & s2 & s2b
    return np.where(Bst & T, 3, np.where(Bst, 1, np.where(T, 2, 0)))


x = np.linspace(-8, 12, 1001); y = np.linspace(-6, 9, 901); X, Y = np.meshgrid(x, y)
x = x[np.abs(x) > 1e-9]
fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.0), sharey=True)
cols = ['#f2f2f2', '#f6d7bf', '#c9daf0', '#b9a3d6']
for a, g1, ttl in ((ax[0], 1.0, r'(a) $g_1 > 0$'), (ax[1], -1.0, r'(b) $g_1 < 0$')):
    R = regions(X, Y, g1)
    a.contourf(X, Y, R, levels=[-0.5, 0.5, 1.5, 2.5, 3.5], colors=cols)
    a.axhline(0, color='k', lw=0.5); a.axvline(0, color='k', lw=0.5)
    a.axhline(1.5*np.sign(g1), color='k', lw=0.8, ls='-.')
    a.set_title(ttl, fontsize=10); a.set_xlabel(r'$g_3/M_{\mathrm{p}}^2$')
    a.set_xlim(-8, 12); a.set_ylim(-6, 9)
ax[0].set_ylabel(r'$g_1\lambda/M_{\mathrm{p}}^2$')
from matplotlib.patches import Patch
ax[1].legend(handles=[Patch(color=cols[1], label='torsionful vacuum stable'), Patch(color=cols[2], label='torsion-free de Sitter stable'),
                      Patch(color=cols[3], label='both stable'), Patch(color=cols[0], label='no stable homogeneous state')],
             fontsize=7.5, frameon=False, loc='upper right')
fig.savefig('../../paper/fig_chart_all.pdf', bbox_inches='tight'); plt.close(fig)
# report the stable fractions per quadrant
for g1 in (1.0, -1.0):
    R = regions(X, Y, g1)
    for qx, qy, nm in ((X > 0, Y > 0, 'g3>0, g1 lam>0'), (X > 0, Y < 0, 'g3>0, g1 lam<0'), (X < 0, Y > 0, 'g3<0, g1 lam>0'), (X < 0, Y < 0, 'g3<0, g1 lam<0')):
        msk = qx & qy
        print('g1=%+.0f %-16s: torsionful %.2f, de Sitter %.2f, both %.3f, none %.2f' % (g1, nm, np.mean(R[msk] == 1), np.mean(R[msk] == 2), np.mean(R[msk] == 3), np.mean(R[msk] == 0)))
