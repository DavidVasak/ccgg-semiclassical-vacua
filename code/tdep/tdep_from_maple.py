# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_from_maple.py
# Linearised radial equations for arbitrary couplings, from the Maple derivation
# Paper:  Sec. 5.5 (radial stability), App. F; programme step 3 (scan in g3 of small black holes)
# Task:   programme step 3 (g3 scan)
# Method: Reads tdep_derive_maple.txt (written by tdep_derive.mpl, symbolic in g1, g3, lam, Omega), substitutes
#         numerical g1 and g3, and writes tdep_<name>.pkl in the format of tdep_derive.py (dict with LIN, BG, B,
#         Pt), so that tdep_num.build and the mode solver of ../sds/ work unchanged with which = <name>.
#         --check compares the Maple equations at g1 = 7/3, g3 = 5/7 and g3 = 3 with the SymPy pickles of draft
#         V10 (tdep_ccgg.pkl, tdep_ccgg3.pkl) at random numerical arguments.
# Run:    python3 tdep_from_maple.py --check
#         python3 tdep_from_maple.py NAME G1 G3        (e.g. ccgg_g0.30 2.3333333333 0.30)
import sys, pickle, random
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, convert_xor

KEYS = ('h', 's', 'a1', 'a2', 'P', 'Q')
r, Om, lam, g1, g3 = sp.symbols('r Omega lam g1 g3')
B = {k: sp.Function(k + '0')(r) for k in KEYS}
Pt = {k: sp.Function('d' + k)(r) for k in KEYS}
loc = {'r': r, 'Om': Om, 'lam': lam, 'g1': g1, 'g3': g3}
for k in KEYS:
    for n in range(4):
        loc['b_%s_%d' % (k, n)] = sp.Symbol('b_%s_%d' % (k, n))
        loc['p_%s_%d' % (k, n)] = sp.Symbol('p_%s_%d' % (k, n))


def tofunc(ex):
    """b_k_n -> n-th derivative of the background function, p_k_n -> of the perturbation"""
    rep = {}
    for k in KEYS:
        for n in range(4):
            rep[loc['b_%s_%d' % (k, n)]] = B[k] if n == 0 else sp.Derivative(B[k], (r, n))
            rep[loc['p_%s_%d' % (k, n)]] = Pt[k] if n == 0 else sp.Derivative(Pt[k], (r, n))
    return ex.xreplace(rep)


def read():
    BG, LIN = {}, {}
    for line in open('tdep_derive_maple.txt'):
        kind, name, txt = line.split(' ', 2)
        ex = parse_expr(txt.strip(), local_dict=loc, transformations=standard_transformations + (convert_xor,))
        (BG if kind == 'BG' else LIN)[name] = ex
    return BG, LIN


def make(G1, G3):
    BG, LIN = read()
    sub = {g1: G1, g3: G3}
    return {'LIN': {k: tofunc(v.subs(sub)) for k, v in LIN.items()},
            'BG': {k: tofunc(v.subs(sub)) for k, v in BG.items()}, 'B': B, 'Pt': Pt}


def numeric(ex, vals):
    """evaluate an expression with Function/Derivative objects at random numbers"""
    rep = {}
    for k in KEYS:
        for n in (3, 2, 1):
            rep[sp.Derivative(B[k], (r, n))] = vals[('b', k, n)]
            rep[sp.Derivative(Pt[k], (r, n))] = vals[('p', k, n)]
    ex = ex.subs(rep)
    ex = ex.subs({B[k]: vals[('b', k, 0)] for k in KEYS}).subs({Pt[k]: vals[('p', k, 0)] for k in KEYS})
    return complex(ex.subs({r: vals['r'], sp.Symbol('Omega'): vals['Om'], Om: vals['Om'], sp.Symbol('lam'): vals['lam']}).evalf())


if __name__ == '__main__':
    if sys.argv[1] == '--check':
        for name, G1, G3 in (('ccgg', sp.Rational(7, 3), sp.Rational(5, 7)), ('ccgg3', sp.Rational(7, 3), sp.Integer(3))):
            old = pickle.load(open('tdep_%s.pkl' % name, 'rb'))
            new = make(G1, G3)
            worst = 0
            for trial in range(3):
                random.seed(trial)
                vals = {('b', k, n): random.uniform(0.3, 1.5) for k in KEYS for n in range(4)}
                vals.update({('p', k, n): random.uniform(-1, 1) for k in KEYS for n in range(4)})
                vals.update({'r': random.uniform(0.5, 2), 'Om': random.uniform(0.1, 1), 'lam': random.uniform(0, 0.6)})
                for part in ('LIN', 'BG'):
                    for eq in old[part]:
                        a = numeric(old[part][eq], vals); b = numeric(new[part][eq], vals)
                        rel = abs(a - b) / max(abs(a), abs(b), 1e-300)
                        worst = max(worst, rel)
                        if rel > 1e-10:
                            print('  %s %s %s: V10 %.6e  Maple %.6e  ratio %.6f' % (name, part, eq, a.real, b.real, (b / a).real if a else float('nan')))
            print('%s: largest relative difference between V10 (SymPy) and Maple equations: %.1e' % (name, worst))
    else:
        name, G1, G3 = sys.argv[1], sp.nsimplify(sys.argv[2]), sp.nsimplify(sys.argv[3])
        pickle.dump(make(G1, G3), open('tdep_%s.pkl' % name, 'wb'))
        print('wrote tdep_%s.pkl for g1 = %s, g3 = %s' % (name, G1, G3))
