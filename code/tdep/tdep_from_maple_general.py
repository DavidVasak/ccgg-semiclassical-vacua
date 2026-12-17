# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_from_maple_general.py
# Linearised radial equations for the general torsion term c1 S.S + c2 S.S' + c3 v.v, from the Maple derivation
# Paper:  Sec. 7 (modified theory, CCGG plus the teleparallel term), Sec. 5.5; basis of the focused paper P4
# Task:   V11-T4 (notes/V11_tasks.md)
# Method: Reads tdep_derive_general.txt (tdep_derive_general.mpl, symbolic in g1, c1, c2, c3, lam, Omega),
#         substitutes numbers and writes tdep_<name>.pkl in the format of tdep_derive.py, so that tdep_num.build and
#         the mode solvers work unchanged with which = <name>.
#         --check: (i) at c1 = g3/2, c2 = c3 = 0 the equations must equal those of tdep_derive.mpl (CCGG,
#         tdep_derive_maple.txt) for g1 = 7/3 and g3 = 5/7, 3; (ii) at the example point of the modified theory,
#         g1 = 1, c1 = 3/2, c2 = 0, c3 = -2, they must equal the independent SymPy equations tdep_mod.pkl of V10.
#         Random numerical arguments, relative differences reported.
# Run:    python3 tdep_from_maple_general.py --check
#         python3 tdep_from_maple_general.py NAME G1 C1 C2 C3
import sys, pickle, random
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, convert_xor
import tdep_from_maple as T

c1, c2, c3 = sp.symbols('c1 c2 c3')
loc = dict(T.loc); loc.update({'c1': c1, 'c2': c2, 'c3': c3})

def read(fn='tdep_derive_general.txt', lc=loc):
    BG, LIN = {}, {}
    for line in open(fn):
        kind, name, txt = line.split(' ', 2)
        ex = parse_expr(txt.strip(), local_dict=lc, transformations=standard_transformations + (convert_xor,))
        (BG if kind == 'BG' else LIN)[name] = ex
    return BG, LIN

def make(G1, C1, C2, C3):
    BG, LIN = read(); sub = {T.g1: G1, c1: C1, c2: C2, c3: C3}
    return {'LIN': {k: T.tofunc(v.subs(sub)) for k, v in LIN.items()},
            'BG': {k: T.tofunc(v.subs(sub)) for k, v in BG.items()}, 'B': T.B, 'Pt': T.Pt}

def compare(old, new, label):
    worst = 0
    for trial in range(3):
        random.seed(trial)
        vals = {('b', k, n): random.uniform(0.3, 1.5) for k in T.KEYS for n in range(4)}
        vals.update({('p', k, n): random.uniform(-1, 1) for k in T.KEYS for n in range(4)})
        vals.update({'r': random.uniform(0.5, 2), 'Om': random.uniform(0.1, 1), 'lam': random.uniform(0, 0.6)})
        for part in ('LIN', 'BG'):
            for eq in old[part]:
                a = T.numeric(old[part][eq], vals); b = T.numeric(new[part][eq], vals)
                rel = abs(a - b)/max(abs(a), abs(b), 1e-300); worst = max(worst, rel)
                if rel > 1e-10: print('  %s %s %s: old %.6e new %.6e' % (label, part, eq, a.real, b.real))
    print('%s: largest relative difference %.1e' % (label, worst), flush=True)

if __name__ == '__main__':
    if sys.argv[1] == '--check':
        for G3 in (sp.Rational(5, 7), sp.Integer(3)):
            compare(T.make(sp.Rational(7, 3), G3), make(sp.Rational(7, 3), G3/2, 0, 0), 'CCGG g3 = %s vs tdep_derive.mpl' % G3)
        compare(pickle.load(open('tdep_mod.pkl', 'rb')), make(1, sp.Rational(3, 2), 0, -2), 'modified theory vs tdep_mod.pkl (SymPy, V10)')
    else:
        name = sys.argv[1]; G1, C1, C2, C3 = [sp.nsimplify(x) for x in sys.argv[2:6]]
        pickle.dump(make(G1, C1, C2, C3), open('tdep_%s.pkl' % name, 'wb'))
        print('wrote tdep_%s.pkl for g1 = %s, c = (%s, %s, %s)' % (name, G1, C1, C2, C3))
