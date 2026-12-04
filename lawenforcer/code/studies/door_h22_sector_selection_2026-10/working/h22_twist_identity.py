"""h22_twist_identity.py -- test T1 of KILL_TESTS.txt (door H22-dagger scoping, 14 Oct 2026).

Exact group theory of the Z3 holonomy sectors of G = SU(4) x SU(2)_L x SU(2)_R on an internal space with
pi_1 = Z3 (L(3,1) as in Test S). Every quantity is an integer count of weights, so the arithmetic is exact.

  P  projection facts (must reproduce the record: TOP sec. 3, prop:chargebit, KK repair N3)
  T  twist counts per field and sector; the 3/4 identity t(B-I-I) = (3/4) t(D-I-I) for the cone content
  L  linear-programming separability: can any linear weight (one coefficient per field) make B-I-I the strict
     unique maximiser or minimiser over the 16 sectors? Cone content (decisive) and linear-menu content (contrast)
  H  sympy: convexity of the no-boundary exponent (a+bu)^2/(c+du) along the segment A-I-I -> D-I-I

Run with the Codex 3.12 runtime; numpy, scipy and sympy come from SR/scripts/_deps (inserted below).
Output: h22_twist_identity_output.txt beside this file (the script writes it itself, LF line endings).
"""
import os
import sys
import io
import itertools
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
DEPS = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'scripts', '_deps'))
sys.path.insert(0, DEPS)

import numpy as np                      # noqa: E402
import scipy                            # noqa: E402
from scipy.optimize import linprog      # noqa: E402
import sympy as sp                      # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


# ----------------------------------------------------------------------------------------------------------------
# Sectors. An element of order dividing 3 in a maximal torus is a vector of exponents k (mod 3) of w = exp(2 pi i/3).
# ----------------------------------------------------------------------------------------------------------------
SU4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'Binv': (2, 2, 2, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}
SU2 = {'I': (0, 0), 'w': (1, 2)}


def check_su4_classes():
    """All multisets of 4 exponents in Z3 with sum = 0 mod 3: exactly the five classes above."""
    found = set()
    for k in itertools.product(range(3), repeat=4):
        if sum(k) % 3 == 0:
            found.add(tuple(sorted(k)))
    listed = {tuple(sorted(v)) for v in SU4.values()}
    return found == listed, sorted(found)


# ----------------------------------------------------------------------------------------------------------------
# Representations: weights as functions of the exponent vectors.
# ----------------------------------------------------------------------------------------------------------------
def su4_weights(rep, e):
    e = list(e)
    if rep == '1':
        return [0]
    if rep == '4':
        return [x % 3 for x in e]
    if rep == '4b':
        return [(-x) % 3 for x in e]
    if rep == '6':
        return [(e[i] + e[j]) % 3 for i in range(4) for j in range(i + 1, 4)]
    if rep == '10':
        return [(e[i] + e[j]) % 3 for i in range(4) for j in range(i, 4)]
    if rep == '10b':
        return [(-(e[i] + e[j])) % 3 for i in range(4) for j in range(i, 4)]
    if rep == '15':
        return [(e[i] - e[j]) % 3 for i in range(4) for j in range(4) if i != j] + [0, 0, 0]
    raise ValueError(rep)


def su2_weights(rep, f):
    f1, f2 = f
    if rep == '1':
        return [0]
    if rep == '2':
        return [f1 % 3, f2 % 3]
    if rep == '3':
        return [(f1 - f2) % 3, 0, (f2 - f1) % 3]
    raise ValueError(rep)


def weights(field, sector):
    r4, rL, rR = field
    s4, sL, sR = sector
    out = []
    for a in su4_weights(r4, SU4[s4]):
        for b in su2_weights(rL, SU2[sL]):
            for c in su2_weights(rR, SU2[sR]):
                out.append((a + b + c) % 3)
    return out


def twist(field, sector):
    return sum(1 for w in weights(field, sector) if w != 0)


def dim(field):
    return len(weights(field, ('A', 'I', 'I')))


SECTORS_ALL = [(a, b, c) for a in SU4 for b in SU2 for c in SU2]
# merge B and B^-1 (orientation-preserving diffeomorphism of L(3,1) inverting the deck generator)
SECTORS = [s for s in SECTORS_ALL if s[0] != 'Binv']


def name(s):
    return '%s-%s-%s' % s


# Field contents ----------------------------------------------------------------------------------------------------
CONE = {  # Test S's declared bulk content (sec. 0.3 and sec. 1.4 there)
    'gauge (15,1,1)': ('15', '1', '1'),
    'gauge (1,3,1)': ('1', '3', '1'),
    'gauge (1,1,3)': ('1', '1', '3'),
    'X_R (4b,1,2)': ('4b', '1', '2'),
    'X_L (4,2,1)': ('4', '2', '1'),
}
CONE_EXTRA = {
    'Phi (1,2,2)': ('1', '2', '2'),
    'Sigma (15,2,2)': ('15', '2', '2'),
}
BULK_FAMILY = {  # a bulk 16 (not in Test S, where families sit on a brane): fermions, same SU(4) content as X
    'psi_L (4,2,1)': ('4', '2', '1'),
    'psi_R (4b,1,2)': ('4b', '1', '2'),
}
LINEAR_MENU = {  # strict-K2-admissible content of the linear Majorana arena
    'gauge (15,1,1)': ('15', '1', '1'),
    'gauge (1,3,1)': ('1', '3', '1'),
    'gauge (1,1,3)': ('1', '1', '3'),
    'Delta_R (10,1,3)': ('10', '1', '3'),
    'Delta_L (10b,3,1)': ('10b', '3', '1'),
    'S6 (6,1,1)': ('6', '1', '1'),
    'Phi (1,2,2)': ('1', '2', '2'),
    'Sigma (15,2,2)': ('15', '2', '2'),
}


def twist_table(content):
    return {s: [twist(f, s) for f in content.values()] for s in SECTORS}


def lp_separable(content, target=('B', 'I', 'I'), sense='max'):
    """Is there c with c.(t(target) - t(s)) >= 1 (max) or <= -1 (min) for all s != target?  (scale-free strictness)"""
    T = twist_table(content)
    tt = np.array(T[target], dtype=float)
    rows = []
    for s in SECTORS:
        if s == target:
            continue
        d = tt - np.array(T[s], dtype=float)
        rows.append(-d if sense == 'max' else d)       # -c.d <= -1  <=>  c.d >= 1 ; or c.d <= -1
    A_ub = np.array(rows)
    b_ub = -np.ones(len(rows))
    n = len(tt)
    res = linprog(c=np.zeros(n), A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * n, method='highs')
    return res.status == 0, (res.x if res.status == 0 else None), res.status


def lp_separable_types(content, types, target=('B', 'I', 'I'), sense='max'):
    """The same LP with coefficients shared within a type (e.g. all vectors one coefficient, all scalars another)."""
    T = twist_table(content)
    keys = list(content.keys())
    tnames = sorted(set(types.values()))

    def vec(s):
        v = np.zeros(len(tnames))
        for i, k in enumerate(keys):
            v[tnames.index(types[k])] += T[s][i]
        return v
    tt = vec(target)
    rows = []
    for s in SECTORS:
        if s == target:
            continue
        d = tt - vec(s)
        rows.append(-d if sense == 'max' else d)
    res = linprog(c=np.zeros(len(tnames)), A_ub=np.array(rows), b_ub=-np.ones(len(rows)),
                  bounds=[(None, None)] * len(tnames), method='highs')
    return res.status == 0, tnames, (res.x if res.status == 0 else None)


def main():
    say('h22_twist_identity.py  (door H22-dagger, test T1 of KILL_TESTS.txt)')
    say('python', sys.version.split()[0], '| numpy', np.__version__, '| scipy', scipy.__version__,
        '| sympy', sp.__version__)
    say('')

    # ------------------------------------------------------------------------------------------------------------
    say('=' * 100)
    say('P. Classes and projection facts')
    say('=' * 100)
    ok, found = check_su4_classes()
    say('SU(4) classes of order dividing 3 (exponent multisets, sum = 0 mod 3):', found, '-> five classes:', ok)
    say('sectors: %d classes, %d after merging B with B^-1' % (len(SECTORS_ALL), len(SECTORS)))
    say('')
    hdr = '%-10s %6s %8s %10s %12s %12s %10s %12s' % ('sector', 'ungauge', 'SU3xSU2L', 'Higgs zm',
                                                         'X_R zm', 'X_R lepton', '(6,1,1)zm', '(10,1,3)zm')
    say(hdr)
    facts = {}
    for s in SECTORS:
        ung = sum(dim(f) - twist(f, s) for f in [CONE['gauge (15,1,1)'], CONE['gauge (1,3,1)'],
                                                   CONE['gauge (1,1,3)']])
        e = SU4[s[0]]
        su3_l = (e[0] == e[1] == e[2]) and s[1] == 'I'
        hz = dim(('1', '2', '2')) - twist(('1', '2', '2'), s)
        # X_R (4b,1,2): components (i, a); zero mode iff (-e_i + f_a) = 0 mod 3
        xr = [(i, a) for i in range(4) for a in range(2) if ((-e[i] + SU2[s[2]][a]) % 3) == 0]
        lep = len(xr) > 0 and all(i == 3 for (i, a) in xr)
        z6 = dim(('6', '1', '1')) - twist(('6', '1', '1'), s)
        z10 = dim(('10', '1', '3')) - twist(('10', '1', '3'), s)
        facts[s] = dict(ung=ung, su3l=su3_l, hz=hz, xr=len(xr), lep=lep, z6=z6, z10=z10)
        say('%-10s %6d %8s %10d %12d %12s %10d %12d' % (name(s), ung, su3_l, hz, len(xr), lep, z6, z10))
    say('')
    sm_ok = [s for s in SECTORS if facts[s]['su3l'] and facts[s]['hz'] > 0]
    sm_lep = [s for s in sm_ok if facts[s]['lep']]
    say('sectors keeping SU(3) x SU(2)_L and a (1,2,2) zero mode:', [name(s) for s in sm_ok])
    say('  ... of which with purely leptonic (4b,1,2) zero modes:', [name(s) for s in sm_lep])
    p1 = (sm_lep == [('B', 'I', 'I')])
    free6 = sorted({s[0] for s in SECTORS if facts[s]['z6'] == 0})
    p2 = (free6 == ['B'])
    say('SU(4) classes with no (6,1,1) zero mode (free on V+ = R^6):', free6)
    say('PROJECTION CHECKS: B-I-I unique SM-compatible colour projector: %s ; B unique free on V+: %s'
        % ('PASS' if p1 else 'FAIL', 'PASS' if p2 else 'FAIL'))
    say('')

    # ------------------------------------------------------------------------------------------------------------
    say('=' * 100)
    say('T. Twist counts t(field, sector) = number of components with a non-trivial character')
    say('=' * 100)
    allf = {}
    allf.update(CONE)
    allf.update(CONE_EXTRA)
    allf.update({k: v for k, v in LINEAR_MENU.items() if k not in allf})
    keys = list(allf.keys())
    say('%-10s ' % 'sector' + ' '.join('%9s' % k.split()[0] for k in keys))
    say('%-10s ' % '(dim)' + ' '.join('%9d' % dim(allf[k]) for k in keys))
    for s in SECTORS:
        say('%-10s ' % name(s) + ' '.join('%9d' % twist(allf[k], s) for k in keys))
    say('')
    say('The 3/4 identity t(B-I-I) = (3/4) t(D-I-I), field by field:')
    ident_ok = True
    for k, f in list(CONE.items()) + list(CONE_EXTRA.items()) + list(BULK_FAMILY.items()):
        tb, td = twist(f, ('B', 'I', 'I')), twist(f, ('D', 'I', 'I'))
        r = Fraction(tb, td) if td else None
        hold = (4 * tb == 3 * td)
        ident_ok = ident_ok and hold
        say('  %-18s t(B-I-I) = %3d  t(D-I-I) = %3d  ratio %-6s %s' % (k, tb, td, r, 'holds' if hold else 'FAILS'))
    say('  contrast (linear menu, not required to hold):')
    for k in ['Delta_R (10,1,3)', 'Delta_L (10b,3,1)', 'S6 (6,1,1)']:
        f = LINEAR_MENU[k]
        tb, td = twist(f, ('B', 'I', 'I')), twist(f, ('D', 'I', 'I'))
        say('  %-18s t(B-I-I) = %3d  t(D-I-I) = %3d  ratio %s' % (k, tb, td, Fraction(tb, td) if td else None))
    say('IDENTITY on the cone content (with (1,2,2), (15,2,2) and a bulk 16): %s' % ('HOLDS' if ident_ok else 'FAILS'))
    say('')
    # the same identity for the SU(4) irreps alone (any SU(2) dressing with trivial SU(2) holonomy)
    say('SU(4) irreps alone (t(B)/t(D), trivial SU(2) holonomy):')
    for r in ['1', '4', '4b', '6', '10', '15']:
        tb = sum(1 for w in su4_weights(r, SU4['B']) if w)
        td = sum(1 for w in su4_weights(r, SU4['D']) if w)
        say('  %-3s t(B) = %2d  t(D) = %2d  %s' % (r, tb, td, ('ratio 3/4' if 4 * tb == 3 * td else
                                                            'ratio %s' % (Fraction(tb, td) if td else 'inf'))))
    say('')

    # ------------------------------------------------------------------------------------------------------------
    say('=' * 100)
    say('L. Linear separability of B-I-I over the 16 sectors (scale-free strict LP; status 0 = separable)')
    say('=' * 100)
    res = {}
    for label, content in [('cone (Test S bulk)', CONE),
                           ('cone + (1,2,2) + (15,2,2)', dict(CONE, **CONE_EXTRA)),
                           ('cone + bulk family 16', dict(CONE, **BULK_FAMILY)),
                           ('linear menu (strict K2)', LINEAR_MENU)]:
        for sense in ('max', 'min'):
            sep, x, st = lp_separable(content, sense=sense)
            res[(label, sense)] = sep
            say('  %-28s B-I-I strict unique %s of some linear weight: %s  (linprog status %d)%s'
                % (label, sense, 'YES' if sep else 'no', st,
                   ('  c = ' + np.array2string(np.round(x, 3), separator=', ')) if sep else ''))
    # coarse types: vectors vs scalars (Test S's own bookkeeping has one per-weight function per spin)
    types_cone = {k: ('V' if k.startswith('gauge') else 'S') for k in CONE}
    for sense in ('max', 'min'):
        sep, tn, x = lp_separable_types(CONE, types_cone, sense=sense)
        say('  %-28s B-I-I strict unique %s with one coefficient per spin (%s): %s'
            % ('cone, types V/S', sense, '/'.join(tn), 'YES' if sep else 'no'))
    types_lin = {k: ('V' if k.startswith('gauge') else 'S') for k in LINEAR_MENU}
    for sense in ('max', 'min'):
        sep, tn, x = lp_separable_types(LINEAR_MENU, types_lin, sense=sense)
        say('  %-28s B-I-I strict unique %s with one coefficient per spin (%s): %s%s'
            % ('linear menu, types V/S', sense, '/'.join(tn), 'YES' if sep else 'no',
               ('  c = ' + np.array2string(np.round(x, 3), separator=', ')) if sep else ''))
    cone_closed = not any(res[(l, s)] for l in ['cone (Test S bulk)', 'cone + (1,2,2) + (15,2,2)',
                                                'cone + bulk family 16'] for s in ('max', 'min'))
    say('')
    say('T1 VERDICT LINE: identity %s ; cone content: no linear weight selects B-I-I: %s ; '
        'linear menu: B-I-I separable (max) %s, (min) %s ; projection checks %s'
        % ('HOLDS' if ident_ok else 'FAILS', 'CONFIRMED' if cone_closed else 'REFUTED',
           res[('linear menu (strict K2)', 'max')], res[('linear menu (strict K2)', 'min')],
           'PASS' if (p1 and p2) else 'FAIL'))
    say('')

    # ------------------------------------------------------------------------------------------------------------
    say('=' * 100)
    say('H. Convexity of the no-boundary exponent along A-I-I -> D-I-I (M^2 = a + b u, V = c + d u)')
    say('=' * 100)
    a, b, c, d, u = sp.symbols('a b c d u', real=True)
    f = (a + b * u) ** 2 / (c + d * u)
    second = sp.simplify(sp.diff(f, u, 2))
    claim = 2 * (b * c - a * d) ** 2 / (c + d * u) ** 3
    say('  d2/du2 [(a+bu)^2/(c+du)] =', second)
    say('  equals 2(bc-ad)^2/(c+du)^3:', sp.simplify(second - claim) == 0)
    # tunnelling: interior stationary point of -(a+bu)^2/(c+du)
    fp = sp.solve(sp.Eq(sp.diff(f, u), 0), u)
    say('  stationary points of (a+bu)^2/(c+du):', fp)
    say('')

    with open(os.path.join(HERE, 'h22_twist_identity_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
