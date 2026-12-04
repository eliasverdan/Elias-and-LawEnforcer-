"""g_post_referee.py -- post hoc checks of referee findings F1, F2 and F10 (15 Oct 2026). No kill condition attached.

Uses the functions of g_checks.py (imported; eta values from g_checks.json) and adds the fourth Chern class c4(4), the
properly quantised single-trace partner of c2(4)^2.

  F1  The sector-by-sector parity rule: keep a sector s iff the induced terms of s and of its mirror P(s) are
      P-images (the test of g_checks.p_violation), in the FULL reading (all test bundles) and the NA reading (the
      coroot bundles of the non-abelian factors, theta_h(s) + theta_{sigma h}(P(s)) in Z).
      - single level choices, including mixed levels, c4, the gravitational term and fermion-induced terms;
      - an exhaustive scan over all level classes mod 3 (7 gauge levels; then with the 3 p1 c2 levels).
  F2  Sector filters "no structure in the set induces a fractional term" (each structure at a generic level), for the
      own terms, own + mixed, + c4, + p1 c2; and the mixed terms in A-I-I and B-I-I.
  F10 c4(4) per sector, and its closed form in B on W1.
Output: g_post_referee_output.txt beside this file.  Usage: python -B g_post_referee.py
"""
import os
import sys
import io
import json
import itertools
from fractions import Fraction as Fr
from math import lcm

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g_checks as G        # noqa: E402
import numpy as np          # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


def head(t):
    say('=' * 116)
    say(t)
    say('=' * 116)


with open(os.path.join(HERE, 'g_checks.json'), encoding='utf-8') as fh:
    J = json.load(fh)
G.ETA.update(K={int(k): Fr(v) for k, v in J['eta_K'].items()}, sign=Fr(J['eta_sign']))


def c4_4(R, F):
    """[c4(4)]_(4,4): c4 = e4 of the four Chern roots = V0 V1 V2 V3."""
    V = R['4']
    return Fr(G.I44_3([V[0], V[1], V[2], V[3]], F), 3)


G.STRUCT['c4_4'] = c4_4
G.SIGMA['c4_4'] = 'c4_4'
F2W = G.FILL['W2']
SECT = G.SECTORS
NAMES = [G.NAME(s) for s in SECT]
TEST = G.TESTSET
PAIR = {'A-I-I', 'B-I-I'}


def dvec_full(name, s, F=F2W):
    """d(t) = I_s(t) + I_{P(s)}(sigma t) over the test set (P-consistency of the FULL induced term needs d in Z)."""
    return [G.STRUCT[name](G.roots(s, t, F), F) + G.STRUCT[name](G.roots(G.Pmap(s), G.swapLR(t), F), F) for t in TEST]


def dvec_na(name, s, F=F2W):
    """theta_h(s) + theta_{sigma h}(P(s)) for each non-abelian factor h of s (theta = I(coroot)/2)."""
    out = []
    for nm, fac, X in G.na_factors(s):
        out.append((G.STRUCT[name](G.roots(s, X, F), F) + G.STRUCT[name](G.roots(G.Pmap(s), G.swapLR(X), F), F)) / 2)
    return out


def kept(levels, reading):
    res = []
    for s in SECT:
        tot = None
        for n, k in levels.items():
            if not k:
                continue
            v = dvec_full(n, s) if reading == 'FULL' else dvec_na(n, s)
            v = [k * x for x in v]
            tot = v if tot is None else [a + b for a, b in zip(tot, v)]
        if tot is None or all(x % 1 == 0 for x in tot):
            res.append(G.NAME(s))
    return res


def is_P_invariant(levels):
    return all(levels.get(x, 0) == -levels.get(G.SIGMA[x], 0) for x in levels)


def block_F1():
    head('F1. The sector-by-sector parity rule (keep s iff its induced terms are P-consistent with those of P(s))')
    cases = [
        ('c2(4)^2 alone (the note\'s case)', {'c2sq_4': 1}),
        ('c4(4) alone', {'c4_4': 1}),
        ('mix_4L alone', {'mix_4L': 1}),
        ('mix_4L + mix_4R (equal: what a P-odd scalar vev gives)', {'mix_4L': 1, 'mix_4R': 1}),
        ('mix_4L - mix_4R (P-invariant)', {'mix_4L': 1, 'mix_4R': -1}),
        ('mix_4L + c2sq_4 + c4_4 (k_c4 = k_4)', {'mix_4L': 1, 'c2sq_4': 1, 'c4_4': 1}),
        ('mix_4L + c2sq_4 (k_c4 != k_4)', {'mix_4L': 1, 'c2sq_4': 1}),
        ('p1c2(4) alone', {'p1c2_4': 1}),
        ('mix_4L + p1c2_L - p1c2_R', {'mix_4L': 1, 'p1c2_L': 1, 'p1c2_R': -1}),
        ('fermion (4,2,1) alone, eps = 1', {'f(4,2,1)': 1}),
        ('fermions (4,2,1) and (4,1,2), equal eps (P-odd scalar vev)', {'f(4,2,1)': 1, 'f(4,1,2)': 1}),
        ('fermions (4,2,1) and (4b,2,1), opposite eps', {'f(4,2,1)': 1, 'f(4b,2,1)': -1}),
        ('fermions (4,2,1), (4,1,2) with opposite eps (P-invariant)', {'f(4,2,1)': 1, 'f(4,1,2)': -1}),
    ]
    for lab, lv in cases:
        kf = kept(lv, 'FULL')
        kn = kept(lv, 'NA')
        say('  %-58s P-inv %-5s | FULL keeps %2d %s' % (lab, is_P_invariant(lv), len(kf), kf if len(kf) < 16 else 'all'))
        say('  %-58s %-11s | NA   keeps %2d %s' % ('', '', len(kn), kn if len(kn) < 16 else 'all'))
    say('')


def scan(names, reading):
    """Exhaustive scan over level classes mod 3 (all values are thirds, checked). Returns per class the kept sets."""
    rows = []           # per (sector, test) the integer vector 3 d over names
    owner = []
    den = 1
    for si, s in enumerate(SECT):
        cols = [dvec_full(n, s) if reading == 'FULL' else dvec_na(n, s) for n in names]
        for t in range(len(cols[0])):
            vals = [cols[j][t] for j in range(len(names))]
            for v in vals:
                den = lcm(den, Fr(v).denominator)
            rows.append(vals)
            owner.append(si)
    assert den in (1, 3), 'denominators other than 3: %d' % den
    M = np.array([[int(3 * v) for v in r] for r in rows], dtype=np.int64)       # (rows, names)
    owner = np.array(owner)
    classes = np.array(list(itertools.product(range(3), repeat=len(names))), dtype=np.int64)
    viol = (classes @ M.T) % 3 != 0                                              # (classes, rows)
    keptmask = np.ones((len(classes), len(SECT)), dtype=bool)
    for si in range(len(SECT)):
        keptmask[:, si] = ~viol[:, owner == si].any(axis=1)
    return classes, keptmask, den


def block_scan():
    head('F1 scan. All level classes mod 3: which keep exactly {A-I-I, B-I-I} under the sector-by-sector parity rule')
    gauge = ['c2sq_4', 'c2sq_L', 'c2sq_R', 'mix_4L', 'mix_4R', 'mix_LR', 'c4_4']
    grav = ['p1c2_4', 'p1c2_L', 'p1c2_R']
    pair_idx = [NAMES.index('A-I-I'), NAMES.index('B-I-I')]
    target = np.zeros(len(SECT), dtype=bool)
    target[pair_idx] = True
    for names in (gauge, gauge + grav):
        for reading in ('FULL', 'NA'):
            classes, km, den = scan(names, reading)
            exact = (km == target).all(axis=1)
            pinv = np.array([all((c[names.index(x)] + c[names.index(G.SIGMA[x])]) % 3 == 0 for x in names)
                             for c in classes])
            allkept = km.all(axis=1)
            say('  levels %-46s %-4s: %5d classes; exactly the pair in %4d; of those P-invariant %d;'
                % ('(%d: %s)' % (len(names), ', '.join(names)), reading, len(classes), exact.sum(),
                   (exact & pinv).sum()))
            say('  %-58s       P-invariant classes %d, all keeping every sector: %s'
                % ('', pinv.sum(), bool(allkept[pinv].all())))
            if names == gauge:
                ex = classes[exact]
                i4, ic4 = names.index('c2sq_4'), names.index('c4_4')
                i4L, i4R = names.index('mix_4L'), names.index('mix_4R')
                say('  %-58s       among them k_c4 = k_4 mod 3: %d; k_4L + k_4R != 0 mod 3: %d'
                    % ('', int(((ex[:, ic4] - ex[:, i4]) % 3 == 0).sum()), int(((ex[:, i4L] + ex[:, i4R]) % 3 != 0).sum())))
            else:
                ex = classes[exact]
                g = [names.index(x) for x in grav]
                gl = sorted({tuple(int(v) for v in row[g]) for row in ex})
                say('  %-58s       gravitational levels (k_g4, k_gL, k_gR) mod 3 in those classes: %s' % ('', gl))
    say('')


def block_F2_scan():
    head('F2 scan. No parity at all: keep s iff the TOTAL term (one level class mod 3) induces no fractional NA theta')
    gauge = ['c2sq_4', 'c2sq_L', 'c2sq_R', 'mix_4L', 'mix_4R', 'mix_LR', 'c4_4']
    rows, owner = [], []
    for si, s in enumerate(SECT):
        cols = []
        for n in gauge:
            cols.append([t for nm, fac, t in G.na_thetas(G.STRUCT[n], s, F2W)])
        for t in range(len(cols[0])):
            vals = [cols[j][t] for j in range(len(gauge))]
            assert all((3 * v).denominator == 1 for v in vals)
            rows.append([int(3 * v) for v in vals])
            owner.append(si)
    M = np.array(rows, dtype=np.int64)
    owner = np.array(owner)
    classes = np.array(list(itertools.product(range(3), repeat=len(gauge))), dtype=np.int64)
    frac = (classes @ M.T) % 3 != 0
    km = np.ones((len(classes), len(SECT)), dtype=bool)
    for si in range(len(SECT)):
        km[:, si] = ~frac[:, owner == si].any(axis=1)
    target = np.array([n in PAIR for n in NAMES])
    say('  %d gauge level classes; the NA filter (no parity) keeps exactly {A-I-I, B-I-I} in %d'
        % (len(classes), int((km == target).all(axis=1).sum())))
    say('')


def block_F2():
    head('F2. Sector filters: keep s iff no structure in the set induces a fractional term (each at a generic level)')
    sets = {
        'own (c2(f)^2)': ['c2sq_4', 'c2sq_L', 'c2sq_R'],
        'own + mixed': ['c2sq_4', 'c2sq_L', 'c2sq_R', 'mix_4L', 'mix_4R', 'mix_LR'],
        'mixed only': ['mix_4L', 'mix_4R', 'mix_LR'],
        'own + mixed + c4': ['c2sq_4', 'c2sq_L', 'c2sq_R', 'mix_4L', 'mix_4R', 'mix_LR', 'c4_4'],
        'own + mixed + c4 + p1 c2': ['c2sq_4', 'c2sq_L', 'c2sq_R', 'mix_4L', 'mix_4R', 'mix_LR', 'c4_4',
                                     'p1c2_4', 'p1c2_L', 'p1c2_R'],
    }
    for lab, names in sets.items():
        keepF, keepN = [], []
        for s in SECT:
            fracF = any(not G.is_trivial(G.qform(G.STRUCT[n], s, F2W)) for n in names)
            fracN = any(th % 1 != 0 for n in names for nm, fac, th in G.na_thetas(G.STRUCT[n], s, F2W))
            if not fracF:
                keepF.append(G.NAME(s))
            if not fracN:
                keepN.append(G.NAME(s))
        say('  %-28s FULL keeps %s' % (lab, keepF))
        say('  %-28s NA   keeps %s' % ('', keepN))
    say('  mixed terms in A-I-I and B-I-I (level 1, W2):')
    for s in (('A', 'I', 'I'), ('B', 'I', 'I')):
        for n in ('mix_4L', 'mix_4R', 'mix_LR'):
            q = G.qform(G.STRUCT[n], s, F2W)
            th = [(nm, G.fs(t)) for nm, fac, t in G.na_thetas(G.STRUCT[n], s, F2W)]
            say('    %-8s %-7s FULL trivial %-5s NA thetas %s' % (G.NAME(s), n, G.is_trivial(q), th))
    say('')


def block_F10():
    head('F10. The fourth Chern class c4(4) per sector (the quantised single-trace partner of c2(4)^2)')
    for s in SECT:
        if s[1] != 'I' or s[2] != 'I':
            continue
        q = G.qform(c4_4, s, F2W)
        th = [(nm, G.fs(t % 1)) for nm, fac, t in G.na_thetas(c4_4, s, F2W) if '@4' in nm]
        say('  %-8s FULL non-trivial %-5s NA thetas %s' % (G.NAME(s), not G.is_trivial(q), th))
    s = ('B', 'I', 'I')
    for wn in ('W1', 'W2'):
        X = (1, 1, 0, 0, 0, 0, 0, 0, 0, 0)
        v = c4_4(G.roots(s, X, G.FILL[wn]), G.FILL[wn])
        say('  B-I-I on %s, E3 = L(h1+h2) + O + O (c1^2 = 2, c2(E3) = 0): c4 term = %s = %s mod 1'
            % (wn, G.fs(v), G.fs(v % 1)))
    say('  (W1 closed form claimed by the referee: c2(E3) + (1/3) c1(E3)^2, i.e. 2/3 here)')
    say('')


def main():
    say('g_post_referee.py (post hoc; referee F1, F2, F10)')
    say('')
    block_F1()
    block_scan()
    block_F2_scan()
    block_F2()
    block_F10()
    with open(os.path.join(HERE, 'g_post_referee_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
