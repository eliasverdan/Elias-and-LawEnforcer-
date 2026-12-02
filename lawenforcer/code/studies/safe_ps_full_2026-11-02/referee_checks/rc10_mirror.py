"""rc10_mirror.py -- second pass: is the project's family RGE on the bases exactly covariant under the left-right mirror
(L <-> R with 4 <-> 4bar)? This is the premise of REPORT sec. 7's X3 resolution.

Mirror M on the flavour matrices of the bases: Delta_R <-> Delta_L (symmetric 3x3, no transpose); every structure on
the off-diagonal pair (psi_L, psi_R^c) (Phi holo/anti, Sigma) goes to a structure on the same pair with F -> F^T,
holo -> holo or holo <-> anti; alpha_L <-> alpha_R. Clebsch phase conventions allow a phase c_k per structure:
R(C M F, M alpha) = C M R(F, alpha). The phases are found by a small search (the Delta phases are absorbable and set
to 1), then the relation is tested at fresh random points. Imports the project's spsf_groups and spsf_rge read-only.
Run:  python -u rc10_mirror.py > rc10_mirror_out.txt
"""
import itertools
import pathlib
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / 'working'))
import spsf_groups as G      # noqa: E402  (read-only use)
import spsf_rge as R         # noqa: E402

rng = np.random.default_rng(2026_11_03)
FACT = ('4', 'L', 'R')


def setup(base):
    c = G.Content(base, {})
    S = G.structures(c)
    fr = R.FamilyRGE(c, S)
    lab = [(c.mults[st['mi']].name, st['kind']) for st in S]
    return c, S, fr, lab


def rand_F(S):
    out = []
    for st in S:
        Z = (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) / 2
        if st['r'] == st['s']:
            Z = 0.5 * (Z + st['sym'] * Z.T)
        out.append(Z)
    return out


def build_map(lab, swap_ha):
    """target index and transpose flag for each structure."""
    tgt = []
    for (name, kind) in lab:
        if name == 'Delta_R':
            tgt.append((lab.index(('Delta_L', 'holo')), False))
        elif name == 'Delta_L':
            tgt.append((lab.index(('Delta_R', 'holo')), False))
        else:
            k2 = kind
            if swap_ha.get(name) and kind in ('holo', 'anti'):
                k2 = 'anti' if kind == 'holo' else 'holo'
            tgt.append((lab.index((name, k2)), True))
    return tgt


def apply(F, tgt, ph):
    out = [None] * len(F)
    for k, (t, tr) in enumerate(tgt):
        out[t] = ph[t] * (F[k].T if tr else F[k])
    return out


def resid(fr, F, al, tgt, ph):
    a = dict(zip(FACT, al))
    am = dict(zip(FACT, (al[0], al[2], al[1])))
    lhs = fr.beta(apply(F, tgt, ph), am)
    rhs = apply(fr.beta(F, a), tgt, ph)
    return max(np.abs(x - y).max() for x, y in zip(lhs, rhs)) / max(np.abs(y).max() for y in rhs)


for base in ('B0', 'BSr', 'BSc'):
    c, S, fr, lab = setup(base)
    free = [k for k, (n, _) in enumerate(lab) if not n.startswith('Delta')]
    names = sorted({lab[k][0] for k in free})
    best = None
    for swaps in itertools.product((False, True), repeat=len(names)):
        tgt = build_map(lab, dict(zip(names, swaps)))
        F0, al0 = rand_F(S), rng.uniform(0.1, 1, 3)

        def f(phi):
            ph = np.ones(len(S), complex)
            ph[free] = np.exp(1j * phi)
            return resid(fr, F0, al0, tgt, ph)
        for s in range(6):
            r = minimize(f, rng.uniform(0, 2 * np.pi, len(free)), method='Nelder-Mead',
                         options={'xatol': 1e-12, 'fatol': 1e-15, 'maxiter': 4000})
            if best is None or r.fun < best[0]:
                best = (r.fun, swaps, r.x, tgt)
    fbest, swaps, phi, tgt = best
    ph = np.ones(len(S), complex)
    ph[free] = np.exp(1j * phi)
    fresh = max(resid(fr, rand_F(S), rng.uniform(0.1, 1, 3), tgt, ph) for _ in range(5))
    print(f'{base}: structures {lab}')
    print(f'   holo<->anti swap per field {dict(zip(names, swaps))}; phases (deg) '
          f'{[round(float(np.degrees(np.angle(p))) % 360, 4) for p in ph]}')
    print(f'   fitted residual {fbest:.1e}; residual at 5 fresh random points {fresh:.1e}')
    # invariants: S_L(MF) = S_R(F), S_4 equal
    F = rand_F(S)
    s1, s2 = fr.weights(F)[3], fr.weights(apply(F, tgt, ph))[3]
    print(f'   S(F) {[round(s1[a], 10) for a in FACT]}; S(MF) {[round(s2[a], 10) for a in FACT]}')
