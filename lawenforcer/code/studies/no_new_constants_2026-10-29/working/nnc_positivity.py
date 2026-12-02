"""nnc_positivity.py -- the referee's S4/S6 route, checked in this note's framework (29 Oct 2026, post-referee).

Lemma A: on a rank-10 natural vector bundle other than Sym^2, every gauge plane P_k has dimension <= 1.
Lemma B: a nondegenerate form that is null on P_k and positive definite on P_k^perp / P_k has negative index dim P_k.
So (N3b+) (positivity on every P_k^perp / P_k) plus (N2) leave Sym^2, with (6,4), and the Lorentz-trivial bundles with
a definite form and P_k = 0. Run from this folder: python nnc_positivity.py > nnc_positivity_output.txt
"""
import itertools
import numpy as np
from nnc_common import (Module, so13_basis, REFLECTIONS, invariant_forms, invariant_vectors, null_covectors,
                        n3a_restrict, nullspace)

SO13, KS, RNG = so13_basis(), null_covectors(8), np.random.default_rng(11)
S_SIGS = {(6, 4), (4, 6), (10, 0), (0, 10)}
FAILS = []


def check(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def inertia(B, tol=1e-8):
    ev = np.linalg.eigvalsh(B)
    sc = max(np.max(np.abs(ev)), 1e-300)
    return int(np.sum(ev > tol * sc)), int(np.sum(ev < -tol * sc)), int(np.sum(np.abs(ev) <= tol * sc))


def positive_on_quotient(B, P, tol=1e-8):
    """B null on P (columns), and B restricted to P^perp is positive semidefinite with kernel exactly span(P)."""
    r = np.linalg.matrix_rank(P, tol=1e-9) if P.size else 0
    if r and np.max(np.abs(P.T @ B @ P)) > tol * max(np.max(np.abs(B)), 1.0):
        return False
    Pp = nullspace((B @ P).T) if r else np.eye(B.shape[0])
    ev = np.linalg.eigvalsh(Pp.T @ B @ Pp)
    sc = max(np.max(np.abs(ev)), 1e-300)
    return bool(np.all(ev > -tol * sc)) and int(np.sum(np.abs(ev) <= tol * sc)) == r


def analyse(mod):
    lie = [mod.lie(X) for X in SO13]
    forms = invariant_forms(lie, [mod.grp(R) for R in REFLECTIONS], mod.dim)
    secs = invariant_vectors(lie, [], mod.dim)
    s = sum(RNG.normal() * v for v in secs) if secs else None
    L = n3a_restrict(forms, mod.lie, s, KS) if secs else forms
    planes = [np.array([mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]).T if secs
              else np.zeros((mod.dim, 0)) for k in KS]
    dimP = max((np.linalg.matrix_rank(P, tol=1e-9) if P.size else 0) for P in planes)
    cands = [sum(RNG.normal() * B for B in L) for _ in range(60)] if L else []
    if len(L) == 1:
        cands = [L[0], -L[0]]
    if L:                                        # the Euclidean form, tried only if it lies in L
        A = np.array([b.ravel() for b in L]).T
        E = np.eye(mod.dim).ravel()
        if np.linalg.norm(A @ np.linalg.lstsq(A, E, rcond=None)[0] - E) < 1e-9:
            cands.append(np.eye(mod.dim))
    passing = set()
    for B in cands:
        p, q, z = inertia(B)
        if z == 0 and all(positive_on_quotient(B, P) for P in planes):
            passing.add((p, q))
    return dimP, passing


def lorentz_trivial(mod):
    return all(v == 'triv' for v, _, _ in mod.blocks)


W2 = {'distinct': np.diag([0.3, -0.7]), 'equal': 0.3 * np.eye(2), 'zero': np.diag([0.0, 0.4]),
      'jordan': [[0.3, 1.0], [0.0, 0.3]], 'complex': [[0.2, -0.5], [0.5, 0.2]]}


def wvariants(n):
    if n == 1:
        return {'w0': [[0.0]], 'w.3': [[0.3]]}
    if n == 2:
        return W2
    base = np.diag(np.linspace(-1.3, 1.1, n) + 0.05)
    return {'distinct': base, 'equal': 0.3 * np.eye(n), 'allzero': np.zeros((n, n)),
            'jordan0': np.diag([0.0] * n) + np.diag([1.0] + [0.0] * (n - 2), 1)}


SHAPES = [[('L2', 1), ('T', 1)], [('L2', 1), ('Ts', 1)], [('L2', 1), ('triv', 4)],
          [('T', 2), ('triv', 2)], [('T', 1), ('Ts', 1), ('triv', 2)], [('Ts', 2), ('triv', 2)],
          [('T', 1), ('triv', 6)], [('Ts', 1), ('triv', 6)], [('triv', 10)]]

print('== Controls: Sym^2 at s = 0, 0.1, -0.3 (covariant) and s = 0 (contravariant)')
for kind, s in (('S2s', 0.0), ('S2s', 0.1), ('S2s', -0.3), ('S2', 0.0)):
    dimP, passing = analyse(Module([(kind, [[-2 * s]], 0)], ''))
    check('P1', dimP == 4 and passing == {(6, 4)}, f'{kind} s={s}: dim P_k = {dimP}; passing (N3b+): {sorted(passing)}')

print('\n== Rivals: every C3 shape, with the referee\'s extra W data (zero, equal, all-zero) and a twist on the last block')
worst, survivors, count = 0, [], 0
for shape in SHAPES:
    for choice in itertools.product(*[list(wvariants(n).items()) for _, n in shape]):
        for twist in (None, 0, len(shape) - 1):
            blocks = [(v, M, 1 if i == twist else 0) for i, ((v, _), (_, M)) in enumerate(zip(shape, choice))]
            mod = Module(blocks, ' + '.join(f'{v}x{n}[{w}]' for (v, n), (w, _) in zip(shape, choice)) + f' twist={twist}')
            dimP, passing = analyse(mod)
            count += 1
            worst = max(worst, dimP)
            good = passing & S_SIGS
            if good:
                survivors.append((mod.name, dimP, sorted(good), lorentz_trivial(mod)))
print(f'{count} rival modules; largest gauge plane: {worst}')
for row in survivors:
    print('  survives (N2)+(N3a)+(N3b+):', row)
check('A', worst <= 1, 'Lemma A: every rival gauge plane has dimension <= 1')
check('B', all(lt and dP == 0 and set(sig) <= {(10, 0)} for _, dP, sig, lt in survivors),
      'every survivor is Lorentz-trivial, with P_k = 0 and a definite form (ordinary SO(10)-type)')
check('B0', any('allzero' in n for n, *_ in survivors), 'the trivial R^10 (all weights 0) is among the survivors')
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" ({FAILS})" if FAILS else ''))
