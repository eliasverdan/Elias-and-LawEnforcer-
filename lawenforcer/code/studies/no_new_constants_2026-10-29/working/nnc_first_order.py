"""nnc_first_order.py -- the no-new-constants check on first-order natural bundles of rank 10 (29 Oct 2026).

For each module: the O(1,3)- and SO+-invariant symmetric forms, the natural metric sections (SO+-invariant vectors),
and L, the forms that satisfy (N3a) at a section (or all O(1,3)-forms when there is no section). Verdicts:
RIGID (dim L = 1 with a nondegenerate member), FREE (dim L >= 2 with a nondegenerate member: a free constant), or
DEGENERATE (no nondegenerate member). Run from this folder: python nnc_first_order.py > nnc_first_order_output.txt
"""
import itertools
import numpy as np
from nnc_common import (Module, so13_basis, REFLECTIONS, ETA, SYM, invariant_forms, invariant_vectors,
                        null_covectors, n3a_restrict, signatures)

SO13 = so13_basis()
KS = null_covectors(8)
S_SIGS = {(6, 4, 0), (4, 6, 0), (10, 0, 0), (0, 10, 0)}
FAILS = []


def check(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def analyse(mod):
    lie = [mod.lie(X) for X in SO13]
    grp = [mod.grp(R) for R in REFLECTIONS]
    f_so = invariant_forms(lie, [], mod.dim)
    f_o = invariant_forms(lie, grp, mod.dim)
    s_so = invariant_vectors(lie, [], mod.dim)
    if s_so:
        rng = np.random.default_rng(7)
        s = sum(rng.normal() * v for v in s_so)
        L = n3a_restrict(f_o, mod.lie, s, KS)
    else:
        L = f_o
    nondeg = {g for g in signatures(L) if g[2] == 0} if L else set()
    verdict = 'DEGENERATE' if not nondeg else ('RIGID' if len(L) == 1 else 'FREE')
    return dict(name=mod.name, d_so=len(f_so), d_o=len(f_o), secs=len(s_so), dimL=len(L), nondeg=nondeg,
                verdict=verdict, L=L)


def lam_fit(B):
    G1 = np.array([[np.trace(ETA @ a @ ETA @ b) for b in SYM] for a in SYM])
    G2 = np.array([[np.trace(ETA @ a) * np.trace(ETA @ b) for b in SYM] for a in SYM])
    A = np.stack([G1.ravel(), G2.ravel()], axis=1)
    c = np.linalg.lstsq(A, B.ravel(), rcond=None)[0]
    return c[1] / c[0], np.linalg.norm(A @ c - B.ravel()) / np.linalg.norm(B)


print('== Controls: symmetric 2-tensors, weight M = -2s (section |g|^s g or |g|^s g^-1)')
for kind, sgn in (('S2s', 1), ('S2', -1)):
    for s in (0.0, 0.1, -0.1, 0.5, -0.3):
        for eps in (0, 1):
            r = analyse(Module([(kind, [[-2 * s]], eps)], f'{kind} s={s} eps={eps}'))
            pred = -0.25 - 0.25 / (1 + 4 * sgn * s) ** 2
            lam, res = lam_fit(r['L'][0]) if r['dimL'] == 1 else (float('nan'), float('nan'))
            ok = (r['d_o'] == 2 and r['secs'] == 1 and r['verdict'] == 'RIGID'
                  and r['nondeg'] <= {(6, 4, 0), (4, 6, 0)} and abs(lam - pred) < 1e-8 and res < 1e-8)
            check('C1', ok, f"{r['name']}: d_O={r['d_o']} sections={r['secs']} dim L={r['dimL']} "
                            f"sig={sorted(r['nondeg'])} lambda={lam:.10f} closed form {pred:.10f}")
    for eps in (0, 1):
        su = -0.25 * sgn
        r = analyse(Module([(kind, [[-2 * su]], eps)], f'{kind} unimodular s={su} eps={eps}'))
        check('C2', r['verdict'] == 'DEGENERATE',
              f"{r['name']}: dim L={r['dimL']} nondegenerate members: {sorted(r['nondeg']) or 'none'}")

W1 = {'w0': [[0.0]], 'w.3': [[0.3]]}
W2 = {'distinct': np.diag([0.3, -0.7]), 'equal': 0.3 * np.eye(2), 'jordan': [[0.3, 1.0], [0.0, 0.3]],
      'complex': [[0.2, -0.5], [0.5, 0.2]]}


def wvariants(n):
    if n == 1:
        return W1
    if n == 2:
        return W2
    base = np.diag(np.linspace(-1.3, 1.1, n) + 0.05)
    zero, jord, cplx = base.copy(), base.copy(), base.copy()
    zero[0, 0] = 0.0
    jord[0, 1], jord[1, 1] = 1.0, jord[0, 0]
    cplx[0:2, 0:2] = [[0.2, -0.5], [0.5, 0.2]]
    return {'distinct': base, 'with0': zero, 'jordan': jord, 'complex': cplx}


SHAPES = [[('L2', 1), ('T', 1)], [('L2', 1), ('Ts', 1)], [('L2', 1), ('triv', 4)],
          [('T', 2), ('triv', 2)], [('T', 1), ('Ts', 1), ('triv', 2)], [('Ts', 2), ('triv', 2)],
          [('T', 1), ('triv', 6)], [('Ts', 1), ('triv', 6)], [('triv', 10)]]

print('\n== Every reducible first-order module of rank 10, by shape, W data and sign twist')
tally, free_with_s = {}, 0
for shape in SHAPES:
    menus = [list(wvariants(n).items()) for _, n in shape]
    for choice in itertools.product(*menus):
        for eps0 in (0, 1):
            blocks = [(v, M, eps0 if i == 0 else 0) for i, ((v, _), (_, M)) in enumerate(zip(shape, choice))]
            name = ' + '.join(f'{v}x{n}[{w}]' for (v, n), (w, _) in zip(shape, choice)) + f' eps0={eps0}'
            r = analyse(Module(blocks, name))
            tally[r['verdict']] = tally.get(r['verdict'], 0) + 1
            free_with_s += r['verdict'] == 'FREE' and bool(r['nondeg'] & S_SIGS)
            print(f"  {r['verdict']:10s} d_SO={r['d_so']:2d} d_O={r['d_o']:2d} sections={r['secs']:2d} "
                  f"dim L={r['dimL']:2d} nondeg={sorted(r['nondeg'])}  {name}")
            if r['verdict'] == 'RIGID':
                FAILS.append('C3')
print(f"tally: {tally}; FREE modules with a (6,4)/(4,6)/definite member: {free_with_s}")
check('C3', 'RIGID' not in tally, 'no reducible rank-10 first-order module is RIGID')

r = analyse(Module([('L2', [[0.0]], 0), ('T', [[0.0]], 0)], 'Lambda2 T + T (the de Sitter carrier)'))
check('C4', r['d_o'] == 2 and r['secs'] == 0 and {(6, 4, 0), (4, 6, 0)} <= r['nondeg'] and r['d_so'] == 3,
      f"{r['name']}: d_O={r['d_o']} d_SO={r['d_so']} sections={r['secs']} signatures {sorted(r['nondeg'])}: "
      "one free ratio (two with the SO+ epsilon term), its sign the de Sitter / anti-de Sitter choice")
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" ({sorted(set(FAILS))})" if FAILS else ''))
