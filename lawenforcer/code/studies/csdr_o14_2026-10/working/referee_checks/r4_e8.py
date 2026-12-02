"""Referee check r4: the E8 triplet bound (check E8-1), by an independent root construction.

E8 roots as the 240 lattice vectors {+-e_i +- e_j} and (1/2)(+-1,...,+-1) with an even number of minus signs.
Simple roots from a generic linear functional; positive roots in that basis; the maximum of m1 = n(2) - n(4) over all
labellings in {0,1,2}^8 (a superset of sl2 characteristics, Dynkin-Kostant). Independent cross-check: the actual sl2s
with h = theta (minimal, A1) and h = 2 theta (principal sl2 of an A2) computed straight from the roots.
"""
import itertools
import numpy as np

out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


roots = []
for i in range(8):
    for j in range(i + 1, 8):
        for si in (1, -1):
            for sj in (1, -1):
                v = np.zeros(8); v[i], v[j] = si, sj
                roots.append(v)
for signs in itertools.product((1, -1), repeat=8):
    if signs.count(-1) % 2 == 0:
        roots.append(0.5 * np.array(signs, float))
R = np.array(roots)
say(f'roots: {len(R)}; all norm^2 2: {np.allclose((R * R).sum(1), 2)}; inner products in {{-2..2}}: '
    f'{set(np.round(R @ R.T).astype(int).ravel().tolist()) <= {-2, -1, 0, 1, 2}}')
gen = np.array([np.sqrt(2) ** k * 0.917 + np.pi * k * k * 1e-3 for k in range(1, 9)])
pos = R[R @ gen > 0]
say(f'positive roots: {len(pos)}')
# simple = positive roots that are not a sum of two positive roots
S = set(map(tuple, np.round(pos * 2).astype(int)))
simple = []
for a in pos:
    ta = tuple(np.round(a * 2).astype(int))
    dec = any(tuple(np.round((a - b) * 2).astype(int)) in S for b in pos if not np.allclose(a, b))
    if not dec:
        simple.append(a)
simple = np.array(simple)
C = np.round(simple @ simple.T).astype(int)
say(f'simple roots: {len(simple)}; Cartan matrix eigenvalues all positive: {np.all(np.linalg.eigvalsh(C) > 0)}; det {round(np.linalg.det(C))} (E8: 1)')
coef = np.linalg.solve(simple.T, pos.T).T
say(f'positive roots have non-negative integer coefficients: {np.allclose(coef, np.round(coef)) and (np.round(coef) >= 0).all()};'
    f' highest root coefficients {sorted(np.round(coef[np.argmax(coef.sum(1))]).astype(int).tolist())}')
coef = np.round(coef).astype(int)
best = (-1, None, None)
hist = {}
for lab in itertools.product(range(3), repeat=8):
    k = coef @ np.array(lab)
    n0 = 8 + 2 * int(np.sum(k == 0)); n2 = int(np.sum(k == 2)); n4 = int(np.sum(k == 4))
    m1 = n2 - n4
    hist[m1] = hist.get(m1, 0) + 1
    if m1 > best[0]:
        best = (m1, lab, n0 - n2)
say(f'max m1 over {{0,1,2}}^8: {best[0]} (singlets m0 = {best[2]}); labellings reaching >= 50: '
    f'{sum(v for k, v in hist.items() if k >= 50)}; any >= 61: {any(k >= 61 for k in hist)}')
# the labelled node: its coefficient in the highest root
theta = pos[np.argmax(coef.sum(1))]
lab = np.array(best[1])
say(f'  at the maximum the label 2 sits on the node with highest-root coefficient {int(coef[np.argmax(coef.sum(1))][np.argmax(lab)])} (the adjoint node of E8 has 2)')
# direct: sl2 with h = theta (minimal orbit) and h = 2 theta (principal sl2 in an A2 = <alpha, beta>, alpha+beta = theta)
for name, h in (('minimal A1, h = theta', theta), ('principal sl2 of A2, h = 2 theta', 2 * theta)):
    ev = np.concatenate([np.round(R @ h).astype(int), np.zeros(8, int)])
    n = lambda k: int(np.sum(ev == k))
    m1 = n(2) - n(4)
    say(f'  {name}: eigenvalue counts {dict(sorted({k: n(k) for k in set(ev.tolist())}.items()))}; triplets m1 = {m1}, '
        f'singlets m0 = {n(0) - n(2)}, doublets = {n(1) - n(3)}')
say('  The A2 sl2 reaches 55 = 27 + 27 + 1 (e8 = (8,1) + (1,78) + (3,27) + (3b,27b) under A2 x E6); 61 is needed.')
open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')
