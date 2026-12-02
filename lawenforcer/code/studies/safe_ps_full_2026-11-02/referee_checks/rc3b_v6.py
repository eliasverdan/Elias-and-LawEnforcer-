"""rc3b_v6.py -- follow-up to rc3_links.py, whose fourth case (B0 + V6x1) was stopped by its 590 s timeout.

rc3's census printed 'numerical pairs = rule pairs: False' for B0 + V6x1 because it compared ORIENTED pairs: rc_lib.Model
orders types by insertion, rc2_lp.Content by sort order. Here the census compares unordered pairs, and the V test is
run for B0 + V6x1 (one base family) only.
Run:  python -u rc3b_v6.py > rc3b_v6_out.txt
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import time

import numpy as np

import rc_lib as L
import rc2_lp as R2

rng = np.random.default_rng(1234)
t0 = time.time()
for base, mult in (('B0', (('V6', 1),)), ('BSr', (('V6', 1),)), ('BSc', (('V6', 2),)), ('B0', (('V5', 2),))):
    c = R2.Content(base, mult)
    N = dict(c.N)
    N[('4', 2, 1)] -= 2
    N[('4b', 1, 2)] -= 2
    M = L.Model(N, c.mults, rng)
    S = M.structures()
    num = [sorted({tuple(sorted((st['r'], st['s']))) for st in S if st['mi'] == i}) for i in range(len(c.mults))]
    rule = [sorted({tuple(sorted(p)) for p in c.pairs[i]}) for i in range(len(c.mults))]
    print(f'{c.label}: {len(S)} structures; unordered numerical pairs = rule pairs: {num == rule}')

c = R2.Content('B0', (('V6', 1),))
N = dict(c.N)
N[('4', 2, 1)] -= 2
N[('4b', 1, 2)] -= 2
M = L.Model(N, c.mults, rng)
S = M.structures()
sets = [list(range(M.soff[i], M.soff[i] + s.nreal)) for i, s in enumerate(M.scal)]
F = []
for st in S:
    Z = rng.normal(size=(M.N[st['r']], M.N[st['s']])) + 1j * rng.normal(size=(M.N[st['r']], M.N[st['s']]))
    if st['r'] == st['s']:
        Z = 0.5 * (Z + st['sym'] * Z.T)
    F.append(Z)
Y = M.assemble(S, F)
Yd = np.conj(np.transpose(Y, (0, 2, 1)))
Y2s = [np.einsum('aij,ajk->ik', Yd[s], Y[s]) for s in sets]
out = {}
for i, si in enumerate(sets):
    for j, sj in enumerate(sets):
        if j < i:
            continue
        cr = np.real(np.trace(Y2s[i] @ Y2s[j]))
        v = 0.0
        for a in si:
            K = np.matmul(Yd[a][None, :, :], Y[sj])
            v += np.sum(K * np.transpose(K, (0, 2, 1)))
        out[(i, j)] = abs(2 * v) / cr
        print(f'  {c.mults[i]}-{c.mults[j]}: |V|/Tr = {out[(i, j)]:.3e}  rule says linked: {j in c.links[i]}'
              f'  [{time.time() - t0:.0f} s]', flush=True)
miss = [k for k, v in out.items() if v > 1e-10 and k[1] not in c.links[k[0]]]
print(f'B0 + V6x1 (one base family): rule links {[sorted(l) for l in c.links]}; misses {miss if miss else "none"}')
