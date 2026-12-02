"""rc3_links.py -- referee check 3 (brief item 3): link rules against numerical V_sigma,tau, with the referee's own
Clebsch tensors, on certified contents that K4/K6 did not test numerically (B0 + V4x2, B0 + V5x2), on B0 + V3x2 (in K4)
and on two uncertified contents with richer links (B0 + V6x1, BSr + V6x1, with fewer base families to keep it light).

For each content: random gauge-invariant Yukawa (all structures, complex Gaussian flavour matrices), then
  ratio(sigma, tau) = |V_sigma,tau| / Tr(Yh2^(sigma) Yh2^(tau)),  V_sigma,tau = 2 sum_{a in sigma, b in tau} Tr(Y^a+ Y^b Y^a+ Y^b)
against the referee's rule link set (rc2_lp.Content). A pair outside the rule set with ratio > 1e-10 is a miss.
Run:  python -u rc3_links.py > rc3_links_out.txt
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import time

import numpy as np

import rc_lib as L
import rc2_lp as R2

rng = np.random.default_rng(99)
SCALN = {'DR': 'DR', 'DL': 'DL', 'Phi': 'Phi', 'Sr': 'Sr', 'Sc': 'Sc'}


def run(base, mult, base_fam=None, trials=2):
    t0 = time.time()
    c = R2.Content(base, mult)
    N = dict(c.N)
    if base_fam is not None:            # fewer base families (only the type-level support matters here)
        N[('4', 2, 1)] = N[('4', 2, 1)] - 3 + base_fam
        N[('4b', 1, 2)] = N[('4b', 1, 2)] - 3 + base_fam
    M = L.Model(N, c.mults, rng)
    S = M.structures()
    # structure census against the referee's rules
    num_pairs = [sorted({(st['r'], st['s']) for st in S if st['mi'] == i}) for i in range(len(c.mults))]
    rule_pairs = [sorted(p) for p in c.pairs]
    print(f'{c.label} (base families {base_fam or 3}): {len(S)} structures; nF {M.nF}, nS {M.nS}; '
          f'numerical pairs = rule pairs: {num_pairs == rule_pairs}')
    sets = [list(range(M.soff[i], M.soff[i] + s.nreal)) for i, s in enumerate(M.scal)]
    worst_out = 0.0
    best_in = {}
    for trial in range(trials):
        F = []
        for st in S:
            Z = rng.normal(size=(M.N[st['r']], M.N[st['s']])) + 1j * rng.normal(size=(M.N[st['r']], M.N[st['s']]))
            if st['r'] == st['s']:
                Z = 0.5 * (Z + st['sym'] * Z.T)
            F.append(Z)
        Y = M.assemble(S, F)
        Yd = np.conj(np.transpose(Y, (0, 2, 1)))
        Y2s = [np.einsum('aij,ajk->ik', Yd[s], Y[s]) for s in sets]
        for i, si in enumerate(sets):
            for j, sj in enumerate(sets):
                cr = np.real(np.trace(Y2s[i] @ Y2s[j]))
                v = 0.0
                Yt = Y[sj]
                for a in si:
                    K = np.matmul(Yd[a][None, :, :], Yt)
                    v += np.sum(K * np.transpose(K, (0, 2, 1)))
                v = 2 * v
                ratio = abs(v) / cr if cr > 0 else (0.0 if abs(v) == 0 else np.inf)
                if j not in c.links[i]:
                    worst_out = max(worst_out, ratio)
                else:
                    best_in[(i, j)] = max(best_in.get((i, j), 0.0), ratio)
    print(f'  rule links {[sorted(l) for l in c.links]}; max ratio OFF the rule set {worst_out:.1e} '
          f'({"MISS" if worst_out > 1e-10 else "no miss"}); ratios ON the rule set '
          f'{ {f"{c.mults[i]}-{c.mults[j]}": round(r, 4) for (i, j), r in best_in.items()} }  ({time.time() - t0:.0f} s)')


run('B0', (('V4', 2),))
run('B0', (('V5', 2),))
run('B0', (('V3', 2),))
run('B0', (('V6', 1),), base_fam=1)
run('BSr', (('V6', 1),), base_fam=1, trials=1)
