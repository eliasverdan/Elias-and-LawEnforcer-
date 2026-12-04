"""h22_post_referee_lp_variants.py -- variants of block T of h22_post_referee_checks.py (post hoc, 14 Oct 2026).

Block T found that, over all 16 sectors and with one free one-loop coefficient per field (any signs), the tree level
(rank-based: V_0 = 0 > V_1 > V_2) plus one loop admits a window in which B-I-I is the strict unique global minimum.
Which freedoms does that need? Variants:
  P1  one coefficient for all gauge fields (all massless 7D vectors at the symmetric point), one for X_R and X_L
      together (one per spin)
  P2  one gauge coefficient; X_R and X_L separate (their masses differ in Test S: X_L massive outside the cone)
  P3  gauge SU(4) and SU(2) separate; X_R and X_L together
  P4  per field (block T)
each with the tree ratio free (V_2 < V_1 <= 0) and fixed at V_2 = 2 V_1 (the toy a4 value) and V_2 = 1.5 V_1.
For each feasible case: a witness, the sign pattern of the coefficients, and the ratio of the one-loop term to the
tree gap at the witness (the size the physical coefficients would need).
Output: h22_post_referee_lp_variants_output.txt beside this file.
"""
import os
import sys
import io
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h22_twist_identity as T          # noqa: E402
import numpy as np                      # noqa: E402
from scipy.optimize import linprog      # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


SECT = T.SECTORS
NAME = T.name
KEYS = list(T.CONE.keys())       # gauge (15,1,1), gauge (1,3,1), gauge (1,1,3), X_R, X_L
TW = {s: np.array([T.twist(T.CONE[k], s) for k in KEYS], float) for s in SECT}


def max_rank(s):
    e4, fR = T.SU4[s[0]], T.SU2[s[2]]
    arena = [(i, a) for i in range(4) for a in range(2) if ((-e4[i] + fR[a]) % 3) == 0]
    if not arena:
        return 0
    for (i, a), (j, b) in itertools.combinations(arena, 2):
        if i != j and a != b:
            return 2
    return 1


R = {s: max_rank(s) for s in SECT}
TARGET = ('B', 'I', 'I')

# parameter maps: coefficient vector c (len m) -> per-field Delta = M c
MAPS = {
    'P1 gauge common, X common': np.array([[1, 0], [1, 0], [1, 0], [0, 1], [0, 1]], float),
    'P2 gauge common, X_R / X_L separate': np.array([[1, 0, 0], [1, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float),
    'P3 SU(4) / SU(2) gauge separate, X common': np.array([[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]],
                                                         float),
    'P4 per field': np.eye(5),
}


def solve(M, ratio=None):
    m = M.shape[1]
    # variables: c (m), V1, V2
    A, b, Aeq, beq = [], [], [], []
    A.append(np.concatenate([np.zeros(m), [-1, 1]]))      # V2 - V1 <= -1
    b.append(-1)
    A.append(np.concatenate([np.zeros(m), [1, 0]]))       # V1 <= 0
    b.append(0)
    if ratio is not None:                                 # V2 = ratio * V1
        Aeq.append(np.concatenate([np.zeros(m), [ratio, -1]]))
        beq.append(0)

    def vrow(rr):
        return np.array([1.0 if rr == 1 else 0.0, 1.0 if rr == 2 else 0.0])
    for s in SECT:
        if s == TARGET:
            continue
        A.append(np.concatenate([(TW[TARGET] - TW[s]) @ M, vrow(R[TARGET]) - vrow(R[s])]))
        b.append(-1)
    kw = dict(A_ub=np.array(A), b_ub=np.array(b), bounds=[(None, None)] * (m + 2), method='highs')
    if Aeq:
        kw.update(A_eq=np.array(Aeq), b_eq=np.array(beq))
    # minimise the size of the one-loop coefficients relative to the tree gap: minimise sum |c| via split variables
    # (simple version: feasibility first, then a bounded L1 objective)
    res = linprog(np.zeros(m + 2), **kw)
    if res.status != 0:
        return None
    # L1-minimal witness with the tree gap V1 - V2 fixed to 1
    A2 = list(kw['A_ub'])
    b2 = list(kw['b_ub'])
    nv = m + 2
    # add u >= |c|: variables x = [c, V1, V2, u]
    A_big, b_big = [], []
    for row, bb in zip(A2, b2):
        A_big.append(np.concatenate([row, np.zeros(m)]))
        b_big.append(bb)
    for i in range(m):
        r1 = np.zeros(nv + m)
        r1[i], r1[nv + i] = 1, -1
        A_big.append(r1)
        b_big.append(0)
        r2 = np.zeros(nv + m)
        r2[i], r2[nv + i] = -1, -1
        A_big.append(r2)
        b_big.append(0)
    eqA = [np.concatenate([np.zeros(m), [1, -1], np.zeros(m)])]     # V1 - V2 = 1
    eqb = [1]
    if ratio is not None:
        eqA.append(np.concatenate([np.zeros(m), [ratio, -1], np.zeros(m)]))
        eqb.append(0)
    obj = np.concatenate([np.zeros(nv), np.ones(m)])
    res2 = linprog(obj, A_ub=np.array(A_big), b_ub=np.array(b_big), A_eq=np.array(eqA), b_eq=np.array(eqb),
                   bounds=[(None, None)] * nv + [(0, None)] * m, method='highs')
    return res2.x[:nv] if res2.status == 0 else res.x


def main():
    say('h22_post_referee_lp_variants.py (post hoc; which freedoms let tree + one loop make B-I-I the global minimum)')
    say('rank of the X_R arena: ' + ' '.join('%s %d' % (NAME(s), R[s]) for s in SECT))
    say('fields: ' + ', '.join(KEYS))
    say('')
    for label, M in MAPS.items():
        for ratio in (None, 2.0, 1.5):
            x = solve(M, ratio)
            tag = 'ratio free' if ratio is None else 'V2 = %.1f V1' % ratio
            if x is None:
                say('  %-44s %-12s : no (B-I-I never the strict unique global minimum)' % (label, tag))
            else:
                m = M.shape[1]
                c, v1, v2 = x[:m], x[m], x[m + 1]
                delta = M @ c
                say('  %-44s %-12s : YES  coefficients %s  (per field %s)  V1 %.3f V2 %.3f'
                    % (label, tag, np.round(c, 3), np.round(delta, 3), v1, v2))
    say('')
    say('Reading: the coefficients are per counted component (complex for X, adjoint weight for gauge fields), in units')
    say('of the tree gap V1 - V2 = 1 (L1-minimal witness).')
    with open(os.path.join(HERE, 'h22_post_referee_lp_variants_output.txt'), 'w', newline='\n',
              encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
