"""Referee check r7: which sign(Phi) insertions split the 126's Pati-Salam components (for SHOULD-FIX S3)?

E = R^10 = E+ (6) + E- (4), S = diag(1_6, -1_4). On Lambda^5 E (252) the Hodge star squares to -1, and the 126 is its
+i eigenspace. Three SO(10)-covariant ways to let S act on a 5-form, each projected back onto the 126:
  Lambda^5 S                       (all five indices; eigenvalue (-1)^q on Lambda^p E+ x Lambda^q E-),
  D1 = sum_i S_i                   (one index at a time, a derivation; eigenvalue p - q),
  D2 = sum_{i<j} S_i S_j           (two indices; eigenvalue ((p - q)^2 - 5)/2).
The PS components are identified by (p, q) and by the so(6) + so(4) Casimirs.
"""
import itertools, math
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent / 'r7_126_insertions_output.txt'
log = []
def p_(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)
idx = list(itertools.combinations(range(10), 5)); pos = {I: n for n, I in enumerate(idx)}
n = len(idx)
star = np.zeros((n, n))
for a, I in enumerate(idx):
    Ic = tuple(x for x in range(10) if x not in I)
    perm = list(I) + list(Ic)
    sgn = np.linalg.det(np.eye(10)[perm])
    star[pos[Ic], a] = round(sgn)
p_(f'star^2 = -1: {np.allclose(star@star, -np.eye(n))}')
P = (np.eye(n) - 1j*star)/2                      # projector onto the +i eigenspace
w, U = np.linalg.eigh((P + P.conj().T)/2)
Ub = U[:, w > 0.5]
p_(f'dim of the +i eigenspace (the 126): {Ub.shape[1]}')
pq = [(sum(1 for x in I if x < 6), sum(1 for x in I if x >= 6)) for I in idx]
L5S = np.diag([(-1.0)**q for (pp, q) in pq])
D1 = np.diag([float(pp - q) for (pp, q) in pq])
D2 = np.diag([((pp - q)**2 - 5)/2 for (pp, q) in pq])
# PS Casimirs on Lambda^5 E (to label the components)
def so_gens(rng_):
    out = []
    for i in rng_:
        for j in rng_:
            if i < j:
                M = np.zeros((10, 10)); M[i, j] = 1; M[j, i] = -1; out.append(M)
    return out
def lift(M):
    W = np.zeros((n, n))
    for a, I in enumerate(idx):
        for slot in range(5):
            for r in range(10):
                c = M[r, I[slot]]
                if c == 0: continue
                J = list(I); J[slot] = r
                if len(set(J)) < 5: continue
                order = sorted(range(5), key=lambda k: J[k])
                sgn = np.linalg.det(np.eye(5)[order])
                W[pos[tuple(sorted(J))], a] += sgn*c
    return W
C6 = -sum(lift(M)@lift(M) for M in so_gens(range(6)))
C4 = -sum(lift(M)@lift(M) for M in so_gens(range(6, 10)))
H = Ub.conj().T
M6, M4 = H@C6@Ub, H@C4@Ub
for name, Op in (('Lambda^5 S', L5S), ('D1 (one index)', D1), ('D2 (two indices)', D2)):
    R = H@Op@Ub
    # joint diagonalisation with the Casimirs: report the operator's mean on each (C6, C4) eigenspace
    Z = M6 + 0.0137*M4 + 0.00071*R
    ev, V = np.linalg.eigh((Z + Z.conj().T)/2)
    vals = {}
    for k in range(V.shape[1]):
        v = V[:, k]
        c6 = float(np.real(v.conj()@M6@v)); c4 = float(np.real(v.conj()@M4@v)); r = float(np.real(v.conj()@R@v))
        key = (round(c6, 3), round(c4, 3))
        vals.setdefault(key, []).append(r)
    desc = '; '.join(f'(C_so6, C_so4) = {k}: dim {len(v)}, eigenvalue {np.mean(v):+.3f} (spread {np.ptp(v):.1e})'
                     for k, v in sorted(vals.items()))
    p_(f'{name:18s} on the 126: {desc}')
p_('labels: (10,1,3)+(10bar,3,1) dim 60; (15,2,2) dim 60; (6,1,1) dim 6')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')
