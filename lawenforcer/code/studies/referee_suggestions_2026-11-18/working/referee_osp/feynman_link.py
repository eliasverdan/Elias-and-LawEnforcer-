# Referee script (18 Nov 2026): the de Donder Feynman structure of S8 (Definition wn:def:feynman),
#   Pi_dD(k) h = k (.) (i_k h - (1/2) tr h k),
# is the composite of the anti-BRST and BRST operators on the even part of Sym^2_0 U, for EVERY k (null or not).
# Then Pi^2 = <k,k> Pi is the relation {Q_1,Q_2} = -<k,k> X_12, and Lemma wn:lem:R1 is invariance plus nilpotency.
# Run: py -3.11 feynman_link.py > feynman_link_output.txt     (imports osp_exact.py with Part 1 skipped)
import sys, io, contextlib
sys.argv.append('skip1')
with contextlib.redirect_stdout(io.StringIO()):
    import osp_exact as m
import numpy as np
from fractions import Fraction as Fr
eta = m.eta; S0 = m.S0
ev = [i for i in range(S0.d) if S0.par[i] == 0]
def hmat(i):
    A, B = S0.labels[i]; h = np.zeros((4, 4), dtype=object); h[A, B] = Fr(1); h[B, A] = Fr(1); return h
def coords(h): return [h[A, B] for (A, B) in [S0.labels[i] for i in ev]]
for kv in ([1, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0], [2, 1, -1, 3]):
    kup = np.array(kv, dtype=np.int64); kl = eta @ kup; k2 = int(kup @ eta @ kup)
    Q1 = S0.rep(m.Qop(0, kup), 1); Q2 = S0.rep(m.Qop(1, kup), 1)
    P21 = (Q2 @ Q1)[np.ix_(ev, ev)]; P12 = (Q1 @ Q2)[np.ix_(ev, ev)]
    Pi = np.zeros((10, 10), dtype=object)
    for c, i in enumerate(ev):
        h = hmat(i); v = h @ kl - Fr(1, 2) * (eta @ h).trace() * kup
        out = np.outer(kup, v) + np.outer(v, kup)
        Pi[:, c] = coords(out)
    s21 = next((s for s in (1, -1) if not np.any(P21 - s * Pi)), None); s12 = next((s for s in (1, -1) if not np.any(P12 - s * Pi)), None)
    print(f'k = {kv}, <k,k> = {k2:+d}:  Q_2 Q_1 = ({s21}) Pi_dD on the even part: {s21 is not None};  Q_1 Q_2 = ({s12}) Pi_dD: {s12 is not None};  '
          f'Pi^2 = <k,k> Pi: {not np.any(Pi @ Pi - k2 * Pi)};  rank Pi = {m.fr_rank([[x for x in row] for row in Pi.tolist()])}')
