"""edit_s3_k11d.py -- agent "editor", 28 Sep 2026 (pre-freeze drafting aid for protocol_v2.txt control K11(d); not a
frozen test). Same light-doublet reduction and conventions as edit_s3_toy.py (this folder), with the entry structure of
K11(d): Phi-Sigma entries (1,3), (2,4) real, soft (1,2) real PLUS a complex alpha_2-type (1,2) term added by hand.
K11(d) requires dist(theta-bar, {0, pi}) > 1e-6 in at least 50 % of 2000 samples (shows that S3(d) can fail).
Also re-runs the positive control K11(e) (every off-diagonal entry real): every sample must have dist <= 1e-10.
"""
import numpy as np

rng = np.random.default_rng(20260929)


def herm(n=3):
    A = rng.uniform(-1, 1, (n, n)) + 1j * rng.uniform(-1, 1, (n, n))
    return (A + A.conj().T) / 2


def sample(complex12):
    while True:
        M = np.diag(rng.uniform(0.2, 1.2, 4)).astype(complex)
        def put(i, j, val):
            M[i, j] += val
            M[j, i] += np.conj(val)
        v12 = rng.uniform(-0.3, 0.3) + (rng.uniform(-0.3, 0.3) + 1j * rng.uniform(-0.3, 0.3) if complex12 else 0.0)
        put(0, 1, v12); put(0, 2, rng.uniform(-0.3, 0.3)); put(1, 3, rng.uniform(-0.3, 0.3))
        P = np.diag([1.0, 1.0, 0.0, 0.0])
        lo, hi = -5.0, 5.0
        f = lambda s: np.linalg.eigvalsh(M - s * P)[0]
        if f(lo) < 0 or f(hi) > 0:
            continue
        for _ in range(200):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
        ev, V = np.linalg.eigh(M - lo * P)
        if ev[1] < 0.01:
            continue
        c = V[:, 0]
        return c * np.exp(-1j * np.angle(c[np.argmax(np.abs(c))]))


def dist(c):
    Yu, Yd, Y15u, Y15d = [herm() for _ in range(4)]
    h1, h2, h3, h4 = c
    Mu = (Yu * np.conj(h1) + Yd * np.conj(h2) + Y15u * np.conj(h3) + Y15d * np.conj(h4)) / 2
    Md = (Yu * h2 + Yd * h1 + Y15u * h4 + Y15d * h3) / 2
    th = np.angle(np.linalg.det(Mu) * np.linalg.det(Md))
    return min(abs(th), abs(np.pi - abs(th)))


d = np.array([dist(sample(True)) for _ in range(2000)])
print('K11(d) (complex alpha_2-type (1,2) added, Phi-Sigma real): fraction > 1e-6 = %.3f ; median = %.2e (requirement: >= 0.5)'
      % (np.mean(d > 1e-6), np.median(d)))
d = np.array([dist(sample(False)) for _ in range(2000)])
print('K11(e) (all off-diagonal entries real): max = %.2e (requirement: <= 1e-10 in every sample)' % d.max())
print('done')
