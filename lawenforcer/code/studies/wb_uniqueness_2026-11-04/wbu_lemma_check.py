"""Numerical check of the three identities/inequalities behind the exact lemma (REPORT sec. LEMMA)."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import wbu_run as R  # noqa: E402
import numpy as np  # noqa: E402
rng = np.random.default_rng(11)
worst = [0, 0, 0, np.inf]
for _ in range(20000):
    x = rng.normal(size=16) * rng.uniform(0.1, 2)
    X = R.X_of(x); H = R.T.composite(X)
    n = np.sum(np.abs(X) ** 2); l = np.sum(np.abs(X[3]) ** 2)
    HH = H @ H.conj().T; q = np.trace(HH @ HH).real
    worst[0] = max(worst[0], abs(np.sum(np.abs(H) ** 2) - n ** 2) / n ** 2)
    worst[1] = max(worst[1], abs(np.sum(np.abs(H[R.TW]) ** 2) - (n ** 2 - l ** 2)) / n ** 2)
    worst[2] = max(worst[2], (l ** 4 - q) / n ** 4)
    lam = 2 * rng.uniform(1.0, 10)
    worst[3] = min(worst[3], R.W(x, lam) - (-1.0))
print('max rel |H|^2 - n^2: %.1e' % worst[0])
print('max rel |P_t H|^2 - (n^2 - l^2): %.1e' % worst[1])
print('max (l^4 - q)/n^4 (must be <= 0): %.2e' % worst[2])
print('min W - V(D5) over random points, sigma in [1, 10]: %.3e (must be >= 0)' % worst[3])
