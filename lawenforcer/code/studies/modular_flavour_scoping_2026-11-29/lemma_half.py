"""lemma_half.py -- numerical bound behind Scoping MF0 §5 / note S9 Lemma 1.

For the weight-2 level-3 triplet Y(tau) (mf_common.Y2) and the A4 invariants M_S, M_A (mf_common.MS, MA), scan
  M = cos(t) M_S(Y(tau)) + i sin(t) M_A(Y(tau)),  |Re tau| <= 1/2,  0.5 <= Im tau <= 6,  t in [0, pi)
(the overall scale drops out of the ratio) and report min s2/s1 (singular values s1 >= s2 >= s3), from a random
scan followed by Nelder-Mead polishing of the 30 lowest points. The box contains the standard fundamental domain
(|Re tau| <= 1/2, |tau| >= 1); singular-value ratios are invariant under the modular group up to the unitary rho(g)
and the factor (c tau + d)^2, so the bound on the box covers all tau with Im tau <= 6, and the cusp limit is printed.
This is a numerical bound, not a proof. Run: python lemma_half.py [seed]  (pinned Python of the record)."""
import sys
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts'))
import ty_common as T  # noqa: E402,F401  (puts the pinned numpy/scipy on the path)
import mf_common as M  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402


def ratio(p):
    re, im, th = p
    if im < 0.5 or im > 6 or abs(re) > 0.5:
        return 10.0
    y = M.Y2(complex(re, im))
    s = np.linalg.svd(np.cos(th) * M.MS(y) + 1j * np.sin(th) * M.MA(y), compute_uv=False)
    return s[1] / s[0]


def main(seed=7, n=200000):
    rng = np.random.default_rng(seed)
    re = rng.uniform(-0.5, 0.5, n)
    im = np.exp(rng.uniform(np.log(0.5), np.log(6.0), n))
    th = rng.uniform(0, np.pi, n)
    y = M.Y2(re + 1j * im)
    m = np.cos(th)[:, None, None] * M.MS(y) + 1j * np.sin(th)[:, None, None] * M.MA(y)
    s = np.linalg.svd(m, compute_uv=False)
    r = s[:, 1] / s[:, 0]
    print('random scan: %d points, min s2/s1 = %.6f, min s3/s1 = %.2e' % (n, r.min(), (s[:, 2] / s[:, 0]).min()))
    best = min((minimize(ratio, [re[j], im[j], th[j]], method='Nelder-Mead',
                         options=dict(xatol=1e-10, fatol=1e-12, maxiter=4000)) for j in np.argsort(r)[:30]),
               key=lambda o: o.fun)
    print('polished: min s2/s1 = %.6f at Re tau %.4f, Im tau %.4f, t %.4f' % (best.fun, *best.x))
    print('cusp: Y(6i) = %s ; singular values of M_S = %s' % (np.round(M.Y2(6j), 8),
                                                              np.round(np.linalg.svd(M.MS(M.Y2(6j)),
                                                                                     compute_uv=False), 6)))
    print('bound s2/s1 >= 1/2 holds on the scanned box: %s' % (min(r.min(), best.fun) >= 0.5 - 1e-6))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
