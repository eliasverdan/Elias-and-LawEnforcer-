"""cusp_far.py -- the near-cusp region extended to Im tau in [3, 7] (referee of S9 sec. 7, M3/M4). Random W4 (no tilde)
points (mf_common.start: couplings log-uniform in [1e-6, 3] with random signs, Majorana in [1e-4, 1.5], Re tau uniform
in [-1/2, 1/2]), with Im tau set uniformly in each bin. For each bin: the fraction of points whose thetabar_tree tends
to 0 or to pi (theta = pi is not viable: it is a negative light-quark mass), the median distance of thetabar from 0 on
the 0-branch, and the light-state left/right misalignment angle of M_d and M_e, angle = arccos|<u, v>| for the lightest
singular vectors (0 for a Hermitian matrix; the 'defect' 1 - |<u, v>| of cusp_hermiticity.py is ~ angle^2 / 2)."""
import sys
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts'))
import ty_common as T  # noqa: E402,F401
import mf_common as M  # noqa: E402
import numpy as np  # noqa: E402


def angle(A):
    U, s, Vh = np.linalg.svd(A)
    return float(np.arccos(min(1.0, abs(np.vdot(U[:, 2], Vh.conj().T[:, 2])))))


def main(seed=31, n=600):
    rng = np.random.default_rng(seed)
    m = M.ModelMF(form='W4', tilde=False)
    for lo, hi in ((3, 4), (4, 5), (5, 6), (6, 7)):
        rows = []
        for _ in range(n):
            x = M.start(m, rng)
            x[m.i_tau + 1] = rng.uniform(lo, hi)
            mm = m.matrices(x)
            th = abs(mm['thbar'])
            rows.append((th, np.pi - th, angle(mm['Md']), angle(mm['Me'])))
        a = np.array(rows)
        zero = a[a[:, 0] < a[:, 1]]
        print('Im tau [%d,%d): n=%d ; 0-branch %.2f, pi-branch %.2f ; 0-branch median |thetabar| %.1e, frac < 1e-10: %.2f ;'
              ' light misalignment angle median M_d %.3f, M_e %.3f rad'
              % (lo, hi, n, len(zero) / n, 1 - len(zero) / n, np.median(zero[:, 0]), np.mean(zero[:, 0] < 1e-10),
                 np.median(a[:, 2]), np.median(a[:, 3])))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 31)
