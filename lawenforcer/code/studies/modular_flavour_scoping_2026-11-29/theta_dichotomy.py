"""theta_dichotomy.py -- the strong-CP / SR0 dichotomy for modular A4 at weight 4 in the benchmark's Yukawa form
(Scoping MF0 §6; note S9 §7). Model: mf_common.ModelMF(form='W4', tilde=False), random parameters (mf_common.start).
No data are fitted. Reports:
  (1) off the P loci: the distribution of |thetabar_tree| = |arg det(M_u M_d)| over random points;
  (2) on Re tau = 0: thetabar in {0, pi}, M_u, M_d, M_e Hermitian, and |sin delta_CKM| (CKM phase not protected);
  (3) on Re tau = 1/2: thetabar in {0, pi}, and Hermiticity after one common diagonal rephasing D M D (D from a
      grid of sixth roots of unity);
  (4) on |tau| = 1 (Re tau != 0, +-1/2): |thetabar|.
On the P loci the Dirac matrices are Hermitian (up to a common rephasing), so Test SR0's eigenvalue no-go applies to
M_e = 0.0626 M_u - 3.000 M_d; off them thetabar_tree is generically O(1) and must be tuned to zero.
Run: python theta_dichotomy.py [seed]  (pinned Python of the record)."""
import sys
import cmath
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts'))
import ty_common as T  # noqa: E402
import mf_common as M  # noqa: E402
import numpy as np  # noqa: E402


def herm_res(A):
    return float(np.max(np.abs(A - A.conj().T)) / np.max(np.abs(A)))


def main(seed=17, n=3000):
    rng = np.random.default_rng(seed)
    m = M.ModelMF(form='W4', tilde=False)
    # (1) generic points
    th = []
    for _ in range(n):
        th.append(abs(m.matrices(M.start(m, rng))['thbar']))
    th = np.array(th)
    print('(1) random points (n=%d): median |thetabar| = %.3f rad; fraction |thetabar| < 1e-3: %.4f; < 0.1: %.3f'
          % (n, np.median(th), np.mean(th < 1e-3), np.mean(th < 0.1)))
    # (2) Re tau = 0
    ths, hr, sd = [], [], []
    for _ in range(n // 3):
        x = M.start(m, rng)
        x[m.i_tau] = 0.0
        mm = m.matrices(x)
        ths.append(min(abs(mm['thbar']), abs(abs(mm['thbar']) - np.pi)))
        hr.append(max(herm_res(mm['Mu']), herm_res(mm['Md']), herm_res(mm['Me'])))
        obs, ext, _ = m.observables(x, 'NO')
        sd.append(abs(np.sin(obs[T.K_CKM_DELTA])))
    print('(2) Re tau = 0 (n=%d): max dist(thetabar, {0,pi}) = %.1e ; max anti-Hermitian part = %.1e ; '
          '|sin delta_CKM| median %.2f, fraction > 0.3: %.2f' % (n // 3, max(ths), max(hr), np.median(sd),
                                                               np.mean(np.array(sd) > 0.3)))
    # (3) Re tau = 1/2
    phases = [cmath.exp(1j * np.pi * k / 3) for k in range(6)]
    ths, hr = [], []
    for _ in range(200):
        x = M.start(m, rng)
        x[m.i_tau] = 0.5 - 1e-12
        mm = m.matrices(x)
        ths.append(min(abs(mm['thbar']), abs(abs(mm['thbar']) - np.pi)))
        best = min(max(herm_res(D @ mm[k] @ D) for k in ('Mu', 'Md', 'Me'))
                   for a in phases for b in phases for D in [np.diag([1, a, b])])
        hr.append(best)
    print('(3) Re tau = 1/2 (n=200): max dist(thetabar, {0,pi}) = %.1e ; max anti-Hermitian part after the best common '
          'rephasing D M D = %.1e' % (max(ths), max(hr)))
    # (4) |tau| = 1, generic angle
    th4 = []
    for _ in range(500):
        x = M.start(m, rng)
        # tau = exp(i phi), phi in (pi/3, 2pi/3) away from pi/2 (Re tau = 0) and the ends (Re tau = +-1/2)
        phi = np.pi / 2 + rng.choice([-1, 1]) * rng.uniform(0.05, np.pi / 6 - 0.05)
        x[m.i_tau], x[m.i_tau + 1] = np.cos(phi), np.sin(phi)
        th4.append(abs(m.matrices(x)['thbar']))
    print('(4) |tau| = 1 (n=500, Re tau != 0, +-1/2): median |thetabar| = %.3f rad' % np.median(th4))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 17)
