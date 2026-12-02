"""theta_cusp.py -- where do random points with small |thetabar| sit? (Scoping MF0 §6; follow-up to theta_dichotomy.py)
Bins random W4 (no tilde) points by Im tau; per bin: fraction |thetabar| < 1e-3 and median |sin delta_CKM| among them."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts'))
import ty_common as T
import mf_common as M
import numpy as np
rng = np.random.default_rng(23)
m = M.ModelMF(form='W4', tilde=False)
rows = []
for _ in range(4000):
    x = M.start(m, rng)
    obs, ext, mm = m.observables(x, 'NO')
    rows.append((x[m.i_tau + 1], abs(mm['thbar']), abs(np.sin(obs[T.K_CKM_DELTA]))))
a = np.array(rows)
for lo, hi in ((0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 4.0)):
    s = a[(a[:, 0] >= lo) & (a[:, 0] < hi)]
    small = s[s[:, 1] < 1e-3]
    print('Im tau in [%.1f, %.1f): n=%4d  frac |thetabar|<1e-3 = %.3f  median|thetabar| = %.2e  '
          'median |sin dCKM| (small-thetabar pts) = %s  (all pts) = %.2e'
          % (lo, hi, len(s), len(small) / max(len(s), 1), np.median(s[:, 1]),
             ('%.2e' % np.median(small[:, 2])) if len(small) else '-', np.median(s[:, 2])))
