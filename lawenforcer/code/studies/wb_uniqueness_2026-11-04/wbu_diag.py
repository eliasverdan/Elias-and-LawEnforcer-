"""Post hoc (not pre-registered; cannot change the verdict): polish near-minimisers with tight tolerances and measure
the Hessian of W at D5 on the twisted block."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import wbu_run as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

r = 1.0
xd = np.zeros(16); xd[2 * (2 * 3 + 0)] = r
VD5 = R.W(xd, 0.0)
rng = np.random.default_rng(7)
for s in (1.05, 1.2, 1.5, 2.0, R.T.SIGMA_HI):
    lam = 2 * s
    worst = 0.0; nlow = 0
    for _ in range(40):
        x0 = rng.normal(size=16) * rng.uniform(0.2, 1.5)
        res = minimize(R.W, x0, args=(lam,), method='BFGS', options=dict(gtol=1e-13, maxiter=20000))
        pass
        if res.fun < VD5 - 1e-12:
            nlow += 1
        if res.fun < VD5 + 1e-9:
            worst = max(worst, R.tw_norm(res.x))
    # Hessian at D5 (finite differences), eigenvalues
    h = 1e-4; E = np.eye(16); Hs = np.zeros((16, 16))
    for i in range(16):
        for j in range(16):
            Hs[i, j] = (R.W(xd + h * E[i] + h * E[j], lam) - R.W(xd + h * E[i] - h * E[j], lam)
                        - R.W(xd - h * E[i] + h * E[j], lam) + R.W(xd - h * E[i] - h * E[j], lam)) / (4 * h * h)
    ev = np.sort(np.linalg.eigvalsh(Hs))
    print('sigma %.4f: starts below V(D5) %d; max twisted norm among minima after polish %.2e; Hessian eigs %s'
          % (s, nlow, worst, np.round(ev, 6)))
