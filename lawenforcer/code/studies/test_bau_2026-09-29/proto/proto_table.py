"""Derivation-stage check of the kappa-table interpolation error (asinh transform, bilinear on the frozen grid),
to set the K4 tolerance before freezing.  Local 2x2 cells only (no full table)."""
import sys
import pathlib
import math

HERE = pathlib.Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / 'scripts'))
import bau_common as B  # noqa: E402
import numpy as np  # noqa: E402

rng = np.random.default_rng(11)
worst_rel, worst_abs, rows = 0.0, 0.0, []
for t in range(120):
    K = 10 ** rng.uniform(-3, 3)
    P0 = 10 ** rng.uniform(-4, 0)
    init = 'thermal' if t % 2 == 0 else 'zero'
    lk, lp = math.log10(K), math.log10(P0)
    ik = int(np.floor((lk - B.TAB_LOGK[0]) / (B.TAB_LOGK[1] - B.TAB_LOGK[0])))
    ip = int(np.floor((lp - B.TAB_LOGP[0]) / (B.TAB_LOGP[1] - B.TAB_LOGP[0])))
    ip = min(ip, len(B.TAB_LOGP) - 2)
    T = np.zeros((len(B.TAB_LOGK), len(B.TAB_LOGP)))
    for a in (ik, ik + 1):
        Kn = 10 ** B.TAB_LOGK[a]
        P = 10 ** B.TAB_LOGP[[ip, ip + 1]]
        prod, _ = B.stage_ode(Kn, P, np.ones(2), 1e-4, init)
        T[a, ip:ip + 2] = np.arcsinh(prod / B.KAPPA0)
    kt = B.kappa_interp(T, np.array([K]), np.array([P0]))[0]
    ke, _ = B.stage_ode(K, [P0], [1.0], 1e-4, init)
    err = abs(kt - ke[0])
    rel = err / abs(ke[0]) if ke[0] != 0 else np.inf
    rows.append((K, P0, init, ke[0], kt, rel))
    worst_rel = max(worst_rel, err / (abs(ke[0]) + 1e-4))
    worst_abs = max(worst_abs, err)
rows.sort(key=lambda r: -r[5])
print('worst |dk|/(|k| + 1e-4) = %.4f ; worst |dk| = %.2e' % (worst_rel, worst_abs))
print('ten worst relative errors (K, P0, init, kappa_ode, kappa_table, rel):')
for r in rows[:10]:
    print('  K %.3e P0 %.3e %-7s ode %+.4e table %+.4e rel %.3e' % r)
neg = [r for r in rows if r[3] < 0]
print('negative kappa cases: %d of %d' % (len(neg), len(rows)))
