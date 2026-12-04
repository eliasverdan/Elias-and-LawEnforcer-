"""V2 equivalence test (disclosed): run 3's fast V_SM against run 2's (SL.v1 + Profile.at) on random points; timing."""
import sys, pathlib, time, math
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import pix_run2 as A
import pix_run3 as B
MR = A.sm_setup(); B.sm_setup(); A.jsplines(); B.jsplines(); np = A.np
M = A.matchings()
rng = np.random.default_rng(1)
worst = 0.0
for nm in M:
    m = M[nm]
    pr = A.SL.Profile(m['x'], A.xi_of(m), 'i', lam_x=m['lam'])
    Va = A.UV(pr); Vb = B.UV(pr)
    for _ in range(300):
        h = 10 ** rng.uniform(8, 13.9); R = (10 ** rng.uniform(6, 13.5)) ** 2 * rng.integers(0, 2); T = 10 ** rng.uniform(8, 13) * rng.integers(0, 2)
        hh = np.array([h, 1.01 * h])
        a = Va.vsm(hh, R, T) - Va.vsm(0 * hh + 1.0, R, T); b = Vb.vsm(hh, R, T) - Vb.vsm(0 * hh + 1.0, R, T)
        da = Va.dV(h, R, T); db = Vb.dV(h, R, T)
        worst = max(worst, float(np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-300))), abs(da - db) / max(abs(da), 1e-300))
    t = time.time()
    for _ in range(500): Vb.vsm(hh, R, T)
    tb = (time.time() - t) / 500
    t = time.time()
    for _ in range(100): Va.vsm(hh, R, T)
    ta = (time.time() - t) / 100
    print(nm, 'worst rel diff so far', worst, 'time old/new us', round(ta * 1e6), round(tb * 1e6))
