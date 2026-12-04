"""POST-RUN-1 timing probe (disclosed in DEVIATIONS V2): cost of one V_U evaluation and its parts."""
import sys, pathlib, time, math
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import pix_run2 as P
MR = P.sm_setup(); P.jsplines(); np = P.np
M = P.matchings(); m = M['RI_k1']
X = P.XTab(1.0, m['lam'], m['x'])
pr = P.SL.Profile(m['x'], P.xi_of(m), 'i', lam_x=m['lam'])
V = P.UV(pr, X)
h = np.array([1e13, 1.0001e13]); R = 3 * (1e12) ** 2; T = 1e11
for nm, f in (('full', lambda: V(h, R, T)), ('vsm', lambda: V.vsm(h, R, T)), ('W', lambda: X.W(h / MR, R / MR ** 2)),
              ('DVT', lambda: X.DVT(h / MR, T / MR)), ('prof.at', lambda: pr.at(np.array([30.0, 30.1]))),
              ('v1', lambda: P.SL.v1(h * h, R, h * h, pr.at(np.array([30.0, 30.1])), True)),
              ('a_sp', lambda: X.a_sp(0.01, 0.01))):
    t = time.time()
    for _ in range(2000):
        f()
    print(nm, round((time.time() - t) / 2000 * 1e6, 1), 'us')
