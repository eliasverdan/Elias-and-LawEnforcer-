"""Referee of Test HSM, script 5: the large-s strip at f = 0.5681 (GL-HS's C-M2 region), with exact evaluations.

At cases D and S the interpolant stops at the last admissible node s = 1.35 (y = 0.2-1.25), while the admissibility
edge is at s ~ 1.57-1.60 (r4_maps_output.txt). Model G's curve at small tan b runs through that strip with a Sigma-
dominated up state. Here, per (setting, branch, tan b), the curve is sampled with exact evaluations for s in
[1.25, edge], R_G, the S1 margin and |E| are printed, and every exact sign change of R_G is refined (glhs_lib.refine_G)
and evaluated (r2_reproduce.evaluate: S1, the GW point, the band, the two-field part, lambda(mu_m), M_h).
Writes nothing but stdout.
Usage (from this folder): py -3.11 r5_strip.py <setting> [<setting> ...]
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r2_reproduce as R   # noqa: E402
G = R.G

T0 = time.time()
hs = G.HS(); ev = G.Evaluator(hs)
print(f'engine built in {time.time() - T0:.0f} s', flush=True)
for name in sys.argv[1:]:
    st, Lb, lN = R.setting(name)
    for sig in (1, -1):
        for tb in (0.02, 0.05):
            XD, YD = R.branch(sig, st.yb, st.ytau)
            sb = tb / math.sqrt(1 + tb * tb)
            # s(u) = |XD| sqrt(1+u^2) / (sb u): u for s in [1.25, 1.62]
            def u_of_s(s):
                k = abs(XD) / (sb * s)          # u / sqrt(1+u^2) = k
                return k / math.sqrt(1 - k * k)
            us = np.geomspace(u_of_s(1.62), u_of_s(1.25), 14)
            print(f'--- {name} sig {sig:+d} tb {tb}: scanning s 1.25-1.62 (lambda_0 {lN:.4g})', flush=True)
            prev = None
            for u in us[::-1]:
                y, s = (float(v) for v in G.yt_s_of_u(sig, tb, u, st.yb, st.ytau))
                r = ev.at(st, Lb, (1.0, 1.0), y, s, want_gw=False, lN=lN)
                if not r['adm']:
                    print(f'   u {u:.5f} y {y:.4f} s {s:.4f}: inadmissible', flush=True)
                    prev = None
                    continue
                LS = R.light(r['Mu'], r['Md'], y, s, sig, st, 'G')
                print(f"   u {u:.5f} y {y:.4f} s {s:.4f}: RG {LS['RG']:+.4e} S1m {LS['S1m']:+.2e} |E| {LS['Enorm']:.2e} "
                      f"sigma_u {LS['sigma_u']:.4f}", flush=True)
                if prev is not None and prev[1] * LS['RG'] < 0:
                    ua, ub = sorted((prev[0], u))
                    yy = G.refine_G(ev, st, Lb, (1.0, 1.0), sig, tb, ua, ub, lN)
                    if yy is None:
                        print('   refinement failed', flush=True)
                    else:
                        R.evaluate(hs, ev, name, sig, 'G', yy[0], yy[1], rec=None, full=True, label=f'strip tb {tb}')
                prev = (u, LS['RG'])
print(f'done in {time.time() - T0:.0f} s', flush=True)
