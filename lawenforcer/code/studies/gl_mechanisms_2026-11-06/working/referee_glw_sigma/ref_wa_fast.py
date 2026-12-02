"""Referee: one decisive down-run with GL-S's beta function (GLS.beta_c) against GL-W's FastBeta (glw_lib.GLW.down),
at (0.5681, D) F(0.8), L_c, lambda_N = 1e4. (ref_wa.py stopped at this step: GL-W's GLS instance had no unpack until
its own run_up; here both GW evaluations use the same up-run.)
Usage: python ref_wa_fast.py > ref_wa_fast_output.txt"""
import sys, math, json
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import ref_lib as R
GLW = R.GLMDIR / 'glw'
sys.path.append(str(GLW))
import glw_lib as WL                                     # noqa: E402  (read-only)

WIN = json.load(open(GLW / 'glw_windows.json'))
M = R.Model(); W = WL.GLW('sigma')
case, flab = [0.5681, 'D'], 'F:0.8'
w = [r for r in WIN['rows'] if r['case'] == case and r['fit'] == flab][0]['window']
ft = R.fit(flab)
su = M.up(case[0], case[1], ft, 3e16)
W.S.unpack = M.S.unpack
for Lb, lab in ((w['L_c'], 'L_c'), (w['L_lo_M1'] * 1.001, 'LO')):
    sdA = M.down(su, 1e4, Lb)
    sdB = W.down(su, 1e4, Lb)
    worst = 0.0
    for t in np.linspace(math.log(Lb), math.log(R.MR), 41):
        a, b = sdA.sol(t), sdB.sol(t)
        worst = max(worst, float(np.abs(a - b).max() / np.abs(a).max()))
    GA = M.gw(su, sdA); GB = W.method1(sdB, su)
    print(f"({case[0]:g}, {case[1]}) {flab} {lab} Lb {Lb:.6e}: max rel diff of c(t) along the run (41 points) {worst:.1e}; "
          f"mu* {GA['mu']:.10e} vs {GB['mustar']:.10e}; M_WR {GA['MWR']:.10e} (GL-S beta_c) vs {GB['MWR']:.10e} (FastBeta), "
          f"rel {GA['MWR'] / GB['MWR'] - 1:+.1e}", flush=True)
print('ALL DONE')
