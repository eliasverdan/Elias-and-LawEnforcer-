"""Referee check of W-A: two windows recomputed with GL-S's own beta function (GLS.beta_c, not FastBeta) and the
referee's own edge finding:
  - L_hi: secant/brentq on ln M_WR(ln Lambda_b) = ln(1.7 m_R) (W1's convention, method 1);
  - L_cross: root of lambda_D5(m_R; ln Lambda_b) = 0 (the D5 quartic exactly at m_R), a different criterion from
    GL-W's bisection on 'a crossing exists'; M_WR just above it;
  - L_0.6: M_WR^ext = 0.6 m_R (extended convention, method 2 at m_R).
Also the lambda_N convergence at the centre, and one decisive down-run compared with GL-W's FastBeta down-run.
Usage: python ref_wa.py > ref_wa_output.txt ; writes ref_wa.json"""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
import ref_lib as R

GLW = R.GLMDIR / 'glw'
WIN = json.load(open(GLW / 'glw_windows.json'))
M = R.Model()
out = []
COMBOS = [([0.5681, 'D'], 'F:0.8'), ([1e-5, 'H'], "F':0.5")]


def row(case, flab):
    return [r for r in WIN['rows'] if r['case'] == case and r['fit'] == flab][0]['window']


for case, flab in COMBOS:
    t0 = time.time()
    ft = R.fit(flab)
    su = M.up(case[0], case[1], ft, 3e16)
    cache = {}

    def pt(lnL, lN=1e4):
        key = (round(lnL, 12), lN)
        if key not in cache:
            sd = M.down(su, lN, math.exp(lnL))
            G = M.gw(su, sd)
            cache[key] = (G, float(sd.sol(math.log(R.MR)) @ M.vD5))
        return cache[key]
    w = row(case, flab)
    # L_hi
    f_hi = lambda x: math.log(pt(x)[0]['MWR'] / (1.7 * R.MR))
    a, b = math.log(w['L_hi'] / 1.15), math.log(w['L_hi'] * 1.15)
    Lhi = math.exp(brentq(f_hi, a, b, xtol=1e-7))
    # L_cross: lambda_D5 at m_R = 0
    f_cr = lambda x: pt(x)[1]
    a, b = math.log(w['L_cross'] / 1.1), math.log(w['L_cross'] * 1.1)
    Lcr = math.exp(brentq(f_cr, a, b, xtol=1e-8))
    Gc = pt(math.log(Lcr * (1 + 1e-6)))[0]
    Gb = pt(math.log(Lcr * (1 - 1e-6)))[0]
    # L_0.6 (extended convention)
    f_06 = lambda x: math.log(pt(x)[0]['MWR'] / (0.6 * R.MR))
    a, b = math.log(w['L_06'] / 1.15), math.log(w['L_06'] * 1.15)
    L06 = math.exp(brentq(f_06, a, b, xtol=1e-7))
    Lc = math.sqrt(Lcr * Lhi)
    Gm = pt(math.log(Lc))[0]
    conv = {}
    for lN in (30.0, 1e2, 1e3, 1e4):
        conv[lN] = pt(math.log(Lc), lN)[0]['MWR']
    rec = dict(case=case, fit=flab, L_hi=Lhi, L_cross=Lcr, L_06=L06, L_c=Lc, MWR_cross=Gc['MWR'], crossing_above=Gc['crossing'],
               crossing_below=Gb['crossing'], mu_at_cross=Gc['mu'], MWR_c=Gm['MWR'], B_c=Gm['B'], ratio_c=Lc / Gm['MWR'],
               conv={str(k): v for k, v in conv.items()},
               glw=dict(L_hi=w['L_hi'], L_cross=w['L_cross'], L_06=w['L_06'], L_c=w['L_c'], MWR_cross=w.get('MWR_at_L_cross')))
    print(f"== ({case[0]:g}, {case[1]}) {flab}: L_hi {Lhi:.6e} (GL-W {w['L_hi']:.6e}, rel {Lhi / w['L_hi'] - 1:+.1e}); L_cross "
          f"{Lcr:.6e} (GL-W {w['L_cross']:.6e}, rel {Lcr / w['L_cross'] - 1:+.1e}); crossing just above/below {Gc['crossing']}/"
          f"{Gb['crossing']}; mu* there {Gc['mu'] / R.MR:.6f} m_R; M_WR at the crossing edge {Gc['MWR'] / R.MR:.4f} m_R (GL-W "
          f"{w.get('MWR_at_L_cross', float('nan')) / R.MR:.4f}); L_0.6 {L06:.6e} (GL-W {w['L_06']:.6e}, rel {L06 / w['L_06'] - 1:+.1e}); "
          f"centre {Lc:.6e}: M_WR {Gm['MWR']:.6e} = {Gm['MWR'] / R.MR:.4f} m_R, Lambda_b/M_WR {Lc / Gm['MWR']:.3f}, B {Gm['B']:.5f}; "
          f"lambda_N convergence at the centre: M(1e4)/M(1e3)-1 {conv[1e4] / conv[1e3] - 1:+.2e}, M(1e3)/M(1e2)-1 "
          f"{conv[1e3] / conv[1e2] - 1:+.2e}, M(1e2)/M(30)-1 {conv[1e2] / conv[30.0] - 1:+.2e} [{time.time() - t0:.0f} s, "
          f"{len(cache)} down-runs]", flush=True)
    out.append(rec)

# one decisive down-run compared with GL-W's FastBeta (glw_lib.GLW.down) at (0.5681, D) F(0.8), L_c
sys.path.append(str(GLW))
import glw_lib as WL                                     # noqa: E402  (read-only import; no bytecode)
W = WL.GLW('sigma')
case, flab = [0.5681, 'D'], 'F:0.8'
w = row(case, flab)
ft = R.fit(flab)
su = M.up(case[0], case[1], ft, 3e16)
sdA = M.down(su, 1e4, w['L_c'])
sdB = W.down(su, 1e4, w['L_c'])
tm = math.log(R.MR)
dc = float(np.abs(sdA.sol(tm) - sdB.sol(tm)).max() / np.abs(sdA.sol(tm)).max())
GA = M.gw(su, sdA); GBp = W.method1(sdB, su)
print(f"FastBeta check at ({case[0]:g}, {case[1]}) {flab} L_c {w['L_c']:.6e}: max rel diff of c(m_R) {dc:.1e}; M_WR "
      f"{GA['MWR']:.10e} (GL-S beta_c) vs {GBp['MWR']:.10e} (FastBeta), rel {GA['MWR'] / GBp['MWR'] - 1:+.1e}", flush=True)
out.append(dict(fastbeta_check=dict(dc=dc, M_glsbeta=GA['MWR'], M_fast=GBp['MWR'])))
json.dump(out, open(R.HERE / 'ref_wa.json', 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
print('ALL DONE', flush=True)
