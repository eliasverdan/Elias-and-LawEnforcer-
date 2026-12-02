"""Computation CB, the control kept by deviation D1: at one point and mu_m, the two-loop valley against formula (b).
The valley as ha_run.valley: V_val(h) = min_s V(s, h) at h = eps s0, eps in (0.02, 0.03, 0.04, 0.05, 0.06, 0.08), fitted
to h^2, h^4, h^6, h^8; lambda_val = 4 a4 + dl_mf. Here V includes V2, at cb_run's two-loop vacuum and tuning (read from
out/cb_<k>.json). The minimisation in s at fixed h uses two five-point cubic fits in x = s^2 (+-1 %, then +-0.25 %),
started from the previous h.

EXPECTED OUTCOME (written before the first run): |lambda_val - lambda^(2) (formula (b))| <= 0.003 (the protocol's
method-control tolerance), as at one loop (< 1e-5 there, REFEREE_HA M1).

Usage: py -3.11 cb_valley.py <k> [fac]    Output: out/cb_valley_<k>[_<fac>].json; stdout to cb_valley_<k>[_<fac>]_run<N>_output.txt.
RUN 1 (point 1, mu_m): PASS, |difference| 1.5e-7.
Added after REFEREE_CB F8: an optional scale factor fac (default 1). EXPECTED OUTCOME for point 1 at 2 mu_m (written before
it), where the two-loop vacuum sits 22 % below the one-loop one: the same tolerance, 0.003.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cb_run as RUN   # noqa: E402

L = RUN.L; G = RUN.G
EPS = (0.02, 0.03, 0.04, 0.05, 0.06, 0.08)


def smin_h(P, h, s_guess):
    s = s_guess
    for width in (0.01, 0.0025):
        xg = s * s
        xs = xg * (1 + width * np.array([-1.0, -0.5, 0.0, 0.5, 1.0]))
        vs = np.array([RUN.Vc(P, math.sqrt(x), h, True) for x in xs])
        co = np.polyfit(xs - xg, vs, 3)
        roots = np.roots(np.polyder(co)); roots = roots[np.isreal(roots)].real
        dx = roots[np.argmin(np.abs(roots))]
        s = math.sqrt(xg + dx)
    return s, float(np.polyval(co, dx))


def run(k, fac=1.0):
    t0 = time.time()
    res = json.loads((HERE / 'out' / f'cb_{k}.json').read_text(encoding='utf-8'))
    row = res['scales'][[r_['fac'] for r_ in res['scales']].index(fac)]
    assert row['fac'] == fac and row['two'].get('lam') is not None
    sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
    rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
    P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=True)
    P.state = 0
    s0 = row['two']['s0']
    RUN.set_vacuum(P, s0)
    P.mt2 = row['two']['mt2']
    V00 = RUN.Vc(P, s0, 0.0, True)
    print(f'CB valley, point {k}, mu = {fac:g} mend: s0 {s0:.8f}, m_t^2 {P.mt2:+.6e}, formula (b) lambda {row["two"]["lam"]:+.6f}'
          f'  ({time.time() - t0:.0f} s)', flush=True)
    vals = []; s_prev = s0
    for e in EPS:
        h = e * s0
        sv, Vv = smin_h(P, h, s_prev); s_prev = sv
        vals.append((h, Vv - V00, sv))
        print(f'  eps {e}: s_min {sv:.8f}  V_val - V(s0,0) {Vv - V00:+.6e}  ({time.time() - t0:.0f} s)', flush=True)
    hh = np.array([v_[0] for v_ in vals]); yy = np.array([v_[1] for v_ in vals])
    X = np.vstack([hh ** 2, hh ** 4, hh ** 6, hh ** 8]).T
    co, *_ = np.linalg.lstsq(X, yy, rcond=None)
    co5, *_ = np.linalg.lstsq(X[:-1], yy[:-1], rcond=None)
    lam_val = 4 * co[1] + dl_mf
    diff = lam_val - row['two']['lam']
    out = dict(k=k, lam_val=float(lam_val), lam_b=row['two']['lam'], diff=float(diff), a2=float(co[0]), a4=float(co[1]),
               a4_drop_last=float(co5[1]), points=[dict(h=float(h), dV=float(dv), s=float(sv)) for h, dv, sv in vals],
               verdict='PASS' if abs(diff) <= 0.003 else 'FAIL')
    print(f'  valley lambda {lam_val:+.6f} (a4 drop last: {4 * co5[1] + dl_mf:+.6f}); formula (b) {row["two"]["lam"]:+.6f};'
          f' difference {diff:+.6f} -> {out["verdict"]} (tolerance 0.003)  ({time.time() - t0:.0f} s)', flush=True)
    tag = f'{k}' if fac == 1.0 else f'{k}_{fac:g}'
    (HERE / 'out' / f'cb_valley_{tag}.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')


if __name__ == '__main__':
    run(int(sys.argv[1]), float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
