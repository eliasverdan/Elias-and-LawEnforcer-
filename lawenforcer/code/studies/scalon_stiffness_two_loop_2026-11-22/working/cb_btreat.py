"""Computation CB, treatment (b) in full (deviation D4; REFEREE_CB F1). V0's plane coefficients are shifted by
(a, b, c) ln(mu/mu_m), with (a, b, c) the two-loop running of the s^4, s^2 h^2, h^4 coefficients extracted at mu_m
(out/cb_beta2_<k>.json, stage 1, run 4: the tachyon-free grid). Then the two-loop vacuum, the tuning and formula (b) are
redone exactly as cb_run does (vacuum_and_tuning_2, formula_b). This replaces cb_beta2's stage-2 linearisation, which
held the vacuum fixed and so added a L to B_eff one for one.
 - Only V0 is shifted: the running inside V1 and V2 would be three-loop order. dl_mf is unchanged.
 - At mu_m the shift is zero, so (b) = (a) there.

EXPECTED OUTCOME (written before the first run): at 2 mu_m it reproduces the referee's R5 (ref_cb_btreat_k_run1_output.txt,
lambda (b) in full = -0.3124, -0.1415, -0.1471, -0.2095 at points 0, 1, 3, 5) to 1e-5; at 4 mu_m there is no vacuum with
the shift either (a > 0 at every point).

Usage: py -3.11 cb_btreat.py <k>    Output: out/cb_btreat_<k>.json; stdout to cb_btreat_<k>_run<N>_output.txt.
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


def run(k):
    t0 = time.time()
    b2 = json.loads((HERE / 'out' / f'cb_beta2_{k}.json').read_text(encoding='utf-8'))
    res = json.loads((HERE / 'out' / f'cb_{k}.json').read_text(encoding='utf-8'))
    a_, b_, c_ = b2['beta2_plane']['s4'], b2['beta2_plane']['s2h2'], b2['beta2_plane']['h4']
    sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
    rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    print(f'CB (b) in full, point {k}: (a, b, c) = ({a_:+.6e}, {b_:+.6e}, {c_:+.6e}) per e-fold', flush=True)
    rows = [dict(fac=1.0, lam_a=res['scales'][0]['two']['lam'], lam_b=res['scales'][0]['two']['lam'], shift=0.0, vacuum=True)]
    for fac in (2.0, 4.0):
        mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
        P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=True)
        P.state = 0
        one = RUN.one_loop(P, v_ext / mu, mu, dl_mf)
        Lg = math.log(fac)
        P.v4 = np.array(P.v4, float)
        P.v4[0] += a_ * Lg; P.v4[2] += b_ * Lg; P.v4[4] += c_ * Lg
        P.state += 1; RUN._CACHE.clear()
        row_a = res['scales'][[r_['fac'] for r_ in res['scales']].index(fac)]
        lam_a = row_a['two'].get('lam')
        try:
            s2, d2, hist = RUN.vacuum_and_tuning_2(P, one['s0'])
        except RUN.NoVacuum as exc:
            rows.append(dict(fac=fac, lam_a=lam_a, lam_b=None, shift=None, vacuum=False, reason=str(exc)[:3000]))
            print(f'  mu {fac:g} mend: NO VACUUM with the (b) shift ({str(exc)[:120]}...)  ({time.time() - t0:.0f} s)', flush=True)
            RUN._CACHE.clear()
            continue
        fb = RUN.formula_b(P, s2, True)
        lam_b = fb['two_field_b'] + dl_mf
        Mh, _ = G.Mh_of_at(lam_b, mu)
        s_a = row_a['two'].get('s0')
        rows.append(dict(fac=fac, lam_a=lam_a, lam_b=lam_b, shift=None if lam_a is None else lam_b - lam_a, vacuum=True,
                         s0=s2, s0_over_s0a=None if s_a is None else s2 / s_a, B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'],
                         B_a=row_a['two'].get('B_eff'), K_a=row_a['two'].get('K_eff'), Lam_a=row_a['two'].get('Lam_eff'),
                         d2_resid=d2, Mh=Mh, fit_resid=fb['fit_resid_rel']))
        print(f'  mu {fac:g} mend: lambda (a) {lam_a} -> (b) in full {lam_b:+.6f} (shift {rows[-1]["shift"]}); vacuum s0 {s2:.6f}'
              f' (x{rows[-1]["s0_over_s0a"]} of (a)); B {fb["B_eff"]:.6f} (a: {row_a["two"].get("B_eff")}); K {fb["K_eff"]:.6f};'
              f' Lam {fb["Lam_eff"]:.6f}; d2 resid {d2:.1e}  ({time.time() - t0:.0f} s)', flush=True)
        RUN._CACHE.clear()
    lb = [r_['lam_b'] for r_ in rows if r_['lam_b'] is not None]
    out = dict(k=k, beta2_plane=dict(s4=a_, s2h2=b_, h4=c_), rows=rows, vacuum_at_every_scale=bool(len(lb) == 3),
               spread_b_full_two_scales=float(max(lb[:2]) - min(lb[:2])) if len(lb) >= 2 else None)
    print(f'  spread (mu_m, 2 mu_m) under (b) in full: {out["spread_b_full_two_scales"]}; vacuum at every scale:'
          f' {out["vacuum_at_every_scale"]}', flush=True)
    (HERE / 'out' / f'cb_btreat_{k}.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')


if __name__ == '__main__':
    run(int(sys.argv[1]))
