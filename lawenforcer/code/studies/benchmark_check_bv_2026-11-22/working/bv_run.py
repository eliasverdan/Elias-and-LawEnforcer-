"""Check BV, main run (PROTOCOL_BV s.2.2-2.4): at candidate cand (1: K1, 2: K2) and x = mu/m_R in (0.5, 1, 2, 4):
 (A) the record's formula (GL-JN's referee own_matching: B held and B(mu'));
 (B) the direct one-loop matching (audit HA's method: computation CB's one-loop vacuum, tuning and formula (b) on the 191
     plane, E inside the couplings, dl_mf the engine's tree exchange);
 (C) the direct two-loop matching, treatment (a) (CB's V2 in its matching mode, V2g; coarse scan, joint tuning, formula (b)).
Also V0, V1, V2 at the one-loop vacuum (V2/V1) and the V2 parts at the two-loop vacuum.

EXPECTED OUTCOME (written before the first run; PROTOCOL_BV Q2-Q4): at x = 1 the direct one-loop lambda lies within 0.01
of the record's; |V2/V1| < 10 % at x = 1; a two-loop vacuum exists at all four scales.
RUN 1 RESULT, K1 (bv_run_K1_run1_output.txt, out/bv_run_K1.json): x = 1 direct one loop lambda -0.010601 (record, B
 held, -0.009984: within 0.01, holds); V2/V1 at the one-loop vacuum +1.7e-5 at x = 1 (holds; +0.053, -0.156, -0.299 at
 x = 0.5, 2, 4); two-loop vacuum at x = 0.5, 1, 2, none at x = 4 (fails). M_h one loop 122.00, 124.56, 126.16, 127.30;
 two loops (a) 123.75, 124.92, 124.67, -.

Usage: py -3.11 bv_run.py <cand>    Output: out/bv_run_K<cand>.json; stdout to bv_run_K<cand>_run<N>_output.txt.
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402

RF = Bc.RF


def run(cand):
    t0 = time.time()
    pt = Bc.point(cand)
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45)
    out = dict(cand=cand, setup_sec=Bc.SETUP_SEC, scales=[])
    fn = HERE / 'out' / f'bv_run_K{cand}.json'
    print(f'BV K{cand}: GW conv {pt["r"]["gw"]["conv"]}, B {pt["r"]["gw"]["B"]:.9f}, v {pt["r"]["gw"]["v"]:.6e}  '
          f'({time.time() - t0:.0f} s)', flush=True)
    for x in Bc.X_SCALES:
        sc = Bc.at_scale(pt, x, below=below)
        mu = sc['mu']
        t1 = time.time()
        P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0,
                                  two_loop=True)
        P.state = 0
        rec = sc['record']
        print(f'  x {x}: plane built ({time.time() - t1:.0f} s); record: M_h(B held) {rec["Mh_B_held"]}, M_h(B(mu)) '
              f'{rec["Mh_B_mu"]}; lam (B held) {rec["lam_B_held"]:+.6f}, lam (B(mu)) {rec["lam_B_mu"]:+.6f}', flush=True)
        one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, sc['dl_mf'], RF.mh_of)
        size = dict(V0=P.V0(one['s0'], 0.0), V1=P.V1(one['s0'], 0.0), V2=P.V2g(one['s0'], 0.0))
        size['V2_over_V1'] = size['V2'] / size['V1']
        print(f'    one loop (direct): s0 {one["s0"]:.8f} B {one["B_eff"]:.6f} K {one["K_eff"]:.6f} Lam {one["Lam_eff"]:.6f} '
              f'-> lambda {one["lam"]:+.6f} (M_h {one["Mh"]}); d2 resid {one["d2_resid"]:.1e}; V2/V1 at this vacuum '
              f'{size["V2_over_V1"]:+.4f}  ({time.time() - t0:.0f} s)', flush=True)
        row = dict(x=x, mu=mu, record=rec, one=one, size_at_one_loop_vacuum=size, dl_mf=sc['dl_mf'], lam_h_tree=sc['lam_h'])
        mt2_one = P.mt2
        try:
            s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
            fb = BL.formula_b(P, s2, True)
            lam2 = fb['two_field_b'] + sc['dl_mf']
            Mh2 = RF.mh_of(lam2, mu)[0]
            v2, parts = P.V2(s2, 0.0, parts=True)
            row['two'] = dict(vacuum=True, s0=s2, s0_over_s1=s2 / one['s0'], mt2=P.mt2, d2_resid=d2, tuning=hist,
                              lam=lam2, Mh=Mh2, V2_at_vacuum=v2, V2_parts=parts, **fb)
            print(f'    two loops (a): s0 {s2:.8f} (x{s2 / one["s0"]:.4f}) B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} '
                  f'Lam {fb["Lam_eff"]:.6f} (fit resid {fb["fit_resid_rel"]:.1e}) -> lambda {lam2:+.6f} (M_h {Mh2}); '
                  f'd2 resid {d2:.1e}  ({time.time() - t0:.0f} s)', flush=True)
        except BL.NoVacuum as exc:
            P.mt2 = mt2_one
            row['two'] = dict(vacuum=False, reason=str(exc)[:3000], lam=None, Mh=None)
            print(f'    two loops (a): NO VACUUM ({str(exc)[:150]}...)  ({time.time() - t0:.0f} s)', flush=True)
        out['scales'].append(row)
        fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
        BL._CACHE.clear()
    Bc.EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
    print(f'done ({out["sec"]} s)', flush=True)


if __name__ == '__main__':
    run(int(sys.argv[1]))
