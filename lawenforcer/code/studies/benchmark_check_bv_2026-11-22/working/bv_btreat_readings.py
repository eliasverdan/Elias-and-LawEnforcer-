"""Check BV, deviation D3: readings of treatment (b) for the extraction-scale dependence, at candidate cand and scale x.
One plane potential and one one-loop vacuum at x (bv_lib.one_loop, as bv_btreat stage 2); then, per reading, V0's plane
coefficients (s^4, s^2 h^2, h^4) are shifted by D(x), m_t^2 restarts from the one-loop value, and the two-loop vacuum,
tuning and formula (b) are redone (bv_lib.vacuum_and_tuning_2, formula_b):
 (r0) D2's primary, D = beta2(x_ext = 2) ln x (a re-run: must reproduce bv_btreat's stage 2 at this x);
 (r1) D = beta2(x_ext = 4) ln x;
 (r2) running: D = beta2(0) ln x + beta2' (ln x)^2 / 2, beta2' = (beta2(ln 4) - beta2(ln 2)) / ln 2,
      beta2(0) = 2 beta2(ln 2) - beta2(ln 4).
Inputs: out/bv_btreat_K<cand>.json (x_ext = 2) and out/bv_btreat_K<cand>_ext4.json (x_ext = 4).

EXPECTED OUTCOME (written before the first run): (r0) reproduces bv_btreat's lambda at this x to 1e-6; (r1) and (r2)
differ from the primary by less than 0.003 in lambda (about 1 GeV) at x = 0.5 and 2, so the label reads the same.
RUN 1 RESULT, K1 (bv_btreat_readings_K1_x0.5_run1_output.txt, _x2_run1_output.txt): r0 reproduces bv_btreat exactly at
 x = 0.5 and to 4e-8 in lambda at x = 2. x = 0.5: r0 -0.008769 (124.977), r1 -0.007984 (125.219), r2 -0.009982
 (124.599). x = 2: r0 -0.015185 (123.231), r1 -0.016586 (122.771), r2 -0.014523 (123.446). Largest difference from the
 primary 0.0014 (r1 at x = 2): within 0.003, as expected; the label reads BV-HOLDS under all three.

Usage: py -3.11 bv_btreat_readings.py <cand> <x>
 Output: out/bv_btreat_readings_K<cand>_x<x>.json; stdout to bv_btreat_readings_K<cand>_x<x>_run<N>_output.txt.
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
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402

RF = Bc.RF
KEYS = ('s4', 's2h2', 'h4')
IDX = {'s4': 0, 's2h2': 2, 'h4': 4}


def shifts(cand, x):
    b2 = json.loads((HERE / 'out' / f'bv_btreat_K{cand}.json').read_text(encoding='utf-8'))['stage1']['beta2_plane']
    b4 = json.loads((HERE / 'out' / f'bv_btreat_K{cand}_ext4.json').read_text(encoding='utf-8'))['stage1']['beta2_plane']
    L = math.log(x)
    L2, L4 = math.log(2.0), math.log(4.0)
    out = {}
    out['r0'] = {k: b2[k] * L for k in KEYS}
    out['r1'] = {k: b4[k] * L for k in KEYS}
    r2 = {}
    for k in KEYS:
        slope = (b4[k] - b2[k]) / (L4 - L2)
        b0 = b2[k] - slope * L2
        r2[k] = b0 * L + slope * L * L / 2
    out['r2'] = r2
    return out, b2, b4


def run(cand, x):
    t0 = time.time()
    D, b2, b4 = shifts(cand, x)
    pt = Bc.point(cand)
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45)                  # as bv_btreat stage 2, at every x
    sc = Bc.at_scale(pt, x, below=below)
    mu = sc['mu']
    P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=True)
    P.state = 0
    one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, sc['dl_mf'], RF.mh_of)
    v4_0 = np.array(P.v4, float).copy()
    mt2_one = P.mt2
    print(f'BV (b) readings, K{cand}, x {x}: one loop s0 {one["s0"]:.8f}, lambda {one["lam"]:+.6f} (M_h {one["Mh"]})  '
          f'({time.time() - t0:.0f} s)', flush=True)
    out = dict(cand=cand, x=x, mu=mu, one_loop=one, beta2_ext2=b2, beta2_ext4=b4, shifts=D, readings={})
    fn = HERE / 'out' / f'bv_btreat_readings_K{cand}_x{x:g}.json'
    for name in ('r0', 'r1', 'r2'):
        P.v4 = v4_0.copy()
        for k in KEYS:
            P.v4[IDX[k]] += D[name][k]
        P.mt2 = mt2_one
        P.state += 1
        BL._CACHE.clear()
        try:
            s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
        except BL.NoVacuum as exc:
            out['readings'][name] = dict(vacuum=False, reason=str(exc)[:3000], lam=None, Mh=None)
            print(f'  {name}: NO VACUUM ({str(exc)[:120]}...)  ({time.time() - t0:.0f} s)', flush=True)
            fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
            continue
        fb = BL.formula_b(P, s2, True)
        lam = fb['two_field_b'] + sc['dl_mf']
        Mh = RF.mh_of(lam, mu)[0]
        out['readings'][name] = dict(vacuum=True, s0=s2, s0_over_s1=s2 / one['s0'], d2_resid=d2, lam=lam, Mh=Mh,
                                     B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'], fit_resid=fb['fit_resid_rel'],
                                     shift=D[name])
        print(f'  {name}: shift (s4, s2h2, h4) ({D[name]["s4"]:+.4e}, {D[name]["s2h2"]:+.4e}, {D[name]["h4"]:+.4e}) -> '
              f'lambda {lam:+.6f} (M_h {Mh}); s0 {s2:.6f}; B {fb["B_eff"]:.6f}; d2 resid {d2:.1e}  ({time.time() - t0:.0f} s)',
              flush=True)
        fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
        BL._CACHE.clear()
    Bc.EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
    print(f'done ({out["sec"]} s)', flush=True)


if __name__ == '__main__':
    run(int(sys.argv[1]), float(sys.argv[2]))
