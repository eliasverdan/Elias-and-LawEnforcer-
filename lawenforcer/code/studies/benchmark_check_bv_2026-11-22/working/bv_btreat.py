"""Check BV, treatment (b) in full (PROTOCOL_BV s.2.5; computation CB's deviation D4 (i), cb_beta2 stage 1 + cb_btreat).

Stage 1 (extraction at m_R, couplings of candidate cand at x = 1, the 191 model with E inside the couplings):
   R(phi) = - mu d_mu V2|explicit - beta1.d_c V1 + gamma1 phi.d_phi V1 = beta2.d_c V0 - gamma2 phi.d_phi V0,
 with V1 and V2 the FULL one- and two-loop potentials (no light subtraction), m_t^2 = 0, at plane points s = 1,
 t = h/s in (0, 0.05, ..., 0.3). R/s^4 = a + a1 t + b t^2 + a3 t^3 + c t^4 is fitted; control BV-C6: residual < 1e-6 of
 max |R| at points checked tachyon-free. V2 by the level sums (V2g, full=True: the form control BV-C4 checks on this
 model); the per-state V2 (full=True) is evaluated beside it at Q = 1 at t = 0 and 0.2 as a cross-check of the full mode.
Stage 2: at x = 0.5, 2, 4 the plane coefficients of V0 (s^4, s^2 h^2, h^4) are shifted by (a, b, c) ln x; then the
 two-loop vacuum, the tuning and formula (b) are redone exactly as in bv_run (computation CB's functions). Only V0 is
 shifted (the running inside V1 and V2 is three-loop order); dl_mf unchanged; at x = 1 the shift is zero, so (b) = (a).

EXPECTED OUTCOME (written before the first run; PROTOCOL_BV Q4-Q5 and C6): the fit residual is below 1e-6 of max |R|
with every grid point tachyon-free; |a1|, |a3| small against |a| (no term odd in the doublet); V2g = V2 (full) to 1e-10.
Under (b) a two-loop vacuum exists at x = 0.5 and 2; whether M_h stays in the window there is what the label decides
(not predicted beyond Q5).
RUN 1 RESULT (K1, extraction at m_R; bv_btreat_K1_run1_output.txt, out/bv_btreat_K1_run1_stage1_at_mR.json): every grid
 point tachyonic (min m_S^2 -3.9e-3 to -9.3e-3; the tree D5 quartic is -3.2e-4 at m_R, diagnostic D-T); residual 3.5e-3,
 a1 -8.8e-5, a3 -9.2e-3 against a +1.5e-4: BV-C6 FAIL. V2g = V2 (full) to 5e-16. Stopped before stage 2.
RUN 2 (deviation D2, DEVIATIONS_BV.txt): extraction at x_ext = 2 (primary, with stage 2) and at x_ext = 4 (stage 1
 only, a check). Tachyonic grid points are dropped from the fit; at least six must remain. EXPECTED OUTCOME (written
 before it): every grid point tachyon-free at x_ext = 2 and 4; the fit residual below 1e-6 of max |R| (BV-C6 PASS);
 V2g = V2 (full) to 1e-10; the shift coefficients at x_ext = 2 and 4 agree to within a few tens of per cent. Stage 2 as
 stated above.
RUN 2 RESULT, K1 (bv_btreat_K1_run2_output.txt, bv_btreat_K1_ext4_run2_output.txt; out/bv_btreat_K1.json, _ext4.json):
 - x_ext = 2: all seven points tachyon-free (min m_S^2 +0.045 to +0.050); (a, b, c) = (+6.463e-4, +1.847e-3, +4.651e-4)
   per e-fold, a1 -1e-12, a3 -3e-11; residual 2.6e-11: BV-C6 PASS. x_ext = 4: (+1.420e-3, +2.605e-3, +6.397e-4),
   residual 5.0e-12. The agreement expectation FAILS for a (x2.2); b x1.41, c x1.38 (deviation D3 adds readings).
 - Stage 2 (x_ext = 2): x 0.5 lambda -0.008769 (M_h 124.977); x 2 lambda -0.015185 (M_h 123.231); x 4 no vacuum.
RUN 2, K2 (bv_btreat_K2_run2_output.txt): x_ext = 2 only; the same expected outcome.

Usage: py -3.11 bv_btreat.py <cand> <x_ext> [stage1]
 Output: out/bv_btreat_K<cand>.json (x_ext = 2, with stage 2) or out/bv_btreat_K<cand>_ext<x_ext>.json (stage 1 only);
 stdout to bv_btreat_K<cand>[_ext<x_ext>]_run<N>_output.txt.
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
import bv_flow as BF   # noqa: E402
import bv_lib as BL   # noqa: E402

RF = Bc.RF
hs = Bc.hs
T_GRID = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3)
CROSS_T = (0.0, 0.2)
X_B = (0.5, 2.0, 4.0)


def stage1(pt, t0, x_ext):
    r = pt['r']
    assert x_ext >= 1.0, 'the engine down-run covers x >= 1'
    tt = math.log(x_ext * Bc.MR)
    c = np.array(r['sd'].sol(tt), float)
    v = np.array(r['su'].sol(tt), float)
    g, fam = hs.unpack(v)
    sc = Bc.at_scale(pt, x_ext)
    dcs = float(np.abs(c - sc['c']).max() / np.abs(c).max())
    P = Bc.CBL.PlanePotential(Bc.cp, c, g, fam, sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=True)
    P.state = 0
    dc, dv = BF.flow(hs, c, v)
    Gam, gam = BF.gamma_vector(hs, v)
    print(f'stage 1 at x_ext = {x_ext}: plane built ({time.time() - t0:.0f} s); couplings vs own_matching {dcs:.1e}; gamma1 '
          + json.dumps({kk: round(float(x), 6) for kk, x in gam.items()}), flush=True)
    s = 1.0
    rows = []
    eps = 0.05
    cross = []
    for t in T_GRID:
        h = t * s
        w = np.linalg.eigvalsh(P.Ms(s, h))
        tach = float(w.min())
        vq = []
        for sg in (+1, -1):
            Q2 = math.exp(2 * sg * eps)
            vq.append(P.V2g(s / math.sqrt(Q2), h / math.sqrt(Q2), full=True) * Q2 ** 2)
        mudV2 = (vq[0] - vq[1]) / (2 * eps)
        phi = s * P.n + h * P.r
        e = 1e-3
        b1dV1 = (BF.V1_full(hs, c + e * dc, *hs.unpack(v + e * dv), phi)
                 - BF.V1_full(hs, c - e * dc, *hs.unpack(v - e * dv), phi)) / (2 * e)
        de = 1e-4
        gdV1 = (BF.V1_full(hs, c, g, fam, phi + de * Gam * phi) - BF.V1_full(hs, c, g, fam, phi - de * Gam * phi)) / (2 * de)
        R = -mudV2 - b1dV1 + gdV1
        rows.append(dict(t=t, s=s, h=h, min_mS2=tach, max_mS2=float(w.max()), mudV2=mudV2, b1dV1=b1dV1, gdV1=gdV1, R=R))
        print(f'  t = {t}: min m_S^2 {tach:+.3e}; mu dV2 {mudV2:+.8e}  beta1.dV1 {b1dV1:+.8e}  gamma1.phi dV1 {gdV1:+.8e}'
              f'  R {R:+.8e}  ({time.time() - t0:.0f} s)', flush=True)
        if t in CROSS_T:
            a_ = P.V2(s, h, full=True)
            b_ = P.V2g(s, h, full=True)
            cross.append(dict(t=t, V2=a_, V2g=b_, rel=abs(a_ - b_) / abs(a_)))
            print(f'    full-mode cross-check at Q = 1: V2 {a_:+.12e}  V2g {b_:+.12e}  rel {cross[-1]["rel"]:.1e}', flush=True)
    ok = all(r_['min_mS2'] >= -1e-12 for r_ in rows)
    use = [r_ for r_ in rows if r_['min_mS2'] >= -1e-12]           # deviation D2: tachyonic grid points are dropped
    if len(use) < 6:
        out = dict(mu=x_ext * Bc.MR, x_ext=x_ext, tachyon_free=ok, n_used=len(use), beta2_plane=None, c6='FAIL',
                   points=rows, gamma1=gam, full_cross=cross, plane_v4=[float(a) for a in P.v4])
        print(f'  only {len(use)} tachyon-free grid points: no extraction (D2)  ({time.time() - t0:.0f} s)', flush=True)
        return out
    X = np.array([[1.0, r_['t'], r_['t'] ** 2, r_['t'] ** 3, r_['t'] ** 4] for r_ in use])
    y = np.array([r_['R'] / r_['s'] ** 4 for r_ in use])
    co, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = float(np.max(np.abs(X @ co - y)) / np.max(np.abs(y)))
    c6 = 'PASS' if resid < 1e-6 else 'FAIL'
    out = dict(mu=x_ext * Bc.MR, x_ext=x_ext, tachyon_free=ok, n_used=len(use),
               beta2_plane=dict(s4=float(co[0]), s3h=float(co[1]), s2h2=float(co[2]), sh3=float(co[3]), h4=float(co[4])),
               fit_resid_rel=resid, c6=c6, points=rows, gamma1=gam, full_cross=cross,
               full_cross_worst=max(cc['rel'] for cc in cross), plane_v4=[float(a) for a in P.v4])
    print(f'  fit R/s^4 = a + a1 t + b t^2 + a3 t^3 + c t^4 over {len(use)} points: a {co[0]:+.6e}  a1 {co[1]:+.2e}  '
          f'b {co[2]:+.6e}  a3 {co[3]:+.2e}  c {co[4]:+.6e};  residual {resid:.1e} of max |R|; all tachyon-free {ok} -> '
          f'BV-C6 {c6}  ({time.time() - t0:.0f} s)', flush=True)
    print(f'  plane V0 coefficients at x_ext (s^4, s^3h, s^2h^2, sh^3, h^4): ' + ', '.join(f'{a:+.6e}' for a in P.v4),
          flush=True)
    return out


def stage2(pt, st1, cand, t0):
    a_, b_, c_ = st1['beta2_plane']['s4'], st1['beta2_plane']['s2h2'], st1['beta2_plane']['h4']
    fa = HERE / 'out' / f'bv_run_K{cand}.json'
    ra = json.loads(fa.read_text(encoding='utf-8')) if fa.exists() else dict(scales=[])
    by_x = {round(row['x'], 6): row for row in ra['scales']}
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45)
    rows = []
    r1 = by_x.get(1.0)
    if r1 is not None:
        tw = r1['two']
        rows.append(dict(x=1.0, lam_a=tw.get('lam'), lam_b=tw.get('lam'), Mh_b=tw.get('Mh'), shift=0.0, vacuum=tw.get('vacuum')))
    for x in X_B:
        sc = Bc.at_scale(pt, x, below=below)
        mu = sc['mu']
        P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0,
                                  two_loop=True)
        P.state = 0
        one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, sc['dl_mf'], RF.mh_of)
        Lg = math.log(x)
        v4_before = [float(q) for q in P.v4]
        P.v4 = np.array(P.v4, float)
        P.v4[0] += a_ * Lg; P.v4[2] += b_ * Lg; P.v4[4] += c_ * Lg
        P.state += 1; BL._CACHE.clear()
        row_a = by_x.get(round(x, 6))
        lam_a = None if row_a is None else row_a['two'].get('lam')
        try:
            s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
        except BL.NoVacuum as exc:
            rows.append(dict(x=x, mu=mu, lam_a=lam_a, lam_b=None, Mh_b=None, shift=None, vacuum=False, reason=str(exc)[:3000],
                             one_loop=one, v4_before=v4_before, v4_after=[float(q) for q in P.v4]))
            print(f'  x {x}: NO VACUUM with the (b) shift ({str(exc)[:150]}...)  ({time.time() - t0:.0f} s)', flush=True)
            BL._CACHE.clear()
            continue
        fb = BL.formula_b(P, s2, True)
        lam_b = fb['two_field_b'] + sc['dl_mf']
        Mh = RF.mh_of(lam_b, mu)[0]
        s_a = None if row_a is None else row_a['two'].get('s0')
        rows.append(dict(x=x, mu=mu, lam_a=lam_a, lam_b=lam_b, Mh_b=Mh, shift=None if lam_a is None else lam_b - lam_a,
                         vacuum=True, s0=s2, s0_over_s1=s2 / one['s0'], s0_over_s0a=None if s_a is None else s2 / s_a,
                         B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'], fit_resid=fb['fit_resid_rel'], d2_resid=d2,
                         tuning=hist, one_loop=one, v4_before=v4_before, v4_after=[float(q) for q in P.v4],
                         B_a=None if row_a is None else row_a['two'].get('B_eff'),
                         Mh_a=None if row_a is None else row_a['two'].get('Mh')))
        print(f'  x {x}: lambda (a) {lam_a} -> (b) in full {lam_b:+.6f} (M_h {Mh}); vacuum s0 {s2:.6f} (x{s2 / one["s0"]:.4f} of '
              f'one loop); B {fb["B_eff"]:.6f}; K {fb["K_eff"]:.6f}; Lam {fb["Lam_eff"]:.6f}; d2 resid {d2:.1e}  '
              f'({time.time() - t0:.0f} s)', flush=True)
        BL._CACHE.clear()
    return rows


def run(cand, x_ext, only1):
    t0 = time.time()
    pt = Bc.point(cand)
    print(f'BV (b) in full, K{cand}: GW conv {pt["r"]["gw"]["conv"]}; extraction at x_ext = {x_ext}'
          f'{" (stage 1 only)" if only1 else ""}  ({time.time() - t0:.0f} s)', flush=True)
    st1 = stage1(pt, t0, x_ext)
    out = dict(cand=cand, x_ext=x_ext, setup_sec=Bc.SETUP_SEC, stage1=st1)
    fn = HERE / 'out' / (f'bv_btreat_K{cand}_ext{x_ext:g}.json' if only1 else f'bv_btreat_K{cand}.json')
    fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
    if not only1 and st1['beta2_plane'] is not None:
        out['rows'] = stage2(pt, st1, cand, t0)
    Bc.EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
    print(f'done ({out["sec"]} s)', flush=True)


if __name__ == '__main__':
    run(int(sys.argv[1]), float(sys.argv[2]), len(sys.argv) > 3 and sys.argv[3] == 'stage1')
