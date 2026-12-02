"""Test TL: Check BV's treatment (b) in full (bv_btreat.py, PROTOCOL_BV s.2.5 with DEVIATIONS_BV D2) on TL_POINT.
Stage 1 at x_ext = 2 (R(phi) fit, BV-C6); stage 2 at the x given (V0's plane coefficients shifted by (a, b, c) ln x,
two-loop vacuum, tuning, formula (b)). Functions copied from bv_btreat.py unchanged except: outputs to out/ with the point
tag, the (a) values read from out/bv_run_<P>_x<x>.json, stage 1 reusable from out/bv_btreat_<P>_stage1.json.
Usage: TL_POINT=<p> py -3.11 tl_bv_btreat.py <x> [<x> ...]   (stage 1 is computed if its file is missing)"""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
sys.path.insert(0, str(T.NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_flow as BF   # noqa: E402
import bv_lib as BL   # noqa: E402
RF = Bc.RF
hs = Bc.hs
T_GRID = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3)
CROSS_T = (0.0, 0.2)


def stage1(pt, t0, x_ext):
    r = pt['r']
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
    use = [r_ for r_ in rows if r_['min_mS2'] >= -1e-12]
    if len(use) < 6:
        print(f'  only {len(use)} tachyon-free grid points: no extraction (D2)  ({time.time() - t0:.0f} s)', flush=True)
        return dict(mu=x_ext * Bc.MR, x_ext=x_ext, tachyon_free=ok, n_used=len(use), beta2_plane=None, c6='FAIL',
                    points=rows, gamma1=gam, full_cross=cross, plane_v4=[float(a) for a in P.v4])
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


def row_a_of(x):
    f = T.OUT / f'bv_run_{T.POINT}_x{x:g}.json'
    if not f.exists():
        return None
    sc = json.loads(f.read_text(encoding='utf-8'))['scales']
    return sc[0] if sc and 'two' in sc[0] else None


def stage2_x(pt, st1, x, t0, below):
    a_, b_, c_ = st1['beta2_plane']['s4'], st1['beta2_plane']['s2h2'], st1['beta2_plane']['h4']
    sc = Bc.at_scale(pt, x, below=below)
    mu = sc['mu']
    P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0,
                              two_loop=True)
    P.state = 0
    one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, sc['dl_mf'], RF.mh_of)
    print(f'  x {x}: one loop s0 {one["s0"]:.8f} lambda {one["lam"]:+.6f} (M_h {one["Mh"]}); record M_h(B held) '
          f'{sc["record"]["Mh_B_held"]}  ({time.time() - t0:.0f} s)', flush=True)
    Lg = math.log(x)
    v4_before = [float(q) for q in P.v4]
    P.v4 = np.array(P.v4, float)
    P.v4[0] += a_ * Lg; P.v4[2] += b_ * Lg; P.v4[4] += c_ * Lg
    P.state += 1; BL._CACHE.clear()
    row_a = row_a_of(x)
    lam_a = None if row_a is None else row_a['two'].get('lam')
    try:
        s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
    except BL.NoVacuum as exc:
        print(f'  x {x}: NO VACUUM with the (b) shift ({str(exc)[:150]}...)  ({time.time() - t0:.0f} s)', flush=True)
        BL._CACHE.clear()
        return dict(x=x, mu=mu, lam_a=lam_a, lam_b=None, Mh_b=None, shift=None, vacuum=False, reason=str(exc)[:3000],
                    one_loop=one, record=sc['record'], v4_before=v4_before, v4_after=[float(q) for q in P.v4])
    fb = BL.formula_b(P, s2, True)
    lam_b = fb['two_field_b'] + sc['dl_mf']
    Mh = RF.mh_of(lam_b, mu)[0]
    s_a = None if row_a is None else row_a['two'].get('s0')
    row = dict(x=x, mu=mu, lam_a=lam_a, lam_b=lam_b, Mh_b=Mh, shift=None if lam_a is None else lam_b - lam_a,
               vacuum=True, s0=s2, s0_over_s1=s2 / one['s0'], s0_over_s0a=None if s_a is None else s2 / s_a,
               B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'], fit_resid=fb['fit_resid_rel'], d2_resid=d2,
               tuning=hist, one_loop=one, record=sc['record'], v4_before=v4_before, v4_after=[float(q) for q in P.v4],
               B_a=None if row_a is None else row_a['two'].get('B_eff'),
               Mh_a=None if row_a is None else row_a['two'].get('Mh'), mt2=P.mt2)
    print(f'  x {x}: lambda (a) {lam_a} -> (b) in full {lam_b:+.6f} (M_h {Mh}); vacuum s0 {s2:.6f} (x{s2 / one["s0"]:.4f} of '
          f'one loop); B {fb["B_eff"]:.6f}; K {fb["K_eff"]:.6f}; Lam {fb["Lam_eff"]:.6f}; d2 resid {d2:.1e}  '
          f'({time.time() - t0:.0f} s)', flush=True)
    BL._CACHE.clear()
    return row


def run(xs, x_ext=2.0):
    t0 = time.time()
    pt = Bc.point(1)
    print(f'BV (b) in full, {T.POINT}: GW conv {pt["r"]["gw"]["conv"]}; extraction at x_ext = {x_ext}  '
          f'({time.time() - t0:.0f} s)', flush=True)
    f1 = T.OUT / f'bv_btreat_{T.POINT}_stage1.json'
    if f1.exists():
        st1 = json.loads(f1.read_text(encoding='utf-8'))['stage1']
        print(f'stage 1 read from {f1.name}: {st1["beta2_plane"]}', flush=True)
    else:
        st1 = stage1(pt, t0, x_ext)
        f1.write_text(json.dumps(Bc.clean(dict(info=T.info(), code={'tl_bv_btreat.py': T.sha(__file__)}, stage1=st1)),
                                 indent=1), encoding='utf-8')
    if st1['beta2_plane'] is None or not xs:
        return
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45) if min(xs) < 1 else None
    for x in xs:
        row = stage2_x(pt, st1, x, t0, below)
        fn = T.OUT / f'bv_btreat_{T.POINT}_x{x:g}.json'
        fn.write_text(json.dumps(Bc.clean(dict(info=T.info(), code={'tl_bv_btreat.py': T.sha(__file__)}, row=row,
                                               beta2_plane=st1['beta2_plane'])), indent=1), encoding='utf-8')
    Bc.EN.restore_setting()
    print(f'done ({time.time() - t0:.0f} s)', flush=True)


if __name__ == '__main__':
    run([float(q) for q in sys.argv[1:]])
