"""Test TL: Check LD treatment (b) along r1 (ld_btreat.py; PROTOCOL_LD s.2.2, PROTOCOL_BV s.2.5 with D2) on TL_POINT.
Changes against ld_btreat.py: tl_target first; r1 from out/ld_dir_<P>_bv<x>.json; stage 1 reusable from
out/ld_btreat_<P>_stage1.json; stage-2 scales from argv, one output per scale out/ld_btreat_<P>_x<x>.json.
Usage: TL_POINT=<p> py -3.11 tl_ld_btreat.py <x> [<x> ...]"""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
sys.path.insert(0, str(T.NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
t0 = time.time()
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_flow as BF   # noqa: E402
import bv_lib as BL   # noqa: E402
RF = Bc.RF
hs = Bc.hs
T_GRID = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3)
CROSS_T = (0.0, 0.2)
X_EXT = 2.0


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def r1_of(x):
    return np.asarray(json.loads((T.OUT / f'ld_dir_{T.POINT}_bv{x:g}.json').read_text(encoding='utf-8'))['bv']['r1'], float)


def dl_mf_along(c, r, lam_h):
    Z = np.zeros((Bc.C.n, Bc.C.n))
    dl, mn, chk = Bc.G.tree_multifield_E(Bc.hs, c, r, float(lam_h), Z)
    return float(dl)


def stage1(pt):
    r = pt['r']
    tt = math.log(X_EXT * Bc.MR)
    c = np.array(r['sd'].sol(tt), float)
    v = np.array(r['su'].sol(tt), float)
    g, fam = hs.unpack(v)
    sc = Bc.at_scale(pt, X_EXT)
    dcs = float(np.abs(c - sc['c']).max() / np.abs(c).max())
    r1 = r1_of(X_EXT)
    P = Bc.CBL.PlanePotential(Bc.cp, c, g, fam, r1, np.zeros((2, 2), complex), 0.0, two_loop=True)
    P.state = 0
    dc, dv = BF.flow(hs, c, v)
    Gam, gam = BF.gamma_vector(hs, v)
    log(f'stage 1 at x_ext = {X_EXT}: plane along r1 built; couplings vs own_matching {dcs:.1e}; angle r1-rdir '
        f'{math.acos(min(1.0, abs(float(r1 @ sc["rdir"])))):.6f} rad; gamma1 '
        + json.dumps({kk: round(float(x), 6) for kk, x in gam.items()}))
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
        log(f'  t = {t}: min m_S^2 {tach:+.3e}; R {R:+.8e}')
        if t in CROSS_T:
            a_ = P.V2(s, h, full=True)
            b_ = P.V2g(s, h, full=True)
            cross.append(dict(t=t, V2=a_, V2g=b_, rel=abs(a_ - b_) / abs(a_)))
    ok = all(r_['min_mS2'] >= -1e-12 for r_ in rows)
    use = [r_ for r_ in rows if r_['min_mS2'] >= -1e-12]
    if len(use) < 6:
        log(f'  only {len(use)} tachyon-free grid points: no extraction (BV D2)')
        return dict(x_ext=X_EXT, tachyon_free=ok, n_used=len(use), beta2_plane=None, c6='FAIL', points=rows, gamma1=gam,
                    full_cross=cross)
    X = np.array([[1.0, r_['t'], r_['t'] ** 2, r_['t'] ** 3, r_['t'] ** 4] for r_ in use])
    y = np.array([r_['R'] / r_['s'] ** 4 for r_ in use])
    co, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = float(np.max(np.abs(X @ co - y)) / np.max(np.abs(y)))
    c6 = 'PASS' if resid < 1e-6 else 'FAIL'
    log(f'  fit over {len(use)} points: a {co[0]:+.6e}  a1 {co[1]:+.2e}  b {co[2]:+.6e}  a3 {co[3]:+.2e}  c {co[4]:+.6e}; '
        f'residual {resid:.1e}; all tachyon-free {ok} -> BV-C6 {c6}')
    return dict(x_ext=X_EXT, tachyon_free=ok, n_used=len(use),
                beta2_plane=dict(s4=float(co[0]), s3h=float(co[1]), s2h2=float(co[2]), sh3=float(co[3]), h4=float(co[4])),
                fit_resid_rel=resid, c6=c6, points=rows, gamma1=gam, full_cross=cross,
                full_cross_worst=max(cc['rel'] for cc in cross), plane_v4=[float(a) for a in P.v4])


def stage2_x(pt, st1, x, below):
    a_, b_, c_ = st1['beta2_plane']['s4'], st1['beta2_plane']['s2h2'], st1['beta2_plane']['h4']
    sc = Bc.at_scale(pt, x, below=below)
    mu = sc['mu']
    r1 = r1_of(x)
    dl = dl_mf_along(sc['c'], r1, sc['lam_h'])
    P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], r1, np.zeros((2, 2), complex), 0.0, two_loop=True)
    P.state = 0
    one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, dl, RF.mh_of)
    Lg = math.log(x)
    v4_before = [float(q) for q in P.v4]
    P.v4 = np.array(P.v4, float)
    P.v4[0] += a_ * Lg; P.v4[2] += b_ * Lg; P.v4[4] += c_ * Lg
    P.state += 1
    BL._CACHE.clear()
    try:
        s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
    except BL.NoVacuum as exc:
        log(f'  x {x}: NO VACUUM with the (b) shift ({str(exc)[:150]}...)')
        BL._CACHE.clear()
        return dict(x=x, mu=mu, vacuum=False, reason=str(exc)[:3000], lam_b=None, Mh_b=None, dl_mf=dl, one_loop=one,
                    v4_before=v4_before, v4_after=[float(q) for q in P.v4])
    fb = BL.formula_b(P, s2, True)
    lam_b = fb['two_field_b'] + dl
    Mh = RF.mh_of(lam_b, mu)[0]
    log(f'  x {x}: (b) lambda {lam_b:+.8f}; M_h {Mh:.4f}; vacuum s0 {s2:.6f} (x{s2 / one["s0"]:.4f} of one loop); B '
        f'{fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} Lam {fb["Lam_eff"]:.6f}; d2 resid {d2:.1e}; one loop M_h {one["Mh"]:.4f}')
    BL._CACHE.clear()
    return dict(x=x, mu=mu, vacuum=True, lam_b=lam_b, Mh_b=Mh, dl_mf=dl, s0=s2, s0_over_s1=s2 / one['s0'],
                B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'], two_field_b=fb['two_field_b'],
                fit_resid=fb['fit_resid_rel'], d2_resid=d2, mt2=P.mt2, tuning=hist, one_loop=one,
                v4_before=v4_before, v4_after=[float(q) for q in P.v4])


def run(xs):
    pt = Bc.point(1)
    f1 = T.OUT / f'ld_btreat_{T.POINT}_stage1.json'
    if f1.exists():
        st1 = json.loads(f1.read_text(encoding='utf-8'))['stage1']
    else:
        st1 = stage1(pt)
        f1.write_text(json.dumps(Bc.clean(dict(info=T.info(), code={'tl_ld_btreat.py': T.sha(__file__)}, stage1=st1)),
                                 indent=1), encoding='utf-8')
    if st1['beta2_plane'] is None or not xs:
        return
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45) if min(xs) < 1 else None
    for x in xs:
        row = stage2_x(pt, st1, x, below)
        (T.OUT / f'ld_btreat_{T.POINT}_x{x:g}.json').write_text(
            json.dumps(Bc.clean(dict(info=T.info(), row=row, beta2_plane=st1['beta2_plane'])), indent=1), encoding='utf-8')
    Bc.EN.restore_setting()
    log('done')


if __name__ == '__main__':
    run([float(q) for q in sys.argv[1:]])
