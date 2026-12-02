"""Referee, item B(ii): H_a2's treatment (b) at x = 2 (stored 122.19482 GeV against the edge 122.2): reproduce it, then
vary the treatment's own numerical settings:
  S1  stage-1's log-step eps for mu dV2/dmu (0.05 as frozen; 0.025; Richardson) -> new (a, b, c) -> stage 2 redone;
  S2  formula (b)'s steps at the (b) vacuum (dx 1e-3 / 4e-3 x0; fit points TS x0.5 / x2);
  S3  the joint tuning continued to |d2V/dh2| < 1e-13 s0^2.
Usage: TL_POINT=H_a2 py -3.11 ref_Bii.py. Writes only referee/out/ref_Bii_<P>.json."""
import os, sys, json, math, pathlib, time
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
TLW = HERE.parent / 'twoloop'
sys.path.insert(0, str(TLW))
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
t0 = time.time()
import tl_target as T   # noqa: E402
sys.path.insert(0, str(T.NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_flow as BF   # noqa: E402
import bv_lib as BL   # noqa: E402
RF = Bc.RF; hs = Bc.hs
T_GRID = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3)
X = 2.0
res = dict(point=T.POINT, LB=T.LB)
fn = OUTD / f'ref_Bii_{T.POINT}.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    fn.write_text(json.dumps(Bc.clean(res), indent=1), encoding='utf-8')


st1_stored = json.loads((TLW / 'out' / f'bv_btreat_{T.POINT}_stage1.json').read_text(encoding='utf-8'))['stage1']
row_stored = json.loads((TLW / 'out' / f'bv_btreat_{T.POINT}_x2.json').read_text(encoding='utf-8'))['row']
pt = Bc.point(1)
log(f'point: HE.LB {T.HE.LB:.6e}; GW v {pt["r"]["gw"]["v"]:.6e}')
r = pt['r']
tt = math.log(X * Bc.MR)
c = np.array(r['sd'].sol(tt), float); v = np.array(r['su'].sol(tt), float)
g, fam = hs.unpack(v)
sc = Bc.at_scale(pt, X)
P = Bc.CBL.PlanePotential(Bc.cp, c, g, fam, sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=True)
P.state = 0
log('plane built')
dc, dv = BF.flow(hs, c, v)
Gam, gam = BF.gamma_vector(hs, v)
rows = []
for t in T_GRID:
    s = 1.0; h = t
    phi = s * P.n + h * P.r
    e = 1e-3
    b1 = (BF.V1_full(hs, c + e * dc, *hs.unpack(v + e * dv), phi) - BF.V1_full(hs, c - e * dc, *hs.unpack(v - e * dv), phi)) / (2 * e)
    de = 1e-4
    gd = (BF.V1_full(hs, c, g, fam, phi + de * Gam * phi) - BF.V1_full(hs, c, g, fam, phi - de * Gam * phi)) / (2 * de)
    md = {}
    for eps in (0.05, 0.025):
        vq = []
        for sg in (+1, -1):
            Q2 = math.exp(2 * sg * eps)
            vq.append(P.V2g(s / math.sqrt(Q2), h / math.sqrt(Q2), full=True) * Q2 ** 2)
        md[eps] = (vq[0] - vq[1]) / (2 * eps)
    md['rich'] = (4 * md[0.025] - md[0.05]) / 3
    Rr = {k: -md[k] - b1 + gd for k in md}
    stored_R = [p for p in st1_stored['points'] if abs(p['t'] - t) < 1e-12][0]['R']
    rows.append(dict(t=t, R=Rr, stored_R=stored_R, mudV2=md))
    log(f'  t {t}: R(eps 0.05) {Rr[0.05]:+.10e} (stored {stored_R:+.10e}); R(0.025) {Rr[0.025]:+.10e}; R(rich) {Rr["rich"]:+.10e}')
res['stage1_rows'] = rows
fits = {}
for kk in (0.05, 0.025, 'rich'):
    Xm = np.array([[1.0, q['t'], q['t'] ** 2, q['t'] ** 3, q['t'] ** 4] for q in rows])
    y = np.array([q['R'][kk] for q in rows])
    co, *_ = np.linalg.lstsq(Xm, y, rcond=None)
    fits[str(kk)] = dict(a=float(co[0]), b=float(co[2]), c=float(co[4]))
    log(f'  fit eps {kk}: a {co[0]:+.8e} b {co[2]:+.8e} c {co[4]:+.8e}')
# drop-a-point refits (stored R)
for drop in (0.0, 0.3):
    use = [q for q in rows if abs(q['t'] - drop) > 1e-12]
    Xm = np.array([[1.0, q['t'], q['t'] ** 2, q['t'] ** 3, q['t'] ** 4] for q in use])
    co, *_ = np.linalg.lstsq(Xm, np.array([q['stored_R'] for q in use]), rcond=None)
    fits[f'stored_drop{drop}'] = dict(a=float(co[0]), b=float(co[2]), c=float(co[4]))
res['fits'] = fits
res['stored_abc'] = dict(a=st1_stored['beta2_plane']['s4'], b=st1_stored['beta2_plane']['s2h2'], c=st1_stored['beta2_plane']['h4'])
save()

# ---------------------------------------------------------------- stage 2 at x = 2
BL._CACHE.clear()
one = BL.one_loop(P, Bc.v_ext_over_mu(sc), sc['mu'], sc['dl_mf'], RF.mh_of)
mt2_one = P.mt2
v4_0 = np.array(P.v4, float)
log(f'one loop: s0 {one["s0"]:.8f} M_h {one["Mh"]:.6f} (stored {row_stored["one_loop"]["Mh"]:.6f})')
res['one'] = dict(s0=one['s0'], Mh=one['Mh'], stored=row_stored['one_loop']['Mh'])


def formula_var(P, s0, dxf, tsf):
    x0 = s0 * s0; dx = dxf * x0
    Vx = lambda x: BL.Vc(P, math.sqrt(x), 0.0, True)
    m2h = lambda x: BL.d2h(P, math.sqrt(x), 1e-3 * s0, True)
    B_eff = 0.5 * (Vx(x0 + dx) - 2 * Vx(x0) + Vx(x0 - dx)) / (dx * dx)
    K_eff = 0.5 * (m2h(x0 + dx) - m2h(x0 - dx)) / (2 * dx)
    ts = BL.TS * tsf * s0
    f0 = BL.Vc(P, s0, 0.0, True)
    yy = np.array([BL.Vc(P, s0, q, True) - f0 for q in ts])
    Xm = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
    co, *_ = np.linalg.lstsq(Xm, yy, rcond=None)
    return float(4 * (co[1] - K_eff * K_eff / (4 * B_eff)))


def stage2(abc, tag, variants=False):
    P.mt2 = mt2_one
    P.v4 = v4_0.copy()
    Lg = math.log(X)
    P.v4[0] += abc['a'] * Lg; P.v4[2] += abc['b'] * Lg; P.v4[4] += abc['c'] * Lg
    P.state += 1; BL._CACHE.clear()
    s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
    fb = BL.formula_b(P, s2, True)
    lam = fb['two_field_b'] + sc['dl_mf']
    Mh = RF.mh_of(lam, sc['mu'])[0]
    out = dict(abc=abc, s0=s2, d2=d2, lam=lam, Mh=Mh, B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'],
               lam_drop_first=fb['Lam_drop_first'], lam_drop_last=fb['Lam_drop_last'])
    log(f'stage 2 [{tag}]: s0 {s2:.8f} lambda {lam:+.10f} M_h {Mh:.6f}  (d2 {d2:.1e})')
    if variants:
        vs = {}
        for dxf, tsf in ((1e-3, 1.0), (4e-3, 1.0), (2e-3, 0.5), (2e-3, 2.0)):
            l2 = formula_var(P, s2, dxf, tsf) + sc['dl_mf']
            vs[f'dx{dxf:g}_ts{tsf:g}'] = dict(lam=l2, Mh=RF.mh_of(l2, sc['mu'])[0])
            log(f'   formula (b) dx {dxf:g} ts x{tsf:g}: lambda {l2:+.10f} M_h {vs[f"dx{dxf:g}_ts{tsf:g}"]["Mh"]:.6f}')
        # tighter tuning
        s0 = s2
        for it in range(6):
            s0 = BL.vac_fit(P, s0, True, 0.005)
            d2b = BL.d2h(P, s0, 1e-3 * s0, True)
            if abs(d2b) < 1e-13 * s0 * s0:
                break
            P.mt2 -= d2b
        fb2 = BL.formula_b(P, s0, True)
        l3 = fb2['two_field_b'] + sc['dl_mf']
        vs['tight_tuning'] = dict(s0=s0, d2=d2b, lam=l3, Mh=RF.mh_of(l3, sc['mu'])[0])
        log(f'   tuning to 1e-13: s0 {s0:.10f} d2 {d2b:.1e} lambda {l3:+.10f} M_h {vs["tight_tuning"]["Mh"]:.6f}')
        # vacuum by brent instead of the cubic fit
        from scipy.optimize import minimize_scalar
        rr = minimize_scalar(lambda s: BL.Vc(P, s, 0.0, True), bracket=(0.99 * s0, s0, 1.01 * s0), tol=1e-14)
        vs['brent_vacuum'] = dict(s0=float(rr.x), ds_rel=float(rr.x / s0 - 1))
        log(f'   brent vacuum s0 {rr.x:.10f} (rel {rr.x / s0 - 1:+.1e})')
        out['variants'] = vs
    res.setdefault('stage2', {})[tag] = out
    save()
    return out


stage2(res['stored_abc'], 'stored_abc', variants=True)
stage2(fits['0.025'], 'eps0.025')
stage2(fits['rich'], 'richardson')
res['sec'] = round(time.time() - t0, 1)
save()
log('done')
