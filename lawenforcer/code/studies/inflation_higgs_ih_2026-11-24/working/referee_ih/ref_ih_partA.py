"""Referee IH: independent reproduction of Part A (PROTOCOL_IH s.2.1) at x = 1 (and 0.5, 2), and of IH-C1.

Own code paths (only the setup is the record's: ld_x.LDSub for the potential on X, its spectra and V0, and the record's
light_direction / retune_joint for the aligned vacuum and tuning):
 - the curvature term NOT linearised: the full shifted-mass one-loop potential at finite R (vectors split
   (1, +R/12, 3/2), (3, +R/12, 5/6), (-1, -R/6, 3/2); Weyl fermions (-2, +R/12, 3/2); scalars unshifted at xi = 1/6),
   written here from the protocol's table, not from ih_x.V1_shifted;
 - also the linearised dV_R, re-implemented here (to compare per H with ih_x's numbers);
 - the (s, s_L) minimum by a 2-D Newton iteration on finite differences of V (no analytic gradients);
 - Hessians by second differences of V itself (Richardson-combined, steps e and 2e), not by differences of gradients;
 - xi(H) = m^2/(12 H^2) at H/m_R = 0.005, 0.01, 0.02 and the intercept of xi = xi_dir + a H^2.
 IH-C1: at Check BV's x = 1 point, convention F, the record's joint vacuum and tuning (retune_joint('F')); K/2B from
 own second differences (m_s^2 = d2V/ds2, K = (1/2) d m_light^2 / d s^2 from the lowest doublet level at s0 +- 1e-3);
 m^2/H^2 at H = 0.005 from the lowest eigenvalue of the own full X-Hessian at the own (s, s_L) minimum.

Usage (VC_CACHE must point at Check VC's cache):  py -3.11 ref_ih_partA.py [x ...]   (default: 1 0.5 2)
Output: stdout; out_ref/ref_ih_partA.json
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
IHW = HERE.parent
NOTES = IHW.parents[1]
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
sys.path.insert(0, str(LDW))
t0 = time.time()
import numpy as np   # noqa: E402
import ld_x as LX   # noqa: E402  (read-only: the potential on X)

VC = LX.VC
DIM = VC.DIM
K64 = 1.0 / (64 * math.pi ** 2)
DBL = list(range(2, DIM))
OUTF = HERE / 'out_ref' / 'ref_ih_partA.json'
HS = (0.005, 0.01, 0.02)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def save(obj):
    def cl(v):
        if isinstance(v, dict):
            return {str(k): cl(w) for k, w in v.items()}
        if isinstance(v, (list, tuple)):
            return [cl(w) for w in v]
        if isinstance(v, np.ndarray):
            return cl(v.tolist())
        if isinstance(v, (np.floating, np.integer)):
            return v.item()
        return v
    OUTF.write_text(json.dumps(cl(obj), indent=1), encoding='utf-8')


# ---------------------------------------------------------------- own one-loop pieces on the record's spectra
def cwsum(m2, c, mu2):
    m2 = np.asarray(m2, float)
    m2 = m2[np.abs(m2) > 1e-30]
    return float(np.sum(m2 * m2 * (np.log(np.abs(m2) / mu2) - c)))


def V1_mine(sub, y, conv, R, mode):
    """mode 'none': flat V1; 'shift': full shifted masses at finite R; 'lin': flat V1 + R-linear term."""
    sp = sub._spectra(y, conv, False)
    mu2 = sub.mu2
    ws, wv = sp['ws'], sp['wv']
    wfs = [wf for wf, _ in sp['fl']]
    v = cwsum(ws, 1.5, mu2)
    if mode == 'shift':
        v += cwsum(wv + R / 12.0, 1.5, mu2) + 3.0 * cwsum(wv + R / 12.0, 5.0 / 6.0, mu2) - cwsum(wv - R / 6.0, 1.5, mu2)
        for wf in wfs:
            v += -2.0 * cwsum(wf + R / 12.0, 1.5, mu2)
    else:
        v += 3.0 * cwsum(wv, 5.0 / 6.0, mu2)
        for wf in wfs:
            v += -2.0 * cwsum(wf, 1.5, mu2)
        if mode == 'lin':
            k = np.abs(wv) > 1e-30
            lin = float(np.sum(wv[k] * (np.log(np.abs(wv[k]) / mu2) - 2.0 / 3.0)))
            for wf in wfs:
                kf = np.abs(wf) > 1e-30
                lin -= float(np.sum(wf[kf] * (np.log(np.abs(wf[kf]) / mu2) - 1.0))) / 3.0
            v += R * lin
    return K64 * v


def Vtot(sub, conv, H, mode):
    R = 12.0 * H * H

    def f(y):
        return sub.V0(y) + V1_mine(sub, y, conv, R, mode) + H * H * float(y @ y)
    return f


# ---------------------------------------------------------------- own numerics
def hess_fd(f, y, idx, e):
    n = len(idx)
    M = np.zeros((n, n))
    f0 = f(y)
    for i, a in enumerate(idx):
        yp = y.copy(); yp[a] += e
        ym = y.copy(); ym[a] -= e
        M[i, i] = (f(yp) - 2.0 * f0 + f(ym)) / (e * e)
    for i, a in enumerate(idx):
        for j in range(i + 1, n):
            b = idx[j]
            acc = 0.0
            for sa, sb, w in ((1, 1, 1.0), (1, -1, -1.0), (-1, 1, -1.0), (-1, -1, 1.0)):
                yy = y.copy(); yy[a] += sa * e; yy[b] += sb * e
                acc += w * f(yy)
            M[i, j] = M[j, i] = acc / (4.0 * e * e)
    return M


def hess_rich(f, y, idx, e=2e-3):
    return (4.0 * hess_fd(f, y, idx, e) - hess_fd(f, y, idx, 2 * e)) / 3.0


def grad_rich(f, y, idx, e=1e-3):
    g = np.zeros(len(idx))
    for i, a in enumerate(idx):
        def d(ee):
            yp = y.copy(); yp[a] += ee
            ym = y.copy(); ym[a] -= ee
            return (f(yp) - f(ym)) / (2.0 * ee)
        g[i] = (4.0 * d(e) - d(2 * e)) / 3.0
    return g


def newton_min(f, y0, iters=10, tol=1e-13):
    """minimum over (s, s_L) at d = 0 by Newton steps on finite differences of f."""
    y = np.zeros(DIM); y[:2] = y0[:2]
    hist = []
    for k in range(iters):
        g = grad_rich(f, y, [0, 1])
        M = hess_fd(f, y, [0, 1], 2e-3)
        st = -np.linalg.solve(M, g)
        y[0] += st[0]; y[1] += st[1]
        hist.append(dict(it=k, step=float(np.abs(st).max()), grad=float(np.abs(g).max())))
        if np.abs(st).max() < tol:
            break
    return y, hist


def lowest_doublet(f, y):
    w = np.linalg.eigvalsh(hess_rich(f, y, DBL))
    return float(w[0]), w[:6].tolist()


def fit_intercept(rows):
    X = np.array([[1.0, r['H'] ** 2] for r in rows]); yv = np.array([r['xi'] for r in rows])
    co, *_ = np.linalg.lstsq(X, yv, rcond=None)
    return float(co[0]), float(co[1]), float(np.abs(X @ co - yv).max())


def make_sub(x, s0, mt2):
    c = np.asarray(VC.RC.couplings(math.log(x))[0], float)
    G, src = LX.load_G(x, c, log=log)
    if G is None:
        raise SystemExit(f'cache miss at x = {x}; refusing to build (would write outside the referee folder)')
    return LX.LDSub(x, s0, mt2, G=G, G_source=src, log=log)


def self_check(sub, conv, y):
    """own V1 against the record's V1 at R = 0, and the timing of one evaluation."""
    ta = time.time()
    a = V1_mine(sub, y, conv, 0.0, 'none')
    dt = time.time() - ta
    b = V1_mine(sub, y, conv, 0.0, 'shift')
    c = sub.V1(y, conv)
    log(f'  self-check ({conv}): own V1 {a:+.15e}, shifted at R=0 {b:+.15e}, record V1 {c:+.15e}; one V1 call {dt:.3f} s')
    assert abs(a - c) <= 1e-13 * max(1.0, abs(c)) and abs(b - c) <= 1e-13 * max(1.0, abs(c))
    return dict(own=a, shifted_R0=b, record=c, sec=dt)


out = dict(setup_sec=round(time.time() - t0, 1), cache=str(VC.CACHE))
XI = jload(IHW / 'out' / 'ih_xi.json')
xs = [float(a) for a in sys.argv[1:]] or [1.0, 0.5, 2.0]

# ---------------------------------------------------------------- IH-C1 (x = 1, convention F)
if 1.0 in xs:
    bv = VC.BV[1.0]
    log(f'IH-C1: Check BV point x = 1 (s0 {bv["s0"]:.8f}, m_t^2 {bv["mt2"]:+.8f}), convention F, record retune_joint')
    sub = make_sub(1.0, bv['s0'], bv['mt2'])
    tu = sub.retune_joint('F')
    log(f'  joint vacuum F (record): s {tu["s"]:.10f}, m_t^2 {tu["mt2"]:+.12f}')
    out['C1_selfcheck'] = self_check(sub, 'F', sub.y_fv)
    fF = Vtot(sub, 'F', 0.0, 'none')
    yv, hv = newton_min(fF, sub.y_fv)
    s0 = float(yv[0])
    ms2 = float(hess_rich(fF, yv, [0])[0, 0])
    ml = []
    for sg in (1, -1):
        y = yv.copy(); y[0] += sg * 1e-3
        ml.append(lowest_doublet(fF, y)[0])
    m0 = lowest_doublet(fF, yv)[0]
    K = 0.5 * (ml[0] - ml[1]) / (4 * s0 * 1e-3)
    B = ms2 / (8 * s0 * s0)
    fH = Vtot(sub, 'F', 0.005, 'none')
    yH, hH = newton_min(fH, yv)
    wX = np.linalg.eigvalsh(hess_rich(fH, yH, list(range(DIM))))
    c1 = dict(s0_own=s0, s0_record=float(tu['s']), sL_own=float(yv[1]), m_light_at_vacuum=m0, ms2=ms2, K=K, B=B,
              K2B=K / (2 * B), m2H2=float(wX[0]) / 0.005 ** 2, X_levels=wX[:6].tolist(), sH=float(yH[0]),
              target=dict(K2B=1.2210, m2H2=-0.44208), ih=dict(K2B=XI['C1']['K2B'], m2H2=XI['C1']['m2H2']))
    out['C1'] = c1
    log(f'  own: s0 {s0:.10f} (record {tu["s"]:.10f}), light level at vacuum {m0:+.3e}; m_s^2 {ms2:.8e}, K {K:.8e}, '
        f'B {B:.8e}, K/2B {K / (2 * B):.6f} (IH {XI["C1"]["K2B"]:.6f}, target 1.2210); m^2/H^2 at H 0.005 '
        f'{c1["m2H2"]:+.6f} (IH {XI["C1"]["m2H2"]:+.6f}, target -0.44208)')
    save(out)
    del sub

# ---------------------------------------------------------------- Part A, convention H, projection on r1
out['x'] = {}
for x in xs:
    ent_ih = XI['x'][f'{x:g}']
    s_ih, mt2_ih = ent_ih['s0'], ent_ih['mt2']
    log(f'x = {x}: IH aligned point s0 {s_ih:.12f}, m_t^2 {mt2_ih:+.12f}')
    sub = make_sub(x, s_ih, mt2_ih)
    r1, dinfo = LX.light_direction(sub, log=log)
    sub.set_dir(r1)
    ent = dict(x=x, angle_tree=dinfo['angle_tree'], rows={})
    ent['selfcheck'] = self_check(sub, 'H', sub.y_fv)
    f0 = Vtot(sub, 'H', 0.0, 'none')
    y0, h0 = newton_min(f0, sub.y_fv)
    m00, lv00 = lowest_doublet(f0, y0)
    ent.update(s0_own=float(y0[0]), sL_own=float(y0[1]), s0_ih=s_ih, m_light_H0=m00, levels_H0=lv00)
    log(f'  own vacuum s0 {y0[0]:.12f} (IH {s_ih:.12f}), s_L {y0[1]:+.2e}; lowest doublet level at H = 0 {m00:+.3e} '
        f'(levels {lv00[:5]})')
    # Check VC's K/2B on X by own differences
    ms2 = float(hess_rich(f0, y0, [0])[0, 0])
    ml = []
    for sg in (1, -1):
        y = y0.copy(); y[0] += sg * 1e-3
        ml.append(lowest_doublet(f0, y)[0])
    K = 0.5 * (ml[0] - ml[1]) / (4 * y0[0] * 1e-3); B = ms2 / (8 * y0[0] ** 2)
    ent['k2b_own'] = dict(ms2=ms2, K=K, B=B, K2B=K / (2 * B), xi_formula=(1 - K / (2 * B)) / 6,
                          ih_K2B=ent_ih['k2b']['K2B'])
    log(f'  own K/2B {K / (2 * B):.7f} (IH {ent_ih["k2b"]["K2B"]:.7f}); formula xi {(1 - K / (2 * B)) / 6:+.8f}')
    save(out)
    modes = ('none', 'shift', 'lin') if x == 1.0 else ('none', 'shift')
    for mode in modes:
        rows = []
        for H in HS:
            f = Vtot(sub, 'H', H, mode)
            y, hh = newton_min(f, y0)
            m2, lv = lowest_doublet(f, y)
            rows.append(dict(H=H, s=float(y[0]), sL=float(y[1]), ds=float(y[0] - y0[0]), m2=m2, xi=m2 / (12 * H * H),
                             levels=lv, newton=hh[-1]))
            log(f'    {mode:5s} H {H}: s {y[0]:.10f} (ds {y[0] - y0[0]:+.4e}), m^2 {m2:+.8e}, xi {m2 / (12 * H * H):+.9f}')
        xi_dir, slope, resid = fit_intercept(rows)
        ent['rows'][mode] = dict(rows=rows, xi_dir=xi_dir, slope=slope, fit_resid=resid)
        log(f'  {mode}: xi_dir {xi_dir:+.9f} (slope {slope:+.4e}, resid {resid:.1e})')
        save(out)
    ent['delta_thr_shift'] = ent['rows']['shift']['xi_dir'] - ent['rows']['none']['xi_dir']
    ent['ih_delta_thr'] = ent_ih['delta_thr']
    ent['ih_xi_dir_none'] = ent_ih['direct_no_thr']['xi_dir']
    ent['ih_xi_dir_thr'] = ent_ih['direct_thr']['xi_dir']
    if 'lin' in ent['rows']:
        ent['delta_thr_lin'] = ent['rows']['lin']['xi_dir'] - ent['rows']['none']['xi_dir']
    log(f'  delta_thr: full shifted-mass {ent["delta_thr_shift"]:+.7e}'
        + (f', own linearised {ent["delta_thr_lin"]:+.7e}' if 'delta_thr_lin' in ent else '')
        + f'; IH {ent_ih["delta_thr"]:+.7e}. xi_dir none {ent["rows"]["none"]["xi_dir"]:+.8f} (IH '
        f'{ent_ih["direct_no_thr"]["xi_dir"]:+.8f})')
    out['x'][f'{x:g}'] = ent
    save(out)
    del sub

VC.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
save(out)
log('done')
