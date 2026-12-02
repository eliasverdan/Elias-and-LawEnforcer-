"""Referee IH-R: Part A (PROTOCOL_IHR s.2.2) at Check RI's points by own routes, and the sizing of the choices behind it.

Only the set-up is the record's: ld_x.LDSub for the potential on Check VC's subspace X (its V0 and projected spectra),
the cached Hessian bilinears (read and verified by ld_x.load_G; nothing is written to the cache), and the record's
light_direction at the aligned point. Everything else is written here:
 A. at IH-R's aligned point (X's one-loop joint vacuum and tuning at x_k, from out/ihr_xi.json):
   - own vacuum (2-D Newton on finite differences of V), own K/2B (second differences of V);
   - the direct response with the FULL shifted-mass one-loop potential at finite R (vectors (1, +R/12, 3/2),
     (3, +R/12, 5/6), (-1, -R/6, 3/2); Weyl fermions (-2, +R/12, 3/2); scalars unshifted at xi = 1/6), and without it;
     Hessians by Richardson-combined second differences of V; xi_dir = intercept of xi(H) = a + b H^2 at
     H/m_R = 0.005, 0.01, 0.02; delta_thr = difference of the intercepts;
   - the decomposition of the linear response: with W = |y|^2/12 + L(y) the R-coefficient of V (L the R-linear one-loop
     term), c = (1/6 + t_h) - (K/2B)(1/6 + t_s), t_h = d_h^2 L on the light multiplet, t_s = (1/s) d_s L;
     so delta_thr = t_h - (K/2B) t_s. Checked against the direct route.
 B. at Check RI's point (ld_dir.json 'ri': the RG-improved two-loop vacuum's s0, Check LD's r1), same scale x_k:
   - t_h and t_s there, and delta_thr with F's (the matching's own) K/2B in the response;
 C. the terms proportional to d_tau of the RG-improved potential's R-part (neglected by PROTOCOL_IHR s.6), at both
    points: with tau(y) the improved scale (V1h(y; tau*) = 0, tau = tau* + ln k),
      W_RGI = |y|^2/12 + L(y; tau(y))  ->  dc = L_tau [tau_hh - (K/2B) tau_s / s],
    tau_hh = -d_h^2 V1h / d_tau V1h, tau_s = -d_s V1h / d_tau V1h (couplings held at x_k: an ESTIMATE).

Usage (VC_CACHE must point at Check VC's cache):  py -3.11 ref_ihr_partA.py [k ...]   (default: 1 0.5 2)
Output: stdout; out_ref/ref_ihr_partA.json
"""
import sys
sys.dont_write_bytecode = True
import json   # noqa: E402
import math   # noqa: E402
import os   # noqa: E402
import pathlib   # noqa: E402
import time   # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
CK = W.parent
NOTES = CK.parent
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
if not os.environ.get('VC_CACHE'):
    raise SystemExit('VC_CACHE not set')
sys.path.insert(0, str(LDW))
t00 = time.time()
import numpy as np   # noqa: E402
import ld_x as LX   # noqa: E402  (read-only: the potential on X)

VC = LX.VC
DIM = VC.DIM
DBL = list(range(2, DIM))
K64 = 1.0 / (64 * math.pi ** 2)
HS = (0.005, 0.01, 0.02)
OUTF = HERE / 'out_ref' / 'ref_ihr_partA.json'


def log(m):
    print(f'[{time.time() - t00:6.0f} s] {m}', flush=True)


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
        if isinstance(v, float) and (math.isinf(v) or math.isnan(v)):
            return str(v)
        return v
    OUTF.write_text(json.dumps(cl(obj), indent=1), encoding='utf-8')


# ---------------------------------------------------------------- own one-loop pieces on the record's spectra
def cwsum(m2, c, mu2):
    m2 = np.asarray(m2, float)
    m2 = m2[np.abs(m2) > 1e-30]
    return float(np.sum(m2 * m2 * (np.log(np.abs(m2) / mu2) - c)))


def V1_own(sub, y, R, mode, mu2=None):
    """'none': flat V1 (convention H); 'shift': full curved-space shifted masses at finite R."""
    sp = sub._spectra(y, 'H', False)
    mu2 = sub.mu2 if mu2 is None else mu2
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
    return K64 * v


def Lc(sub, y, mu2=None):
    """the R-linear coefficient of the curved-space V1 (heavy vectors and Weyl fermions, convention H)."""
    sp = sub._spectra(y, 'H', False)
    mu2 = sub.mu2 if mu2 is None else mu2
    wv = sp['wv']
    k = np.abs(wv) > 1e-30
    v = float(np.sum(wv[k] * (np.log(np.abs(wv[k]) / mu2) - 2.0 / 3.0)))
    for wf, _ in sp['fl']:
        kf = np.abs(wf) > 1e-30
        v -= float(np.sum(wf[kf] * (np.log(np.abs(wf[kf]) / mu2) - 1.0))) / 3.0
    return K64 * v


def Vtot(sub, H, mode):
    R = 12.0 * H * H

    def f(y):
        return sub.V0(y) + V1_own(sub, y, R, mode) + H * H * float(y @ y)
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


def newton_min(f, y0, iters=12, tol=1e-13):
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


def multiplet(f, y):
    w, U = np.linalg.eigh(hess_rich(f, y, DBL))
    return w, U[:, :4]


def proj4(f, y, U4):
    M = U4.T @ hess_rich(f, y, DBL) @ U4
    return np.linalg.eigvalsh(0.5 * (M + M.T))


def fit_intercept(rows):
    X = np.array([[1.0, r['H'] ** 2] for r in rows]); yv = np.array([r['xi'] for r in rows])
    co, *_ = np.linalg.lstsq(X, yv, rcond=None)
    return float(co[0]), float(co[1]), float(np.abs(X @ co - yv).max())


def make_sub(x, s0, mt2):
    c = np.asarray(VC.RC.couplings(math.log(x))[0], float)
    G, src = LX.load_G(x, c, log=log)
    if G is None:
        raise SystemExit(f'cache miss at x = {x}; refusing to build (it would write into the cache)')
    return LX.LDSub(x, s0, mt2, G=G, G_source=src, log=log), G, src


def k2b_own(f0, y0):
    s0 = float(y0[0])
    ms2 = float(hess_rich(f0, y0, [0])[0, 0])
    ml = []
    for sg in (1, -1):
        y = y0.copy(); y[0] += sg * 1e-3
        ml.append(float(np.linalg.eigvalsh(hess_rich(f0, y, DBL))[0]))
    K = 0.5 * (ml[0] - ml[1]) / (4 * s0 * 1e-3)
    B = ms2 / (8 * s0 * s0)
    return dict(ms2=ms2, K=K, B=B, K2B=K / (2 * B))


def decompose(sub, y, U4, k, eps=1e-3):
    """t_h, t_s and the d_tau pieces at y (mu = x_k; tau* derivatives with mu = x_k / k and with mu = x_k)."""
    s = float(y[0])
    mu2 = sub.mu2
    Lf = lambda yy: Lc(sub, yy)
    th = proj4(Lf, y, U4)
    gL = grad_rich(Lf, y, [0, 1])
    L0 = Lf(y)
    Ltau = (Lc(sub, y, mu2 * math.exp(2 * eps)) - Lc(sub, y, mu2 * math.exp(-2 * eps))) / (2 * eps)
    out = dict(s=s, t_h=float(np.mean(th)), t_h_levels=th.tolist(), L_s=float(gL[0]), t_s=float(gL[0] / s),
               L_sL=float(gL[1]), L=L0, L_tau=Ltau)
    for tag, m2 in (('tau_star', mu2 / (k * k)), ('tau_vac', mu2)):
        V1f = lambda yy, m2=m2: V1_own(sub, yy, 0.0, 'none', m2)
        v1 = V1f(y)
        Ft = (V1_own(sub, y, 0.0, 'none', m2 * math.exp(2 * eps)) - V1_own(sub, y, 0.0, 'none', m2 * math.exp(-2 * eps))) \
            / (2 * eps)
        Fs = float(grad_rich(V1f, y, [0])[0])
        Fhh = proj4(V1f, y, U4)
        out[tag] = dict(mu=math.sqrt(m2), V1h=v1, F_tau=Ft, F_s=Fs, F_hh=float(np.mean(Fhh)), F_hh_levels=Fhh.tolist(),
                        tau_s=-Fs / Ft, tau_hh=-float(np.mean(Fhh)) / Ft, s_tau_s=-s * Fs / Ft)
    return out


def dc_dtau(dec, K2B, tag='tau_star'):
    d = dec[tag]
    return dec['L_tau'] * (d['tau_hh'] - K2B * d['tau_s'] / dec['s'])


# ---------------------------------------------------------------- the run
XI = jload(W / 'out' / 'ihr_xi.json')
LDD = jload(LDW / 'out' / 'ld_dir.json')['ri']
ks = [float(a) for a in sys.argv[1:]] or [1.0, 0.5, 2.0]
out = dict(setup_sec=round(time.time() - t00, 1), cache=str(VC.CACHE), k={})
log(f'engine imported; cache {VC.CACHE}')
for k in ks:
    kk = f'{k:g}'
    e = XI['k'][kk]
    F = e['F']
    K2B_F = F['K'] / (2 * F['B'])
    x = e['point']['x']
    ent = dict(k=k, x=x, F=dict(K2B=K2B_F, s0=F['s0'], tau=F['tau']), ihr=dict(s0=e['s0'], mt2=e['mt2'],
               delta_thr=e['delta_thr'], xi_tree=e['xi_tree'], xi_eff=e['xi_eff'], K2B_X=e['k2b_X']['K2B'],
               xi_dir_none=e['direct_no_thr']['xi_dir'], xi_dir_thr=e['direct_thr']['xi_dir']))
    log(f'k = {k}: x_k {x:.6f}; IH-R aligned point s0 {e["s0"]:.12f}, m_t^2 {e["mt2"]:+.12f}')
    # ------------------------------------------------ A. IH-R's aligned point
    sub, G, src = make_sub(x, e['s0'], e['mt2'])
    r1, dinfo = LX.light_direction(sub, log=log)
    sub.set_dir(r1)
    ent['A_dir'] = dict(angle_tree=dinfo['angle_tree'], n_rounds=dinfo['n_rounds'], last_change=dinfo['last_change'])
    sp_chk = sub.V1(sub.y_fv, 'H')
    own_chk = V1_own(sub, sub.y_fv, 0.0, 'none')
    log(f'  self-check: own V1 {own_chk:+.15e}, record V1 {sp_chk:+.15e}; shifted at R = 0 '
        f'{V1_own(sub, sub.y_fv, 0.0, "shift"):+.15e}')
    assert abs(own_chk - sp_chk) <= 1e-13 * max(1.0, abs(sp_chk))
    f0 = Vtot(sub, 0.0, 'none')
    y0, h0 = newton_min(f0, sub.y_fv)
    w0, U4 = multiplet(f0, y0)
    kb = k2b_own(f0, y0)
    ent['A_vac'] = dict(s0=float(y0[0]), sL=float(y0[1]), levels=w0[:6].tolist(), **kb)
    log(f'  own vacuum s0 {y0[0]:.12f} (IH-R {e["s0"]:.12f}), s_L {y0[1]:+.1e}; levels {w0[0]:+.2e} .. {w0[3]:+.2e} | '
        f'{w0[4]:.4e}; own K/2B {kb["K2B"]:.7f} (IH-R {e["k2b_X"]["K2B"]:.7f})')
    save(out | dict(k={**out['k'], kk: ent}))
    dec = decompose(sub, y0, U4, k)
    ent['A_dec'] = dec
    dform = dec['t_h'] - kb['K2B'] * dec['t_s']
    cform = (1.0 / 6.0 + dec['t_h']) - kb['K2B'] * (1.0 / 6.0 + dec['t_s'])
    ent['A_dec']['delta_formula_Xresp'] = dform
    ent['A_dec']['c_formula_Xresp'] = cform
    ent['A_dec']['delta_formula_Fresp'] = dec['t_h'] - K2B_F * dec['t_s']
    log(f'  decomposition at X vacuum: t_h {dec["t_h"]:+.7f} (levels spread {max(dec["t_h_levels"]) - min(dec["t_h_levels"]):.1e}), '
        f't_s {dec["t_s"]:+.7f}, L_sL {dec["L_sL"]:+.1e}; delta formula (X K/2B) {dform:+.7f} (IH-R direct '
        f'{e["delta_thr"]:+.7f}); with F K/2B {ent["A_dec"]["delta_formula_Fresp"]:+.7f}')
    for tag in ('tau_star', 'tau_vac'):
        d = dec[tag]
        log(f'    d_tau pieces ({tag}, mu {d["mu"]:.4f}): V1h {d["V1h"]:+.4e}, dV1h/dtau {d["F_tau"]:+.4e}, s tau_s '
            f'{d["s_tau_s"]:+.4f}, tau_hh {d["tau_hh"]:+.5f}; L_tau {dec["L_tau"]:+.5f}; dc (X K/2B) '
            f'{dc_dtau(dec, kb["K2B"], tag):+.6f}, (F K/2B) {dc_dtau(dec, K2B_F, tag):+.6f}')
    save(out | dict(k={**out['k'], kk: ent}))
    # direct routes
    ent['A_rows'] = {}
    for mode in ('none', 'shift'):
        rows = []
        for H in HS:
            f = Vtot(sub, H, mode)
            y, hh = newton_min(f, y0)
            w = np.linalg.eigvalsh(hess_rich(f, y, DBL))
            m2 = float(w[0])
            rows.append(dict(H=H, s=float(y[0]), sL=float(y[1]), ds=float(y[0] - y0[0]), m2=m2, xi=m2 / (12 * H * H),
                             spread=float(w[3] - w[0]), newton=hh[-1]))
            log(f'    {mode:5s} H {H}: s {y[0]:.10f} (ds {y[0] - y0[0]:+.5e}), m^2 {m2:+.8e}, xi {m2 / (12 * H * H):+.9f}'
                f'; spread {w[3] - w[0]:.1e}')
        a, b, r = fit_intercept(rows)
        ent['A_rows'][mode] = dict(rows=rows, xi_dir=a, slope=b, fit_resid=r)
        log(f'  {mode}: xi_dir {a:+.9f} (slope {b:+.4e}, resid {r:.1e})')
        save(out | dict(k={**out['k'], kk: ent}))
    dthr = ent['A_rows']['shift']['xi_dir'] - ent['A_rows']['none']['xi_dir']
    ent['A_delta_thr_shift'] = dthr
    ent['A_formula_vs_direct_none'] = ent['A_rows']['none']['xi_dir'] - (1 - kb['K2B']) / 6
    ent['A_formula_vs_direct_shift'] = ent['A_rows']['shift']['xi_dir'] - cform
    log(f'  delta_thr (full shifted-mass, own) {dthr:+.8e}; IH-R {e["delta_thr"]:+.8e} (diff {dthr - e["delta_thr"]:+.1e}); '
        f'decomposition {dform:+.8e}; xi_dir none - own formula {ent["A_formula_vs_direct_none"]:+.1e}; shift - '
        f'own formula {ent["A_formula_vs_direct_shift"]:+.1e}')
    save(out | dict(k={**out['k'], kk: ent}))
    # ------------------------------------------------ B. Check RI's point, Check LD's r1
    p = LDD[kk]
    r1LD = np.asarray(p['r1'], float)
    subB = LX.LDSub(x, float(p['s0']), float(p['mt2']), G=G, G_source=src, log=log)
    subB.set_dir(r1LD)
    yB = np.zeros(DIM); yB[0] = float(p['s0'])
    fB = Vtot(subB, 0.0, 'none')
    wB, UB = multiplet(fB, yB)
    yl = VC.coords(r1LD)[2:]
    wgt = float(np.sum((UB.T @ (yl / np.linalg.norm(yl))) ** 2))
    gB = grad_rich(fB, yB, [0, 1])
    decB = decompose(subB, yB, UB, k)
    decB['delta_Fresp'] = decB['t_h'] - K2B_F * decB['t_s']
    decB['delta_Xresp'] = decB['t_h'] - kb['K2B'] * decB['t_s']
    ent['B'] = dict(s0=float(p['s0']), mt2=float(p['mt2']), levels=wB[:6].tolist(), r1_weight=wgt, dV_ds=float(gB[0]),
                    dec=decB)
    log(f'  RI point s0 {p["s0"]:.8f}: levels {wB[0]:+.3e} .. {wB[3]:+.3e} | {wB[4]:.4e}; LD r1 weight in the lowest '
        f'multiplet {wgt:.10f}; dV/ds there (fixed scale, not stationary) {gB[0]:+.4e}')
    log(f'  decomposition at RI point: t_h {decB["t_h"]:+.7f}, t_s {decB["t_s"]:+.7f}; delta with F K/2B '
        f'{decB["delta_Fresp"]:+.7f}, with X K/2B {decB["delta_Xresp"]:+.7f}')
    for tag in ('tau_star', 'tau_vac'):
        d = decB[tag]
        log(f'    d_tau pieces ({tag}, mu {d["mu"]:.4f}): V1h {d["V1h"]:+.4e}, dV1h/dtau {d["F_tau"]:+.4e}, s tau_s '
            f'{d["s_tau_s"]:+.4f}, tau_hh {d["tau_hh"]:+.5f}; L_tau {decB["L_tau"]:+.5f}; dc (F K/2B) '
            f'{dc_dtau(decB, K2B_F, tag):+.6f}')
    xt = (1 - K2B_F) / 6
    alt = dict(ihr=e['xi_eff'],
               X_vac_F_resp=xt + ent['A_dec']['delta_formula_Fresp'],
               RI_point_F_resp=xt + decB['delta_Fresp'],
               RI_point_F_resp_dtau=xt + decB['delta_Fresp'] + dc_dtau(decB, K2B_F, 'tau_star'),
               RI_point_F_resp_dtau_vac=xt + decB['delta_Fresp'] + dc_dtau(decB, K2B_F, 'tau_vac'))
    ent['xi_eff_alternatives'] = alt
    log('  xi_eff: ' + '; '.join(f'{a} {v:+.5f}' for a, v in alt.items()) + f'  ({time.time() - t00:.0f} s)')
    out['k'][kk] = ent
    save(out)
    del sub, subB, G

VC.EN.restore_setting()
out['sec'] = round(time.time() - t00, 1)
save(out)
log('done')
