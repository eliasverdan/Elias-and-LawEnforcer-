"""Check BV: the vacuum, tuning and formula-(b) functions of computation CB's cb_run.py (run-4 version, read on 22 Nov),
copied unchanged so that BV does not import cb_run (which builds the 83 model and asserts CB's protocol). The only
change: one_loop takes the SM side as an argument (GL-JN's referee mh_of here; CB used glhs_lib.Mh_of_at)."""
import json
import math

import numpy as np
from scipy.optimize import minimize_scalar

# ------------------------------------------------------------------------------------------- evaluation with a cache
_CACHE = {}


def Vc(P, s, h, two):
    key = (id(P), P.state, float(s), float(h), bool(two), float(P.mt2))
    if key not in _CACHE:
        _CACHE[key] = P.V(s, h, two)
    return _CACHE[key]


def set_vacuum(P, s0):
    P.set_vacuum(s0)
    P.state = getattr(P, 'state', 0) + 1


def d2h(P, s, dh, two):
    """ha_run.PlaneV.d2h: Richardson second difference of V in h at (s, 0)."""
    f0 = Vc(P, s, 0.0, two)

    def sd(e):
        return (Vc(P, s, e, two) - 2 * f0 + Vc(P, s, -e, two)) / (e * e)
    return (4 * sd(dh) - sd(2 * dh)) / 3


def vacuum_and_tuning_1(P, s_guess):
    """ha_run.vacuum_and_tuning (V2 off): s0 = argmin V(s, 0); m_t^2 -> m_t^2 - d2V/dh2(s0, 0); stop at 1e-10 s0^2."""
    a = P.v4
    s0 = s_guess
    P.mt2 = -(2 * a[2] + P.eE) * s0 * s0
    for it in range(30):
        res = minimize_scalar(lambda s: Vc(P, s, 0.0, False), bracket=(0.97 * s0, 1.03 * s0), method='brent', tol=1e-13,
                              options=dict(maxiter=500))
        s0 = float(res.x)
        d2 = d2h(P, s0, 1e-3 * s0, False)
        if abs(d2) < 1e-10 * s0 * s0:
            break
        P.mt2 -= d2
    return s0, d2, it + 1


class NoVacuum(Exception):
    pass


def vac_fit(P, s_guess, two, width, steps=12):
    """five-point cubic fit of V(s, 0) in x = s^2 over x_guess (1 +- width): the minimum x0. Re-centred while the
    minimum (a real stationary point with positive curvature) falls outside 80 % of the window; when the window holds no
    minimum, one window step downhill. Raises NoVacuum after `steps` steps."""
    xg = s_guess ** 2
    for _ in range(steps):
        xs = xg * (1 + width * np.array([-1.0, -0.5, 0.0, 0.5, 1.0]))
        vs = np.array([Vc(P, math.sqrt(x), 0.0, two) for x in xs])
        co = np.polyfit(xs - xg, vs, 3)
        roots = np.roots(np.polyder(co))
        roots = roots[np.abs(roots.imag) < 1e-12 * max(1.0, xg)].real
        roots = roots[np.polyval(np.polyder(co, 2), roots) > 0]
        if len(roots):
            dx = float(roots[np.argmin(np.abs(roots))])
            if abs(dx) <= 0.8 * width * xg:
                return math.sqrt(xg + dx)
            xg = xg + float(np.clip(dx, -width * xg, width * xg))
        else:
            slope = co[-2]                                # dV/dx at the window centre
            xg = xg - math.copysign(width * xg, slope)
        if xg <= 0:
            break
    raise NoVacuum(f'no minimum of V(s, 0) found from s = {s_guess:.6f} (width {width})')


SCAN = np.linspace(0.30, 1.40, 23)


def scan_vacuum(P, s_start):
    """coarse scan of V(s, 0) (two loops) at s = s_start x (0.30 ... 1.40, 23 points); the deepest interior local minimum,
    or None."""
    ss = SCAN * s_start
    vs = np.array([Vc(P, s, 0.0, True) for s in ss])
    mins = [i for i in range(1, len(ss) - 1) if vs[i] < vs[i - 1] and vs[i] < vs[i + 1]]
    prof = [dict(s_over=float(f), V=float(v)) for f, v in zip(SCAN, vs)]
    if not mins:
        return None, prof
    i = min(mins, key=lambda j: vs[j])
    return float(ss[i]), prof


def vacuum_and_tuning_2(P, s_start):
    """two loops: the coarse scan, a +-5 % refinement, then the vacuum and the tuning iterated jointly (cubic fits
    +-0.5 %, the Richardson second difference, Newton then secant steps in m_t^2, a re-scan if the vacuum is lost),
    at most eight rounds, stop at |d2V/dh2| < 1e-10 s0^2."""
    s_scan, prof = scan_vacuum(P, s_start)
    if s_scan is None:
        raise NoVacuum('no interior minimum of V(s, 0) for s/s1 in [0.30, 1.40]: ' + json.dumps(prof))
    s0 = vac_fit(P, s_scan, True, 0.05)
    hist = [dict(it='scan', s0=s_scan, s0_over_s1=s_scan / s_start)]
    prev = None
    for it in range(8):
        try:
            s0 = vac_fit(P, s0, True, 0.005)
        except NoVacuum:
            s_scan, prof = scan_vacuum(P, s_start)
            hist.append(dict(it=f'rescan {it}', mt2=P.mt2, s0=s_scan))
            if s_scan is None:
                raise NoVacuum(f'vacuum lost during the tuning at m_t^2 = {P.mt2:+.6e}: ' + json.dumps(prof))
            s0 = vac_fit(P, s_scan, True, 0.05)
            s0 = vac_fit(P, s0, True, 0.005)
        d2 = d2h(P, s0, 1e-3 * s0, True)
        hist.append(dict(it=it, s0=s0, mt2=P.mt2, d2=d2))
        if abs(d2) < 1e-10 * s0 * s0 or it == 7:
            break
        slope = 1.0
        if prev is not None and prev[0] != P.mt2:
            slope = (prev[1] - d2) / (prev[0] - P.mt2)
            if not (0.5 < slope < 2.0):
                slope = 1.0
        prev = (P.mt2, d2)
        P.mt2 -= d2 / slope
    return s0, d2, hist


TS = np.array([0.01, 0.015, 0.02, 0.025, 0.03, 0.035])


def formula_b(P, s0, two):
    """ha_run.formula_b, with V2 on or off."""
    x0 = s0 * s0; dx = 2e-3 * x0

    def Vx(x):
        return Vc(P, math.sqrt(x), 0.0, two)

    def m2h(x):
        return d2h(P, math.sqrt(x), 1e-3 * s0, two)
    B_eff = 0.5 * (Vx(x0 + dx) - 2 * Vx(x0) + Vx(x0 - dx)) / (dx * dx)
    K_eff = 0.5 * (m2h(x0 + dx) - m2h(x0 - dx)) / (2 * dx)
    ts = TS * s0
    f0 = Vc(P, s0, 0.0, two)
    yy = np.array([Vc(P, s0, t, two) - f0 for t in ts])
    X = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
    co, *_ = np.linalg.lstsq(X, yy, rcond=None)
    coF, *_ = np.linalg.lstsq(X[1:], yy[1:], rcond=None)
    coL, *_ = np.linalg.lstsq(X[:-1], yy[:-1], rcond=None)
    resid = float(np.linalg.norm(X @ co - yy) / abs(co[1] * ts[-1] ** 4))
    return dict(B_eff=float(B_eff), K_eff=float(K_eff), Lam_eff=float(co[1]), a2_fixed_s=float(co[0]),
                two_field_b=float(4 * (co[1] - K_eff * K_eff / (4 * B_eff))), Lam_drop_first=float(coF[1]),
                Lam_drop_last=float(coL[1]), fit_resid_rel=resid)


def one_loop(P, s_guess, mu, dl_mf, mh_of):
    set_vacuum(P, s_guess)                                 # heavy subspaces: independent of s0 (ha_heavy.set_heavy)
    s1, d2, nit = vacuum_and_tuning_1(P, s_guess)
    set_vacuum(P, s1)
    s1, d2, nit2 = vacuum_and_tuning_1(P, s1)
    fb = formula_b(P, s1, False)
    lam1 = fb['two_field_b'] + dl_mf
    Mh1 = mh_of(lam1, mu)[0]
    return dict(s0=s1, v_GeV=s1 * mu, mt2=P.mt2, d2_resid=d2, iterations=[nit, nit2], lam=lam1, Mh=Mh1, **fb)
