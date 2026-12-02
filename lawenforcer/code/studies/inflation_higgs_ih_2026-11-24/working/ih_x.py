"""Check IH, Part A tools on Check VC's subspace X (PROTOCOL_IH s.2.1); ld_x and vc_common imported read-only.

IHSub is Check LD's LDSub (vc_common.Sub at a given point, projection on a given direction) with:
 - dVR_and_grad: the one-loop curvature threshold linear in R over the convention's projected spectra,
   R/(64 pi^2) [sum_v m_v^2 (ln(m_v^2/mu^2) - 2/3) - (1/3) sum_f m_f^2 (ln(m_f^2/mu^2) - 1)], and its analytic gradient;
 - V1_shifted: the one-loop V1 with the curved-space mass shifts of the vectors (split (1, 1/12, 3/2), (3, 1/12, 5/6),
   (-1, -1/6, 3/2)) and the Weyl fermions ((-2, 1/12, 3/2)); scalars unshifted (xi = 1/6). Used by IH-C5(b) only;
 - the inflationary function V + H^2 |y|^2 [+ dV_R at R = 12 H^2], its (s, s_L) minimisation at d = 0, the Hessians,
   Check VC's K/2B diagnostic, and the direct response xi_dir.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ih_common as IC   # noqa: E402
if str(IC.LDW) not in sys.path:
    sys.path.insert(0, str(IC.LDW))
import numpy as np   # noqa: E402
from scipy.optimize import minimize   # noqa: E402
import ld_x as LX   # noqa: E402  (Check LD, read-only)

VC = LX.VC
DIM = VC.DIM
K64 = VC.K64


def module_hashes():
    """sha256 of every imported module file under the notes tree (engines included)."""
    out = {}
    for name, m in list(sys.modules.items()):
        f = getattr(m, '__file__', None)
        if not f:
            continue
        p = pathlib.Path(f).resolve()
        try:
            p.relative_to(IC.NOTES)
        except ValueError:
            continue
        if p.suffix == '.py':
            out[str(p.relative_to(IC.NOTES)).replace('\\', '/')] = IC.file_sha(p)
    return dict(sorted(out.items()))


class IHSub(LX.LDSub):
    # ---------------------------------------------------------------- curvature threshold, linear in R
    def dVR_and_grad(self, y, conv, R):
        sp = self._spectra(y, conv, True)
        L = lambda m2: np.log(np.abs(m2) / self.mu2)
        wv = sp['wv']; kv = np.abs(wv) > 1e-30
        v = 0.0
        fv = np.zeros_like(wv)
        v += R * K64 * float(np.sum(wv[kv] * (L(wv[kv]) - 2.0 / 3.0)))
        fv[kv] = R * K64 * (L(wv[kv]) + 1.0 / 3.0)
        ff = []
        for wf, _ in sp['fl']:
            kf = np.abs(wf) > 1e-30
            f = np.zeros_like(wf)
            v += -R * K64 / 3.0 * float(np.sum(wf[kf] * (L(wf[kf]) - 1.0)))
            f[kf] = -R * K64 / 3.0 * L(wf[kf])
            ff.append(f)
        fs = np.zeros_like(sp['ws'])
        return v, self._grad_from(y, conv, sp, fs, fv, ff)

    def V1_shifted(self, y, conv, R):
        sp = self._spectra(y, conv, False)

        def cw(m2, c, n):
            m2 = m2[np.abs(m2) > 1e-30]
            return n * K64 * float(np.sum(m2 * m2 * (np.log(np.abs(m2) / self.mu2) - c)))
        wv = sp['wv']
        v = self._cw(sp['ws'], 1.5, 1)
        v += cw(wv + R / 12.0, 1.5, 1) + cw(wv + R / 12.0, 5.0 / 6.0, 3) + cw(wv - R / 6.0, 1.5, -1)
        for wf, _ in sp['fl']:
            v += cw(wf + R / 12.0, 1.5, -2)
        return v

    # ---------------------------------------------------------------- the inflationary function
    def fH(self, conv, H, thr):
        def f(y):
            v, g = self.V_and_grad(y, conv)
            v += H * H * float(y @ y); g = g + 2.0 * H * H * y
            if thr:
                dv, dg = self.dVR_and_grad(y, conv, 12.0 * H * H)
                v += dv; g = g + dg
            return v, g
        return f


def sym_min(fun, y0):
    """minimum over (s, s_L) at d = 0 (Check VC's diagnostic)."""
    def f2(z):
        y = np.zeros(DIM); y[0], y[1] = z
        v, g = fun(y)
        return v, g[:2]
    res = minimize(f2, np.asarray(y0[:2], float), jac=True, method='L-BFGS-B',
                   options=dict(gtol=1e-14, ftol=1e-17, maxiter=500))
    y = np.zeros(DIM); y[:2] = res.x
    return y, dict(nit=int(res.nit), grad=float(np.abs(res.jac).max()))


def hess(fun, y, h=1e-4, idx=None):
    idx = list(range(DIM)) if idx is None else list(idx)
    Hm = np.zeros((len(idx), len(idx)))
    for j, a in enumerate(idx):
        e = np.zeros(DIM); e[a] = h
        Hm[:, j] = ((fun(y + e)[1] - fun(y - e)[1]) / (2 * h))[idx]
    return 0.5 * (Hm + Hm.T)


DBL = list(range(2, DIM))


def k2b(sub, conv, ds=1e-3):
    """Check VC's diagnostic at the sub's vacuum: B = m_s^2/(8 s0^2) from the (s, s) Hessian element, K = (1/2) d m_light^2
    / d s^2 from the lowest doublet level at s0 +- ds."""
    f = lambda y: sub.V_and_grad(y, conv)
    y0 = sub.y_fv.copy(); s0 = float(y0[0])
    H0 = hess(f, y0)
    ms2 = float(H0[0, 0])
    ml = []
    for sg in (1, -1):
        y = y0.copy(); y[0] += sg * ds
        ml.append(float(np.linalg.eigvalsh(hess(f, y, idx=DBL))[0]))
    dm2_ds2 = (ml[0] - ml[1]) / (2 * ds * 2 * s0)
    K = 0.5 * dm2_ds2; B = ms2 / (8 * s0 ** 2)
    return dict(ms2=ms2, B=B, K=K, K2B=K / (2 * B), xi_formula=IC.xi_tree(K, B), H_s_sL=float(H0[0, 1]),
                H_sL_sL=float(H0[1, 1]))


def light_level(fun, y):
    w = np.linalg.eigvalsh(hess(fun, y, idx=DBL))
    return float(w[0]), dict(levels=w[:6].tolist(), spread=float(w[3] - w[0]), gap=float(w[4] - w[3]))


def xi_direct(sub, conv, thr, Hs=IC.H_PROBE, log=print):
    rows = []
    for H in Hs:
        f = sub.fH(conv, H, thr)
        y, info = sym_min(f, sub.y_fv)
        m2, lv = light_level(f, y)
        rows.append(dict(H=H, s=float(y[0]), sL=float(y[1]), ds=float(y[0] - sub.y_fv[0]), m2=m2, xi=m2 / (12 * H * H),
                         min_info=info, level=lv))
        log(f'    H {H}: s {y[0]:.8f} (ds {y[0] - sub.y_fv[0]:+.3e}), m^2 {m2:+.6e}, m^2/H^2 {m2 / (H * H):+.6f}, '
            f'xi {m2 / (12 * H * H):+.7f}; levels spread {lv["spread"]:.1e}, gap {lv["gap"]:.3e}')
    X = np.array([[1.0, r['H'] ** 2] for r in rows]); yv = np.array([r['xi'] for r in rows])
    co, *_ = np.linalg.lstsq(X, yv, rcond=None)
    resid = float(np.abs(X @ co - yv).max())
    return dict(rows=rows, xi_dir=float(co[0]), slope=float(co[1]), fit_resid=resid)


def align(sub, log=print, rounds=4, tol=1e-9):
    """PROTOCOL_IH s.2.1: light_direction and retune_joint('H') repeated until s0 and r1 move by < tol."""
    hist = []
    r_prev = None; s_prev = float(sub.y_fv[0])
    for k in range(rounds):
        r1, d = LX.light_direction(sub, log=log)
        tu = sub.retune_joint('H')
        dr = float('inf') if r_prev is None else float(min(np.linalg.norm(r1 - r_prev), np.linalg.norm(r1 + r_prev)))
        dsv = abs(float(tu['s']) - s_prev)
        hist.append(dict(round=k + 1, s=float(tu['s']), mt2=float(tu['mt2']), ds=dsv, dr=dr,
                         angle_tree=d['angle_tree'], level_resid=float(tu['residual']), grad=float(tu['grad'])))
        log(f'  align round {k + 1}: s {tu["s"]:.12f} (moved {dsv:.1e}), m_t^2 {tu["mt2"]:+.12f}, r1 moved {dr:.1e}, '
            f'angle to r_tree {d["angle_tree"]:.6f}')
        s_prev = float(tu['s'])
        if r_prev is not None and dr < tol and dsv < tol:
            r_prev = r1
            break
        r_prev = r1
    sub.set_dir(r_prev)
    return r_prev, hist
