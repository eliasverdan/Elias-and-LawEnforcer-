"""Referee 2 (PT-A2): an independent implementation of the aligned Hermitian form in its 16 parameters.
Only constants and the data vector (values, sigmas at m_R) are taken from the engine; matrices, observables,
windows and chi2 are written here from the protocol's formulas.
p (16): 0-2 ln|h_i| ; 3-5 asinh(F_ii/F0) ; 6-8 asinh(G'_01,02,12 / F0) ; 9 ln r ; 10 asinh(s/S0) ;
        11-13 asinh(t_u, t_e, t_D / S0) ; 14 z_v (v126 in its window, or c_I) ; 15 z_t (v_t in its band, or |c_II|)."""
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import pt_models as P                      # engine first (vendored numpy)
import numpy as np
from scipy.optimize import least_squares
T = P.T
F0, S0, W, FMAX, VH, YP = T.F0, T.S0, T.W, T.FMAX, T.VH, T.YUK_PERT
VT_BAND, CI_FREE, CII_FREE = T.VT_BAND, T.CI_FREE, T.CII_FREE
ORDER = [0, 1, 2, 3, 9, 13, 22, 24, 26, 15, 17, 27, 29, 31, 19, 20]     # engine coordinate of each p_k
uf, us, ut = math.asinh(100.0 / F0), math.asinh(1e4 / S0), math.asinh(1e5 / S0)
LB = np.array([math.log(1e-10)] * 3 + [-uf] * 6 + [math.log(1e-3), -us, -ut, -ut, -ut, -25.0, -25.0])
UB = np.array([math.log(100.0)] * 3 + [uf] * 6 + [math.log(1e5), us, ut, ut, ut, 25.0, 25.0])


def from_engine(x):
    x = np.asarray(x, float)
    return x[ORDER].copy()


def to_engine(p):
    x = np.zeros(33)
    x[ORDER] = p
    return x


def sgm(z):
    return 1.0 / (1.0 + math.exp(-z)) if z > -700 else 0.0


def build(p, signs=(1, 1, -1), sII=-1.0, scales='programme', vt_direct=None):
    h = np.exp(p[0:3]) * np.array(signs, float)
    f = F0 * np.sinh(p[3:6])
    g = F0 * np.sinh(p[6:9])
    r = math.exp(p[9]); s = S0 * math.sinh(p[10])
    tu, te, tD = (S0 * np.sinh(p[11:14])).tolist()
    H = np.diag(h).astype(complex); F = np.diag(f).astype(complex)
    Gp = np.array([[0, g[0], g[1]], [-g[0], 0, g[2]], [-g[1], -g[2], 0]], float)
    G = 1j * Gp
    Md = H + F + G
    Mu = r * (H + s * F + tu * G)
    Me = H - 3 * F + te * G
    MD = r * (H - 3 * s * F + tD * G)
    viol = 0.0
    if scales == 'programme':
        sF = np.max(np.abs(f))
        v10 = np.max(np.abs(h)) / YP
        g120 = math.sqrt(g[0] ** 2 + g[1] ** 2 + g[2] ** 2) / YP      # largest singular value of a real 3x3 antisym.
        room2 = VH ** 2 - v10 ** 2 * (1 + r * r) - g120 ** 2 * ((3 + te) ** 2 + (1 - te) ** 2 + r * r * (
            (3 * tu + tD) ** 2 + (tu - tD) ** 2)) / 16.0
        vmin = sF / FMAX
        vmax = math.sqrt(max(room2, 0.0) / (1 + (r * s) ** 2))
        feas = vmax - vmin
        v126 = vmin + max(feas, 0.0) * sgm(p[14]) if feas > 0 else max(vmin, 1e-300)
        viol = max(0.0, -feas) / max(vmin, 1e-300) + max(0.0, -room2) / VH ** 2
        if vt_direct is None:
            lo, hi = math.log(VT_BAND[0]), math.log(VT_BAND[1])
            vt = math.exp(lo + (hi - lo) * sgm(p[15]))
        else:
            vt = vt_direct
        cI = v126 / W; cII = sII * vt / v126
        win = (vmin, vmax)
    else:
        lo, hi = math.log(CI_FREE[0]), math.log(CI_FREE[1]); cI = math.exp(lo + (hi - lo) * sgm(p[14]))
        lo, hi = math.log(CII_FREE[0]), math.log(CII_FREE[1]); cII = sII * math.exp(lo + (hi - lo) * sgm(p[15]))
        v126 = cI * W; vt = abs(cII) * v126; win = (float('nan'),) * 2
    ml = cII * F - cI * (MD @ np.diag(1.0 / f) @ MD.T)
    return dict(H=H, F=F, G=G, Gp=Gp, Md=Md, Mu=Mu, Me=Me, MD=MD, ml=ml, viol=viol, v126=v126, vt=vt, cI=cI, cII=cII,
                r=r, s=s, tu=tu, te=te, tD=tD, win=win, h=h, f=f, g=g)


def _left(M):
    Wm, S, _ = np.linalg.svd(M)                       # psi^T M chi : M = W S X^dag ; rotation U = conj(W)
    return S[::-1], Wm[:, ::-1].conj()


def _angles(V):
    s13 = abs(V[0, 2]); c13 = math.sqrt(max(1 - s13 ** 2, 1e-300))
    s12 = abs(V[0, 1]) / c13; s23 = abs(V[1, 2]) / c13
    c12 = math.sqrt(max(1 - s12 ** 2, 0)); c23 = math.sqrt(max(1 - s23 ** 2, 0))
    J = (V[0, 0] * V[1, 1] * np.conj(V[0, 1]) * np.conj(V[1, 0])).imag        # = Im(V_us V_cb V_ub* V_cs*)
    sd = J / (c12 * s12 * c23 * s23 * c13 ** 2 * s13)
    cd = (s12 ** 2 * s23 ** 2 + c12 ** 2 * c23 ** 2 * s13 ** 2 - abs(V[2, 0]) ** 2) / (2 * s12 * s23 * c12 * c23 * s13)
    return s12, s23, s13, math.atan2(sd, cd) % (2 * math.pi)


def observables(b):
    mu, Uu = _left(b['Mu']); md, Ud = _left(b['Md']); me, Ue = _left(b['Me'])
    c = _angles(Uu.conj().T @ Ud)
    ms = 0.5 * (b['ml'] + b['ml'].T)
    _, S, Bh = np.linalg.svd(ms)                      # U^T m U = d  ->  m = U* d U^dag : right vectors are U (up to phases)
    mn = S[::-1]; Vn = Bh.conj().T[:, ::-1]
    U = Ue.conj().T @ Vn
    q = _angles(U)
    obs = np.concatenate([mu, md, me, [c[0], c[1], c[2], c[3], q[0] ** 2, q[2] ** 2, q[1] ** 2,
                                       mn[1] ** 2 - mn[0] ** 2, mn[2] ** 2 - mn[0] ** 2]])
    return obs, dict(mnu=mn, dpmns=q[3], U=U)


KD = T.K_CKM_DELTA


def resid(p, vals, sig, signs=(1, 1, -1), sII=-1.0, scales='programme', vt_direct=None):
    try:
        with np.errstate(all='ignore'):
            b = build(p, signs, sII, scales, vt_direct)
            obs, _ = observables(b)
            R = (obs - vals) / sig
            R[KD] = ((obs[KD] - vals[KD] + math.pi) % (2 * math.pi) - math.pi) / sig[KD]
            out = np.append(R, 1000.0 * b['viol'])
        if not np.all(np.isfinite(out)):
            return np.full(19, 1e3)
        return out
    except (np.linalg.LinAlgError, ValueError, FloatingPointError, ZeroDivisionError, OverflowError):
        return np.full(19, 1e3)


def fit(p0, vals, sig, signs=(1, 1, -1), sII=-1.0, scales='programme', max_nfev=200, jac='2-point', tol=1e-10):
    span = UB - LB
    p0 = np.clip(p0, LB + 1e-9 * span, UB - 1e-9 * span)
    try:
        sol = least_squares(resid, p0, jac=jac, bounds=(LB, UB), method='trf', x_scale='jac', max_nfev=max_nfev,
                            ftol=tol, xtol=tol, gtol=tol, args=(vals, sig, signs, sII, scales))
        p = sol.x
    except Exception:
        p = p0
    R = resid(p, vals, sig, signs, sII, scales)
    return p, float(np.sum(R[:18] ** 2)), float(R[18] / 1000.0), float(np.max(np.abs(R[:18])))


def data(ordering='NO', theta12=None):
    d = T.data_at(T.MR, ordering, 'SK', None, True)
    vals, sig = d['vals'].copy(), d['sig'].copy()
    if theta12 is not None:
        k = T.OBS_NAMES.index('s12sq'); vals[k], sig[k] = theta12
    return vals, sig, d
