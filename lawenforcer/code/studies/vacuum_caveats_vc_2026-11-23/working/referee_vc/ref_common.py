"""Referee VC: shared helpers for the referee's own checks of Check VC (no file outside working/referee_vc/ is written).

Imports the check's vc_common read-only for the potential on X (V, V_and_grad, VT pieces); everything that decides a
referee statement is computed here independently:
 - the joint vacuum and tuning with the doublet block from second differences of V (Richardson), not from gradients;
 - lambda~ minimisation with an unconstrained parametrisation y = y_fv + (rho_min + t^2) z/|z| (BFGS), no penalty;
 - V on spheres |y - y_fv| = rho (the valley) at radii from 1e-3 to 50 with several starts;
 - the one-loop potential at arbitrary points of the 248-dimensional field space (engine B.val / B.hess, C.mass2, the
   Yukawa blocks), in both conventions, for one-loop tests off X.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys

sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '4'
os.environ.setdefault('VC_CACHE', str(_REPO / "scratch/vc_cache"))
import hashlib   # noqa: E402
import json   # noqa: E402
import math   # noqa: E402
import pathlib   # noqa: E402
import time   # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
OUTR = HERE / 'out_ref'
OUTR.mkdir(exist_ok=True)
if str(WORK) not in sys.path:
    sys.path.insert(0, str(WORK))
import numpy as np   # noqa: E402
from scipy.optimize import brentq, minimize   # noqa: E402

T0 = time.time()
_LOG = [None]


def open_log(name):
    """also write every log line to out_ref/<name> (flushed), so a killed run leaves its progress behind."""
    _LOG[0] = open(OUTR / name, 'a', encoding='utf-8')


def log(m):
    line = f'[{time.time() - T0:6.0f} s] {m}'
    print(line, flush=True)
    if _LOG[0] is not None:
        _LOG[0].write(line + '\n'); _LOG[0].flush()


import vc_common as VC   # noqa: E402  (read-only)

DIM = VC.DIM
N = VC.N
print(f'[{time.time() - T0:6.0f} s] vc_common imported (setup {VC.SETUP_SEC} s)', flush=True)


class SubR(VC.Sub):
    """vc_common.Sub with one change: when the cache key computed from this process's couplings is absent (the
    couplings can differ from the check's runs in the last bits), the newest cached G for this x is loaded instead,
    after verifying six of its bilinear blocks against fresh engine Hessians (relative tolerance 1e-9). Otherwise
    the parent rebuilds as usual."""

    def _hessian_bilinears(self, log):
        if VC.CACHE is not None:
            h = hashlib.sha256(np.ascontiguousarray(self.c).tobytes() + VC.E.tobytes()).hexdigest()[:16]
            key = VC.CACHE / f'G_x{self.x:g}_{h}.npy'
            if key.exists():
                log(f'cache hit {key.name}')
                return np.load(key)
            cands = sorted(VC.CACHE.glob(f'G_x{self.x:g}_*.npy'), key=lambda p: p.stat().st_mtime, reverse=True)
            E = VC.E
            for p in cands:
                G = np.load(p)
                worst = 0.0
                Hd = {}
                for a in (0, 1, 2, 9, 17):
                    Hd[a] = np.tensordot(self.c, np.array(VC.B.hess(E[:, a])), axes=1)
                    Hd[a] = 0.5 * (Hd[a] + Hd[a].T)
                    worst = max(worst, float(np.abs(Hd[a] - G[a, a]).max() / np.abs(Hd[a]).max()))
                Hab = np.tensordot(self.c, np.array(VC.B.hess(E[:, 0] + E[:, 2])), axes=1)
                Gab = 0.5 * (Hab - Hd[0] - Hd[2]); Gab = 0.5 * (Gab + Gab.T)
                worst = max(worst, float(np.abs(Gab - G[0, 2]).max() / max(np.abs(Gab).max(), 1e-300)))
                log(f'cache key {key.name} absent; {p.name} verified against fresh engine Hessians: worst relative '
                    f'difference {worst:.2e}')
                if worst < 1e-9:
                    return G
        log('cache: rebuilding (parent)')
        return super()._hessian_bilinears(log)


def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def save(name, obj):
    (OUTR / name).write_text(json.dumps(VC.clean(obj), indent=1, default=str), encoding='utf-8')


def load_json(name):
    return json.loads((WORK / 'out' / name).read_text(encoding='utf-8'))


# ------------------------------------------------------------------ second differences of V (Richardson)
def hess_V(fun, y, idx, h=2e-3):
    """Hessian block of the scalar function fun on the coordinates idx at y: central second differences at h and 2h,
    Richardson-combined (error O(h^4)); fun is evaluated only (no gradients)."""
    idx = list(idx)
    n = len(idx)
    f0 = fun(y)

    def D(hh):
        H = np.zeros((n, n))
        cache = {}
        for i, a in enumerate(idx):
            e = np.zeros(DIM); e[a] = hh
            cache[(i, 1)] = fun(y + e); cache[(i, -1)] = fun(y - e)
            H[i, i] = (cache[(i, 1)] - 2 * f0 + cache[(i, -1)]) / (hh * hh)
        for i in range(n):
            for j in range(i + 1, n):
                ea = np.zeros(DIM); ea[idx[i]] = hh
                eb = np.zeros(DIM); eb[idx[j]] = hh
                H[i, j] = H[j, i] = (fun(y + ea + eb) - fun(y + ea - eb) - fun(y - ea + eb) + fun(y - ea - eb)) / (4 * hh * hh)
        return H
    return (4 * D(h) - D(2 * h)) / 3


def multiplets(w, tol=1e-7):
    groups = []
    for i, x in enumerate(w):
        if groups and abs(x - w[groups[-1][-1]]) <= tol * max(1.0, abs(x)):
            groups[-1].append(i)
        else:
            groups.append([i])
    return groups


# ------------------------------------------------------------------ the false vacuum and the tuning (own procedure)
def vacuum_s(P, conv, s_guess, extra=None):
    """the stationary point of V (+ extra(y) term, with its gradient) along s at s_L = 0, d = 0: root of dV/ds."""
    def g(s):
        y = np.zeros(DIM); y[0] = s
        gr = P.grad(y, conv)
        if extra is not None:
            gr = gr + extra(y)[1]
        return gr[0]
    a, b = 0.98 * s_guess, 1.02 * s_guess
    for _ in range(20):
        if g(a) < 0 < g(b):
            break
        a *= 0.98; b *= 1.02
    return brentq(g, a, b, xtol=1e-15, rtol=1e-15, maxiter=200)


def tune_own(P, conv, s_guess, mt2_start, tol=1e-9, maxit=8):
    """own joint vacuum and tuning: s from dV/ds = 0 at s_L = d = 0, then m_t^2 -> m_t^2 - (lowest eigenvalue of the
    16 x 16 doublet block of second differences of V); repeated until the eigenvalue is below tol. (The Richardson
    second differences of V ~ 0.3 at h = 2e-3 have a round-off floor near 1e-10, so tol = 1e-9; a residual light level
    of 1e-9 m_R^2 changes lambda~ by 2e-9 / rho^2, i.e. by 0.5 % of |lambda~| at rho = 0.02.)"""
    P.mt2 = mt2_start
    s = s_guess
    hist = []
    for it in range(maxit):
        s = vacuum_s(P, conv, s)
        y = np.zeros(DIM); y[0] = s
        Hd = hess_V(lambda z: P.V(z, conv), y, range(2, DIM))
        w, U = np.linalg.eigh(Hd)
        hist.append(dict(it=it, s=s, mt2=P.mt2, w0=float(w[0])))
        if abs(w[0]) < tol:
            break
        P.mt2 -= w[0]
    y = np.zeros(DIM); y[0] = s
    g = P.grad(y, conv)
    return dict(s=s, mt2=P.mt2, w=w.tolist(), U=U, grad_max=float(np.abs(g).max()), grad_sL=float(g[1]), hist=hist,
                y_fv=y)


# ------------------------------------------------------------------ lambda~ and the valley
def lam_tilde(P, conv, y_fv, V_fv, y):
    rho = float(np.linalg.norm(y - y_fv))
    return 4 * (P.V(y, conv) - V_fv) / rho ** 4


def lam_min_from(P, conv, y_fv, V_fv, y0, rho_min=0.05, maxiter=2000):
    """minimise lambda~ from y0 with y = y_fv + (rho_min + t^2) z/|z| (BFGS, unconstrained, no penalty)."""
    z0 = y0 - y_fv
    r0 = float(np.linalg.norm(z0))
    p0 = np.r_[z0 / r0, math.sqrt(max(r0 - rho_min, 1e-8))]

    def f(p):
        z = p[:DIM]; t = p[DIM]; nz = float(np.linalg.norm(z)); u = z / nz; rho = rho_min + t * t
        v, gr = P.V_and_grad(y_fv + rho * u, conv)
        dv = v - V_fv
        F = 4 * dv / rho ** 4
        gz = (4 / rho ** 3) * (gr - u * (u @ gr)) / nz
        gt = (4 * float(gr @ u) / rho ** 4 - 16 * dv / rho ** 5) * 2 * t
        return F, np.r_[gz, gt]
    res = minimize(f, p0, jac=True, method='BFGS', options=dict(gtol=1e-11, maxiter=maxiter))
    z = res.x[:DIM]; rho = rho_min + res.x[DIM] ** 2
    y = y_fv + rho * z / np.linalg.norm(z)
    return dict(lam=float(res.fun), rho=float(rho), y=y, nit=int(res.nit), success=bool(res.success))


def valley_at(P, conv, y_fv, rho, u0, maxiter=3000):
    """min of V on the sphere |y - y_fv| = rho from the direction u0; returns (V, y)."""
    def f(z):
        nz = float(np.linalg.norm(z)); u = z / nz
        v, gr = P.V_and_grad(y_fv + rho * u, conv)
        return v, rho * (gr - u * (u @ gr)) / nz
    res = minimize(f, u0 / np.linalg.norm(u0), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=maxiter, gtol=1e-13, ftol=1e-16))
    u = res.x / np.linalg.norm(res.x)
    return float(res.fun), y_fv + rho * u


def describe(y, y_r=None):
    d = y[2:]; nd = float(np.linalg.norm(d))
    out = dict(s=float(y[0]), sL=float(y[1]), d=nd, w_Phi=float(np.sum(d[:8] ** 2)) / max(nd * nd, 1e-300),
               w_Sigma=float(np.sum(d[8:] ** 2)) / max(nd * nd, 1e-300))
    if y_r is not None:
        out['r_overlap'] = float(abs(d @ y_r[2:])) / max(nd, 1e-300)
    return out


# ------------------------------------------------------------------ the one-loop potential at any point of the 248 fields
def V_full_both(P, phi):
    """(V_H, V_F) at an arbitrary 248-component phi: V0 = c.B.val + m_t^2/2 |phi_DOUB|^2 and the one-loop CW sum with
    the scalar mass matrix c.B.hess(phi) + m_t^2 P_DOUB, C.mass2 and the Yukawa blocks; H with the check's fixed
    heavy-only projections (P.Qs, P.Qv, P.Qf), F with all states. One engine Hessian call."""
    c = P.c
    V0 = float(c @ np.array(VC.B.val(phi))) + 0.5 * P.mt2 * float(np.sum(phi[VC.DOUB] ** 2))
    Ms = np.tensordot(c, np.array(VC.B.hess(phi)), axes=1)
    Ms[np.diag_indices(N)] += P.mt2 * VC.PDN
    Ms = 0.5 * (Ms + Ms.T)
    Mv = VC.C.mass2(phi, P.gg)
    MF = [sum(cpf[k] * VC.S.M.ys[k](phi) for k in VC.S.names) for cpf in P.fam]
    out = []
    for conv in ('H', 'F'):
        if conv == 'H':
            ms = P.Qs.T @ Ms @ P.Qs; mv = P.Qv.T @ Mv @ P.Qv
            As = [Q.conj().T @ (F @ F.conj().T) @ Q for F, Q in zip(MF, P.Qf)]
        else:
            ms = Ms; mv = Mv; As = [F @ F.conj().T for F in MF]
        v = P._cw(np.linalg.eigvalsh(0.5 * (ms + ms.T)), 1.5, 1) + P._cw(np.linalg.eigvalsh(0.5 * (mv + mv.T)), 5 / 6, 3)
        for A in As:
            v += P._cw(np.linalg.eigvalsh(0.5 * (A + A.conj().T)), 1.5, -2)
        out.append(V0 + v)
    return tuple(out), Ms


def off_X_basis(phi):
    """orthonormal basis of the complement of X and of the gauge orbit at phi (as the check's T4)."""
    gold = np.array([VC.C.t[a] @ phi for a in range(VC.C.t.shape[0])]).T
    L_ = np.concatenate([VC.E, gold], axis=1)
    UL, sL, _ = np.linalg.svd(L_, full_matrices=False)
    UL = UL[:, sL > 1e-9 * sL.max()]
    w, V_ = np.linalg.eigh(np.eye(N) - UL @ UL.T)
    return V_[:, w > 0.5]


# ------------------------------------------------------------------ the thermal potential (own evaluation, F)
def VT_only(P, y, T):
    sp = P._spectra(y, 'F', False)
    v = P.V0(y) + P.V1(y, 'F', sp)
    if T > 0:
        T2 = T * T; pref = T2 * T2 / (2 * math.pi ** 2)
        v += pref * (float(np.sum(VC.JB(sp['ws'] / T2))) + 3 * float(np.sum(VC.JB(sp['wv'] / T2)))
                     - 2 * sum(float(np.sum(VC.JF(wf / T2))) for wf, _ in sp['fl']))
    return v
