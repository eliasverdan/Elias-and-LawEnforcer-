"""Test IRU common code (protocol working/IRU_PROTOCOL.txt, frozen prefix sha256 a11c38e1...fc14).
W1's engine is imported read-only from N/gauge_loop_so77_2026-11-05/w1/."""
import sys, pathlib, hashlib, math
import numpy as np
from scipy.linalg import null_space, orth

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'IRU_PROTOCOL.txt'
FROZEN = 'a11c38e1e4a2816a9d3a606802b06b6bf621efe212b57eadcae0a9e57d78fc14'
MARK = b'----- marker: everything above this line is frozen -----'
_b = PROTO.read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK) + len(MARK)]).hexdigest() == FROZEN, 'protocol prefix changed'

W1DIR = HERE.parents[1] / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from w1_rg import W1, orbit_info, is_D5, special_starts          # noqa: E402
from fastv2 import FastV2, sphere_min_lbfgs                       # noqa: E402

A0 = 272.0
CACHE = HERE / 'iru_cache.npz'


class IRU:
    def __init__(self, need_cache=True):
        self.w = W1(); w = self.w
        self.C = w.C; self.n = w.C.n; self.K = w.K
        self.Gm = w.Gm; self.cN = np.array(w.cN); self.PT = np.array(w.Pm).T; self.pq = np.array(w.pq)
        assert abs(self.n - 128) == 0 and self.K == 37
        self.sp = special_starts(w); self.spS = np.array(list(self.sp.values()))
        if need_cache:
            d = np.load(CACHE)
            self.s = d['s']; self.LibX = d['LibX']; self.LibI = d['LibI']
            self.S = self.s; self.Sinv = 1.0 / self.s
        # subspaces (Euclidean in c)
        I = np.eye(self.K)
        QE = null_space(self.PT - I, rcond=1e-9)
        A = np.vstack([self.PT - I, np.diag((self.pq != 0).astype(float))])
        QE0 = null_space(A, rcond=1e-9)
        self.Q = {'E0': QE0, 'E': QE, 'F': I}
        rng = np.random.default_rng(5)
        for name, Q in self.Q.items():
            x = rng.normal(size=Q.shape[1]); c = Q @ x; b = self.beta(c)
            res = np.linalg.norm(b - Q @ (Q.T @ b)) / np.linalg.norm(b)
            assert res < 1e-9, (name, res)
            assert np.linalg.norm(self.PT @ c - c) < 1e-9 * np.linalg.norm(c) or name == 'F'
        for name in ('E0', 'E'):
            Q = self.Q[name]
            assert np.linalg.norm(self.cN - Q @ (Q.T @ self.cN)) < 1e-9 * np.linalg.norm(self.cN), name

    # ---- flow ----
    def beta(self, c):
        return 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c)

    def ang_rhs(self, tau, ch):
        b = self.beta(ch)
        return -(b - (ch @ b) * ch) / A0

    # ---- scaled coordinates ----
    def ang_y(self, c1, c2):
        y1 = self.S * c1; y2 = self.S * c2
        cs = (y1 @ y2) / (np.linalg.norm(y1) * np.linalg.norm(y2))
        return math.acos(max(-1.0, min(1.0, cs)))

    def Qy(self, name):
        """orthonormal basis (Euclidean in y) of S W."""
        return orth(self.S[:, None] * self.Q[name])

    # ---- minimisation ----
    def gmin(self, c, nrand, rng, extra=None, gtol=1e-10, ftol=1e-14):
        fv = FastV2(self.w, c)
        S = [self.spS, rng.normal(size=(nrand, self.n))]
        if extra is not None and len(extra):
            S.append(np.atleast_2d(extra))
        return sphere_min_lbfgs(fv, np.vstack(S), gtol=gtol, ftol=ftol)

    def lmin(self, c, starts, gtol=1e-10, ftol=1e-14):
        fv = FastV2(self.w, c)
        return sphere_min_lbfgs(fv, np.atleast_2d(starts), gtol=gtol, ftol=ftol)

    def lib_lowest(self, c, k=24, extra=None):
        v = self.LibI @ c
        idx = np.argsort(v)[:k]
        X = self.LibX[idx]
        if extra is not None and len(extra):
            X = np.vstack([X, np.atleast_2d(extra)])
        return float(v[idx[0]]), X

    def rmin(self, c, extra=None):
        """refined minimum: local L-BFGS from the 24 lowest library directions (+ extra)."""
        _, X = self.lib_lowest(c, 24, extra)
        pol = self.lmin(c, X)
        return pol[0]

    # ---- labels ----
    def label(self, x):
        info = orbit_info(self.w, x)
        if is_D5(info):
            lab = 'D5'
        elif info['normR'] < 1e-5 * info['normP'] and info['normL'] < 1e-5 * info['normP']:
            lab = 'PHI'
        else:
            lab = 'OTHER'
        nmax = max(info['normR'], info['normL'], info['normP'])
        sig = 'R%d%s_L%d%s_P%d_s%d' % (info['rankR'], '' if info['normR'] > 1e-5 * nmax else 'z',
                                       info['rankL'], '' if info['normL'] > 1e-5 * nmax else 'z',
                                       int(info['normP'] > 1e-5 * nmax), info['stab'])
        info = {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in info.items()}
        return lab, sig, info


# ---------------- deviation D1 (performance): fast sign-of-minimum search ----------------
from scipy.optimize import minimize as _minimize


class _Neg(Exception):
    pass


def _lbfgs_one(fv, x0, gtol, ftol, stop_below):
    best = [np.inf, None]

    def obj(p):
        r = np.sqrt(p @ p); q = p / r
        v, gr = fv.val_grad(q[None, :]); v = v[0]; gr = gr[0]
        if v < best[0]:
            best[0] = float(v); best[1] = q.copy()
        if stop_below is not None and v < stop_below:
            raise _Neg
        gp = (gr - (gr @ q) * q) / r
        return v + (r * r - 1)**2, gp + 4 * (r * r - 1) * p
    try:
        _minimize(obj, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=gtol, ftol=ftol))
    except _Neg:
        pass
    return best[0], best[1]


def fmin(u, c, starts, gtol=1e-7, ftol=1e-11, stop_below=None):
    """minimum of V_c on the unit sphere from the given starts; c is rescaled to unit mean |V| on the library, so
    values and thresholds are relative. With stop_below, returns at the first value below it."""
    c = c / np.abs(u.LibI @ c).mean()
    fv = FastV2(u.w, c); out = []
    for s in np.atleast_2d(starts):
        v, x = _lbfgs_one(fv, s, gtol, ftol, stop_below)
        out.append((v, x))
        if stop_below is not None and v < stop_below:
            break
    out.sort(key=lambda z: z[0])
    return out
