"""Test TS-N2 engine: one-loop running, Gildener-Weinberg search and vacuum analysis for the minimal left-right model
(lr_model.py) on the record's one-loop functional (betacore.py, copied unchanged). numpy only (scipy is not installed
in this runtime; RK4 and the minimisers are written here).

Conventions. t = ln(mu / m_R). State y = [g3, g, gB, ht, yn, f1, f2, f3] + c (27 quartics, lr_model.NAMES), gL = gR = g.
Unit sphere: |x| = 1 in the 20 canonical real coordinates, i.e. tr Phi^dag Phi + tr D_L^dag D_L + tr D_R^dag D_R = 1/2.
lambda(n) = V_4(n) = c . I(n); along a ray V = lambda phi^4. TS-N1's points have tr(...) = 1, i.e. |x|^2 = 2, so
tr M_V^4 here = (1/4) x TS-N1's value.
"""
import itertools
import math

import numpy as np

import lr_model as lr
from betacore import yukawa_beta_matrices

PI = math.pi
K16 = 16 * PI * PI
K64 = 64 * PI * PI
MT = 172.57
SM_IN = dict(g1=0.46273, g2=0.64764, g3=1.16516, yt=0.93286)      # record inputs at M_t (protocol s.2)
YN = ('ht', 'yn', 'f')
N = 20


def rk4_step(f, t, y, h):
    k1 = f(t, y); k2 = f(t + h / 2, y + h / 2 * k1); k3 = f(t + h / 2, y + h / 2 * k2); k4 = f(t + h, y + h * k3)
    return y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def sm_inputs(mR, nstep=4000):
    """one-loop SM running from M_t: g2, g', gB (1/gB^2 = 1/g'^2 - 1/g2^2), g3, y_t at mu = mR."""
    T = math.log(mR / MT)
    a1 = lambda t: 4 * PI / SM_IN['g1'] ** 2 - (41 / 10) / (2 * PI) * t
    a2 = lambda t: 4 * PI / SM_IN['g2'] ** 2 - (-19 / 6) / (2 * PI) * t
    a3 = lambda t: 4 * PI / SM_IN['g3'] ** 2 - (-7.0) / (2 * PI) * t
    def rhs(t, y):
        g1s = 4 * PI / a1(t); g2s = 4 * PI / a2(t); g3s = 4 * PI / a3(t)
        return y * (4.5 * y * y - 8 * g3s - 9 / 4 * g2s - 17 / 12 * (3 / 5) * g1s) / K16
    y = np.array(SM_IN['yt']); h = T / nstep
    for i in range(nstep):
        y = rk4_step(rhs, i * h, y, h)
    aY = (5 / 3) * a1(T); aB = aY - a2(T)
    return dict(g=math.sqrt(4 * PI / a2(T)), gp=math.sqrt(4 * PI / aY), gB=math.sqrt(4 * PI / aB),
                g3=math.sqrt(4 * PI / a3(T)), yt=float(y))


class Engine:
    def __init__(self, verbose=False, seed=11):
        self.M = lr.build(verbose=verbose, seed=seed)
        self.B = self.M.B; self.K = self.B.K
        self.T = self.B.T; self.T2 = self.B.T2
        self.gens = self.M.t
        self.b = lr.gauge_b(self.M)
        self.named = lr.named_points()
        self.nR = self.named['NEUTRAL_R']; self.vR = self.B.val(self.nR)
        self.named_vals = {k: self.B.val(v) for k, v in self.named.items()}
        rng = np.random.default_rng(3)
        pts = [rng.normal(size=N) for _ in range(2 * self.K + 10)]
        V = np.array([self.B.val(p) for p in pts])
        cN, *_ = np.linalg.lstsq(V, np.array([(p @ p) ** 2 / 4.0 for p in pts]), rcond=None)
        self.cN = cN
        self.cN_res = np.linalg.norm(V @ cN - np.array([(p @ p) ** 2 / 4.0 for p in pts]))
        # fast quartic beta arrays
        self.Gm = self.M.Gm; self.Gm2 = self.Gm.reshape(self.K, self.K * self.K)
        self.Tkeys = list(self.M.Tm); self.Tmat = np.array([self.M.Tm[k] for k in self.Tkeys])
        self.Fkeys = list(self.M.Fm); self.Fmat = np.array([self.M.Fm[k] for k in self.Fkeys])
        self.Fidx = np.array([[YN.index(s) for s in k] for k in self.Fkeys])
        self.Y2 = np.array([[self.M.Y2[(g, s)] for s in YN] for g in lr.GROUPS])              # (3 groups, 3 structs)
        self.C2 = np.array([[self.M.C2[(g, f)] for f in ('L', 'R', 'B')] for g in lr.GROUPS])
        self.deg = self.B.deg
        self._fit_yukawa()
        self.YT = lr.YT

    # ---------------- Yukawa betas as an exact cubic polynomial (fitted to betacore.yukawa_beta_matrices) --------
    def yuk_direct(self, yv, g):
        """yv = (ht, yn, f1, f2, f3); g dict '3','L','R','B' -> coupling. Returns 16 pi^2 beta (5,) and residual."""
        fams = [{'ht': 0.0, 'yn': 0.0, 'f': yv[2]}, {'ht': 0.0, 'yn': 0.0, 'f': yv[3]}, {'ht': yv[0], 'yn': yv[1], 'f': yv[4]}]
        C2F = lr.fermion_C2(self.M, g)
        by, res = yukawa_beta_matrices(self.M.Ya, fams, C2F)
        leak = max(abs(by[0]['ht']), abs(by[0]['yn']), abs(by[1]['ht']), abs(by[1]['yn']))
        return np.array([by[2]['ht'], by[2]['yn'], by[0]['f'], by[1]['f'], by[2]['f']]), max(res, leak)

    def _fit_yukawa(self):
        rng = np.random.default_rng(7)
        self.monos = list(itertools.combinations_with_replacement(range(5), 3))
        g0 = {'3': 0.0, 'L': 0.0, 'R': 0.0, 'B': 0.0}
        X = []; Yv = []; worst = 0.0
        for _ in range(70):
            yv = rng.uniform(-1, 1, size=5)
            b, r = self.yuk_direct(yv, g0); worst = max(worst, r)
            X.append([yv[i] * yv[j] * yv[k] for i, j, k in self.monos]); Yv.append(b)
        X = np.array(X); Yv = np.array(Yv)
        coef, *_ = np.linalg.lstsq(X, Yv, rcond=None)
        self.ycoef = coef.T                                                         # (5, 35)
        self.yuk_fit_res = np.linalg.norm(X @ coef - Yv) / np.linalg.norm(Yv)
        self.yuk_proj_res = worst
        # gauge part: beta_o contains -k[o, f] g_f^2 y_o
        self.ygauge = np.zeros((5, 4))
        for o in range(5):
            yv = np.zeros(5); yv[o] = 1.0
            b0, _ = self.yuk_direct(yv, g0)
            for fi, f in enumerate(('3', 'L', 'R', 'B')):
                g = dict(g0); g[f] = 1.0
                b1, _ = self.yuk_direct(yv, g)
                self.ygauge[o, fi] = -(b1[o] - b0[o])

    def yuk_beta(self, yv, g3, gL, gR, gB):
        mono = np.array([yv[i] * yv[j] * yv[k] for i, j, k in self.monos])
        return self.ycoef @ mono - (self.ygauge @ np.array([g3 * g3, gL * gL, gR * gR, gB * gB])) * yv

    # ---------------- quartic beta (16 pi^2 dc/dt), same constants as Model.beta_c ----------------
    def beta_c(self, c, gL, gR, gB, yv):
        g2 = {'L': gL * gL, 'R': gR * gR, 'B': gB * gB}
        bt = 0.5 * (self.Gm2 @ np.outer(c, c).reshape(-1))
        w = np.array([1.5 * g2[a] * g2[b] for a, b in self.Tkeys])
        bt += w @ self.Tmat
        Yc = np.array([[0.0, 0.0, yv[2]], [0.0, 0.0, yv[3]], [yv[0], yv[1], yv[4]]])     # (family, structure)
        y4 = np.prod(Yc[:, self.Fidx], axis=2).sum(axis=0)                               # (nkeys,)
        bt -= y4 @ self.Fmat
        ysum2 = (Yc ** 2).sum(axis=0)
        gam = self.Y2 @ ysum2 - 3.0 * (self.C2 @ np.array([g2['L'], g2['R'], g2['B']]))
        bt += (self.deg @ gam) * c
        return bt

    def beta_c_model(self, c, gL, gR, gB, yv):
        """the same through betacore.Model.beta_c (for the cross-check)."""
        fam = [{'ht': 0.0, 'yn': 0.0, 'f': yv[2]}, {'ht': 0.0, 'yn': 0.0, 'f': yv[3]}, {'ht': yv[0], 'yn': yv[1], 'f': yv[4]}]
        ysum4 = {k: sum(np.prod([cp[s] for s in k]) for cp in fam) for k in self.M.Fm}
        ysum2 = {s: sum(cp[s] ** 2 for cp in fam) for s in YN}
        return self.M.beta_c(c, {'L': gL, 'R': gR, 'B': gB}, ysum4, ysum2)

    # ---------------- full right-hand side ----------------
    def rhs(self, t, y):
        g3, g, gB = y[0], y[1], y[2]; yv = y[3:8]
        out = np.empty_like(y)
        out[0] = -self.b['3'] * g3 ** 3; out[1] = -self.b['L'] * g ** 3; out[2] = -self.b['B'] * gB ** 3
        out[3:8] = self.yuk_beta(yv, g3, g, g, gB)
        if len(y) > 8:
            out[8:] = self.beta_c(y[8:], g, g, gB, yv)
        return out / K16

    def run_gy(self, y0, L, h=0.02):
        """gauge + Yukawa from t = 0 to t = L (L may be negative)."""
        n = max(1, int(math.ceil(abs(L) / h))); hh = L / n
        y = np.array(y0, float)
        for i in range(n):
            y = rk4_step(self.rhs, i * hh, y, hh)
            if not np.all(np.isfinite(y)) or np.abs(y).max() > 20:
                return None
        return y

    # ---------------- potential on the sphere ----------------
    def C2d(self, c):
        return np.tensordot(c, self.T2, 1)

    def val_grad(self, C2d, X):
        W = (X[:, :, None] * X[:, None, :]).reshape(len(X), -1)
        A = W @ C2d
        V = np.sum(A * W, axis=1)
        G = 4.0 * np.einsum('iab,ib->ia', A.reshape(len(X), N, N), X)
        return V, G

    def polish(self, C2d, x, iters=60):
        x = x / np.linalg.norm(x)
        for _ in range(iters):
            Cxx = (C2d @ np.outer(x, x).reshape(-1)).reshape(N, N)
            g = 4.0 * Cxx @ x; V = g @ x / 4.0
            gt = g - (g @ x) * x
            if np.linalg.norm(gt) < 1e-15:
                break
            P = np.eye(N) - np.outer(x, x)
            Hp = P @ (12.0 * Cxx - (g @ x) * np.eye(N)) @ P
            ev, U = np.linalg.eigh(Hp)
            scale = max(np.abs(ev).max(), 1e-12)
            d = -U @ ((U.T @ gt) / np.maximum(np.abs(ev), 1e-7 * scale))
            d = d - (d @ x) * x
            s = 1.0; ok = False
            while s > 1e-10:
                y = x + s * d; y /= np.linalg.norm(y)
                Vy = (C2d @ np.outer(y, y).reshape(-1)) @ np.outer(y, y).reshape(-1)
                if Vy < V - 1e-18:
                    x = y; ok = True; break
                s *= 0.5
            if not ok:
                break
        w = np.outer(x, x).reshape(-1)
        return x, float((C2d @ w) @ w)

    def multistart(self, c, nrand=64, seed=0, iters=250, npolish=6):
        """global minimum of V_4 on the unit sphere: named + random starts, batched descent, Newton polish."""
        C2d = self.C2d(c)
        rng = np.random.default_rng(seed)
        X = np.concatenate([np.array(list(self.named.values())), rng.normal(size=(nrand, N))], axis=0)
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        scale = max(np.abs(c).max(), 1e-12)
        eta = np.full(len(X), 0.05 / scale)
        f, g = self.val_grad(C2d, X)
        for it in range(iters):
            rg = g - np.sum(g * X, axis=1, keepdims=True) * X
            Y = X - eta[:, None] * rg
            Y /= np.linalg.norm(Y, axis=1, keepdims=True)
            fy, gy = self.val_grad(C2d, Y)
            ok = fy <= f
            Y[np.abs(Y) < 1e-40] = 0.0                       # no subnormal products (they slow the matmul 100x)
            X[ok] = Y[ok]; f[ok] = fy[ok]; g[ok] = gy[ok]
            eta[ok] = np.minimum(eta[ok] * 1.3, 2.0 / scale); eta[~ok] *= 0.5
        order = np.argsort(f)
        out = []
        for i in order[:npolish]:
            out.append(self.polish(C2d, X[i]))
        out.sort(key=lambda z: z[1])
        return out[0][0], out[0][1], np.sort(f)

    def describe(self, x, g, gB):
        x = x / np.linalg.norm(x)
        P, L, R = lr.fields(x)
        nP = float(x[lr.SL['P']] @ x[lr.SL['P']]); nL = float(x[lr.SL['L']] @ x[lr.SL['L']]); nR = float(x[lr.SL['R']] @ x[lr.SL['R']])
        D = R if nR >= nL else L
        nd = np.vdot(D, D).real
        inv = float(abs(np.trace(D @ D)) / nd) if nd > 1e-14 else float('nan')
        ev = self.vec_masses(x, g, g, gB)
        unbroken = int(np.sum(ev < 1e-9 * max(ev.max(), 1e-30)))
        neutral = (nP < 1e-6) and (min(nL, nR) < 1e-6) and (inv < 1e-5)
        return dict(nPhi=nP, nL=nL, nR=nR, inv=inv, unbroken=unbroken, neutral=bool(neutral),
                    which=('R' if nR >= nL else 'L'))

    # ---------------- spectra ----------------
    def vec_masses(self, x, gL, gR, gB):
        gv = np.array([gL] * 3 + [gR] * 3 + [gB])
        U = (self.gens @ x) * gv[:, None]
        return np.linalg.eigvalsh(U @ U.T)

    def ferm_masses(self, x, yv):
        """squared singular values of the Weyl mass matrices, all three families."""
        Mf = np.tensordot(x, self.YT['f'], 1)
        M3 = yv[0] * np.tensordot(x, self.YT['ht'], 1) + yv[1] * np.tensordot(x, self.YT['yn'], 1) + yv[4] * Mf
        out = [np.linalg.svd(M3, compute_uv=False) ** 2]
        for f in (yv[2], yv[3]):
            if f != 0.0:
                out.append(np.linalg.svd(f * Mf[12:16, 12:16], compute_uv=False) ** 2)
        return np.concatenate(out)

    def spectra(self, C2d, x, g, gB, yv):
        Hs = 12.0 * (C2d @ np.outer(x, x).reshape(-1)).reshape(N, N)
        return np.linalg.eigvalsh(Hs), self.vec_masses(x, g, g, gB), self.ferm_masses(x, yv)

    def AB(self, C2d, x, g, gB, yv, parts=False):
        """V_1(phi x)/phi^4 = A + 2 B ln(phi/mu), |x| = 1; MS-bar constants 3/2 (scalars, fermions), 5/6 (vectors)."""
        A = 0.0; Bp = []
        for m2, n, cst in zip(self.spectra(C2d, x, g, gB, yv), (1.0, 3.0, -2.0), (1.5, 5 / 6, 1.5)):
            m2 = m2[np.abs(m2) > 1e-14]
            Bp.append(n * np.sum(m2 ** 2) / K64)
            A += n * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) / K64
        if parts:
            return A, sum(Bp), Bp
        return A, sum(Bp)

    def V1(self, C2d, x, g, gB, yv):
        """one-loop potential at field x (any norm), mu = 1."""
        tot = 0.0
        for m2, n, cst in zip(self.spectra(C2d, x, g, gB, yv), (1.0, 3.0, -2.0), (1.5, 5 / 6, 1.5)):
            m2 = m2[np.abs(m2) > 1e-300]
            tot += n * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        return tot / K64

    def hessian_V1(self, C2d, x0, g, gB, yv, h, Q=None):
        """finite-difference Hessian and gradient of V_1 at x0, taken along the orthonormal directions Q[:, i]
        (default: the coordinate axes) and returned in the coordinate basis."""
        Q = np.eye(N) if Q is None else Q
        f0 = self.V1(C2d, x0, g, gB, yv)
        H = np.zeros((N, N)); E = Q.T * h
        fp = [self.V1(C2d, x0 + E[i], g, gB, yv) for i in range(N)]
        fm = [self.V1(C2d, x0 - E[i], g, gB, yv) for i in range(N)]
        grad = np.array([(fp[i] - fm[i]) / (2 * h) for i in range(N)])
        for i in range(N):
            H[i, i] = (fp[i] - 2 * f0 + fm[i]) / h ** 2
            for j in range(i + 1, N):
                fpp = self.V1(C2d, x0 + E[i] + E[j], g, gB, yv); fmm = self.V1(C2d, x0 - E[i] - E[j], g, gB, yv)
                H[i, j] = H[j, i] = (fpp - fp[i] - fp[j] + 2 * f0 - fm[i] - fm[j] + fmm) / (2 * h ** 2)
        return Q @ H @ Q.T, Q @ grad

    # ---------------- columns of Phi ----------------
    def nu_column(self, x):
        """the column a of Phi[al, a] that couples (through the 'yn' structure) to the L^c state made massive by the
        Majorana structure at the direction x; computed from the Yukawa tensors."""
        Mf = np.tensordot(x, self.YT['f'], 1)[14:16, 14:16]
        u, s, vh = np.linalg.svd(Mf)
        heavy = vh[0].conj()                                # L^c combination with the Majorana mass
        w = []
        for a in range(2):
            tot = 0.0
            for al in range(2):
                k = 2 * al + a
                for kk in (k, 4 + k):
                    tot += np.linalg.norm(self.YT['yn'][kk][12:14, 14:16] @ heavy) ** 2
            w.append(tot)
        return int(np.argmax(w)), w, s

    @staticmethod
    def column_coords(a):
        return [2 * al + a for al in range(2)] + [4 + 2 * al + a for al in range(2)]
