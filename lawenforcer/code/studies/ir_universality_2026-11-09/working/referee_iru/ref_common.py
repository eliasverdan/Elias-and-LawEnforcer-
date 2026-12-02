"""Referee's common code for Test IRU (10 Nov 2026). Independent of iru_lib / iru_partB / iru_partC.
Imports W1's model (read-only) and iru_cache.npz (library and rms scales). Nothing is written outside this folder."""
import sys, os, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
T = HERE.parents[1]
IRU = T / 'iru'
W1DIR = T.parent / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from w1_rg import W1, orbit_info, is_D5, special_starts      # noqa: E402
from fastv2 import FastV2, sphere_min_lbfgs                   # noqa: E402

K16 = 16 * math.pi**2
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
A0 = 272.0


class Ref:
    def __init__(self):
        self.w = w = W1()
        self.Gm = np.array(w.Gm); self.K = w.K; self.n = w.C.n
        self.cN = np.array(w.cN); self.PT = np.array(w.Pm).T; self.pq = np.array(w.pq)
        self.sp = special_starts(w); self.spnames = list(self.sp); self.spS = np.array(list(self.sp.values()))
        d = np.load(IRU / 'iru_cache.npz')
        self.s = d['s']; self.LibX = d['LibX']; self.LibI = d['LibI']
        # referee's own subspaces: eigen-decomposition of the parity matrix on coefficients
        # (range of the projector (1 + PT)/2, by SVD; PT^2 = 1)
        def rng_of(Pj):
            U_, s_, _ = np.linalg.svd(Pj)
            return U_[:, s_ > 1e-8 * s_[0]]
        self.QE = rng_of(0.5 * (np.eye(self.K) + self.PT))
        # E0: parity-even and pq = 0: the projector restricted to the pq = 0 coordinates (PT preserves them)
        idx0 = np.nonzero(self.pq == 0)[0]
        self.pq_block_closed = float(np.abs(self.PT[np.ix_(np.nonzero(self.pq != 0)[0], idx0)]).max())
        D0 = np.zeros((self.K, self.K)); D0[idx0, idx0] = 1.0
        self.QE0 = rng_of(0.5 * (np.eye(self.K) + self.PT) @ D0)
        self.Q = {'E0': self.QE0, 'E': self.QE, 'F': np.eye(self.K)}

    # ---- flows (referee's own right-hand sides) ----
    def beta_s(self, c):
        return 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c)

    def beta_full(self, c, g, fam):
        """16 pi^2 dc/dt, from W1's fitted tensors, written out independently of W1.beta_c."""
        w = self.w
        bt = 0.5 * (self.Gm @ c) @ c
        for (f1, f2), Tt in w.Tm.items():
            bt = bt + 1.5 * (g[f1] * g[f2])**2 * Tt
        for key, F in w.Fm.items():
            coef = 0.0
            for cp in fam:
                p = 1.0
                for s_ in key:
                    p *= cp[s_]
                coef += p
            bt = bt - coef * F
        gam = np.zeros(3)
        for i, gname in enumerate(w.groups):
            y2 = sum(w.Y2[(gname, s_)] * sum(cp[s_]**2 for cp in fam) for s_ in ('f', 'y'))
            c2 = sum(w.C2[(gname, f)] * g[f]**2 for f in ('4', 'L', 'R'))
            gam[i] = y2 - 3.0 * c2
        return bt + (w.deg @ gam) * c

    def gauge_yukawa(self, Lc, fmax=0.5, pat=(1.0, 1.0, 1.0)):
        fam0 = [{'f': fmax * pat[i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
        return self.w.run_up(MR, G0, fam0, Lc)

    def flow_full(self, c0, Lc, su, xmax=None, scalar_only=False):
        """x = ln(Lambda_c/mu). Returns the dense solution; stops if |c| > 1e9 max(1,|c0|)."""
        tL = math.log(Lc); L = tL - math.log(MR)
        if xmax is None:
            xmax = L
        w = self.w
        def rhs(x, c):
            if scalar_only:
                return -self.beta_s(c) / K16
            g, fam = w.unpack(su.sol(tL - x))
            return -self.beta_full(c, g, fam) / K16
        cap = lambda x, c: np.linalg.norm(c) - 1e9 * max(1.0, np.linalg.norm(c0))
        cap.terminal = True
        return solve_ivp(rhs, (0.0, xmax), np.array(c0, float), method='DOP853', rtol=1e-10, atol=1e-13 * np.linalg.norm(c0),
                         dense_output=True, events=cap)

    # ---- potential ----
    def norm_c(self, c):
        """rescale c to unit mean |V| on the library (values then relative, as in IRU's fmin)."""
        return c / np.abs(self.LibI @ c).mean()

    def frozen_min(self, c, rng, nrand=32, extra=None):
        """The FROZEN global minimiser of protocol s.2: W1's 11 special starts + nrand Gaussian starts,
        sphere_min_lbfgs with gtol 1e-10, ftol 1e-14. Returns the sorted list (value, x)."""
        fv = FastV2(self.w, c)
        S = [self.spS, rng.normal(size=(nrand, self.n))]
        if extra is not None and len(extra):
            S.append(np.atleast_2d(extra))
        return sphere_min_lbfgs(fv, np.vstack(S), gtol=1e-10, ftol=1e-14)

    def label(self, x):
        info = orbit_info(self.w, x)
        if is_D5(info):
            lab = 'D5'
        elif info['normR'] < 1e-5 * info['normP'] and info['normL'] < 1e-5 * info['normP']:
            lab = 'PHI'
        else:
            lab = 'OTHER'
        nmax = max(info['normR'], info['normL'], info['normP'])
        zR = info['normR'] <= 1e-5 * nmax; zL = info['normL'] <= 1e-5 * nmax
        sig = 'R%s_L%s_P%d_s%d' % ('0z' if zR else str(info['rankR']), '0z' if zL else str(info['rankL']),
                                   int(info['normP'] > 1e-5 * nmax), info['stab'])
        return lab, sig, info

    # ---- referee's own search for a negative direction: batched Riemannian descent with early stop ----
    def neg_search(self, c, starts, iters=400, stop=-1e-6, tol=1e-9, nlb=8):
        """c must be normalised (norm_c). Returns (best value, best x, all final values).
        Stops as soon as some V < stop."""
        fv = FastV2(self.w, c)
        X = starts / np.linalg.norm(starts, axis=1, keepdims=True)
        eta = np.full(len(X), 0.05)
        f, g = fv.val_grad(X)
        for it in range(iters):
            j = int(np.argmin(f))
            if stop is not None and f[j] < stop:
                break
            rg = g - np.sum(g * X, axis=1, keepdims=True) * X
            Y = X - eta[:, None] * rg
            Y /= np.linalg.norm(Y, axis=1, keepdims=True)
            fy, gy = fv.val_grad(Y)
            ok = fy <= f
            X[ok] = Y[ok]; f[ok] = fy[ok]; g[ok] = gy[ok]
            eta[ok] = np.minimum(eta[ok] * 1.3, 2.0); eta[~ok] *= 0.5
            if it % 50 == 49 and np.max(np.linalg.norm(rg, axis=1)) < tol:
                break
        j = int(np.argmin(f))
        if stop is not None and f[j] >= stop and nlb > 0:
            # added 10 Nov 10:05 after (E0, 1.0) #21: plain descent can stall in a narrow valley. L-BFGS from the
            # nlb lowest end points, stopping at the first value below `stop`.
            class _Neg(Exception):
                pass
            best = [float(f[j]), X[j].copy()]
            def obj(p):
                r = np.sqrt(p @ p); q = p / r
                v, gr = fv.val_grad(q[None, :]); v = v[0]; gr = gr[0]
                if v < best[0]:
                    best[0] = float(v); best[1] = q.copy()
                if v < stop:
                    raise _Neg
                gp = (gr - (gr @ q) * q) / r
                return v + (r * r - 1)**2, gp + 4 * (r * r - 1) * p
            for i in np.argsort(f)[:nlb]:
                try:
                    minimize(obj, X[i], jac=True, method='L-BFGS-B', options=dict(maxiter=4000, gtol=1e-9, ftol=1e-13))
                except _Neg:
                    break
            return best[0], best[1], f
        return float(f[j]), X[j].copy(), f

    def polish(self, c, x, gtol=1e-10, ftol=1e-14):
        fv = FastV2(self.w, c)
        return sphere_min_lbfgs(fv, np.atleast_2d(x), gtol=gtol, ftol=ftol)[0]

    def lib_starts(self, c, k=24):
        v = self.LibI @ c
        return self.LibX[np.argsort(v)[:k]]


def verdict_starts(W, isig):
    d = json.load(open(IRU / f'starts_{W}_{isig}.json'))
    return [np.array(s['c0']) for s in d['starts']], d


def partC_rows():
    rows = []
    for k in range(3):
        rows += [json.loads(l) for l in open(IRU / f'partC_w{k}.jsonl', encoding='utf-8') if l.strip()]
    return rows
