"""Referee (GL-C) machinery, written independently of glc/: W1's engine (imported read-only: the model, the one-loop
quartic beta w.beta_c, the one-loop Yukawa beta) driven by the referee's own RG runner and the referee's own
Gildener-Weinberg assembly (Coleman-Weinberg A, B from the mass spectra at n_D5; MS-bar, Landau gauge: c = 3/2 for
scalars and Weyl fermions, 5/6 for vectors; n = +1 per real scalar, +3 per massive vector, -2 per Weyl fermion).
Two-loop gauge running: the general formula, coefficients recomputed by hand in the referee report (B matrix of W1's
v2l: 293.1667, 76.5, 382.5, 194.6667, 3) plus the Yukawa terms 4 y^2 (Dirac) and 7.5 f^2 (Majorana) per factor."""
import sys, math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
W1DIR = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from w1_rg import W1, special_starts                     # noqa: E402
from ps_model import fermion_C2                          # noqa: E402
from betacore import yukawa_beta_matrices               # noqa: E402

PI = math.pi; K16 = 16 * PI * PI
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
TOP = 2.435e18
BM = np.array([[293.1666666667, 76.5, 76.5], [382.5, 194.6666666667, 3.0], [382.5, 3.0, 194.6666666667]])
A1 = 2 * (128 + 8) / K16


def fam0_of(fm, pat, y3=Y3):
    return [{'f': fm * PATS[pat][i], 'y': (y3 if i == 2 else 0.0)} for i in range(3)]


class Engine:
    def __init__(self):
        self.w = W1(); self.C = self.w.C; w = self.w
        self.n5 = special_starts(w)['D5_R']
        self.H5 = np.array(w.M.B.hess(self.n5)); self.v5 = np.array(w.M.B.val(self.n5))
        self.bv = np.array([w.b['4'], w.b['L'], w.b['R']])
        self.MF = {s: w.M.ys[s](self.n5) for s in ('f', 'y')}
        self.U5 = self.C.t @ self.n5                       # (21, n): t_A n
        self.fac = self.C.factor

    # ---------------------------------------------------------------- running
    def run_up(self, fam0, g0=None, mlow=MR, loops=1):
        w = self.w; g0 = g0 or G0; nf = len(fam0)
        def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in ('f', 'y')])
        def unpack(v): return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range(nf)]
        def rhs(t, v):
            g, fam = unpack(v); gv = v[:3]
            dg = -self.bv * gv ** 3 / K16
            if loops == 2:
                y4 = 4.0 * sum(cp['y'] ** 2 for cp in fam) + 7.5 * sum(cp['f'] ** 2 for cp in fam)
                dg = dg + gv ** 3 * (BM @ (gv * gv) - y4) / K16 ** 2
            by, _ = yukawa_beta_matrices(w.M.Ya, fam, fermion_C2(w.M, g))
            return np.concatenate([dg, [by[i][s] / K16 for i in range(nf) for s in ('f', 'y')]])
        sol = solve_ivp(rhs, (math.log(mlow), math.log(TOP)), pack(g0, fam0), method='DOP853', rtol=1e-10, atol=1e-13,
                        dense_output=True)
        sol.unpack = unpack
        return sol

    def run_down(self, su, c0, t0, t1, src=None, nsave=400):
        w = self.w
        def rhs(t, c):
            g, fam = su.unpack(su.sol(t))
            b = w.beta_c(c, g, fam)
            return b if src is None else b + src(t, c)
        return solve_ivp(rhs, (t0, t1), c0, method='DOP853', rtol=1e-10, atol=1e-13, dense_output=True,
                         t_eval=np.linspace(t0, t1, nsave))

    # ---------------------------------------------------------------- GW assembly (referee's own)
    def masses(self, c, g):
        ms = np.linalg.eigvalsh(np.tensordot(c, self.H5, axes=1))          # tree scalar m^2 at unit v
        gv = np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in self.fac])
        U = self.U5 * gv[:, None]
        mv = np.linalg.eigvalsh(U @ U.T)                                   # vector m^2 at unit v
        return ms, mv

    def AB(self, c, g, fam):
        ms, mv = self.masses(c, g)
        mf = []
        for cp in fam:
            M = cp['f'] * self.MF['f'] + cp['y'] * self.MF['y']
            mf += list(np.linalg.svd(M, compute_uv=False) ** 2)
        mf = np.array(mf)
        A = 0.0; B = 0.0
        for m2, cst, mult in ((ms, 1.5, 1.0), (mv, 5 / 6, 3.0), (mf, 1.5, -2.0)):
            m2 = m2[np.abs(m2) > 1e-14]
            B += mult * np.sum(m2 ** 2); A += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        return A / (64 * PI * PI), B / (64 * PI * PI)

    def MWR(self, v, g):
        _, mv = self.masses(np.zeros(self.w.K), g)
        vals, cnt = np.unique(np.round(mv[mv > 1e-12] / mv.max(), 9), return_counts=True)
        mW2 = vals[cnt == 2][0] * mv.max()
        return v * math.sqrt(mW2)

    def method1(self, sd, su, t_floor):
        lam = np.array([sd.y[:, k] @ self.v5 for k in range(len(sd.t))])
        neg = np.where(lam <= 0)[0]
        if not len(neg):
            return None
        k = neg[0]
        ts = brentq(lambda t: sd.sol(t) @ self.v5, sd.t[k], sd.t[k - 1], xtol=1e-13) if k > 0 else sd.t[0]
        if ts < t_floor:
            return None
        c = sd.sol(ts); g, fam = su.unpack(su.sol(ts))
        A, B = self.AB(c, g, fam)
        v = math.exp(ts - A / (2 * B) - 0.25)
        return dict(tstar=ts, mustar=math.exp(ts), A=A, B=B, v=v, MWR=self.MWR(v, g), c=c, g=g, fam=fam)

    def method2(self, sd, su, t):
        c = sd.sol(t); g, fam = su.unpack(su.sol(t))
        lam = c @ self.v5; A, B = self.AB(c, g, fam)
        v = math.exp(t - (lam + A) / (2 * B) - 0.25)
        return dict(mu=math.exp(t), lam=lam, A=A, B=B, v=v, MWR=self.MWR(v, g), c=c, g=g, fam=fam)

    def limit_point(self, su, Lb, lamN=1e4, t_match=math.log(MR)):
        sd = self.run_down(su, lamN * self.w.cN, math.log(Lb), t_match)
        r = self.method1(sd, su, t_match)
        if r is not None:
            r['crossing'] = True; r['sd'] = sd
            return r
        r = self.method2(sd, su, t_match); r['crossing'] = False; r['sd'] = sd
        return r
