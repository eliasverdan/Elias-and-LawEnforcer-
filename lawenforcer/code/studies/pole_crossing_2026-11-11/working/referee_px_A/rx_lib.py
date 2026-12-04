"""Referee A (Test PX draft): own block models and crossing rules. No record code is imported.

Model: K blocks of n_a real scalars, V = (1/4) sum_ab Lam_ab rho_a rho_b + (1/4) sum_a g_a sum_{i in a} phi_i^4,
rho_a = phi_a . phi_a. One-loop flow (derived from 16 pi^2 dV/dt = 1/2 tr V''^2 + sum_a gam_a phi_a.grad_a V + source):
  16pi^2 dLam_cd/dt = 2 sum_a n_a Lam_ac Lam_ad + 4 (Lam_cc + Lam_dd) Lam_cd + 8 Lam_cd^2
                      + 6 (g_c + g_d) Lam_cd + 2 (gam_c + gam_d) Lam_cd + S_cd
  16pi^2 dg_a/dt    = 18 g_a^2 + 24 g_a Lam_aa + 4 gam_a g_a + Sg_a
(checked against a brute-force Hessian in rx_selftest.py). The 'large-n' variant keeps only 2 Lam N Lam + S
(a matrix Riccati equation, meromorphic in t).
State vector c = [Lam_ab, a <= b (row-major upper triangle)] + [g_a for a in cubic blocks].
All right-hand sides accept complex c, so the same code runs on arcs in the complex t plane.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp

K16 = 16 * math.pi ** 2


class BlockModel:
    def __init__(self, n, S, gam=None, cubic=(), Sg=None, largen=False, scal=1.0):
        self.n = np.array(n, float); self.K = len(n)
        self.S = np.array(S, float)
        self.gam = np.zeros(self.K) if gam is None else np.array(gam, float)
        self.cubic = list(cubic)                       # indices of blocks carrying a cubic-anisotropy coupling
        self.Sg = np.zeros(len(self.cubic)) if Sg is None else np.array(Sg, float)
        self.largen = largen
        self.iu = np.triu_indices(self.K)
        self.nL = len(self.iu[0]); self.dim = self.nL + len(self.cubic)
        self.scal = scal                               # multiplies the linear (gam) and source terms (for tests)

    # ---- packing ----
    def unpack(self, c):
        Lam = np.zeros((self.K, self.K), dtype=c.dtype)
        Lam[self.iu] = c[:self.nL]
        Lam = Lam + Lam.T - np.diag(np.diag(Lam))
        g = np.zeros(self.K, dtype=c.dtype)
        for k, a in enumerate(self.cubic):
            g[a] = c[self.nL + k]
        return Lam, g

    def pack(self, Lam, g):
        return np.concatenate([Lam[self.iu], np.array([g[a] for a in self.cubic], dtype=Lam.dtype)])

    # ---- beta ----
    def rhs(self, t, c):
        Lam, g = self.unpack(np.asarray(c))
        N = self.n
        if self.largen:
            dL = 2 * (Lam * N[None, :]) @ Lam + self.scal * self.S
            dg = np.zeros(self.K, dtype=Lam.dtype)
        else:
            d = np.diag(Lam)
            dL = (2 * (Lam * N[None, :]) @ Lam + 4 * (d[:, None] + d[None, :]) * Lam + 8 * Lam * Lam
                  + 6 * (g[:, None] + g[None, :]) * Lam
                  + self.scal * 2 * (self.gam[:, None] + self.gam[None, :]) * Lam + self.scal * self.S)
            dg = 18 * g * g + 24 * g * d + self.scal * 4 * self.gam * g
            for k, a in enumerate(self.cubic):
                dg[a] = dg[a] + self.scal * self.Sg[k]
        return self.pack(dL, dg) / K16

    # ---- the potential on the unit sphere: exact minimum for the block model ----
    def eff(self, c):
        """Lam' = Lam + diag(g^-): the lowest quartic form on each block's own best direction (real c)."""
        Lam, g = self.unpack(np.asarray(c, float))
        gm = np.where(g < 0, g, g / self.n)            # axis if g < 0, diagonal if g > 0
        return Lam + np.diag(gm)

    def minV(self, c):
        """4 x min of V on the unit sphere and the support (blocks) of the minimiser. Exact: minimise x^T Lam' x on
        the simplex (x_a = rho_a >= 0, sum = 1) by enumerating faces."""
        Lp = self.eff(c); K = self.K
        best = (np.inf, None, None)
        for mask in range(1, 2 ** K):
            idx = [a for a in range(K) if mask >> a & 1]
            A = Lp[np.ix_(idx, idx)]
            if len(idx) == 1:
                val = A[0, 0]; x = np.array([1.0])
            else:
                try:
                    y = np.linalg.solve(A, np.ones(len(idx)))
                except np.linalg.LinAlgError:
                    continue
                if abs(y.sum()) < 1e-300:
                    continue
                x = y / y.sum()
                if np.any(x <= 0):
                    continue
                val = x @ A @ x
            if val < best[0]:
                best = (float(val), tuple(idx), x)
        return best

    def nu(self, c):
        return -self.minV(c)[0]

    def singlet(self, c):
        """coefficient lam_s of the O(n_tot)-singlet part (lam_s/4)(phi.phi)^2 of V (sphere average)."""
        Lam, g = self.unpack(np.asarray(c))
        n = self.n; nt = n.sum()
        tot = 0.0
        for a in range(self.K):
            for b in range(self.K):
                tot = tot + Lam[a, b] * n[a] * (n[b] + (2 if a == b else 0))
            tot = tot + 3 * g[a] * n[a]
        return tot / (nt * (nt + 2))

    def cN(self):
        Lam = np.ones((self.K, self.K)); g = np.zeros(self.K)
        return self.pack(Lam, g)


# -------------------------------------------------------------------------------------------------- flows
def flow(model, c0, t0, t1, rtol=1e-11, atol=1e-14, events=None, dense=True, method='DOP853'):
    return solve_ivp(model.rhs, (t0, t1), c0, method=method, rtol=rtol, atol=atol, events=events, dense_output=dense)


def entry(model, c0, t0, lam_x, tmin=-200.0, rtol=1e-11):
    """draft s.4.3: t_in = first t going down with nu = lam_x; s = 1/nu; t_p = t_in - s/s'; R = t_in - t_p."""
    def ev(t, c):
        return model.nu(np.real(c)) - lam_x
    ev.terminal = True; ev.direction = 1
    sol = flow(model, np.asarray(c0, float), t0, tmin, events=ev, rtol=rtol)
    if not len(sol.t_events[0]):
        return None
    t_in = float(sol.t_events[0][0]); c_in = sol.y_events[0][0].copy()
    # s' from the right-hand side: nu = -x^T Lam' x at the (locally fixed) minimiser
    val, idx, x = model.minV(c_in)
    dc = model.rhs(t_in, c_in)
    h = 1e-6
    # directional derivative of nu along dc (support fixed)
    nu0 = model.nu(c_in); nu1 = model.nu(c_in + h * dc); nu2 = model.nu(c_in - h * dc)
    dnu = (nu1 - nu2) / (2 * h)
    s = 1 / nu0; ds = -dnu / nu0 ** 2
    t_p = t_in - s / ds
    return dict(t_in=t_in, c_in=c_in, t_p=t_p, R=t_in - t_p, sol=sol, support=idx)


def arc(model, c_in, t_p, R, sign=+1, rtol=1e-12, atol=1e-15, th0=0.0, th1=math.pi):
    """integrate dc/dtheta = i R e^{i theta} beta(c) along t = t_p + R e^{i sign theta}, theta: th0 -> th1."""
    def rhs(th, c):
        z = R * np.exp(1j * sign * th)
        return (1j * sign * z) * model.rhs(t_p + z, c)
    sol = solve_ivp(rhs, (th0, th1), np.asarray(c_in, complex), method='DOP853', rtol=rtol, atol=atol,
                    dense_output=True)
    return sol.y[:, -1], sol


def cross_arc(model, ent, rtol=1e-12):
    cp, _ = arc(model, ent['c_in'], ent['t_p'], ent['R'], +1, rtol=rtol)
    cm, _ = arc(model, ent['c_in'], ent['t_p'], ent['R'], -1, rtol=rtol)
    t_out = ent['t_p'] - ent['R']
    conj_err = float(np.max(np.abs(cp - np.conj(cm))) / max(np.max(np.abs(cp)), 1e-300))
    chi = float(np.linalg.norm(cp.imag) / np.linalg.norm(cp.real))
    return dict(t_out=t_out, c_plus=cp, c_minus=cm, c_out=0.5 * (cp + cm).real, conj_err=conj_err, chi=chi)


def cross_xblock(model, ent):
    """draft s.4.7: the eigenvalue of Lam of largest magnitude changes sign at t_in; everything else is kept."""
    Lam, g = model.unpack(np.asarray(ent['c_in'], float))
    w, U = np.linalg.eigh(Lam)
    k = int(np.argmax(np.abs(w)))
    Lam2 = Lam - 2 * w[k] * np.outer(U[:, k], U[:, k])
    return dict(t_out=ent['t_p'] - ent['R'], c_out=model.pack(Lam2, g), lam1=float(w[k]), u=U[:, k] / U[0, k],
                share=float(abs(w[k]) / np.abs(w).sum()))


def cross_xodd(model, ent):
    return dict(t_out=ent['t_p'] - ent['R'], c_out=-np.asarray(ent['c_in'], float))


def cross_xeven(model, ent):
    c = np.asarray(ent['c_in'], float)
    return dict(t_out=ent['t_p'] - ent['R'], c_out=c - 2 * model.singlet(c) * model.cN())


def cross_invlin(model, ent):
    """draft C7: 'the continuation that is linear in the inverse block matrix': M = Lam^-1 is extrapolated linearly
    in t from t_in to t_out = t_in - 2R with its slope at t_in; g kept."""
    c = np.asarray(ent['c_in'], float)
    Lam, g = model.unpack(c)
    dc = model.rhs(ent['t_in'], c)
    dLam, dg = model.unpack(dc)
    M = np.linalg.inv(Lam); dM = -M @ dLam @ M
    M2 = M - 2 * ent['R'] * dM
    return dict(t_out=ent['t_p'] - ent['R'], c_out=model.pack(np.linalg.inv(M2), g))


def far_real(model, c_out, t_out, t_end, rtol=1e-11):
    return flow(model, np.asarray(c_out, float), t_out, t_end, rtol=rtol)


def far_complex(model, c_plus, t_out, t_end, rtol=1e-11):
    """X-PV: the analytic continuation itself is carried down the real axis (no restart); read Re of it."""
    return solve_ivp(model.rhs, (t_out, t_end), np.asarray(c_plus, complex), method='DOP853', rtol=rtol, atol=1e-15,
                     dense_output=True)


def first_negative(model, sol, t_hi, t_lo, npts=4000, complex_sol=False):
    """first scale going down at which some direction has V_4 <= 0: returns (t, support) or None."""
    ts = np.linspace(t_hi, t_lo, npts)
    prev = None
    for t in ts:
        c = sol.sol(t)
        c = c.real if complex_sol else c
        v, idx, x = model.minV(c)
        if v <= 0:
            if prev is None:
                return float(t), idx, True
            # bisect
            a, b = prev, t
            for _ in range(60):
                m = 0.5 * (a + b)
                cm = sol.sol(m); cm = cm.real if complex_sol else cm
                if model.minV(cm)[0] <= 0:
                    b = m
                else:
                    a = m
            cb = sol.sol(b); cb = cb.real if complex_sol else cb
            return float(b), model.minV(cb)[1], False
        prev = t
    return None
