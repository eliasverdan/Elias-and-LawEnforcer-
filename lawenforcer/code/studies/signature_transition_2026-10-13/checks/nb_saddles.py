"""Arbitrary-precision complex no-boundary saddles for alpha-attractor (E-model) inflation.

Model (reduced Planck units, overall scale V0 removed by rescaling r -> r/sqrt(V0), a -> a/sqrt(V0)):
    V(phi) = (1 - exp(-kappa phi))^2,   kappa = sqrt(2/(3 alpha))   (alpha = 1: Starobinsky / R^2)
Euclidean-signature minisuperspace (HJK 2305.15440 conventions, complex radial variable r):
    ds^2 = dr^2 + a(r)^2 dOmega_3^2
    a'' = -(a/3)(phi'^2 + V),      a phi'' + 3 a' phi' = a V'
    constraint (a'/a)^2 = 1/a^2 + (phi'^2/2 - V)/3
South Pole regularity: a = r + O(r^3), phi = phi0 + O(r^2), phi0 complex.
Endpoint: a(v) = b, phi(v) = chi, (b, chi) real, v complex.  Contour: 0 -> X (real) -> X + iY.
On-shell action (rescaled):  I(v) = 4 pi^2 int_0^v dr (a^3 V - 3a);  physical I = I / V0;
|Psi|^2 = exp(-2 Re I_phys).   0-form KSW integral:  F(v) = int_0^v a^3 dr  (path independent).

Integration: Taylor series (recurrences for products, division and exp) in mpmath arithmetic, with
the order and step chosen from the working precision.  Newton in (phi0, v) in C^2; d/dv is exact (the
ODE right-hand side), d/dphi0 by a complex finite difference (the map is holomorphic in phi0).
"""
from __future__ import annotations

import math

import mpmath as mp


class Model:
    def __init__(self, alpha=1):
        self.alpha = mp.mpf(alpha)
        self.kappa = mp.sqrt(mp.mpf(2) / (3 * self.alpha))

    def V(self, phi):
        return (1 - mp.exp(-self.kappa * phi)) ** 2

    def dV(self, phi):
        e = mp.exp(-self.kappa * phi)
        return 2 * self.kappa * e * (1 - e)

    def phi_end(self):
        # eps_V = 1:  (2/sqrt3 /sqrt(alpha)) ... exact: sqrt(3 alpha/2) log(1 + 2/sqrt(3 alpha))
        return mp.sqrt(3 * self.alpha / 2) * mp.log(1 + 2 / mp.sqrt(3 * self.alpha))

    def efolds(self, phi_i, chi=None):
        """slow-roll N_e = int_chi^phi_i V/V' dphi (HJK eq. S5)."""
        if chi is None:
            chi = self.phi_end()
        return mp.quad(lambda p: self.V(p) / self.dV(p), [chi, phi_i])

    def phi_of_N(self, N, chi=None):
        if chi is None:
            chi = self.phi_end()
        return mp.findroot(lambda p: self.efolds(p, chi) - N, chi + 1 + mp.sqrt(3 * self.alpha / 2) * mp.log(1 + N))

    def A_janssen(self, phi_star, chi=None):
        """Janssen 2406.08422 eq. (59): A = (V'_*/V_*) int_{chi}^{phi_*} |dphi| V'_*/V'(phi)."""
        if chi is None:
            chi = self.phi_end()
        Vs, dVs = self.V(phi_star), self.dV(phi_star)
        return (dVs / Vs) * mp.quad(lambda p: dVs / self.dV(p), [chi, phi_star])


# ------------------------------------------------------------------ series kernels


def _exp_series(phi, kappa, n):
    E = [mp.exp(-kappa * phi[0])]
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, k + 1):
            s += j * phi[j] * E[k - j]
        E.append(-kappa * s / k)
    return E


def _mul(x, y, n):
    return [mp.fsum(x[j] * y[k - j] for j in range(k + 1)) for k in range(n)]


def sp_series(model, phi0, order):
    """Regular South-Pole series a = sum a_k r^k, phi = sum phi_k r^k (a0 = 0, a1 = 1, phi1 = 0).

    phi:  (k+1)(k+3) phi_{k+1} = [a V']_k - sum_{j>=2} a_j (k-j+2)(k-j+1) phi_{k-j+2}
                                         - 3 sum_{j>=1} (j+1) a_{j+1} (k-j+1) phi_{k-j+1}
    a:    (k+1)(k+2) a_{k+2}  = -(1/3) [a (phi'^2 + V)]_k
    """
    kap = model.kappa
    N = order + 2
    a = [mp.mpc(0)] * N
    ph = [mp.mpc(0)] * N
    a[1] = mp.mpc(1)
    ph[0] = mp.mpc(phi0)
    E, E2, V, Vp, dph, dph2 = [], [], [], [], [], []
    for k in range(0, order):
        # series of E = exp(-kap phi) etc. up to index k (phi known up to k)
        if k == 0:
            E.append(mp.exp(-kap * ph[0]))
        else:
            E.append(-kap * mp.fsum(j * ph[j] * E[k - j] for j in range(1, k + 1)) / k)
        E2.append(mp.fsum(E[j] * E[k - j] for j in range(k + 1)))
        V.append((1 if k == 0 else 0) - 2 * E[k] + E2[k])
        Vp.append(2 * kap * (E[k] - E2[k]))
        # phi_{k+1}
        aVp = mp.fsum(a[j] * Vp[k - j] for j in range(1, k + 1))
        rest = mp.fsum(a[j] * (k - j + 2) * (k - j + 1) * ph[k - j + 2] for j in range(2, k + 1))
        rest += 3 * mp.fsum((j + 1) * a[j + 1] * (k - j + 1) * ph[k - j + 1] for j in range(1, k + 1))
        ph[k + 1] = (aVp - rest) / ((k + 1) * (k + 3))
        # phi' series up to index k: (phi')_m = (m+1) phi_{m+1}
        dph.append((k + 1) * ph[k + 1])
        dph2.append(mp.fsum(dph[j] * dph[k - j] for j in range(k + 1)))
        s = mp.fsum(a[j] * (dph2[k - j] + V[k - j]) for j in range(k + 1))
        a[k + 2] = -s / (3 * (k + 1) * (k + 2))
    return a[:order], ph[:order]


def eval_series(c, u):
    """value and derivative of sum c_k u^k (Horner)."""
    v = mp.mpc(0)
    d = mp.mpc(0)
    for k in range(len(c) - 1, -1, -1):
        d = d * u + v
        v = v * u + c[k]
    return v, d


def taylor_step_coeffs(model, a0, a1, p0, p1, n):
    """Taylor coefficients (in u = r - r_c) of a, phi up to order n-1 at a regular point.
    Returns (a, phi, E, E2) with E = exp(-kappa phi) series (reused by integrand_series)."""
    kap = model.kappa
    fdot = mp.fdot
    a = [a0, a1] + [mp.mpc(0)] * (n - 2)
    ph = [p0, p1] + [mp.mpc(0)] * (n - 2)
    jph = [mp.mpc(0), p1] + [mp.mpc(0)] * (n - 2)          # j * phi_j
    dph = [p1] + [mp.mpc(0)] * (n - 1)                    # (phi')_m = (m+1) phi_{m+1}
    E = [mp.exp(-kap * p0)]
    E2, q, dph2, Vs = [], [], [], []
    for k in range(0, n - 2):
        if k >= 1:
            E.append(-kap * fdot(jph[1:k + 1], E[k - 1::-1]) / k)
        E2.append(fdot(E[:k + 1], E[k::-1]))
        Vs.append((1 if k == 0 else 0) - 2 * E[k] + E2[k])
        Vpk = 2 * kap * (E[k] - E2[k])
        # q = a'/a :  q_k = ((k+1) a_{k+1} - sum_{j=1}^k a_j q_{k-j}) / a_0
        qk = (k + 1) * a[k + 1]
        if k >= 1:
            qk -= fdot(a[1:k + 1], q[k - 1::-1])
        q.append(qk / a[0])
        dph2.append(fdot(dph[:k + 1], dph[k::-1]))
        s_ = fdot(a[:k + 1], [dph2[k - j] + Vs[k - j] for j in range(k + 1)])
        a[k + 2] = -s_ / (3 * (k + 1) * (k + 2))
        qdp = fdot(q[:k + 1], dph[k::-1])
        ph[k + 2] = (-3 * qdp + Vpk) / ((k + 1) * (k + 2))
        jph[k + 2] = (k + 2) * ph[k + 2]
        dph[k + 1] = (k + 2) * ph[k + 2]
    return a, ph


def integrand_series(model, a, ph, n):
    """series of a^3 V - 3a and of a^3 (for the action and the 0-form integral)."""
    kap = model.kappa
    fdot = mp.fdot
    jph = [j * ph[j] for j in range(n)]
    E = [mp.exp(-kap * ph[0])]
    for k in range(1, n):
        E.append(-kap * fdot(jph[1:k + 1], E[k - 1::-1]) / k)
    E2 = [fdot(E[:k + 1], E[k::-1]) for k in range(n)]
    V = [(1 if k == 0 else 0) - 2 * E[k] + E2[k] for k in range(n)]
    a2 = [fdot(a[:k + 1], a[k::-1]) for k in range(n)]
    a3 = [fdot(a2[:k + 1], a[k::-1]) for k in range(n)]
    a3V = [fdot(a3[:k + 1], V[k::-1]) for k in range(n)]
    lag = [a3V[k] - 3 * a[k] for k in range(n)]
    return lag, a3


class Path:
    """Integrate along straight legs; carries (a, a', phi, phi', I, F)."""

    def __init__(self, model, order=None, tol=None):
        self.m = model
        self.n = order or max(24, int(mp.mp.dps * 0.75))
        self.tol = tol or mp.mpf(10) ** (-(mp.mp.dps - 8))

    def start(self, phi0, r0=None):
        r0 = r0 or mp.mpf("0.02")
        a, ph = sp_series(self.m, phi0, self.n + 6)
        av, ad = eval_series(a, r0)
        pv, pd = eval_series(ph, r0)
        lag, a3 = integrand_series(self.m, a, ph, self.n + 6)
        Ic = [mp.mpc(0)] + [4 * mp.pi ** 2 * lag[k] / (k + 1) for k in range(len(lag))]
        Fc = [mp.mpc(0)] + [a3[k] / (k + 1) for k in range(len(a3))]
        Iv, _ = eval_series(Ic, r0)
        Fv, _ = eval_series(Fc, r0)
        self.r = mp.mpc(r0)
        self.state = [av, ad, pv, pd, Iv, Fv]
        return self

    def leg(self, target, max_steps=200000):
        """advance in a straight line from self.r to target."""
        n = self.n
        steps = 0
        while True:
            dist = abs(target - self.r)
            if dist < mp.mpf(10) ** (-(mp.mp.dps - 5)):
                break
            direc = (target - self.r) / dist
            a0, a1, p0, p1, I0, F0 = self.state
            a, ph = taylor_step_coeffs(self.m, a0, a1, p0, p1, n)
            # step from coefficient decay: |c_k| h^k <= tol for the last two orders
            scale = max(abs(a0), abs(p0), mp.mpf(1))
            rad = mp.inf
            for c in (a, ph):
                for k in (n - 2, n - 1):
                    if c[k] != 0:
                        rad = min(rad, (self.tol * scale / abs(c[k])) ** (mp.mpf(1) / k))
            h = min(dist, rad * mp.mpf("0.9"))
            u = direc * h
            lag, a3 = integrand_series(self.m, a, ph, n)
            Ic = [I0] + [4 * mp.pi ** 2 * lag[k] / (k + 1) for k in range(n)]
            Fc = [F0] + [a3[k] / (k + 1) for k in range(n)]
            av, ad = eval_series(a, u)
            pv, pd = eval_series(ph, u)
            Iv, _ = eval_series(Ic, u)
            Fv, _ = eval_series(Fc, u)
            self.state = [av, ad, pv, pd, Iv, Fv]
            self.r += u
            steps += 1
            if steps > max_steps:
                raise RuntimeError("too many steps")
        return self


def integrate(model, phi0, v, order=None):
    """0 -> Re v (real axis) -> v.  Returns state at v."""
    P = Path(model, order).start(phi0)
    P.leg(mp.mpc(mp.re(v), 0))
    P.leg(mp.mpc(v))
    return P


def residual(model, phi0, v, b, chi, order=None):
    P = integrate(model, phi0, v, order)
    a, ad, p, pd, I, F = P.state
    return (mp.log(a) - mp.log(b), p - chi), P


def solve_saddle(model, b, chi, phi0, v, order=None, maxit=40, verbose=False):
    """Newton in (phi0, v).  Returns dict with the converged saddle data."""
    phi0 = mp.mpc(phi0)
    v = mp.mpc(v)
    hstep = mp.mpf(10) ** (-(mp.mp.dps // 2))
    prev = None
    for it in range(maxit):
        (R1, R2), P = residual(model, phi0, v, b, chi, order)
        a, ad, p, pd, I, F = P.state
        nrm = max(abs(R1), abs(R2))
        if verbose:
            print(f"   it {it}: |R| = {mp.nstr(nrm, 5)}  phi0 = {mp.nstr(phi0, 12)}  v = {mp.nstr(v, 12)}",
                  flush=True)
        if nrm < mp.mpf(10) ** (-(mp.mp.dps - 10)):
            break
        if prev is not None and nrm < mp.mpf(10) ** (-(mp.mp.dps // 2)) and nrm > prev / 10:
            break                     # stagnation at the integration-error floor
        prev = nrm
        # d/dv exact
        dR1dv = ad / a
        dR2dv = pd
        # d/dphi0 by complex finite difference
        (S1, S2), _ = residual(model, phi0 + hstep, v, b, chi, order)
        dR1dp = (S1 - R1) / hstep
        dR2dp = (S2 - R2) / hstep
        J = mp.matrix([[dR1dp, dR1dv], [dR2dp, dR2dv]])
        d = mp.lu_solve(J, mp.matrix([-R1, -R2]))
        # full Newton step, halved while the residual grows (backtracking)
        lam = mp.mpf(1)
        for _ in range(6):
            try:
                (T1, T2), _P = residual(model, phi0 + lam * d[0], v + lam * d[1], b, chi, order)
                if max(abs(T1), abs(T2)) < nrm or nrm < mp.mpf("1e-6"):
                    break
            except Exception:
                pass
            lam /= 2
        phi0 += lam * d[0]
        v += lam * d[1]
    a, ad, p, pd, I, F = P.state
    cons = (ad / a) ** 2 - 1 / a ** 2 - (pd ** 2 / 2 - model.V(p)) / 3
    return dict(phi0=phi0, v=v, a=a, ad=ad, phi=p, phid=pd, I=I, F=F, residual=nrm, iterations=it,
                constraint=cons)


def slow_roll_guess(model, N_e, chi=None):
    """HJK eqs. (S3)-(S6) initial data for the shooting."""
    if chi is None:
        chi = model.phi_end()
    phi_i = model.phi_of_N(N_e, chi)
    Hc = mp.sqrt(model.V(chi) / 3)
    b = mp.exp(N_e) / Hc
    Hi = mp.sqrt(model.V(phi_i) / 3)
    phi0 = mp.mpc(phi_i, -mp.pi / 2 * model.dV(phi_i) / model.V(phi_i))
    v = mp.mpc(mp.pi / (2 * Hi), mp.acosh(b * Hi) / Hi)
    return phi_i, b, chi, phi0, v
