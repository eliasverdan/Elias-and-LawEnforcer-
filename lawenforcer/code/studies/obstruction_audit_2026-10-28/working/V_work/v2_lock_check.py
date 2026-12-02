"""V2: numerical check of thm:lock's kernel identity (RS l.1730-1785).

For random sign-changing cutoffs f (sums of damped exponentials and cosines) and random nonnegative spectra m' with
sum m' = M, check
  (a) V(M,0,...,0) - V(m') = int_0^M f(u) K(u) du,  K(u) = (M-u) - sum_k (m'_k - u)_+   (direct quadrature of F)
  (b) K(u) = int_u^M mu(s) k_{4s}(u) ds with mu(s) = s^{3/2} g(s) >= 0, g from the Abel inversion of R = 2K/u
  (c) int_0^M f K du = int_0^M mu(s) pi_f(4s) ds
  (d) if pi_f >= 0 on [0,4M] then V(rank one) >= V(m')   (rank one never strictly preferred)
and count, over random sign-changing cutoffs, how often rank one is strictly preferred while pi_f >= 0 on [0,4M]
(the theorem says never).
Only numpy. Quadrature by composite Gauss-Legendre on subintervals split at the breakpoints m'_k.
"""
import numpy as np

rng = np.random.default_rng(20261028)
GL_X, GL_W = np.polynomial.legendre.leggauss(40)


def gl(fun, a, b, n_sub=8):
    """Composite Gauss-Legendre of fun on [a,b]."""
    if b <= a:
        return 0.0
    edges = np.linspace(a, b, n_sub + 1)
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        x = 0.5 * (hi - lo) * GL_X + 0.5 * (hi + lo)
        tot += 0.5 * (hi - lo) * np.sum(GL_W * fun(x))
    return tot


def make_cutoff():
    """f(u) = sum_j a_j exp(-b_j u) cos(w_j u): admissible (finite complex measure on Re tau > 0)."""
    n = rng.integers(1, 4)
    a = rng.normal(size=n)
    b = rng.uniform(0.3, 3.0, size=n)
    w = rng.uniform(0.0, 6.0, size=n) * (rng.random(size=n) < 0.6)
    def f(u):
        u = np.asarray(u, dtype=float)
        return sum(a[j] * np.exp(-b[j] * u) * np.cos(w[j] * u) for j in range(n))
    return f


def F_of(f, m, upper=60.0):
    # F(m) = int_m^inf (v-m) f(v) dv  (f decays at least like e^{-0.3 v})
    return gl(lambda v: (v - m) * f(v), m, upper, n_sub=60)


def V_of(f, spec):
    return sum(F_of(f, m) for m in spec)


def K_of(u, M, mp):
    u = np.asarray(u, dtype=float)
    return (M - u) - sum(np.clip(mk - u, 0.0, None) for mk in mp)


def pi_f(f, q):
    # pi_f(q) = 4 int_0^1 xi(1-xi) f(xi(1-xi) q) dxi
    return gl(lambda xi: 4.0 * xi * (1 - xi) * f(xi * (1 - xi) * q), 0.0, 1.0, n_sub=4)


def mu_of(s, M, mp):
    """mu(s) = s^{3/2} g(s), g(s) = -(1/pi) int_s^M R'(u) (u-s)^{-1/2} du, R = 2K/u, R' = -2A/u^2."""
    pts = sorted(set([s, M] + [x for x in mp if s < x < M]))
    def Rprime(u):
        u = np.asarray(u, dtype=float)
        A = M - sum(np.where(mk > u, mk, 0.0) for mk in mp)
        return -2.0 * A / u ** 2
    tot = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        # substitute u = s + t^2 to remove the (u-s)^{-1/2} singularity: du = 2t dt, (u-s)^{-1/2} = 1/t
        tlo, thi = np.sqrt(lo - s), np.sqrt(hi - s)
        tot += gl(lambda t: Rprime(s + t ** 2) * 2.0, tlo, thi, n_sub=6)
    g = -tot / np.pi
    return s ** 1.5 * g


def check_one(f, M, mp):
    VR1 = V_of(f, [M] + [0.0] * (len(mp) - 1))
    Vmp = V_of(f, mp)
    pts = sorted(set([0.0, M] + [x for x in mp if 0 < x < M]))
    lhs_K = sum(gl(lambda u: f(u) * K_of(u, M, mp), lo, hi, n_sub=6) for lo, hi in zip(pts[:-1], pts[1:]))
    # (c): int mu(s) pi_f(4s) ds
    ss = np.linspace(1e-6, M, 161)
    mus = np.array([mu_of(s, M, mp) for s in ss])
    pis = np.array([pi_f(f, 4 * s) for s in ss])
    rhs = np.trapezoid(mus * pis, ss)
    # (b) reconstruct K at a few u
    errK = 0.0
    for u in np.linspace(0.05 * M, 0.95 * M, 7):
        sel = ss > u
        k4s = 0.5 * u * ss[sel] ** -1.5 * (ss[sel] - u) ** -0.5
        # integrable singularity at s=u: use substitution for accuracy instead of trapezoid
        def integrand(t):
            s = u + t ** 2
            return np.array([mu_of(si, M, mp) for si in np.atleast_1d(s)]) * 0.5 * u * s ** -1.5 * 2.0
        Krec = gl(integrand, 0.0, np.sqrt(M - u), n_sub=4)
        errK = max(errK, abs(Krec - K_of(u, M, mp)))
    return VR1 - Vmp, lhs_K, rhs, mus.min(), errK, pis.min()


print("V2 lock check: (a) Delta V vs int f K; (b) K reconstructed from mu; (c) int mu pi_f; min mu >= 0")
worst_a = worst_c = worst_b = 0.0
min_mu = np.inf
for trial in range(12):
    f = make_cutoff()
    M = rng.uniform(0.05, 1.5)
    n = 8
    # random nonnegative spectrum of sum M, possibly with zeros
    w = rng.exponential(size=n) * (rng.random(size=n) < 0.7)
    if w.sum() == 0:
        w[0] = 1.0
    mp = list(M * w / w.sum())
    dV, a_, c_, mumin, errK, pimin = check_one(f, M, mp)
    worst_a = max(worst_a, abs(dV - a_))
    worst_c = max(worst_c, abs(a_ - c_) / max(1e-12, abs(a_)))
    worst_b = max(worst_b, errK)
    min_mu = min(min_mu, mumin)
    print(f"  trial {trial:2d}: M={M:.3f} dV={dV:+.6e} intfK={a_:+.6e} intmu_pi={c_:+.6e} min mu={mumin:+.3e} "
          f"K-rec err={errK:.1e} min pi_f[0,4M]={pimin:+.3e}")
print(f"max |dV - int fK| = {worst_a:.2e};  max rel |int fK - int mu pi| = {worst_c:.2e} (trapezoid in s);"
      f"  max K-reconstruction error = {worst_b:.2e};  min mu = {min_mu:.3e}")

# (d) scan: rank-one strictly preferred AND pi_f >= 0 on [0,4M]  -> should never happen
count_pref = count_viol = 0
for trial in range(400):
    f = make_cutoff()
    M = rng.uniform(0.02, 2.0)
    # compare with the cone spread spectrum (x^4, y^4, x^2y^2, x^2y^2) at the same norm and the flat spread
    x2 = rng.uniform(0.5, 1.0)
    y2 = 1 - x2
    z = np.sqrt(M)  # z^2 = M with x^2+y^2 = z
    cone = [M * x2 ** 2, M * y2 ** 2, M * x2 * y2, M * x2 * y2] + [0.0] * 4
    VR1 = V_of(f, [M] + [0.0] * 7)
    Vc = V_of(f, cone)
    qs = np.linspace(0, 4 * M, 81)
    pimin = min(pi_f(f, q) for q in qs)
    if VR1 < Vc - 1e-10:
        count_pref += 1
        if pimin >= 0:
            count_viol += 1
print(f"(d) 400 random sign-changing cutoffs: rank one strictly preferred over a cone spread in {count_pref} cases; "
      f"of these, with pi_f >= 0 on [0,4M]: {count_viol} (theorem: 0)")
