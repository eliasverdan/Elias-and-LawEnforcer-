"""
Auditor L, 30 Oct 2026.  Independent first-principles check of the quadratic gauge form factor
of the flat Euclidean spectral action Tr f(D^2/Lambda^2), Lambda = 1, for ONE massless Dirac
fermion of unit charge (abelian), WITHOUT the heat-kernel / Barvinsky-Vilkovisky machinery.

Method: second-order spectral perturbation theory in the plane-wave basis.
  D = i gamma^mu (d_mu - i A_mu),  A_mu(x) = a eps_mu (e^{ipx} + e^{-ipx}),  eps.p = 0, eps^2 = 1.
  D^2 = k^2 + V1 + V2,  <k'|V1|k> = -a (kslash' epsslash + epsslash kslash),  k' = k +- p,
                        <k|V2|k>  = 2 a^2.
  Tr f(H0+V) = Tr f(H0) + Tr f'(H0) V + (1/2) sum_ab |V_ab|^2 f1(l_a,l_b) + O(V^3),
  f1(x,y) = (f'(x)-f'(y))/(x-y).
  Spin traces (done by hand, re-checked numerically below with explicit gamma matrices):
     tr_s[V1_{k'k} V1_{kk'}] = 4 a^2 [ 4 (k.eps)^2 + p^2 ].
  So  delta2/Vol = a^2 * J(p),  J(p) = int d^4k/(2pi)^4 { 8 f'(k^2) + 4[4(k.eps)^2+p^2] f1(k^2,(k+p)^2) }.

Prediction (auditor's derivation via proper time, and RS lem:formfactor):
  delta2/Vol = (1/16pi^2) <F_mn pi_f(-d^2) F_mn>  = a^2 p^2 pi_f(p^2) / (4 pi^2),
  pi_f(q) = 4 int_0^1 xi(1-xi) f(xi(1-xi) q) dxi.
So the check is  J(p) == p^2 pi_f(p^2)/(4 pi^2).

Controls (must FAIL): kernel with xi^2 in place of xi(1-xi); factor 3 in place of 4;
                      F (second antiderivative) in place of f.
"""
import numpy as np
from scipy import integrate

rng = np.random.default_rng(20261030)

# ---------------------------------------------------------------- explicit gamma-matrix check
def euclid_gammas():
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
    I2 = np.eye(2); Z = np.zeros((2, 2))
    g = []
    for s in (s1, s2, s3):
        g.append(np.block([[Z, -1j * s], [1j * s, Z]]))
    g.append(np.block([[Z, I2], [I2, Z]]))
    return g

G = euclid_gammas()
for m in range(4):
    for n in range(4):
        ac = G[m] @ G[n] + G[n] @ G[m]
        assert np.allclose(ac, 2 * (m == n) * np.eye(4))
def slash(v):
    return sum(v[i] * G[i] for i in range(4))
maxdev = 0.0
for _ in range(20):
    k = rng.normal(size=4); p = rng.normal(size=4)
    e = rng.normal(size=4); e -= (e @ p) / (p @ p) * p; e /= np.linalg.norm(e)
    kp = k + p
    V = -(slash(kp) @ slash(e) + slash(e) @ slash(k))
    Vb = -(slash(k) @ slash(e) + slash(e) @ slash(kp))
    lhs = np.trace(V @ Vb).real
    rhs = 4 * (4 * (k @ e) ** 2 + p @ p)
    maxdev = max(maxdev, abs(lhs - rhs) / abs(rhs))
print("spin-trace identity tr[V1 V1^dag] = 4[4(k.e)^2+p^2]: max rel dev over 20 random draws = %.2e" % maxdev)
# hermiticity: V_{kk'} = (V_{k'k})^dagger
k = rng.normal(size=4); p = rng.normal(size=4); e = rng.normal(size=4); e -= (e @ p) / (p @ p) * p
V = -(slash(k + p) @ slash(e) + slash(e) @ slash(k)); Vb = -(slash(k) @ slash(e) + slash(e) @ slash(k + p))
print("hermiticity V_{k,k+p} = V_{k+p,k}^dag:", np.allclose(Vb, V.conj().T))

# ---------------------------------------------------------------- cutoffs (f, f')
cutoffs = {
    "heat e^-u": (lambda u: np.exp(-u), lambda u: -np.exp(-u)),
    "e^-u cos 3u": (lambda u: np.exp(-u) * np.cos(3 * u),
                    lambda u: -np.exp(-u) * (np.cos(3 * u) + 3 * np.sin(3 * u))),
    "(1+u)^-3": (lambda u: (1 + u) ** -3.0, lambda u: -3 * (1 + u) ** -4.0),
    "2e^-2u - e^-u (sign-chg)": (lambda u: 2 * np.exp(-2 * u) - np.exp(-u),
                                lambda u: -4 * np.exp(-2 * u) + np.exp(-u)),
}

def f1(fp, x, y):
    d = x - y
    if abs(d) < 1e-7 * max(1.0, abs(x)):
        h = 1e-5 * max(1.0, abs(x))
        return (fp(x + h) - fp(x - h)) / (2 * h)
    return (fp(x) - fp(y)) / d

def J_of_p(f, fp, P):
    # k = (k1 - P/2, k_perp), |k_perp| = rho; (k.eps)^2 averaged over the 2-sphere in R^3: rho^2/3
    def inner(rho, k1):
        x = (k1 - P / 2) ** 2 + rho ** 2
        y = (k1 + P / 2) ** 2 + rho ** 2
        val = 8 * fp(x) + 4 * (4 * rho ** 2 / 3 + P ** 2) * f1(fp, x, y)
        return 4 * np.pi * rho ** 2 * val
    # polar coordinates in the (k1, rho) half plane, r in [0, inf): handles power-law tails
    def radial(th):
        g = lambda r: r * inner(r * np.sin(th), r * np.cos(th))
        return integrate.quad(g, 0, np.inf, epsabs=1e-13, epsrel=1e-11, limit=400)[0]
    res = integrate.quad(radial, 0, np.pi, epsabs=1e-12, epsrel=1e-10, limit=200)[0]
    return res / (2 * np.pi) ** 4

def pi_f(f, q, kern="ok"):
    if kern == "ok":
        g = lambda xi: 4 * xi * (1 - xi) * f(xi * (1 - xi) * q)
    elif kern == "xi2":
        g = lambda xi: 4 * xi * xi * f(xi * (1 - xi) * q)
    elif kern == "3":
        g = lambda xi: 3 * xi * (1 - xi) * f(xi * (1 - xi) * q)
    return integrate.quad(g, 0, 1, epsabs=1e-14, epsrel=1e-12)[0]

def Fcap(f, m):
    return integrate.quad(lambda v: (v - m) * f(v), m, np.inf, epsabs=1e-14, epsrel=1e-12)[0]

print()
print("%-26s %6s %16s %16s %10s | controls rel.dev: %9s %9s %9s" % ("cutoff", "p^2", "J(p) [pert.th]", "p^2 pi_f/4pi^2", "rel.dev", "xi^2", "3/4", "F not f"))
worst_ok = 0.0; best_ctrl = np.inf; ctrl_max = [0.0, 0.0, 0.0]
for name, (f, fp) in cutoffs.items():
    for P2 in (0.3, 1.0, 3.0, 8.0):
        P = np.sqrt(P2)
        J = J_of_p(f, fp, P)
        pred = P2 * pi_f(f, P2) / (4 * np.pi ** 2)
        c1 = P2 * pi_f(f, P2, "xi2") / (4 * np.pi ** 2)
        c2 = P2 * pi_f(f, P2, "3") / (4 * np.pi ** 2)
        Fc = lambda u: Fcap(f, u)
        c3 = P2 * integrate.quad(lambda xi: 4 * xi * (1 - xi) * Fc(xi * (1 - xi) * P2), 0, 1)[0] / (4 * np.pi ** 2)
        rd = abs(J - pred) / abs(pred)
        rc = [abs(J - c) / abs(pred) for c in (c1, c2, c3)]
        worst_ok = max(worst_ok, rd); best_ctrl = min(best_ctrl, min(rc))
        ctrl_max = [max(a, b) for a, b in zip(ctrl_max, rc)]
        print("%-26s %6.2f %16.10e %16.10e %10.2e | %9.2e %9.2e %9.2e" % (name, P2, J, pred, rd, *rc))
print()
print("worst relative deviation, correct kernel : %.2e" % worst_ok)
print("per-control MAX relative deviation over all cutoffs (each control must fail somewhere):")
for nm, v in zip(("xi^2 kernel", "factor 3", "F in place of f"), ctrl_max):
    print("   %-16s %.2e  -> %s" % (nm, v, "control FAILS as it should" if v > 1e-2 else "CONTROL DOES NOT FAIL"))
print("note: for f = e^{-tau u}, F = e^{-tau u}/tau^2 is proportional to f, so a heat-kernel-only check cannot")
print("      distinguish pi_f from pi_F (the 'F in place of f' control is degenerate on the heat kernel).")
print("VERDICT form factor:", "PASS" if (worst_ok < 1e-6 and min(ctrl_max) > 1e-2) else "FAIL")
# p -> 0 limit: pi_f(0) = (2/3) f(0); and gauge invariance J(0) = 0 (no photon mass)
for name, (f, fp) in cutoffs.items():
    print("%-26s pi_f(0) = %.12f, (2/3) f(0) = %.12f" % (name, pi_f(f, 0.0), 2 * f(0.0) / 3))
