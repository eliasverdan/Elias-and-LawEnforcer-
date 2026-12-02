#!/usr/bin/env python3
# SC320 -- DeWitt-cone essential-self-adjointness gate for Majorana activation (route 1)
#
# Question: does completing the post-GHP fibre geometry across the degenerate-metric
# frontier (det g -> 0) force self-adjoint-extension data on the tangential Dirac
# operator, i.e. boundary data that could carry the Majorana channel?
#
# Structure:
#   A. Anchor: signature branches of the DeWitt fibre form (paper eq. (3)).
#   B. Warped-to-cone reduction: with density weight s>0 and gravitational branch
#      lambda < -1/4, alpha^2 = -(lambda + 1/n), the fibre metric
#          (det g)^s [ tr((ghat^-1 dghat)^2) + 4 n^2 alpha^2 domega^2 ]
#      equals   dtau^2 + c^2 tau^2 dsigmabar^2,   c = s/(2 alpha),
#      with tau = (2 alpha/s)(det g)^{s/2}.
#      Cross-checks: DeWitt's n=3 constant c^2 = 3/32 (s=1/2, lambda=-1);
#      n=4 GR values (s=1/2, lambda=-1/2) give c = 1/2.
#   C. Radial tip analysis: per link channel with sigmabar-normalized spectral
#      value nu (entering as nu/c), and with the Sigma^3 factor collapsing at the
#      slower rate tau^{1/2} (subordinate coupling mu/sqrt(tau)), the two
#      deficiency solutions behave as tau^{+-(nu/c)}. Verified numerically:
#      fitted exponents match +-nu/c independently of mu; Wronskian conserved.
#      Extensions needed (limit circle) iff |nu|/c < 1/2.
#   D. Verdict: extensions forced iff b < c/2, where b is the sigmabar-normalized
#      link Dirac gap. EXTERNAL INPUT (not re-derived here): SC302 gap
#      D_{F0}^2 >= 1/2, assumed stated in trace-form normalization. Then
#      b = 1/sqrt(2) vs threshold c/2 = 1/4: essentially self-adjoint,
#      margin 2*sqrt(2). Phase boundary: forcing iff lambda in (-9/32, -1/4)
#      at s = 1/2, or s > sqrt(2) at lambda = -1/2. Normalization flip only if
#      the SC302 metric is k^2*(trace form) with k < sqrt(2)/4 ~ 0.3536.

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

# ---------------- A. DeWitt signature branches (anchor to eq. (3)) -------------
def dewitt_signature(lam):
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    basis = []
    for mu in range(4):
        for nu in range(mu, 4):
            E = np.zeros((4, 4)); E[mu, nu] = 1.0; E[nu, mu] = 1.0
            basis.append(E)
    G = np.zeros((10, 10))
    for a, h in enumerate(basis):
        for b_, k in enumerate(basis):
            G[a, b_] = np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)
    ev = np.linalg.eigvalsh(G)
    return (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))

check("A1 signature (7,3) for lambda = -0.2  (> -1/4)", dewitt_signature(-0.2) == (7, 3))
check("A2 signature (6,4) for lambda = -0.5  (< -1/4)", dewitt_signature(-0.5) == (6, 4))

# ---------------- B. Warped-to-cone reduction ---------------------------------
w, s_, al, n_, tau, dw, dt, Q = sp.symbols('omega s alpha n tau domega dtau Q', positive=True)

Gs = sp.exp(2 * n_ * s_ * w) * (Q + 4 * n_**2 * al**2 * dw**2)
# tau = (2 alpha/s) e^{n s omega}  =>  e^{n s omega} = s tau/(2 alpha),
#                                      domega = dtau/(n s tau)
Gs_sub = Gs.subs(dw, dt / (n_ * s_ * tau)).subs(sp.exp(2 * n_ * s_ * w), (s_ * tau / (2 * al))**2)
target = dt**2 + (s_**2 / (4 * al**2)) * tau**2 * Q
check("B1 cone reduction  G_s = dtau^2 + c^2 tau^2 dsigmabar^2,  c = s/(2 alpha)",
      sp.simplify(sp.expand(Gs_sub - target)) == 0)

c2 = s_**2 / (4 * al**2)
# DeWitt 1967, n=3, s=1/2, lambda=-1: alpha^2 = -(1/3 + lambda) = 2/3
check("B2 DeWitt n=3 cross-check: c^2 = 3/32  (s=1/2, lambda=-1)",
      sp.simplify(c2.subs({s_: sp.Rational(1, 2), al: sp.sqrt(sp.Rational(2, 3))})
                  - sp.Rational(3, 32)) == 0)
# n=4 GR values: alpha^2 = -(1/4 + lambda) = 1/4
check("B3 n=4 GR values: c = 1/2  (s=1/2, lambda=-1/2)",
      sp.simplify(sp.sqrt(c2).subs({s_: sp.Rational(1, 2), al: sp.Rational(1, 2)})
                  - sp.Rational(1, 2)) == 0)

# ---------------- C. Radial deficiency exponents at the tip -------------------
# Model radial system per joint channel, in x = log(tau):
#   u' = nu u + mu e^{x/2} v
#   v' = -nu v + mu e^{x/2} u
# (nu = channel value of D_link = D_{F0,sigmabar}/c; mu = Sigma^3 channel, rate tau^{1/2}.)
# Deficiency solutions ~ tau^{+-nu}; both L^2 near 0 iff |nu| < 1/2.

def fitted_exponent(nu, mu):
    def rhs(x, Y):
        u1, v1, u2, v2 = Y
        e = mu * np.exp(x / 2.0)
        return [nu * u1 + e * v1, -nu * v1 + e * u1,
                nu * u2 + e * v2, -nu * v2 + e * u2]
    sol = solve_ivp(rhs, [0.0, -20.0], [1.0, 0.0, 0.0, 1.0],
                    rtol=1e-11, atol=1e-14, dense_output=True)
    # exponent fit deep in the asymptotic regime (dominant singular value only,
    # which is well-conditioned)
    xs = (-20.0, -16.0)
    smax = []
    for x in xs:
        u1, v1, u2, v2 = sol.sol(x)
        Phi = np.array([[u1, u2], [v1, v2]])
        smax.append(np.linalg.svd(Phi, compute_uv=False)[0])
    kappa = -(np.log(smax[1]) - np.log(smax[0])) / (xs[1] - xs[0])
    # Wronskian conservation on a window where det is representable in double
    # precision (det ~ 1 while cond(Phi) ~ e^{2 nu |x|})
    dets = []
    for x in (0.0, -4.0):
        u1, v1, u2, v2 = sol.sol(x)
        dets.append(u1 * v2 - u2 * v1)
    wronskian_drift = abs(dets[0] - dets[1]) / max(abs(dets[0]), 1e-300)
    return kappa, wronskian_drift

grid = [(0.10, 0.0), (0.30, 1.0), (0.49, 1.5), (0.51, 1.5),
        (0.80, 3.0), (np.sqrt(2.0), 1.5)]   # last: physical b/c with Sigma^3 spectator
ok_exp, ok_wr, ok_cls = True, True, True
for nu, mu in grid:
    kappa, drift = fitted_exponent(nu, mu)
    ok_exp &= abs(kappa - nu) < 5e-3
    ok_wr &= drift < 1e-6
    ok_cls &= ((kappa < 0.5) == (nu < 0.5))   # limit-circle classification
check("C1 fitted tip exponents = +-nu/c on grid (Sigma^3 term subordinate)", ok_exp)
check("C2 Wronskian conserved along each channel", ok_wr)
check("C3 limit-circle iff |nu|/c < 1/2 reproduced on grid", ok_cls)

# ---------------- D. Verdict inequality and phase boundary --------------------
b_paper = 1.0 / np.sqrt(2.0)          # SC302: D_{F0}^2 >= 1/2 (assumed trace-normalized)
def alpha_of(lam): return np.sqrt(-(0.25 + lam))
def c_of(s, lam):  return s / (2.0 * alpha_of(lam))

s0, lam0 = 0.5, -0.5
check("D1 ESA at (s,lambda) = (1/2,-1/2):  b >= c/2  (0.7071 >= 0.25)",
      b_paper >= c_of(s0, lam0) / 2.0)
check("D2 margin b/(c/2) = 2*sqrt(2)",
      abs(b_paper / (c_of(s0, lam0) / 2.0) - 2.0 * np.sqrt(2.0)) < 1e-12)
lam_flip = -0.25 - (s0 / (4.0 * b_paper))**2
check("D3 forcing sliver boundary: lambda_flip = -9/32 at s = 1/2",
      abs(lam_flip - (-9.0 / 32.0)) < 1e-12)
s_crit = 4.0 * alpha_of(lam0) * b_paper
check("D4 forcing threshold at lambda = -1/2:  s_crit = sqrt(2)",
      abs(s_crit - np.sqrt(2.0)) < 1e-12)
k_crit = c_of(s0, lam0) / (2.0 * b_paper)   # metric = k^2 * (trace form) flips iff k < k_crit
check("D5 normalization flip only if SC302 metric scale k < sqrt(2)/4",
      abs(k_crit - np.sqrt(2.0) / 4.0) < 1e-12)

n_pass = sum(checks)
print(f"\nSC320 audit: {n_pass}/{len(checks)}")
print("Verdict: at (s,lambda) = (1/2,-1/2) the tangential Dirac operator is")
print("essentially self-adjoint across the DeWitt cone tip (margin 2*sqrt(2)).")
print("No boundary condition exists to carry Majorana data; Theorem 7.1 extends")
print("to the weighted-cone completion. Forcing regime: lambda in (-9/32,-1/4)")
print("at s = 1/2, or s > sqrt(2) at lambda = -1/2.")
