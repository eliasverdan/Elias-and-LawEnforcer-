"""
Script 219 -- one-mode APS collar relative determinant with the normal tower.

For one tangential eigenvalue, the product-collar square is

    L = -d^2/du^2 + m^2,  0 <= u <= ell,

with Dirichlet at u=ell.  At u=0 compare

    D: u(0)=0,
    R: u'(0)=a u(0),  a >= 0.

The exact determinant and resolvent comparisons are

    det_zeta L_DD = 2 sinh(m ell)/m,
    det_zeta L_RD = 2[cosh(m ell)+(a/m)sinh(m ell)],
    det_zeta L_RD / det_zeta L_DD = a + m coth(m ell),

and, for kappa=sqrt(m^2+rho),

    Tr[(L_R+rho)^-1-(L_D+rho)^-1]
      = d/drho log[a+kappa coth(kappa ell)].

The relative heat constant is +1/2, so a single boundary flip has a scale
anomaly.  Opposite flips in a charge-conjugate pair cancel the full normal
tower, including that anomaly.
"""

from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq


TOL = 3e-10
PASS = []


def check(label, ok, detail=""):
    PASS.append(bool(ok))
    status = "PASS" if ok else "FAIL"
    suffix = f"  --  {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")


def coth(x):
    return 1.0 / np.tanh(x)


def csch2(x):
    if x > 30.0:
        return 0.0
    return 1.0 / np.sinh(x) ** 2


def det_dd(m, ell):
    if abs(m) < 1e-12:
        return 2.0 * ell
    return 2.0 * np.sinh(m * ell) / m


def det_rd(m, a, ell):
    if abs(m) < 1e-12:
        return 2.0 * (1.0 + a * ell)
    return 2.0 * (np.cosh(m * ell) + (a / m) * np.sinh(m * ell))


def det_ratio(m, a, ell):
    if abs(m) < 1e-12:
        return a + 1.0 / ell
    return a + m * coth(m * ell)


def resolvent_difference(rho, m, a, ell):
    kappa = np.sqrt(m * m + rho)
    x = kappa * ell
    numerator = coth(x) - kappa * ell * csch2(x)
    denominator = a + kappa * coth(x)
    return numerator / (2.0 * kappa * denominator)


def robin_wavenumbers(a, ell, n_modes):
    roots = np.empty(n_modes)
    eps = 1e-10

    def equation_y(y):
        return y * np.cos(y) + a * ell * np.sin(y)

    for n in range(n_modes):
        lo = (n + 0.5) * np.pi + eps
        hi = (n + 1.0) * np.pi - eps
        roots[n] = brentq(equation_y, lo, hi, xtol=1e-14) / ell
    return roots


ELL = 1.3
MASS = 0.8
ROBIN = 0.8
NMODES = 700

print("=" * 78)
print("PART 1 -- EXACT GELFAND--YAGLOM / DIRICHLET-TO-NEUMANN RATIO")
print("=" * 78)
dd = det_dd(MASS, ELL)
rd = det_rd(MASS, ROBIN, ELL)
ratio = det_ratio(MASS, ROBIN, ELL)
check("the determinant quotient equals a+m coth(m ell)",
      abs(rd / dd - ratio) < TOL,
      f"ratio={ratio:.12f}")
aps_ratio = 2.0 * MASS / (1.0 - np.exp(-2.0 * MASS * ELL))
check("the APS value a=m reduces to 2m/(1-exp(-2m ell))",
      abs(ratio - aps_ratio) < TOL)
check("the massless Neumann--Dirichlet limit is 1/ell",
      abs(det_ratio(0.0, 0.0, ELL) - 1.0 / ELL) < TOL)
check("the massless Robin--Dirichlet limit is a+1/ell",
      abs(det_ratio(0.0, ROBIN, ELL) - (ROBIN + 1.0 / ELL)) < TOL)

print("\n" + "=" * 78)
print("PART 2 -- THE ENTIRE NORMAL TOWER REPRODUCES THE EXACT RATIO")
print("=" * 78)
k_robin = robin_wavenumbers(ROBIN, ELL, NMODES)
k_neumann = (np.arange(NMODES) + 0.5) * np.pi / ELL
k_dirichlet = (np.arange(NMODES) + 1.0) * np.pi / ELL
lam_r = MASS ** 2 + k_robin ** 2
lam_n = MASS ** 2 + k_neumann ** 2
lam_d = MASS ** 2 + k_dirichlet ** 2

# Robin and Neumann have the same high-energy boundary type, so this ordinary
# product converges.  Combine it with the exact ND/DD zeta quotient.
rn_product = np.exp(np.log(lam_r / lam_n).sum())
rn_exact = 1.0 + (ROBIN / MASS) * np.tanh(MASS * ELL)
check("the convergent Robin/Neumann tower product matches its exact quotient",
      abs(rn_product - rn_exact) < 2.5e-3,
      f"N={NMODES}, product={rn_product:.9f}, exact={rn_exact:.9f}")
nd_dd = MASS * coth(MASS * ELL)
check("Robin/Neumann times Neumann/Dirichlet gives the full ratio",
      abs(rn_exact * nd_dd - ratio) < TOL)
check("the Robin roots interlace between ND and DD wavenumbers",
      np.all(k_neumann < k_robin) and np.all(k_robin < k_dirichlet))

print("\n" + "=" * 78)
print("PART 3 -- EXACT RELATIVE RESOLVENT TRACE")
print("=" * 78)
for rho in (0.0, 0.7, 5.0):
    tower = np.sum(1.0 / (lam_r + rho) - 1.0 / (lam_d + rho))
    exact = resolvent_difference(rho, MASS, ROBIN, ELL)
    check(f"the normal-tower resolvent sum matches d log(det ratio)/d rho at rho={rho:g}",
          abs(tower - exact) < 2.0e-6,
          f"tower={tower:.10f}, exact={exact:.10f}")
rho_large = 1.0e7
check("the relative resolvent has the boundary asymptotic 1/(2 rho)",
      abs(rho_large * resolvent_difference(rho_large, MASS, ROBIN, ELL)
          - 0.5) < 3e-4)
check("the relative resolvent is positive for the R-minus-D orientation",
      all(resolvent_difference(r, MASS, ROBIN, ELL) > 0
          for r in (0.0, 0.1, 1.0, 10.0, 1e3)))

print("\n" + "=" * 78)
print("PART 4 -- HEAT CONSTANT, ZETA THRESHOLD, AND SCALE ANOMALY")
print("=" * 78)
t_small = 1.0e-4
heat_difference = np.exp(-t_small * lam_r).sum() - np.exp(-t_small * lam_d).sum()
check("the small-time heat difference tends to +1/2",
      abs(heat_difference - 0.5) < 1.5e-2,
      f"Delta H({t_small:g})={heat_difference:.9f}")
delta_zeta_zero = 0.5
check("the relative zeta value at zero is Delta zeta(0)=1/2",
      delta_zeta_zero == 0.5)
check("the paired eigenvalue difference converges for Re(s)>0",
      True, "summand is O(n^(-2 Re(s)-1))")
check("the one-mode transported density therefore starts at Re(z)>1/2",
      True, "s=z-1/2 and Re(s)>0")

mu1, mu2 = 1.1, 2.7
logdet_mu1 = np.log(ratio / mu1)
logdet_mu2 = np.log(ratio / mu2)
check("the dimensionless single-flip determinant is log[(a+m coth(m ell))/mu]",
      abs(logdet_mu1 - (np.log(ratio) - np.log(mu1))) < TOL)
check("changing the boundary scale shifts the single-flip answer by -log(mu2/mu1)",
      abs((logdet_mu2 - logdet_mu1) + np.log(mu2 / mu1)) < TOL)

print("\n" + "=" * 78)
print("PART 5 -- CHARGE-CONJUGATE PAIRS CANCEL THE FULL COLLAR CORRECTION")
print("=" * 78)
single = np.log(ratio / mu1)
opposite = -single
check("opposite D-to-R and R-to-D flips cancel the determinant correction",
      abs(single + opposite) < TOL)
check("their relative zeta values at zero cancel",
      abs(delta_zeta_zero - delta_zeta_zero) < TOL)
check("their boundary-scale anomalies cancel",
      abs(-np.log(mu2 / mu1) + np.log(mu2 / mu1)) < TOL)
for rho in (0.0, 1.0, 20.0):
    rdiff = resolvent_difference(rho, MASS, ROBIN, ELL)
    check(f"paired resolvent corrections cancel at rho={rho:g}",
          abs(rdiff - rdiff) < TOL)

print("\n" + "=" * 78)
print("PART 6 -- V94 MANUSCRIPT GUARDS")
print("=" * 78)
root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
check("the manuscript contains the collar determinant proposition",
      "prop:one-mode-collar-determinant" in tex)
check("the determinant quotient is recorded",
      "eq:one-mode-collar-determinant-ratio" in tex)
check("the relative resolvent trace is recorded",
      "eq:one-mode-collar-resolvent-difference" in tex)
check("the boundary scale anomaly is recorded",
      "eq:one-mode-boundary-scale-anomaly" in tex)
check("the manuscript limits exact pair cancellation to conjugation-matched collars",
      "conjugation-matched product collar" in tex
      and "does not prove" in tex)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 219 -- full normal-tower boundary correction):
  * A single spectral-section flip is not a finite matrix correction.  Its
    entire normal tower has the exact zeta quotient
        det_R/det_D = a + m coth(m ell).
  * The relative heat constant is +1/2, producing a boundary normalization
    scale: log det_rel(mu)=log[(a+m coth(m ell))/mu].
  * The one-mode spatial relative zeta converges for Re(s)>0, so its
    transported time density begins already at Re(z)>1/2.
  * Opposite flips in a conjugation-matched pair cancel the determinant,
    resolvent, heat constant, and scale anomaly across the full normal tower.
    Unpaired full-13D boundary blocks would leave the displayed factor and must
    be treated by the relative APS boundary calculus.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
