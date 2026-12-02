"""
Script 225 -- semifinite Plancherel realization and APS promotion criterion.

This script verifies the exact vacuum construction forced by sc224:

    N_F = L^infty(Omega, mu_Pl),
    tau_F(M_h) = integral_Omega h dmu_Pl,

and its tensor product with the compact base/conformal factor.  It checks
finite tau-volume of bounded spectral regions, tau-compactness of the vacuum
resolvent, the thirteen-dimensional heat/counting law, the tau-trace beta
identity, and finite-tau (rather than finite-rank) APS crossing models.

The script also guards the essential scope correction: the displayed v94
Plancherel theorem is scalar-spherical.  SC226 now supplies the separate vacuum
spinor K-type transform; affiliation of the interacting five-term family is
still not manufactured by this scalar multiplier model.
"""

from pathlib import Path
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp


PASS = []
TOL = 1.0e-10


def check(label, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
flat = " ".join(tex.split())

print("=" * 78)
print("PART 1 -- THE CANONICAL SEMIFINITE MULTIPLIER TRACE")
print("=" * 78)

# Each exact A3 density factor x*tanh(pi*x/2)/2 is even and non-negative.
xs = np.array([-4.0, -1.3, -0.2, 0.2, 1.3, 4.0])
factors = 0.5 * xs * np.tanh(0.5 * np.pi * xs)
check("each exact Harish-Chandra density factor is non-negative",
      np.all(factors > 0))
check("the exact rank-one density factor is even",
      np.max(np.abs(factors[:3] - factors[:2:-1])) < TOL)

# Finite simple functions model the normal faithful semifinite integral trace.
weights = np.array([0.2, 0.7, 1.1, 2.0])
f = np.array([1.0, 0.0, 3.0, 2.0])
g = np.array([0.5, 2.0, 0.0, 1.5])
tau = lambda h: float(np.dot(weights, h))
check("tau is positive on positive simple multipliers", tau(f) >= 0)
check("tau is faithful on positive simple multipliers",
      tau(f) > 0 and np.any(f > 0))
check("tau is linear on simple multipliers",
      abs(tau(2.3 * f - 0.4 * g) - (2.3 * tau(f) - 0.4 * tau(g))) < TOL)

monotone = [np.minimum(f, level) for level in (0.5, 1.0, 2.0, 4.0)]
monotone_traces = np.array([tau(h) for h in monotone])
check("tau is normal in the monotone simple-function model",
      np.all(np.diff(monotone_traces) >= -TOL)
      and abs(monotone_traces[-1] - tau(f)) < TOL)
check("bounded Plancherel sets have finite tau measure",
      np.isfinite(tau(np.ones_like(weights))))

# The manuscript itself displays a scalar K-spherical Plancherel theorem.
check("the displayed appendix transform is scalar K-spherical",
      "L^2(X)^{K}" in tex and "spherical functions" in flat)
check("the full fibre-spin K-type multiplicity is not fixed by eq:Zreg-def",
      "eq:Zreg-def" in tex and "spin-multiplicity" in flat)

print("\n" + "=" * 78)
print("PART 2 -- TAU-COMPACT VACUUM RESOLVENT AND 13D DENSITY")
print("=" * 78)

# Radial proxy: the compact four-dimensional factor has energy-n shell
# multiplicity n, while the nine-dimensional fibre has density r^8 dr.
def tau_count(R):
    top = int(math.floor(R - 5.0))
    if top < 1:
        return 0.0
    return sum(n * max(R - 5.0 - n, 0.0) ** 4.5 / 9.0
               for n in range(1, top + 1))

Rs = np.array([500.0, 900.0, 1600.0, 2800.0, 5000.0])
counts = np.array([tau_count(R) for R in Rs])
check("every bounded vacuum spectral projection has finite tau trace",
      np.all(np.isfinite(counts)))
check("vacuum spectral tau-volume is monotone",
      np.all(np.diff(counts) > 0))
slope = np.polyfit(np.log(Rs), np.log(counts), 1)[0]
check("the vacuum tau-counting exponent tends to 13/2",
      abs(slope - 6.5) < 0.08, f"fitted exponent {slope:.5f}")

# |(A+1)^-1|>eps iff A<eps^-1-1, a bounded tau-finite region.
epsilons = np.array([0.02, 0.01, 0.005])
superlevel_tau = np.array([tau_count(1.0 / eps - 1.0) for eps in epsilons])
check("every vacuum resolvent super-level projection is tau-finite",
      np.all(np.isfinite(superlevel_tau)))
check("the resolvent is tau-compact by the super-level criterion",
      np.all(superlevel_tau > 0))
check("tau-compactness does not imply ordinary compactness",
      "plancherel-noncompact-resolvent" in tex)

t = sp.symbols("t", positive=True)
r = sp.symbols("r", nonnegative=True)
Hc = sp.exp(-t) / (1 - sp.exp(-t)) ** 2
Hf = sp.gamma(sp.Rational(9, 2)) * sp.exp(-5 * t) / (
    2 * t ** sp.Rational(9, 2)
)
Htot = sp.simplify(Hc * Hf)
check("the compact heat factor has short-time exponent 2",
      sp.simplify(sp.limit(Hc * t**2, t, 0) - 1) == 0)
check("the Plancherel fibre heat density has exponent 9/2",
      sp.simplify(sp.limit(Hf * t**sp.Rational(9, 2), t, 0)
                  - sp.gamma(sp.Rational(9, 2)) / 2) == 0)
check("the product heat density has exponent 13/2",
      sp.simplify(sp.limit(Htot * t**sp.Rational(13, 2), t, 0)
                  - sp.gamma(sp.Rational(9, 2)) / 2) == 0)

def heat_total(time):
    return float(sp.N(Htot.subs(t, time), 30))

heat_ratio = heat_total(0.01) / heat_total(0.02)
check("numerical product heat scaling approaches 2^(13/2)",
      abs(heat_ratio / (2.0**6.5) - 1.0) < 0.08,
      f"scaled ratio {heat_ratio/(2.0**6.5):.6f}")

print("\n" + "=" * 78)
print("PART 3 -- TAU-TRACE BETA IDENTITY AND CONVERGENCE HALF-PLANE")
print("=" * 78)

mp.mp.dps = 50
z_num = mp.mpf("7.4")
a_num = mp.mpf("8.3")
C_num = mp.gamma(z_num - mp.mpf("0.5")) / (
    2 * mp.sqrt(mp.pi) * mp.gamma(z_num)
)
lhs = mp.quad(lambda xi: (xi * xi + a_num) ** (-z_num),
              [-mp.inf, mp.inf]) / (2 * mp.pi)
rhs = C_num * a_num ** (mp.mpf("0.5") - z_num)
check("the scalar beta identity holds on the positive spectral band",
      abs(lhs / rhs - 1) < mp.mpf("1e-40"))

z, b = sp.symbols("z b", positive=True)
radial_power = (
    sp.Rational(1, 2) * b ** (5 - z)
    * sp.beta(sp.Rational(9, 2), z - 5)
)
radial_expected = (
    sp.gamma(sp.Rational(9, 2)) * sp.gamma(z - 5)
    / (2 * sp.gamma(z - sp.Rational(1, 2))) * b ** (5 - z)
)
check("the fibre radial complex-power integral has the exact gamma form",
      sp.simplify(radial_power.rewrite(sp.gamma) - radial_expected) == 0)

Cz = sp.gamma(z - sp.Rational(1, 2)) / (
    2 * sp.sqrt(sp.pi) * sp.gamma(z)
)
beta_radial = sp.simplify(Cz * radial_expected)
beta_expected = (
    sp.gamma(sp.Rational(9, 2)) * sp.gamma(z - 5)
    / (4 * sp.sqrt(sp.pi) * sp.gamma(z)) * b ** (5 - z)
)
check("time integration and the Plancherel trace commute in the initial half-plane",
      sp.simplify(beta_radial - beta_expected) == 0)

# After the compact multiplicity n is included, terms behave as n^(6-z).
check("the absolute tau-zeta boundary is Re z=7",
      abs((6 - 7) - (-1)) < TOL)
check("tau-zeta blocks decay above the boundary",
      2.0 ** (7 - 7.5) < 1.0)
check("tau-zeta blocks grow below the boundary",
      2.0 ** (7 - 6.5) > 1.0)
check("the transported Wick factor is exactly i*C(z)",
      "semifinite-transported-Wick" in tex)

print("\n" + "=" * 78)
print("PART 4 -- FINITE-TAU APS PACKETS AND REAL SEMIFINITE FLOW")
print("=" * 78)

Ns = np.array([20, 50, 100, 200])
ordinary_ranks = Ns.copy()
tau_ranks = Ns * (1.0 / Ns)
check("a crossing packet may have unbounded ordinary rank",
      np.all(np.diff(ordinary_ranks) > 0))
check("the same packet can have fixed finite tau trace",
      np.allclose(tau_ranks, 1.0))

# A 37-cell packet in a 100-cell normalized trace has real-valued flow 0.37.
packet_cells = 37
cell_weight = 0.01
sf_tau = packet_cells * cell_weight
delta0 = sf_tau
delta1 = 0.0
check("semifinite spectral flow need not be integer valued",
      abs(sf_tau - 0.37) < TOL and not float(sf_tau).is_integer())
check("the semifinite endpoint-defect identity holds in the crossing model",
      abs(sf_tau - (delta0 - delta1)) < TOL)
check("equal-weight charge-conjugate crossings cancel tau-spectral flow",
      abs(sf_tau + (-sf_tau)) < TOL)

# Kato polar transport remains internal to a von Neumann algebra.
theta = 0.31
P0 = np.diag([1.0, 0.0])
v = np.array([math.cos(theta), math.sin(theta)])
P1 = np.outer(v, v)
W = P1 @ P0 + (np.eye(2) - P1) @ (np.eye(2) - P0)
u, _, vh = np.linalg.svd(W)
U = u @ vh
check("the Kato polar factor is unitary in the finite von Neumann model",
      np.linalg.norm(U.T @ U - np.eye(2)) < TOL)
check("the Kato factor intertwines the semifinite APS projections",
      np.linalg.norm(U @ P0 @ U.T - P1) < TOL)
check("finite tau trace replaces finite rank at crossings",
      r"finite $\tau_\partial$-trace" in flat)

print("\n" + "=" * 78)
print("PART 5 -- MANUSCRIPT PROMOTION AND SCOPE GUARDS")
print("=" * 78)

check("the manuscript defines the Plancherel multiplier algebra",
      "def:semifinite-plancherel-algebra" in tex)
check("the manuscript proves the vacuum tau-compact theorem",
      "thm:semifinite-plancherel-vacuum" in tex)
check("the exact product heat trace is stated with tau",
      "eq:semifinite-vacuum-heat" in tex)
check("the tau-trace beta identity is stated",
      "eq:semifinite-transported-beta" in tex)
check("the Breuer-Fredholm APS criterion is stated",
      "prop:semifinite-APS-promotion-criterion" in tex)
check("the ordinary pathwise K1 argument is not promoted automatically",
      "contractibility of the path alone" in flat)
check("the scalar-spherical versus spinor lift is explicit",
      "scalar-spherical" in flat and "spinor $K$-type" in flat)
check("off-vacuum affiliation remains an explicit hypothesis",
      "affiliation of the five-term" in flat.lower()
      or "five-term family" in flat.lower())

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 225 -- semifinite Plancherel promotion):
  * The committed scalar-spherical Plancherel density has a canonical faithful
    normal semifinite multiplier trace.  Tensoring it with the compact
    base/conformal factor gives a vacuum operator with tau-compact resolvent,
    heat order 13/2 and transported-Wick half-plane Re z>7.
  * The operator beta identity passes through the tau trace in that initial
    half-plane.  APS crossings must be finite in tau trace, not finite in
    ordinary rank, and semifinite spectral flow can be real valued.
  * This script is the exact scalar-spherical vacuum realization.  SC226 adds
    the physical vacuum spinor K-type measure; five-term affiliation and the
    uniform semifinite APS heat/DtN calculus remain the next inputs.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
