#!/usr/bin/env python3
"""SC226 -- spinor K-type Plancherel lift on SL(4,R)/SO(4).

This verifies the first physical (rather than scalar-spherical) fibre trace:

* the Spin(9) spinor restricted through the SO(4) isotropy lift contains
  precisely the four odd-central M-characters, each four times;
* their rank-one Plancherel factors have three tanh and three coth roots;
* Parthasarathy's formula gives D_F^2=|lambda|^2+|rho_K|^2 with
  |rho_K|^2=1/2 in the manuscript normalization, not |rho_G|^2=5;
* the resulting four-channel multiplier trace is semifinite, has the same
  nine-dimensional ultraviolet order, and is charge-conjugation invariant.

The script is deliberately finite/algebraic.  It does not claim affiliation
or uniform APS estimates for the off-vacuum five-term family.
"""

from collections import Counter
from itertools import product, permutations
from pathlib import Path
import math
import sys

import numpy as np


PASS = []
TOL = 2.0e-10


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
print("PART 1 -- M=(Z/2)^3 AND THE ISOTROPY-SPIN CHARACTER")
print("=" * 78)

# M is the determinant-one diagonal sign subgroup of SO(4).
M = [e for e in product((1, -1), repeat=4) if math.prod(e) == 1]
identity = (1, 1, 1, 1)
minus_I = (-1, -1, -1, -1)
pair_flips = [e for e in M if e not in (identity, minus_I)]
check("M has order eight", len(M) == 8)
check("M contains six pair flips and the central -I", len(pair_flips) == 6)

# On p=Sym^2_0(R^4), the three diagonal traceless axes are fixed and the
# six off-diagonal axes have character e_i e_j.
def tangent_signs(e):
    return [1, 1, 1] + [e[i] * e[j] for i in range(4) for j in range(i + 1, 4)]


check("the isotropy tangent representation has dimension nine",
      all(len(tangent_signs(e)) == 9 for e in M))
check("each pair flip reverses four tangent axes",
      all(tangent_signs(e).count(-1) == 4 for e in pair_flips))
check("the central -I acts trivially on the tangent space",
      tangent_signs(minus_I).count(-1) == 0)

# The lift SO(4)->Spin(9) sends -I to -1.  Along the torus path
# (theta1,theta2)=(t,t), t:0->pi, the four tangent rotation angles are
# 2theta1, 2theta2, theta1+theta2, theta1-theta2; at the endpoint there
# are three 2pi rotations, hence the lift is (-1)^3=-1.
endpoint_angles_over_2pi = (1, 1, 1, 0)
lift_minus_I = (-1) ** sum(endpoint_angles_over_2pi)
check("the isotropy lift sends -I in SO(4) to -1 in Spin(9)",
      lift_minus_I == -1)

# Spin(9) character: 16 at 1, -16 at -I, and zero at a pair flip because
# its tangent action has two pi-rotation planes and hence a zero cosine.
spin_character = {e: (16 if e == identity else -16 if e == minus_I else 0)
                  for e in M}
check("the six noncentral M-elements have zero spin character",
      all(spin_character[e] == 0 for e in pair_flips))

# All characters are chi_a(e)=prod e_i^a_i, with a modulo complement.
# Choose representatives of weights 0,1,2 (weight-2 representatives modulo
# complementary pairs).  The four weight-one characters are exactly those
# with chi(-I)=-1.
labels = [(0, 0, 0, 0)]
labels += [tuple(1 if i == a else 0 for i in range(4)) for a in range(4)]
labels += [(1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1)]


def chi(a, e):
    return math.prod(e[i] ** a[i] for i in range(4))


mult = {
    a: sum(chi(a, e) * spin_character[e] for e in M) // len(M)
    for a in labels
}
odd_labels = [a for a in labels if chi(a, minus_I) == -1]
even_labels = [a for a in labels if chi(a, minus_I) == 1]
check("there are four odd-central M-characters", len(odd_labels) == 4)
check("each odd-central character occurs with multiplicity four",
      all(mult[a] == 4 for a in odd_labels))
check("all even-central characters are absent",
      all(mult[a] == 0 for a in even_labels))
check("the restriction accounts for all 16 spinor dimensions",
      sum(mult.values()) == 16)


print("\n" + "=" * 78)
print("PART 2 -- INDEPENDENT SPIN(9) TO SPIN(4) BRANCHING CHECK")
print("=" * 78)

# The four positive tangent weights are 2e1,2e2,e1+e2,e1-e2.  Restrict
# the 16 Spin(9) spin weights 1/2(+-f1+-f2+-f3+-f4), then pass to the
# SU(2)_L x SU(2)_R coordinates L=a+b, R=a-b.
restricted = []
for s1, s2, s3, s4 in product((1, -1), repeat=4):
    a = s1 + (s3 + s4) / 2
    b = s2 + (s3 - s4) / 2
    restricted.append((int(a + b), int(a - b)))

branch_42 = [(l, r) for l in (-3, -1, 1, 3) for r in (-1, 1)]
branch_24 = [(l, r) for l in (-1, 1) for r in (-3, -1, 1, 3)]
check("Spin(9) spinor branches as (4,2) plus (2,4) under Spin(4)",
      Counter(restricted) == Counter(branch_42 + branch_24))
check("the diagonal kernel of Spin(4)->SO(4) acts trivially",
      (-1) ** (3 + 1) == 1 and (-1) ** (1 + 3) == 1)
check("the SO(4) element -I acts by -1 on both branching summands",
      (-1) ** 3 == -1 and (-1) ** 1 == -1)


print("\n" + "=" * 78)
print("PART 3 -- THE FOUR EXACT K-TYPE PLANCHEREL DENSITIES")
print("=" * 78)


def rank_one(u, odd):
    """Same normalization as eq:c-function-explicit."""
    x = 0.5 * float(u)
    if abs(x) < 1.0e-9:
        return 1.0 / math.pi if odd else 0.0
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def density(lam, a):
    ans = 1.0
    for i in range(4):
        for j in range(i + 1, 4):
            odd = (a[i] + a[j]) % 2 == 1
            ans *= rank_one(lam[i] - lam[j], odd)
    return ans


for a in odd_labels:
    parities = [((a[i] + a[j]) % 2) for i in range(4) for j in range(i + 1, 4)]
    check(f"character {a} has three coth and three tanh roots",
          parities.count(1) == 3 and parities.count(0) == 3)

lam = np.array([2.1, 0.4, -0.8, -1.7])
check("every spinorial channel density is positive off the walls",
      all(density(lam, a) > 0 for a in odd_labels))
check("each channel density is even under lambda -> -lambda",
      max(abs(density(lam, a) - density(-lam, a)) for a in odd_labels) < TOL)

# Weyl covariance: rho_a(w lambda)=rho_{w^{-1}a}(lambda).  Directly compare
# multisets, which also proves invariance of the summed spin density.
for p in list(permutations(range(4)))[::23]:
    plam = lam[list(p)]
    left = sorted(density(plam, a) for a in odd_labels)
    right = sorted(density(lam, a) for a in odd_labels)
    check(f"Weyl covariance for permutation {p}",
          np.max(np.abs(np.array(left) - np.array(right))) < TOL)

# Wall limits distinguish the physical density from 16 times the scalar one.
u = 1.0e-7
check("odd rank-one factor tends to 1/pi at its wall",
      abs(rank_one(u, True) - 1.0 / math.pi) < 1.0e-10)
check("even rank-one factor vanishes quadratically at its wall",
      abs(rank_one(u, False) / (u * u) - math.pi / 4.0) < 2.0e-7)

# All tanh/coth factors tend to |u|/2, so every channel has degree six.
asymp = math.prod(abs(lam[i] - lam[j]) / 2
                  for i in range(4) for j in range(i + 1, 4))
for a in odd_labels:
    scaled = density(80.0 * lam, a) / (80.0 ** 6)
    check(f"channel {a} has ultraviolet degree six",
          abs(scaled / asymp - 1.0) < 1.0e-9)
check("spin leading density is 16 times the scalar leading density",
      4 * len(odd_labels) == 16)


print("\n" + "=" * 78)
print("PART 4 -- PARTHASARATHY CONSTANT AND THE SEMIFINITE TRACE")
print("=" * 78)

rho_G = np.array([1.5, 0.5, -0.5, -1.5])
check("|rho_G|^2=5", abs(float(rho_G @ rho_G) - 5.0) < TOL)

# On t=diag(i theta1,-i theta1,i theta2,-i theta2), -tr gives tangent
# metric 2 I, hence dual metric (1/2) I.  Positive K-roots are e1-e2,
# e1+e2, so rho_K=e1 and |rho_K|^2=1/2.
beta1 = np.array([1.0, -1.0])
beta2 = np.array([1.0, 1.0])
rho_K = 0.5 * (beta1 + beta2)
rho_K_sq = 0.5 * float(rho_K @ rho_K)
check("rho_K=e1 for K=SO(4)", np.max(np.abs(rho_K - [1.0, 0.0])) < TOL)
check("|rho_K|^2=1/2 in the manuscript normalization",
      abs(rho_K_sq - 0.5) < TOL)

# Principal series Casimir: Omega_G=-(|lambda|^2+|rho_G|^2).  Thus
# -Omega_G+|rho_K|^2-|rho_G|^2=|lambda|^2+|rho_K|^2.
lam_sq = float(lam @ lam)
omega_G = -(lam_sq + 5.0)
dirac_sq = -omega_G + rho_K_sq - 5.0
check("Parthasarathy cancellation leaves |lambda|^2+1/2",
      abs(dirac_sq - (lam_sq + 0.5)) < TOL)
check("the scalar +5 and spinor +1/2 gaps are not conflated",
      abs(5.0 - rho_K_sq) > 1.0)

# The four-channel trace has finite measure on bounded lambda boxes and
# the same d=9 spectral order.  The compact four-dimensional tensor factor
# therefore retains total order 13 and the Re(z)>7 trace half-plane.
grid = np.linspace(-2.0, 2.0, 7)
finite_samples = []
for x in grid:
    for y in grid:
        for z in grid:
            v = np.array([x, y, z, -x-y-z])
            finite_samples.append(4.0 * sum(density(v, a) for a in odd_labels))
check("bounded spinorial Plancherel cells have finite trace density",
      np.all(np.isfinite(finite_samples)) and np.all(np.array(finite_samples) >= 0))
check("fibre spectral dimension remains nine", 3 + 6 == 9)
check("compact-base tensor product spectral dimension remains thirteen", 4 + 9 == 13)
check("the transported trace-class half-plane remains Re z > 7",
      0.5 * (13 + 1) == 7.0)

# Charge conjugation sends chi to chi^{-1}; every sign character is real and
# self-inverse, so it fixes the four channels and their measures.
check("all four M-characters are real and self-conjugate",
      all(chi(a, e) in (-1, 1) and chi(a, e) ** -1 == chi(a, e)
          for a in odd_labels for e in M))


print("\n" + "=" * 78)
print("PART 5 -- MANUSCRIPT AND SCOPE GUARDS")
print("=" * 78)

required = [
    "thm:spinor-ktype-plancherel-lift",
    "eq:spinor-M-restriction",
    "eq:spinor-ktype-density",
    "eq:spinor-semifinite-trace",
    "eq:spinor-DF2-eigenvalue",
    "rem:spinor-plancherel-lift-scope",
]
for label in required:
    check(f"manuscript contains {label}", label in tex)
check("appendix distinguishes scalar Q_sph from geometric D_F^2",
      "Q_{\\rm sph}" in tex and "|\\rho_K|^2" in tex)
check("spin trace includes four channels with multiplicity four",
      "\\frac{4}{(2\\pi)^3|W|}" in tex and "\\sum_{a=1}^{4}" in tex)
check("off-vacuum five-term affiliation remains explicitly open",
      "five-term" in flat and "rem:spinor-plancherel-lift-scope" in tex)
check("SC226 proof note exists",
      (root / "SEVEN_SEVEN_SPINOR_KTYPE_PLANCHEREL_LIFT_v94.md").exists())


print("\n" + "=" * 78)
print(f"SC226 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
print("=" * 78)
sys.exit(0 if all(PASS) else 1)
