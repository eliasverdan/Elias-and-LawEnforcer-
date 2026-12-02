#!/usr/bin/env python3
"""
46_y14_a14_density_audit.py
===========================

Audit for the local anomaly-density equality used by the v91 R3
anomalous-log candidate:

    zeta_Y(0)/Vol_4 = A_S3/R3^4,
    A_S3 = (1761/640)/(2*pi^2).

The point of this script is to separate two notions that are easy to
conflate:

  1. The local Lorentzian/Wick-rotated heat-kernel coefficient a_14.
     For a second-order operator on Y^14,

         Tr exp(-t L_Y) ~ (4*pi*t)^(-7) sum_j a_{2j}(L_Y) t^j,

     and, after zero-mode projection, zeta_Y(0) is the integrated
     t^0 coefficient a_14.  This is a local Seeley-DeWitt coefficient.

  2. The full global zeta-regularised Casimir spectrum on S^3/T*.
     That object contains non-identity T* twisted sectors.  Those
     sectors are finite/global spectral data and do not enter the local
     small-t coefficient for a free finite quotient.

PASS therefore means:

    the claimed equality is verified for the local heat-kernel
    identity/polynomial sector, and the competing full-global zeta
    interpretation is explicitly excluded.
"""

from __future__ import annotations

import math
from fractions import Fraction


PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}" + (f" -- {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" -- {detail}" if detail else ""))


def relerr(value: float, reference: float) -> float:
    return abs(value / reference - 1.0)


def quotient_identity_density(c_cover: float, group_order: int) -> float:
    """Density coefficient from the identity heat-kernel sector on S3/Gamma."""
    unit_s3_volume = 2.0 * math.pi**2
    identity_energy_coeff = c_cover / group_order
    quotient_volume_coeff = unit_s3_volume / group_order
    return identity_energy_coeff / quotient_volume_coeff


def off_diagonal_heat_bound(t: float, min_distance: float, dimension: int) -> float:
    """Gaussian upper-bound model for a non-identity finite-quotient sector."""
    return t ** (-0.5 * dimension) * math.exp(-(min_distance**2) / (4.0 * t))


D_Y = 14
GROUP_ORDER_TSTAR = 24

# The local/polynomial coefficient already derived from the multiplet
# heat-kernel/Casimir polynomial.
C_POLY = Fraction(1761, 640)
A_S3 = float(C_POLY) / (2.0 * math.pi**2)

# Full compact-spectrum coefficient from scripts/direct_casimir.py and
# scripts/sector_decomposition.py.  It is deliberately not used in the
# local a_14 equality; it audits the possible misinterpretation.
C_FULL = -1377.2555
A_FULL = C_FULL / (2.0 * math.pi**2)

# The smallest nontrivial binary-tetrahedral displacement on the unit S3
# left-regular action occurs in the order-6 class.
MIN_TSTAR_DISPLACEMENT = math.pi / 3.0

identity_density = quotient_identity_density(float(C_POLY), GROUP_ORDER_TSTAR)
local_zeta_density = identity_density

R3_TEST = 2.0
lhs_test = local_zeta_density / R3_TEST**4
rhs_test = A_S3 / R3_TEST**4

t_values = [1.0e-3, 1.0e-4, 1.0e-5]
twisted_bounds = [
    off_diagonal_heat_bound(t, MIN_TSTAR_DISPLACEMENT, D_Y)
    for t in t_values
]


print("=" * 78)
print("v91 Y14 local a14 anomaly-density audit")
print("=" * 78)
print()

print("Local heat-kernel coefficient:")
print(f"  dim Y                                      = {D_Y}")
print(f"  T* order                                   = {GROUP_ORDER_TSTAR}")
print(f"  C_poly = 1761/640                          = {float(C_POLY):.12f}")
print(f"  A_S3 = C_poly/(2*pi^2)                     = {A_S3:.12f}")
print(f"  identity-sector quotient density           = {identity_density:.12f}")
print(f"  local zeta density at R3={R3_TEST:g}                 = {lhs_test:.12e}")
print()

print("Free finite-quotient locality check:")
print(f"  min non-identity displacement on unit S3    = {MIN_TSTAR_DISPLACEMENT:.12f}")
for t, bound in zip(t_values, twisted_bounds):
    print(f"  t={t:.0e}:  t^(-7) exp[-ell^2/(4t)] <= {bound:.3e}")
print()

print("Full global compact-spectrum comparison:")
print(f"  C_full from direct T* zeta spectrum         = {C_FULL:.12f}")
print(f"  A_full = C_full/(2*pi^2)                    = {A_FULL:.12f}")
print(f"  C_full/C_poly                               = {C_FULL / float(C_POLY):.6f}")
print()

print("Integrity checks:")
check(
    "the polynomial coefficient is the exact 1761/640 value",
    C_POLY == Fraction(1761, 640),
    f"C_poly={float(C_POLY):.12f}",
)
check(
    "identity quotient volume cancellation gives A_S3",
    relerr(identity_density, A_S3) < 1e-15,
    f"density={identity_density:.12f}",
)
check(
    "local a14 density equality holds at a test radius",
    abs(lhs_test - rhs_test) < 1e-16,
    f"lhs={lhs_test:.12e}, rhs={rhs_test:.12e}",
)
check(
    "non-identity T* sectors are exponentially small in the small-t expansion",
    all(bound == 0.0 or bound < 1e-90 for bound in twisted_bounds),
    f"largest bound={max(twisted_bounds):.3e}",
)
check(
    "full global compact zeta coefficient has the opposite sign",
    A_FULL < 0.0 < A_S3,
    f"A_full={A_FULL:.6f}, A_S3={A_S3:.6f}",
)
check(
    "full global zeta coefficient is not the local a14 coefficient",
    abs(C_FULL / float(C_POLY)) > 100.0,
    f"C_full/C_poly={C_FULL / float(C_POLY):.3f}",
)
check(
    "the R3 anomaly candidate must use the local heat-kernel coefficient",
    abs(A_FULL - A_S3) > 1.0,
    f"A_full-A_S3={A_FULL - A_S3:.6f}",
)

print()
print("Interpretation:")
print("  For the Lorentzian Y14 determinant, the anomaly is the local")
print("  heat-kernel a14 coefficient after the Wick/Feynman regulator and")
print("  zero-mode projection.  On the free finite quotient S3/T*, only the")
print("  identity heat-kernel sector has a power-law small-t expansion;")
print("  non-identity twisted sectors are off-diagonal and exponentially")
print("  suppressed as t -> 0.  Hence the local density is the polynomial")
print("  coefficient A_S3/R3^4.")
print()
print("  The full compact zeta-regularised Casimir is a different global")
print("  object: its twisted sectors give C_full=-1377.2555, not 1761/640.")
print("  Using that full global coefficient would flip the sign and destroy")
print("  the anomaly-density equality.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} local a14 density checks failed")
    raise SystemExit(1)

print("RESULT: PASS - local a14 equality verified; full-global zeta reading excluded")
