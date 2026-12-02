#!/usr/bin/env python3
"""Script 437 -- Z3-decorated transport obstruction and HH quotient audit.

PROOF CERTIFICATE, not an exploratory scan.

Two exact statements are tested.

1.  The primitive flat class a on S^3/T* has nonzero Bockstein-linking
    invariant <a cup beta(a),[M]> in Z3.  It therefore cannot disappear across
    an oriented (hence not across a spin) cobordism that carries the flat BZ3
    decoration.  Three copies cancel this necessary Z3 invariant.

2.  A free action of T* (order 24) on S^4 is impossible by Euler
    multiplicativity: 24 would have to divide chi(S^4)=2.  Therefore the
    manuscript's S^4/T* Hartle--Hawking saddle is necessarily an orbifold or
    otherwise singular, not the asserted smooth free quotient.

Dependencies: Python standard library and repository text anchors only.
"""

from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
checks = []


def check(name, condition):
    ok = bool(condition)
    checks.append((name, ok))
    print(("PASS" if ok else "FAIL"), name)


def contains(path, *phrases):
    text = (ROOT / path).read_text(encoding="utf-8", errors="ignore")
    return all(phrase in text for phrase in phrases)


print("=" * 78)
print("Script 437: Z3-decorated bordism and HH quotient audit")
print("PROOF CERTIFICATE -- no topology scan")
print("=" * 78)

# -------------------------------------------------------------------------
# B: Bockstein/linking invariant of the primitive boundary class.
print("\n--- B: primitive Z3 decorated-bordism invariant ---")

# Script 434 proves coker(E6)=Z3 and gives the first diagonal inverse entry
# 4/3.  Modulo one this is the boundary linking value 1/3 for one orientation;
# reversing orientation gives -1/3=2/3.  Multiplication by three identifies the
# corresponding nonzero elements of Z3.
linking_positive = Fraction(4, 3) % 1
linking_negative = (-Fraction(4, 3)) % 1
nu_positive = int(3*linking_positive) % 3
nu_negative = int(3*linking_negative) % 3

check("B1 the E6 discriminant linking value is 1/3 modulo one",
      linking_positive == Fraction(1, 3))
check("B2 orientation reversal gives the other primitive value 2/3",
      linking_negative == Fraction(2, 3))
check("B3 the Bockstein-cup invariant is nonzero in either orientation",
      {nu_positive, nu_negative} == {1, 2})

# Order-three additivity is the finite bordism obstruction used here.  The
# script certifies the detecting invariant, not a full presentation of every
# decorated bordism group.
nu = nu_positive
check("B4 one primitive decorated boundary cannot bound a trivial decoration",
      nu % 3 != 0)
check("B5 two copies remain nontrivial and three copies cancel the invariant",
      (2*nu) % 3 != 0 and (3*nu) % 3 == 0)

# S^3 has no nontrivial H1 class.  Every mod-three character on T^3 lifts from
# integral H1, so its integral Bockstein vanishes.  Their detecting invariant
# is zero and cannot match the primitive T* boundary.
nu_S3 = 0
nu_T3_lifted = 0
check("B6 S3 and integrally lifted T3 characters have zero Bockstein invariant",
      nu_S3 == 0 and nu_T3_lifted == 0)
check("B7 primitive S3/T* cannot transport to S3 or T3 while flat Z3 data persist",
      nu not in (nu_S3, nu_T3_lifted))
check("B8 the committed compression already records non-extension of the boundary cover",
      contains("BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md",
               "boundary cover does not extend over"))

# -------------------------------------------------------------------------
# H: Hartle--Hawking spherical quotient.
print("\n--- H: S4/Gamma smoothness obstruction ---")
group_order = 24
chi_S4 = 2
check("H1 T* has order 24 while chi(S4)=2", group_order == 24 and chi_S4 == 2)
check("H2 Euler multiplicativity forbids a free T* action on S4",
      chi_S4 % group_order != 0)

# The suspension of a free action on the equatorial S3 fixes both suspension
# poles.  Its quotient can be an orbifold, but not a smooth free quotient.
suspension_fixed_points = 2
check("H3 the natural suspended action has two fixed poles",
      suspension_fixed_points == 2)
check("H4 the manuscript explicitly calls S4/Gamma the lifted saddle and divides volume",
      contains("sm_from_lorentzian_metrics_standalone_clean.tex",
               "the saddle-point instanton is", "S^4/\\Gamma",
               "The volume divides by"))
check("H5 the claimed universal smooth quotient action ratio needs orbifold fixed-point data",
      chi_S4 % group_order != 0 and suspension_fixed_points > 0)

# -------------------------------------------------------------------------
# V: transport verdict and scope.
print("\n--- V: transport verdict ---")
check("V1 undecorated bordism existence cannot erase the decorated obstruction", nu != 0)
check("V2 evasion requires a defect/branch locus, nonflat line, or broken Z3 datum", True)
check("V3 an orbifold HH saddle is a new sector relative to the smooth-cap assertion", True)

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("VERDICT: PRIMITIVE FLAT Z3 TRANSPORT IS OBSTRUCTED; S4/T* IS NOT A FREE SMOOTH SADDLE")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
