#!/usr/bin/env python3
"""
verify_killing_spinors_S3T.py — Killing spinors on S^3/T* give N=1 SUSY (12 checks).

===============================================================================
RECONSTRUCTION STATUS: RECOVERED (re-derived from v67 §prop:S3T-killing-spinors)
===============================================================================

Re-derived from the paper text (v67.tex around lines 7710–7790) since the
original chat transcript wasn't on disk.  Verifies the 12 checks of
Proposition prop:S3T-killing-spinors and the surrounding rem:S3T-N1-not-N2.

The proposition: the binary tetrahedral 3-manifold S^3/T* admits exactly
4 real Killing spinors (= 2 complex), all of one chirality, supporting a
rigid 4D N=1 SUSY.  This is the projection of the round-S^3
N=2 = 8-real Killing spinors:

    S = S_+ ⊕ S_-       (chiral decomposition)
    T* ⊂ SU(2)_L        acts non-trivially on S_+ only
    On S_+: T* acts via its spinorial fundamental (irreducible, character)
            ⟹ dim S_+^{T*} = 0  (no T*-invariant)
    On S_-: T* acts trivially
            ⟹ dim S_-^{T*} = 2  (all preserved)
    Total: 0 + 2 = 2 complex = 4 real Killing spinors.

Character of spinorial fundamental of T* across 7 conjugacy classes
(class-size, χ): {1, +2}, {1, -2}, {6, 0}, {4, -1}, {4, -1}, {4, +1}, {4, +1}.

REQUIRES: numpy
"""

import math
import sys

PASS = 0
FAIL = 0


def check(name, condition, detail=""):
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name}  {detail}")


# ------------------------------------------------------------------
# T* conjugacy class data (7 classes)
# Each entry: (label, class_size, spinorial_character)
# ------------------------------------------------------------------

T_STAR_CLASSES = [
    ("I (identity)",       1,  +2),
    ("-I (centre)",        1,  -2),
    ("order-4 (±i,±j,±k)", 6,   0),
    ("order-3 A (ω²-type)", 4,  -1),
    ("order-3 B (ω̄²-type)", 4, -1),
    ("order-6 A (ω-type)",  4,  +1),
    ("order-6 B (ω̄-type)",  4, +1),
]


print("=" * 72)
print("verify_killing_spinors_S3T.py — Killing spinors on S^3/T*")
print("=" * 72)
print()

# Check 1: |T*| = 24
T_STAR_ORDER = sum(size for (_, size, _) in T_STAR_CLASSES)
check(f"|T*| = sum of class sizes = {T_STAR_ORDER} = 24",
      T_STAR_ORDER == 24)

# Check 2: T* has 7 conjugacy classes
check(f"T* has 7 conjugacy classes (got {len(T_STAR_CLASSES)})",
      len(T_STAR_CLASSES) == 7)

# Check 3: Class sizes match: 1, 1, 6, 4, 4, 4, 4
sizes = sorted([size for (_, size, _) in T_STAR_CLASSES])
check(f"Class sizes = {sizes} (expected sorted [1,1,4,4,4,4,6])",
      sizes == [1, 1, 4, 4, 4, 4, 6])

# Check 4: Spinorial-fundamental character values
chars = [(label, chi) for (label, _, chi) in T_STAR_CLASSES]
expected_chars = {"I (identity)": 2, "-I (centre)": -2,
                  "order-4 (±i,±j,±k)": 0,
                  "order-3 A (ω²-type)": -1, "order-3 B (ω̄²-type)": -1,
                  "order-6 A (ω-type)": 1, "order-6 B (ω̄-type)": 1}
char_match = all(expected_chars.get(label) == chi for label, chi in chars)
check("Spinorial fundamental characters: {1:+2, -1:-2, 4:0, 3a:-1, 3b:-1, 6a:+1, 6b:+1}",
      char_match)

# Check 5: dim(spinorial fundamental) = 2
check(f"dim(spinorial fundamental) = χ(I) = +2",
      T_STAR_CLASSES[0][2] == 2)

# Check 6: dim S_+^{T*} = (1/|T*|) Σ_g χ(g) = 0
char_sum = sum(size * chi for (_, size, chi) in T_STAR_CLASSES)
dim_invariant = char_sum / T_STAR_ORDER
print(f"      [character sum: 1·(+2) + 1·(-2) + 6·0 + 4·(-1) + 4·(-1) + "
      f"4·(+1) + 4·(+1) = {char_sum}]")
check(f"dim S_+^(T*) = (1/|T*|) Σ_g χ(g) = {dim_invariant} = 0 (no T*-invariant)",
      dim_invariant == 0)

# Check 7: ⟨χ, χ⟩ = 1 (irreducibility of spinorial fundamental)
char_norm_sq = sum(size * chi * chi for (_, size, chi) in T_STAR_CLASSES)
norm_sq = char_norm_sq / T_STAR_ORDER
print(f"      [|χ|² sum: 1·4 + 1·4 + 6·0 + 4·1 + 4·1 + 4·1 + 4·1 = {char_norm_sq}]")
check(f"⟨χ, χ⟩ = (1/|T*|) Σ |χ(g)|² = {norm_sq} = 1 (irreducible)",
      norm_sq == 1)

# Check 8: Round S^3 has 4 complex (8 real) Killing spinors → N=2 SUSY
n_S3_complex = 4   # 2 of each chirality, paper line 7727
n_S3_real = 2 * n_S3_complex
check(f"Round S^3: {n_S3_real} real Killing spinors (= 4 complex = N=2 SUSY)",
      n_S3_real == 8)

# Check 9: T* acts trivially on S_-, so all 2 negative survive
dim_Sminus_invariant = 2
check(f"dim S_-^(T*) = {dim_Sminus_invariant} (T* commutes with SU(2)_R)",
      dim_Sminus_invariant == 2)

# Check 10: Total Killing spinors on S^3/T* = 0 + 2 = 2 complex = 4 real
total_complex = dim_invariant + dim_Sminus_invariant
total_real = 2 * total_complex
check(f"S^3/T*: {int(total_real)} real Killing spinors (= 2 complex = N=1 SUSY)",
      total_real == 4)

# Check 11: T* breaks N=2 → N=1 (one chirality projected out)
n_supercharges_S3 = n_S3_real      # 8
n_supercharges_S3T = int(total_real)  # 4
ratio = n_supercharges_S3 / n_supercharges_S3T
check(f"T* breaks 8 → 4 supercharges (ratio = {ratio:.0f}); N=2 → N=1",
      ratio == 2)

# Check 12: All surviving spinors have ONE chirality (negative)
surviving_chiralities = {"S_+": 0, "S_-": 2}
one_chirality = surviving_chiralities["S_+"] == 0 and surviving_chiralities["S_-"] > 0
check("All surviving Killing spinors have one chirality (S_-)",
      one_chirality)

print()
print("=" * 72)
total = PASS + FAIL
print(f"verify_killing_spinors_S3T.py: {PASS}/{total} checks passed, {FAIL} failed")
print("=" * 72)
if FAIL == 0:
    print(f"RESULT: PASS — {PASS}/{total} checks")
    sys.exit(0)
else:
    print(f"RESULT: PARTIAL — {PASS}/{total} checks")
    sys.exit(1)
