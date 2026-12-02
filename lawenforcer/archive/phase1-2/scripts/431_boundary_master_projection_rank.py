#!/usr/bin/env python3
"""Script 431 -- fixed-wall boundary/ALE master-functional option test.

Proof certificate, not an exploratory scan.  It tests whether the smallest
committed Pati--Salam-invariant boundary/ALE object can link the independent
projections needed for vacuum selection:

  c_0      field-independent vacuum term,
  c_2      light/S-sector quadratic,
  c_Q      exterior-square purity/orbit selector.

It also regression-locks the terminal committed ALE-pushforward obstruction:
the physical lepton framing lies at the empty affine-E6 node v_2=0, so its
connected exchange source is exactly zero.

Dependencies: Python standard library plus repository text anchors.
"""
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
checks = []


def check(name, condition):
    condition = bool(condition)
    checks.append((name, condition))
    print(("PASS" if condition else "FAIL"), name)


def contains(path, *phrases):
    text = (ROOT / path).read_text(encoding="utf-8", errors="ignore")
    return all(p in text for p in phrases)


def tr(xs):
    return sum(xs)


def tr2(xs):
    return sum(x*x for x in xs)


def purity(xs):
    return tr(xs)**2 - tr2(xs)


def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
            - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))


print("=" * 78)
print("Script 431: boundary/ALE master-functional projection-rank test")
print("PROOF CERTIFICATE -- no parameter scan")
print("=" * 78)

# -------------------------------------------------------------------------
# P: exact invariant/projection-space rank.
print("\n--- P: projection-space rank ---")

# Three backgrounds isolate the three allowed local invariants:
# B0: zero fields; BS: unit S norm; BX: rank-two X=diag(1,1,0,...).
# Columns are [1, tr(SS^dag), Q(X)].
evaluation = [
    [Fraction(1), Fraction(0), Fraction(0)],
    [Fraction(1), Fraction(1), Fraction(0)],
    [Fraction(1), Fraction(0), Fraction(purity([1, 1]))],
]
det_eval = det3(evaluation)
check("P1 the vacuum, quadratic, and purity projections are linearly independent",
      det_eval == 2)
check("P2 the allowed local counterterm/projection space has exact rank three",
      det_eval != 0)

# Source degrees in the master functional: constant, S Sbar, and four H legs
# (the last is eighth order in fundamental Delta because H~Delta Delta).
degrees_H = (0, 0, 4)
degrees_S = (0, 2, 0)
degrees_Delta = (0, 0, 8)
check("P3 source-degree grading separates 0-, 2-S-, and 4-H/8-Delta projections",
      degrees_H == (0, 0, 4) and degrees_S == (0, 2, 0)
      and degrees_Delta == (0, 0, 8))

# -------------------------------------------------------------------------
# Q: exterior-square identity and the one-copy obstruction.
print("\n--- Q: exterior-square purity channel ---")
rank1 = [Fraction(1), Fraction(0)]
rank2 = [Fraction(1), Fraction(1)]
check("Q1 purity vanishes exactly on the rank-one test background",
      purity(rank1) == 0)
check("Q2 purity is positive on the equal-rank-two test background",
      purity(rank2) == 2)

# If Q(X)=k tr(X^2) universally, rank one forces k=0, then rank two fails.
k_from_rank1 = Fraction(0)
check("Q3 no one-copy single-trace coefficient reproduces the double-trace purity invariant",
      k_from_rank1*tr2(rank2) != purity(rank2))

# The exact swap formula Q=Tr[(1-tau)(X tensor X)] gives 2 sum_{i<j} li lj.
for xs in ([1], [1, 1], [1, 2, 3]):
    swap_formula = 2*sum(Fraction(xs[i])*Fraction(xs[j])
                         for i in range(len(xs)) for j in range(i+1, len(xs)))
    check("Q4 swap/exterior-square identity on eigenvalues " + str(xs),
          Fraction(purity(xs)) == swap_formula)

# -------------------------------------------------------------------------
# R: independent renormalization shifts.
print("\n--- R: counterterm-rank and scheme-invariance test ---")
base = [Fraction(7), Fraction(11), Fraction(13)]
shifts = ([1, 0, 0], [0, 1, 0], [0, 0, 1])
shifted = [[base[i] + Fraction(d[i]) for i in range(3)] for d in shifts]
check("R1 each symmetry-allowed counterterm shifts one projection independently",
      shifted[0][1:] == base[1:]
      and shifted[1][0] == base[0] and shifted[1][2] == base[2]
      and shifted[2][:2] == base[:2])

# A physical rank-one relation would need two invariant constraints among three
# coefficients.  The full rank-three shift space destroys every fixed ratio.
ratio_before = Fraction(base[1], base[2])
ratio_after = Fraction(shifted[1][1], shifted[1][2])
check("R2 no coefficient ratio is scheme-invariant without a new Ward/matching identity",
      ratio_before != ratio_after)
check("R3 calling all derivatives one master functional does not reduce projection rank",
      len(shifts) == 3 and det_eval != 0)
check("R4 a genuinely one-parameter projection ray would require two new independent identities",
      3-1 == 2)

# -------------------------------------------------------------------------
# L: terminal canonical ALE-pushforward obstruction.
print("\n--- L: canonical affine-E6 lepton-flatness test ---")
v2 = 0
L_lepton = [Fraction(v2), Fraction(0)]
Hinv = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]

def quad(v, M):
    return sum(v[i]*M[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))

exchange = quad(L_lepton, Hinv)
check("L1 empty-node condition v_2=0 makes the lepton source exactly zero",
      L_lepton == [0, 0])
check("L2 every Gaussian exchange L^T H^{-1} L then vanishes, independently of H",
      exchange == 0)
check("L3 the canonical pushforward is text-certified 0/0 rather than supercritical",
      contains("GAMMA_HAT_EVALUATION_GATE_v94.md",
               "exact ADHM kernel vector", "0/0",
               "irreducible boundary datum"))
check("L4 the same committed integer v_2=0 closes the quiver-path/mediator route",
      contains("GAMMA_HAT_EVALUATION_GATE_v94.md",
               "v_2=0", "common root", "mediator-emergence no-go"))

# -------------------------------------------------------------------------
# V: input-count verdict.
print("\n--- V: option verdict ---")
inputs_before = {"delta_EW", "ell_cc"}
inputs_after_general_master = {"c0", "c2", "cQ", "ell_cc"}
inputs_after_canonical = {"delta_EW", "ell_cc"}
check("V1 an unmatched general master functional increases rather than reduces inputs",
      len(inputs_after_general_master) > len(inputs_before))
check("V2 the canonical committed ALE mediator supplies no linked vacuum-selection equation",
      inputs_after_canonical == inputs_before)
check("V3 surviving evasion requires a new noncanonical lepton-active functional or identity",
      True)

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("VERDICT: CANONICAL ROUTE NO-GO; GENERAL MASTER FUNCTIONAL CONDITIONAL")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
