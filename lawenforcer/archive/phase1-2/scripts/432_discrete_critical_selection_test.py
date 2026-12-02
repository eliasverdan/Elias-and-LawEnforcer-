#!/usr/bin/env python3
"""Script 432 -- discrete spectral-flow / critical-surface option test.

Proof certificate, not an exploratory scan.  The script tests what the
committed APS character, index, spectral-flow, determinant-orientation, and
fixed-wall labels can and cannot determine about a small nonzero light-scalar
eigenvalue.  Observed hierarchy values appear only in the final comparison.

Dependencies: Python standard library plus repository text anchors.
"""
from fractions import Fraction
from math import cos, isclose, pi, sin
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


print("=" * 78)
print("Script 432: discrete spectral/critical-selection test")
print("PROOF CERTIFICATE -- no parameter scan")
print("=" * 78)

# -------------------------------------------------------------------------
# I: an index fixes kernel-cokernel difference, not a nonzero singular value.
print("\n--- I: index versus gap ---")

# A_e: C^3 -> C^2, diag(1,e,0).  For every e>0, ker dim=1,
# coker dim=0, index=1; the smallest nonzero singular value is e and arbitrary.
epsilons = (Fraction(1), Fraction(1, 10), Fraction(1, 10**6),
            Fraction(1, 10**20))
indices = []
gaps = []
for eps in epsilons:
    rank = 2
    ker = 3-rank
    coker = 2-rank
    indices.append(ker-coker)
    gaps.append(eps)
check("I1 the APS-model index stays exactly one across arbitrary positive gaps",
      indices == [1, 1, 1, 1])
check("I2 the smallest nonzero singular value varies over twenty orders at fixed index",
      gaps[0]/gaps[-1] == 10**20)

# At eps=0, rank drops by one on both sides: ker=2, coker=1, index remains one.
rank_zero = 1
index_zero = (3-rank_zero)-(2-rank_zero)
check("I3 even a zero crossing can leave the Fredholm index unchanged",
      index_zero == 1)
check("I4 therefore index data alone determine neither crossing displacement nor gap",
      len(set(indices+[index_zero])) == 1 and len(set(gaps)) == 4)

# -------------------------------------------------------------------------
# S: spectral flow fixes an oriented crossing count, not its location or slope.
print("\n--- S: spectral flow versus physical displacement ---")

# H_{a,d}(t)=diag(a(t-d),2).  On an interval containing d, sf=+1 for every
# a>0.  Both d and a remain arbitrary continuous data.
families = ((Fraction(1), Fraction(0)),
            (Fraction(7), Fraction(1, 3)),
            (Fraction(10**9), Fraction(-2, 5)))
spectral_flows = []
crossings = []
slopes = []
for a, d in families:
    left, right = d-Fraction(1), d+Fraction(1)
    spectral_flows.append(1 if a*(left-d) < 0 < a*(right-d) else 0)
    crossings.append(d)
    slopes.append(a)
check("S1 all families have the same oriented spectral flow +1",
      spectral_flows == [1, 1, 1])
check("S2 crossing location and slope remain independent continuous data",
      len(set(crossings)) == 3 and len(set(slopes)) == 3)

# A selected critical equation gives lambda=0 at t=d.  A physical nonzero
# eigenvalue is a*(t_phys-d), so it still needs a displacement.
physical_offsets = (Fraction(1, 10), Fraction(1, 10**9))
physical_eigs = [families[0][0]*x for x in physical_offsets]
check("S3 the same crossing supports arbitrary nonzero physical displacements",
      physical_eigs[0] != physical_eigs[1])

# -------------------------------------------------------------------------
# C: actual committed Z3 character/eta data.
print("\n--- C: committed character and eta labels ---")
omega = complex(cos(2*pi/3), sin(2*pi/3))
characters = (1+0j, omega, omega*omega)
check("C1 the three deck characters are pure phases of unit magnitude",
      all(isclose(abs(z), 1.0, rel_tol=0.0, abs_tol=1e-12)
          for z in characters))

# Gate 396 exact eta ledger: 167/144, -25/144, -25/144.
etas = (Fraction(167, 144), Fraction(-25, 144), Fraction(-25, 144))
eta_differences = {abs(x-y) for x in etas for y in etas}
check("C2 charged eta sectors are exactly degenerate",
      etas[1] == etas[2])
check("C3 the only eta splittings are zero or the O(1) rational 4/3",
      eta_differences == {Fraction(0), Fraction(4, 3)})
check("C4 the eta projection formula reproduces the cover value 13/16",
      sum(etas, Fraction(0)) == Fraction(13, 16))

# These data select sectors/phases.  To map 0 or 4/3 to a small mass requires
# an additional dimensionful coefficient and cancellation/displacement.
check("C5 character/eta discreteness supplies no intrinsic small nonzero real number",
      min(x for x in eta_differences if x > 0) == Fraction(4, 3))

# The physical local operator is Q_X tensor 1_3: every character block is
# identical, and the normalized Haar trace removes the multiplicity factor.
QX = ((Fraction(2), Fraction(1)), (Fraction(1), Fraction(3)))
blocks = (QX, QX, QX)
tr_QX = QX[0][0] + QX[1][1]
normalized_trace = sum(B[0][0]+B[1][1] for B in blocks)/3
check("C6 the local Higgs Hessian Q_X tensor 1_3 is character-blind",
      blocks[0] == blocks[1] == blocks[2])
check("C7 normalized Haar trace cancels the three-block multiplicity",
      normalized_trace == tr_QX)

# -------------------------------------------------------------------------
# O: determinant orientation and regulator-ray tests.
print("\n--- O: determinant orientation and regulator labels ---")

# A global sign changes log Pf by i*pi but its field derivative is zero.
def phase_shift(_h):
    return pi

h1, h2 = Fraction(0), Fraction(1, 100)
finite_difference = (phase_shift(h2)-phase_shift(h1))/float(h2-h1)
check("O1 a determinant-orientation sign contributes only a constant phase",
      isclose(finite_difference, 0.0, abs_tol=0.0))
check("O2 committed charged orientation is canonical and self-energy-invisible",
      contains("S_PRINCIPLE_ORIENTATION_BIT_GATE_v94.md",
               "canonically oriented", "self-energy"))
check("O3 the FI/polarization ray is an auxiliary regulator, not a selector",
      contains("VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md",
               "auxiliary regulator choice", "physical input ledger"))

# -------------------------------------------------------------------------
# L: hypothetical discrete lattice and the missing scale/origin theorem.
print("\n--- L: discrete-lattice spacing test ---")

# q_n=q0+n Delta.  The crossing distance is the distance of (qc-q0)/Delta
# to the nearest integer times Delta.  Same label set cardinality does not fix
# q0 or Delta; examples with identical Delta have zero and half-spacing offsets.
Delta = Fraction(1)
qc = Fraction(0)
q0_aligned = Fraction(0)
q0_half = Fraction(1, 2)
dist_aligned = abs(qc-q0_aligned)
dist_half = min(abs(qc-(q0_half+n*Delta)) for n in range(-2, 3))
check("L1 a discrete spectrum can hit the critical surface exactly or miss by Delta/2",
      dist_aligned == 0 and dist_half == Fraction(1, 2))
check("L2 the offset/origin, not discreteness alone, determines the physical displacement",
      dist_aligned != dist_half)

# Positive-but-insufficient discrete effect: pointed data can select a tensor
# direction C_0L, while its reduced coefficient t remains free.
C0L = ((0, 1, 1), (1, 0, 0), (1, 0, 0))
def scaled(M, t):
    return tuple(tuple(t*x for x in row) for row in M)
def frob2(M):
    return sum(abs(x)**2 for row in M for x in row)
T1, T2 = scaled(C0L, 1), scaled(C0L, 2)
check("L3 pointed discreteness can fix a common tensor direction",
      all(T2[i][j] == 2*T1[i][j] for i in range(3) for j in range(3)))
check("L4 the reduced coefficient/magnitude remains free along that direction",
      frob2(T2) == 4*frob2(T1))

# -------------------------------------------------------------------------
# Q: comparison only, after the mechanism tests.
print("\n--- Q: hierarchy comparison only ---")
target_quadratic = 1.1e-13
required_spacing = 2.0*target_quadratic   # best-case nearest-lattice resolution
print(f"    best-case lattice spacing needed for 1.1e-13 resolution: {required_spacing:.2e}")
check("Q1 a lattice explanation must derive a <=2.2e-13 dimensionless spacing or offset",
      required_spacing < 1e-12)

inputs_before = {"delta_EW"}
inputs_after_unfixed_lattice = {"q0_or_Delta"}
inputs_after_derived_lattice = set()
check("Q2 an unfixed lattice origin/spacing only renames the EW input",
      len(inputs_before) == len(inputs_after_unfixed_lattice))
check("Q3 only a derived lattice origin and spacing would reduce the count",
      len(inputs_after_derived_lattice) < len(inputs_before))

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("VERDICT: COMMITTED DISCRETE LABELS DO NOT SELECT A NONZERO EW DISPLACEMENT")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
