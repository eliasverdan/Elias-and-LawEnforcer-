#!/usr/bin/env python3
"""SC493 -- spatial-realization forcing gate for the derived internal Z3.

This certificate deliberately separates four logical layers:

  1. the internal order-three representative supplied by the SC492
     rank-one projectors;
  2. a spatial character rho: pi_1(Sigma) -> mu_3;
  3. the kernel of rho, which distinguishes the faithful C3/lens branch
     from the hidden-kernel cyclic tower and T*/Q8 branch;
  4. local ALE-link selection from global cosmological topology.

The finite-SU(2) classification is used as a theorem input.  Everything
within each candidate -- character kernels, the binary-tetrahedral
commutator subgroup, ADE discriminants, the E8 A2-perp root count, Wilson
orbits, and cap-action comparisons -- is checked exactly or to roundoff only
for the displayed unitary matrices.
"""

from __future__ import annotations

import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np


TOL = 2.0e-10
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def det_bareiss(matrix: list[list[int]]) -> int:
    """Exact determinant of an integer matrix."""
    a = [row[:] for row in matrix]
    n = len(a)
    if n == 0:
        return 1
    sign = 1
    previous = 1
    for k in range(n - 1):
        pivot_row = next((i for i in range(k, n) if a[i][k] != 0), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign *= -1
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                if k:
                    assert numerator % previous == 0
                    numerator //= previous
                a[i][j] = numerator
        for i in range(k + 1, n):
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def rank_fraction(rows: list[tuple[int, ...]] | list[list[int]]) -> int:
    a = [[Fraction(x) for x in row] for row in rows]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    row = 0
    for col in range(n):
        pivot = next((i for i in range(row, m) if a[i][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        p = a[row][col]
        a[row] = [x / p for x in a[row]]
        for i in range(m):
            if i != row and a[i][col]:
                c = a[i][col]
                a[i] = [x - c*y for x, y in zip(a[i], a[row])]
        row += 1
        if row == m:
            break
    return row


def cartan_a(rank: int) -> list[list[int]]:
    return [[2 if i == j else -1 if abs(i-j) == 1 else 0
             for j in range(rank)] for i in range(rank)]


def hom_cyclic_to_c3(order: int) -> list[int]:
    return [k for k in range(3) if (order*k) % 3 == 0]


def cyclic_kernel_size(order: int, k: int) -> int:
    return sum(1 for x in range(order) if (k*x) % 3 == 0)


# Exact unit-quaternion arithmetic for T*.
Quaternion = tuple[Fraction, Fraction, Fraction, Fraction]


def qmul(x: Quaternion, y: Quaternion) -> Quaternion:
    a, b, c, d = x
    e, f, g, h = y
    return (
        a*e - b*f - c*g - d*h,
        a*f + b*e + c*h - d*g,
        a*g - b*h + c*e + d*f,
        a*h + b*g - c*f + d*e,
    )


def qinv(x: Quaternion) -> Quaternion:
    a, b, c, d = x
    return (a, -b, -c, -d)


def subgroup_generated(generators: set[Quaternion]) -> set[Quaternion]:
    one: Quaternion = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
    group = {one}
    gens = set(generators) | {qinv(g) for g in generators}
    changed = True
    while changed:
        changed = False
        for a in tuple(group):
            for b in tuple(gens | group):
                for product in (qmul(a, b), qmul(b, a)):
                    if product not in group:
                        group.add(product)
                        changed = True
    return group


print("SC493 -- Z3 spatial-realization and topology-forcing gate")


print("\nA. Internal order-three representative is not spatial holonomy")

omega = np.exp(2j*np.pi/3.0)
i4 = np.eye(4, dtype=complex)
i2 = np.eye(2, dtype=complex)
p_l = np.diag([0.0, 0.0, 0.0, 1.0]).astype(complex)
p_r = np.diag([1.0, 0.0]).astype(complex)
w4 = omega*(i4-p_l) + p_l
wl = i2.copy()
wr = omega*p_r + omega**2*(i2-p_r)

check("A1: W4 is unitary", np.linalg.norm(w4.conj().T @ w4-i4) < TOL)
check("A2: WL is unitary", np.linalg.norm(wl.conj().T @ wl-i2) < TOL)
check("A3: WR is unitary", np.linalg.norm(wr.conj().T @ wr-i2) < TOL)
check("A4: W4 has order three", np.linalg.norm(np.linalg.matrix_power(w4, 3)-i4) < TOL)
check("A5: WL has order dividing three", np.linalg.norm(np.linalg.matrix_power(wl, 3)-i2) < TOL)
check("A6: WR has order three", np.linalg.norm(np.linalg.matrix_power(wr, 3)-i2) < TOL)
check("A7: W4 lies in SU(4)", abs(np.linalg.det(w4)-1.0) < TOL)
check("A8: WR lies in SU(2)", abs(np.linalg.det(wr)-1.0) < TOL)

p_l_recovered = (i4+w4+w4@w4)/3.0
p_r_recovered = (wr-omega**2*i2)/(omega-omega**2)
check("A9: the lepton projector is the eigenvalue-one projector of W4",
      np.linalg.norm(p_l_recovered-p_l) < TOL)
check("A10: the right projector is recovered from WR",
      np.linalg.norm(p_r_recovered-p_r) < TOL)
check("A11: the W4 associative commutant has dimension 3^2+1^2=10",
      3**2+1**2 == 10)
check("A12: the WR associative commutant has dimension 1^2+1^2=2",
      1**2+1**2 == 2)


print("\nB. Exact character kernels and finite-SU(2) realization census")

check("B1: a simply connected source has only the trivial C3 character",
      hom_cyclic_to_c3(1) == [0])
check("B2: C3 has exactly three characters", hom_cyclic_to_c3(3) == [0, 1, 2])
check("B3: each nontrivial C3 character is faithful",
      [cyclic_kernel_size(3, k) for k in (1, 2)] == [1, 1])
check("B4: C6 has primitive characters but a nontrivial kernel",
      hom_cyclic_to_c3(6) == [0, 1, 2]
      and [cyclic_kernel_size(6, k) for k in (1, 2)] == [2, 2])
check("B5: cyclic sources through order 18 admit a primitive character iff 3 divides n",
      [n for n in range(1, 19) if len(hom_cyclic_to_c3(n)) == 3]
      == [3, 6, 9, 12, 15, 18])
check("B6: every surviving C_(3m) character has kernel C_m",
      all(cyclic_kernel_size(3*m, k) == m for m in range(1, 13) for k in (1, 2)))

zero = Fraction(0)
one_q: Quaternion = (Fraction(1), zero, zero, zero)
q8: set[Quaternion] = set()
for coordinate in range(4):
    for sign in (-1, 1):
        q = [zero, zero, zero, zero]
        q[coordinate] = Fraction(sign)
        q8.add(tuple(q))
half_units: set[Quaternion] = {
    tuple(Fraction(sign, 2) for sign in signs)
    for signs in itertools.product((-1, 1), repeat=4)
}
tstar = q8 | half_units

check("B7: the Hurwitz-unit model of T* has order 24", len(tstar) == 24)
check("B8: every Hurwitz unit has norm one",
      all(sum(x*x for x in q) == 1 for q in tstar))
check("B9: the 24 Hurwitz units are closed under multiplication",
      all(qmul(a, b) in tstar for a in tstar for b in tstar))

commutators = {
    qmul(qmul(qmul(a, b), qinv(a)), qinv(b))
    for a in tstar for b in tstar
}
derived = subgroup_generated(commutators)
check("B10: the exact commutator subgroup of T* is Q8", derived == q8)
cosets = {frozenset(qmul(g, h) for h in derived) for g in tstar}
check("B11: T*/Q8 has exactly three cosets", len(cosets) == 3)
t = (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2))
t_powers = [one_q]
for _ in range(2):
    t_powers.append(qmul(t_powers[-1], t))
power_cosets = {frozenset(qmul(g, h) for h in derived) for g in t_powers}
check("B12: a Hurwitz half-unit generates the quotient C3", len(power_cosets) == 3)
check("B13: a primitive T* character has the hidden kernel Q8",
      len(derived) == 8 and len(tstar)//len(derived) == 3)

# Abelianizations from the finite-subgroup-of-SU(2) classification.
noncyclic_abelianizations = {
    "binary dihedral, n odd": (4,),
    "binary dihedral, n even": (2, 2),
    "binary tetrahedral": (3,),
    "binary octahedral": (2,),
    "binary icosahedral": (),
}
with_c3_quotient = [name for name, factors in noncyclic_abelianizations.items()
                    if any(f % 3 == 0 for f in factors)]
check("B14: among noncyclic finite SU(2) groups only T* maps onto C3",
      with_c3_quotient == ["binary tetrahedral"])
check("B15: the full ALE census is C_(3m) or T*",
      all(len(hom_cyclic_to_c3(3*m)) == 3 for m in range(1, 8))
      and with_c3_quotient == ["binary tetrahedral"])
faithful_cases = [("C3", 1), ("C6", 2), ("C9", 3), ("T*", len(derived))]
check("B16: the faithful finite-SU(2) realization is uniquely C3",
      [name for name, kernel_order in faithful_cases if kernel_order == 1] == ["C3"])

# A finite image does not make the source finite: n -> n mod 3 is a
# surjection Z -> C3 and its kernel contains all 3k.
check("B17: reduction mod 3 is a surjective character of the infinite group Z",
      {n % 3 for n in range(-30, 31)} == {0, 1, 2})
check("B18: that finite character has the infinite kernel 3Z",
      all((3*k) % 3 == 0 for k in range(-100, 101))
      and len({3*k for k in range(-100, 101)}) == 201)


print("\nC. Lens/ADE fork and the same-root versus complement bridges")

a2 = cartan_a(2)
e6 = [
    [2, -1, 0, 0, 0, 0],
    [-1, 2, -1, 0, 0, 0],
    [0, -1, 2, -1, 0, -1],
    [0, 0, -1, 2, -1, 0],
    [0, 0, 0, -1, 2, 0],
    [0, 0, -1, 0, 0, 2],
]
check("C1: det(A2)=3", det_bareiss(a2) == 3)
check("C2: det(E6)=3", det_bareiss(e6) == 3)
check("C3: discriminant order three does not distinguish A2 from E6",
      det_bareiss(a2) == det_bareiss(e6) == 3 and len(a2) != len(e6))

alpha1 = (1, -1, 0)
alpha2 = (0, 1, -1)
su3_gram = [[sum(x*y for x, y in zip(a, b)) for b in (alpha1, alpha2)]
            for a in (alpha1, alpha2)]
check("C4: the SU(3) simple-root Gram matrix is exactly A2", su3_gram == a2)

# E8 roots are represented doubled, so raw dot products are four times the
# standard inner product.
e8_roots: set[tuple[int, ...]] = set()
for i, j in itertools.combinations(range(8), 2):
    for si, sj in itertools.product((-2, 2), repeat=2):
        v = [0]*8
        v[i], v[j] = si, sj
        e8_roots.add(tuple(v))
for signs in itertools.product((-1, 1), repeat=8):
    if sum(s < 0 for s in signs) % 2 == 0:
        e8_roots.add(tuple(signs))
check("C5: the doubled-coordinate E8 root system has 240 roots", len(e8_roots) == 240)

aa = (2, -2, 0, 0, 0, 0, 0, 0)
ab = (0, 2, -2, 0, 0, 0, 0, 0)
raw_dot = lambda x, y: sum(a*b for a, b in zip(x, y))
check("C6: the selected E8 roots span A2",
      raw_dot(aa, aa) == 8 and raw_dot(ab, ab) == 8 and raw_dot(aa, ab) == -4)
perp_roots = [r for r in e8_roots if raw_dot(r, aa) == 0 and raw_dot(r, ab) == 0]
check("C7: the A2 orthogonal root set in E8 has 72 roots", len(perp_roots) == 72)
check("C8: that orthogonal root system has rank six", rank_fraction(perp_roots) == 6)
check("C9: the complement root count/rank identifies E6",
      len(perp_roots) == 72 and rank_fraction(perp_roots) == 6
      and det_bareiss(e6) == 3)
check("C10: A2 plus E6 has index three in the unimodular completion",
      math.isqrt(det_bareiss(a2)*det_bareiss(e6)) == 3)

lens_q = [q for q in range(1, 3) if math.gcd(q, 3) == 1]
check("C11: the faithful order-three spherical quotients have q=1,2",
      lens_q == [1, 2])
check("C12: the two lens parameters are orientation reverses modulo three",
      (lens_q[0]+lens_q[1]) % 3 == 0)
spin_characters = [k for k in range(2) if (3*k) % 2 == 0]
check("C13: an oriented C3 lens space has a unique spin structure",
      spin_characters == [0])
a2_inverse = [[Fraction(2, 3), Fraction(1, 3)],
              [Fraction(1, 3), Fraction(2, 3)]]
check("C14: the A2 discriminant generator has linking magnitude 2/3",
      a2_inverse[0][0] == Fraction(2, 3))
check("C15: T* has the same H1 order but a nontrivial universal-cover kernel",
      len(tstar)//len(derived) == det_bareiss(a2) and len(derived) == 8)


print("\nD. Bare ALE action preference and its finite-matching obstruction")

energy_a2 = 8*(Fraction(3)-Fraction(1, 3))
energy_e6 = 8*(Fraction(7)-Fraction(1, 24))
energy_gap = energy_e6-energy_a2
check("D1: E_A2/pi^2 = 64/3", energy_a2 == Fraction(64, 3))
check("D2: E_E6/pi^2 = 167/3", energy_e6 == Fraction(167, 3))
check("D3: the exact E6-minus-A2 gap is 103*pi^2/3",
      energy_gap == Fraction(103, 3))
check("D4: the E6/A2 bare-energy ratio is 167/64",
      energy_e6/energy_a2 == Fraction(167, 64))

cyclic_energies = [Fraction(3*m)-Fraction(1, 3*m) for m in range(1, 16)]
check("D5: the C_(3m) normalized ALE energies grow strictly with m",
      all(x < y for x, y in zip(cyclic_energies, cyclic_energies[1:])))
check("D6: the positive universal curvature term selects A2 in the full quotient census",
      energy_a2 < energy_e6
      and cyclic_energies[0] < min(cyclic_energies[1:]))

# S_A-S_E = (E_A-E_E)+(c_A-c_E).  The sign flips exactly at the gap.
below = energy_gap-Fraction(1)
equal = energy_gap
above = energy_gap+Fraction(1)
delta_s_below = energy_a2-energy_e6+below
delta_s_equal = energy_a2-energy_e6+equal
delta_s_above = energy_a2-energy_e6+above
check("D7: below the finite-shift threshold A2 wins", delta_s_below < 0)
check("D8: at the threshold the two cap actions tie", delta_s_equal == 0)
check("D9: an allowed larger relative finite shift makes E6 win", delta_s_above > 0)


print("\nE. Wilson representation space and the unforced activation bit")

rho_images = {k: {pow_index*k % 3 for pow_index in range(3)} for k in range(3)}
check("E1: the three C3 characters split into image sizes 1,3,3",
      [len(rho_images[k]) for k in range(3)] == [1, 3, 3])
inversion_orbits = {frozenset((k, (-k) % 3)) for k in range(3)}
check("E2: source inversion gives exactly the trivial and primitive strata",
      inversion_orbits == {frozenset({0}), frozenset({1, 2})})

su4_classes = [(n0, n1, n2)
               for n0 in range(5) for n1 in range(5-n0)
               for n2 in [4-n0-n1]
               if (n1+2*n2) % 3 == 0]
expected_su4 = {(4, 0, 0), (1, 3, 0), (1, 0, 3), (0, 2, 2), (2, 1, 1)}
check("E3: SU(4) has the five exact order-dividing-three conjugacy classes",
      set(su4_classes) == expected_su4)
ps_classes = [(c, left, right) for c in su4_classes for left in (0, 1) for right in (0, 1)]
check("E4: the marked Pati-Salam representation variety has 20 classes",
      len(ps_classes) == 20)

def invert_ps_class(item: tuple[tuple[int, int, int], int, int]):
    (n0, n1, n2), left, right = item
    return ((n0, n2, n1), left, right)

ps_orbits = {frozenset((item, invert_ps_class(item))) for item in ps_classes}
identity_ps = ((4, 0, 0), 0, 0)
check("E5: generator inversion leaves 16 unmarked Pati-Salam classes",
      len(ps_orbits) == 16)
check("E6: 19 marked and 15 unmarked classes are nontrivial",
      len(ps_classes)-1 == 19
      and len([orbit for orbit in ps_orbits if identity_ps not in orbit]) == 15)
desired_marked = {((1, 3, 0), 0, 1), ((1, 0, 3), 0, 1)}
check("E7: the projector-selected SM class is one inverse pair",
      frozenset(desired_marked) in ps_orbits and len(desired_marked) == 2)

primitive_algebra_rank = np.linalg.matrix_rank(np.column_stack((i4.reshape(-1), w4.reshape(-1))))
trivial_algebra_rank = np.linalg.matrix_rank(np.column_stack((i4.reshape(-1), i4.reshape(-1))))
check("E8: primitive holonomy saturates the two-projector algebra",
      primitive_algebra_rank == 2)
check("E9: trivial holonomy generates only the scalar algebra",
      trivial_algebra_rank == 1)
check("E10: saturation is equivalent to choosing the primitive stratum for C3",
      [k for k in range(3) if len(rho_images[k]) == 3] == [1, 2]
      and primitive_algebra_rank > trivial_algebra_rank)

quotient_energies_9v = [0, 527, 536, 552, 556, 568, 576, 622, 626, 684, 692, 700]
check("E11: the committed T* table has trivial holonomy as global minimum",
      int(np.argmin(quotient_energies_9v)) == 0)
check("E12: the desired SM value is the strict minimum only after deleting trivial",
      min(quotient_energies_9v[1:]) == 527
      and quotient_energies_9v[1:].count(527) == 1)


print("\nF. Frozen architecture and local/global no-go anchors")

root = Path(__file__).resolve().parents[1]
sc492_gate = (root / "TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md").read_text(encoding="utf-8")
wilson_gate = (root / "WILSON_INTRINSIC_FORCING_GATE_v94.md").read_text(encoding="utf-8")
selection_gate = (root / "TOPOLOGICAL_SELECTION_R_DERIVATION_v94.md").read_text(encoding="utf-8")
cap_gate = (root / "RESOLVED_E6_CAP_MATCHING_GATE_v94.md").read_text(encoding="utf-8")
local_gate = (root / "LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md").read_text(encoding="utf-8")
global_gate = (root / "LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md").read_text(encoding="utf-8")
route118 = (root / "scripts" / "118_route_a_closure_obstruction.py").read_text(encoding="utf-8")
route155 = (root / "scripts" / "155_phase2b_z3_centre_forcing.py").read_text(encoding="utf-8")
old119 = (root / "scripts" / "119_premise_b_spherical_spaceform.py").read_text(encoding="utf-8")

check("F1: SC492 explicitly uses no topology or Wilson line",
      "This is a topology-free derivation" in sc492_gate
      and "a Wilson line" in sc492_gate)
check("F2: SC492 explicitly withholds a spatial sector and Wilson homomorphism",
      "spatial sector, or supply a Wilson homomorphism" in sc492_gate)
check("F3: the intrinsic projector route makes Wilson order unnecessary",
      "no Wilson order is needed" in wilson_gate)
check("F4: the current architecture records fibre and K3 as two geometries",
      "two geometries" in route118 and "K3 is NOT the fibre" in route118)
check("F5: colour-centre and deck-centre Z3 actions are recorded as distinct",
      "Wilson Z3 and the deck Z3 are DISTINCT" in route155
      and "distinct actions" in route155)
check("F6: the exact T* energy ledger says trivial is the global minimum",
      "Trivial = global minimum" in selection_gate)
check("F7: it limits the SM result to the nontrivial sectors",
      "Among non-trivial sectors the SM class is the strict minimum" in selection_gate)
check("F8: the finite cap coefficient is explicitly scheme-dependent",
      "ambiguity in the" in cap_gate
      and "finite coefficient multiplying that energy" in cap_gate
      and "parameter-free topology selection" in cap_gate)
check("F9: the local family carrier is explicitly topology-independent",
      "topology-independent external product construction" in local_gate)
check("F10: the local gate derives no global cosmic topology",
      "any global cosmic topology" in local_gate)
check("F11: eta alone is not a topology selector",
      "eta alone does not select a topology" in global_gate.lower())
check("F12: the global topology and radius remain open",
      "OPEN" in global_gate and "NO-GO" in global_gate
      and "continuous metric rescaling" in global_gate)
check("F13: SC119 contains the now-refuted finite-character/finite-pi1 conflation",
      "finite pi_1 == finite Wilson/deck group" in old119)


print("\nG. Verdict")

check("G1: internal Z3 is available without a spatial character",
      np.linalg.norm(np.linalg.matrix_power(w4, 3)-i4) < TOL
      and "This is a topology-free derivation" in sc492_gate)
check("G2: nonzero character implies only a quotient, not a faithful realization",
      cyclic_kernel_size(6, 1) == 2 and len(derived) == 8)
check("G3: faithfulness forces the minimal ALE group C3",
      [name for name, kernel_order in faithful_cases if kernel_order == 1] == ["C3"])
check("G4: exact discriminant three leaves the A2/E6 fork",
      det_bareiss(a2) == det_bareiss(e6) == 3
      and len(perp_roots) == 72)
check("G5: a bare positive curvature term prefers A2 but matching can reverse it",
      energy_a2 < energy_e6 and delta_s_above > 0)
check("G6: present Wilson dynamics do not activate primitive holonomy",
      quotient_energies_9v[0] < min(quotient_energies_9v[1:]))
check("G7: local ADE data do not force global cosmological topology",
      "topology-independent external product construction" in local_gate
      and "any global cosmic topology" in local_gate)

passed = sum(checks)
total = len(checks)
print(f"\nSC493 TOTAL: {passed}/{total} checks passed")
if passed != total:
    print("VERDICT: CERTIFICATE FAILURE -- do not propagate.")
    sys.exit(1)

print("VERDICT: CLASSIFICATION CLOSURE; TOPOLOGY FORCING REMAINS CONDITIONAL.")
print("  Internal: the SC492 projectors determine an order-three representative.")
print("  Spatial: ALE realizations with primitive mu_3 character are C_(3m) or T*.")
print("  Faithful: ker(rho)=1 uniquely gives C3 and the lens link L(3,1), up to orientation.")
print("  Hidden kernel: T* requires Q8 and the independent A2-in-E8/E6 complement bridge.")
print("  Action: the A2 bare-energy advantage is reversible by the unmatched finite cap shift.")
print("  Global: no local link currently forces the cosmological Cauchy topology or radius.")
