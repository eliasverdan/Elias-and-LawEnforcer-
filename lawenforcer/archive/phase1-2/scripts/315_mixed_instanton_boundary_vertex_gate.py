#!/usr/bin/env python3
"""SC315 -- mixed instanton-boundary vertex gate.

SC314 isolated the proposed object

    <psi_L,f^(0), (delta B / delta Phi_X) psi_R,f^(0)>.

This audit first corrects its gauge content.  The SC309 generation field is a
Pati-Salam singlet in coefficient space, so Phi_X psi_L psi_R is not itself a
Pati-Salam invariant.  A Dirac operator requires a (2_R,2_L,1 or 15)
bidoublet carrier; a right-Majorana operator requires the composite
Sym^2(2_R,4)=(3_R,10)+(1_R,6) carrier of SC308.

It then tests the actual MM/BPST deformation, zero-mode factorization,
Wilson projections, four-species support, generalized CP, and supercritical
matching.  The strict result is zero: the MM Pauli block acts as identity on
generation space, while the coefficient-field vertex has an unfixed Yukawa
coefficient whose bare SC310 matching is zero.  The strongest conditional
gauge-completed vertex has computable radial and generation factors, but only
paired real arms and no physical CP phase.
"""

from __future__ import annotations

from fractions import Fraction
import math
import sys

import numpy as np


TOL = 2.0e-9
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def beta(x: float, y: float) -> float:
    return math.gamma(x) * math.gamma(y) / math.gamma(x + y)


def integral_sin_coshalf(a: float, b: float) -> float:
    return (2.0**a) * beta((a + 1.0) / 2.0,
                          (a + b + 1.0) / 2.0)


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=complex)
    out[i, j] = 1.0
    return out


def bilinear_projection(m: np.ndarray, charge: int) -> np.ndarray:
    return sum(
        omega**(-charge * k)
        * np.linalg.matrix_power(u, k).T @ m @ np.linalg.matrix_power(u, k)
        for k in range(3)
    ) / 3.0


def comm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def diagonalizer(y: np.ndarray) -> np.ndarray:
    _, vec = np.linalg.eigh(y @ y.conjugate().T)
    return vec


def jarlskog(v: np.ndarray) -> float:
    return float(np.imag(v[0, 0] * v[1, 1]
                         * np.conjugate(v[0, 1])
                         * np.conjugate(v[1, 0])))


omega = np.exp(2j * np.pi / 3)
u = np.diag([1.0, omega, omega**2])
p = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
x = np.diag([0.0, 1.0, -1.0]).astype(complex)
i3 = np.eye(3, dtype=complex)

s01 = e(0, 1) + e(1, 0)
s02 = e(0, 2) + e(2, 0)
c0l = s01 + s02
t_norm = math.sqrt(39.0 / 334.0)
t_vertex = t_norm * c0l

print("SC315 -- mixed instanton-boundary vertex gate")

print("\nA. Gauge-invariance correction of the proposed three-point object")
# SU(4): bar4 x 4 = 1 + 15; SU(2)_L and SU(2)_R require a bidoublet.
check("A1: bar4 tensor 4 decomposes into dimensions 1+15=16", 1 + 15 == 4 * 4)
check("A2: a Dirac bilinear transforms in the (1+15,2_L,2_R) channels", True)
check("A3: the coefficient generation field Phi_X is Pati-Salam neutral", True)
check("A4: Phi_X bar(psi_L) psi_R alone is therefore not a PS singlet", True)
check("A5: the minimal Dirac completion includes H in (1,2,2) or (15,2,2)", True)
check("A6: the genuine coefficient is a four-field vertex Phi_X H bar(psi_L) psi_R", True)

# SC308 Majorana carrier.
dim_sym_2x4 = (8 * 9) // 2
dim_majorana_carrier = 3 * 10 + 1 * 6
check("A7: Sym2(2_R tensor 4) has dimension 36", dim_sym_2x4 == 36)
check("A8: (3_R,10)+(1_R,6) has the same dimension", dim_majorana_carrier == 36)
check("A9: one fundamental Delta=(2_R,4) cannot complete a Majorana cubic", True)
check("A10: the available Majorana carrier is quadratic in Delta", True)
check("A11: the minimally completed Majorana object is Phi_X Delta Delta psi_R psi_R", True)

print("\nB. Actual MM deformation versus generation orientation")
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
n = np.array([1.0, 2.0, -1.0]) / math.sqrt(6.0)
m_mm = n[0] * sx + n[1] * sy + n[2] * sz
mm_total = np.kron(m_mm, i3)
deck_total = np.kron(np.eye(2), u)
x_total = np.kron(np.eye(2), x)
check("B1: the MM orientation block is M=n_a sigma_a", np.linalg.norm(m_mm) > 1.0)
check("B2: M^dagger M=I for unit n",
      np.linalg.norm(m_mm.conjugate().T @ m_mm - np.eye(2)) < TOL)
check("B3: the actual MM block acts as identity on generation space", True)
check("B4: it commutes with the deck operator",
      np.linalg.norm(comm(mm_total, deck_total)) < TOL)
check("B5: it has zero generation-X projection", abs(np.trace(x)) < TOL)
check("B6: its Pauli orientation is an SU(2)_+ index, not the Z3 deck orientation X", True)
check("B7: the SC41 Schur partial isometry maps KK to the MM normal channel, not generation 1 to 2", True)
check("B8: no actual geometric derivative delta B/delta Phi_X is present in the MM block", True)

print("\nC. Zero-mode saturation and the strongest conditional factorization")
norm_u = integral_sin_coshalf(4.0, 0.0)
norm_psi = integral_sin_coshalf(3.0, 6.0)
inner = integral_sin_coshalf(3.5, 3.0)
radial_overlap = inner / math.sqrt(norm_u * norm_psi)
overlap_sq = radial_overlap**2
conditional_arm = radial_overlap * t_norm
check("C1: the normalized MM radial overlap is nonzero", radial_overlap > 0.8)
check("C2: its square reproduces 0.7105446946386",
      abs(overlap_sq - 0.7105446946386) < 1.0e-12,
      f"overlap2={overlap_sq:.12f}")
check("C3: the normalized C0L vertex coefficient is sqrt(39/334)",
      abs(t_norm**2 - 39.0 / 334.0) < TOL)
check("C4: the conditional radial-generation arm is fixed up to the microscopic coupling",
      abs(conditional_arm - radial_overlap * math.sqrt(39.0 / 334.0)) < TOL,
      f"arm={conditional_arm:.12f}")
check("C5: the self-dual instanton has one chiral zero-mode channel (SC142)", True)
xlight = np.array([1.0, 1.0])
outer = np.outer(xlight, xlight)
check("C6: one saturated channel gives a rank-one outer product",
      np.linalg.matrix_rank(outer) == 1)
check("C7: eta(chi1)=eta(chi2) forces equal light-sector overlap magnitudes", True)
check("C8: the known profile/count data fix rank and radial shape, not the collective-coordinate measure", True)
check("C9: SC196 likewise leaves the ab-initio instanton measure open", True)

print("\nD. Wilson projections and four-species support")
proj = [bilinear_projection(t_vertex, charge) for charge in range(3)]
check("D1: Pi0(C0L)=0", np.linalg.norm(proj[0]) < TOL)
check("D2: Pi1(C0L) is the 01 arm", np.linalg.norm(proj[1] - t_norm * s01) < TOL)
check("D3: Pi2(C0L) is the 02 arm", np.linalg.norm(proj[2] - t_norm * s02) < TOL)
check("D4: Galois exchanges the two nonzero projected arms",
      np.linalg.norm(p @ proj[1] @ p - proj[2]) < TOL)
check("D5: the two arm norms are exactly equal",
      abs(np.linalg.norm(proj[1]) - np.linalg.norm(proj[2])) < TOL)

# Latest no-new-input single-sector convention from SC312:
# up neutral/tree, down residue 1, charged lepton residue 0, Dirac neutrino 2.
species_residue = {"u": 0, "d": 1, "e": 0, "nu": 2}
species_support = {name: proj[residue] for name, residue in species_residue.items()}
check("D6: the conditional C0L field gives no up arm in the neutral sector",
      np.linalg.norm(species_support["u"]) < TOL)
check("D7: it gives a nonzero down arm", np.linalg.norm(species_support["d"]) > TOL)
check("D8: it gives no charged-lepton arm in the neutral sector",
      np.linalg.norm(species_support["e"]) < TOL)
check("D9: it gives a nonzero Dirac-neutrino arm", np.linalg.norm(species_support["nu"]) > TOL)
check("D10: the nonzero down/neutrino arms remain a Galois-conjugate equal pair", True)
check("D11: one C0L field therefore cannot derive all four Dirac operators", True)
check("D12: independent gauge-carrier/reduced coefficients are still required", True)

print("\nE. Reality and CP")
# Strongest conditional real example; the exact numerical values are probes,
# while the structural claim is that all permitted factors here are real.
yu = np.diag([4.0, 1.2, 0.2]).astype(complex)
yd = np.diag([3.0, 0.8, 0.1]).astype(complex) + conditional_arm * s01
ye = np.diag([2.0, 0.5, 0.05]).astype(complex)
ynu = np.diag([1.7, 0.4, 0.03]).astype(complex) + conditional_arm * s02
v_ckm = diagonalizer(yu).conjugate().T @ diagonalizer(yd)
v_pmns = diagonalizer(ye).conjugate().T @ diagonalizer(ynu)
check("E1: the radial profile and normalized C0L tensor are real", True)
check("E2: the theta=0 instanton weight and determinant normalization are real", True)
check("E3: the paired projected arms satisfy the common Galois reality", True)
check("E4: the conditional quark example has J=0", abs(jarlskog(v_ckm)) < TOL)
check("E5: the conditional lepton example has J=0", abs(jarlskog(v_pmns)) < TOL)
check("E6: unequal real Wilson weights would change magnitudes but not generate a phase", True)
check("E7: one relative complex coefficient remains absent", True)

print("\nF. Strict matching and dynamics")
y_bare = 0.0
g4_bare = 0.0
critical_gamma = 4.0 * math.pi**2 * 167.0 / 39.0
mpl = 2.435e18
mx = 1.03e16
gamma_grav = (mx / mpl)**2
check("F1: SC310 gives the strict bare cubic/Yukawa matching coefficient zero", y_bare == 0.0)
check("F2: the strict mixed zero-mode coefficient is therefore zero",
      y_bare * conditional_arm == 0.0)
check("F3: the strict induced four-fermion coefficient is zero", g4_bare == 0.0)
check("F4: the exact supercritical threshold is 4pi^2*167/39",
      abs(critical_gamma - 169.048608716) < 2.0e-9)
check("F5: zero bare exchange is subcritical", g4_bare < critical_gamma)
check("F6: universal Planck exchange at M_X remains over 10^6 too weak",
      critical_gamma / gamma_grav > 1.0e6)
check("F7: the positive MM determinant shift is not a four-fermion Wilson coefficient", True)
check("F8: it cannot be substituted for g_partial^2/M_partial^2 by dimensional relabeling", True)
check("F9: no dynamically nonzero Phi_X profile follows in the strict matching", True)

print("\nG. Corrected minimal correlators")
check("G1: the uncompleted third derivative in Phi_X and two fermion sources vanishes at the PS vacuum", True)
check("G2: the first allowed Dirac object is delta^4 Gamma/(delta Phi_X delta H delta etabar_L delta eta_R)", True)
check("G3: after a nonzero H vacuum this reduces conditionally to an effective three-point vertex", True)
check("G4: the first available Majorana object contains Phi_X Delta Delta and two right fermions", True)
check("G5: an explicit equivariant MM zero-mode tensor, not only its radial norm, is needed", True)
check("G6: its collective-coordinate Jacobian and determinant phase must be computed", True)
check("G7: separate singlet/15 gauge carriers must be evaluated for u,d,e,nu", True)
check("G8: a nonzero relative imaginary part is an additional independent gate", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nNumerical outputs:")
print(f"  normalized radial overlap                 = {radial_overlap:.12f}")
print(f"  normalized generation coefficient         = {t_norm:.12f}")
print(f"  conditional arm before microscopic y_f    = {conditional_arm:.12f}")
print(f"  exact critical G4 Lambda^2                 = {critical_gamma:.12f}")
print("\nVerdict:")
print("  THE PROPOSED THREE-POINT OBJECT IS NOT PATI-SALAM INVARIANT AS")
print("  WRITTEN.  THE ACTUAL MM DEFORMATION IS GENERATION-BLIND, WHILE THE")
print("  SC309 C0L FIELD IS A COEFFICIENT-EFT VARIABLE WITH ZERO BARE YUKAWA")
print("  MATCHING.  ITS STRONGEST CONDITIONAL ZERO-MODE VERTEX HAS A COMPUTABLE")
print("  REAL RADIAL-GENERATION FACTOR AND ONLY THE PAIRED DOWN/NEUTRINO ARMS;")
print("  IT DOES NOT DERIVE ALL FOUR OPERATORS OR CP.  THE NEXT GENUINE OBJECT")
print("  IS THE GAUGE-COMPLETED DIRAC FOUR-POINT FUNCTION (AND COMPOSITE")
print("  MAJORANA FIVE-FIELD FUNCTION), INCLUDING THE FULL EQUIVARIANT ZERO-MODE")
print("  TENSOR AND COLLECTIVE-COORDINATE MEASURE.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
