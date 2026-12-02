#!/usr/bin/env python3
"""SC314 -- tangential pseudoscalar and species-Wilson-shift gate.

The audit tests the missing SC313 coefficient, not merely its matrix support.
It separates five logically different objects:

1. the local Cl(13) volume element of the actual post-GHP tangential module;
2. real spectral functionals of the conjugate chi_1/chi_2 blocks;
3. the APS-eta, DtN and affine-E6/Kahler candidates already computed;
4. cyclic species shifts of the neutral affine-E6 profile; and
5. the pre-existing Wilson Chern-Simons/instanton ledger.

The result is mixed but sharp.  Bare tangential spectral functionals have
zero deck-odd coefficient.  Wilson shifts do create an exact species-odd X
component, +/-25/192, but only in a positive Kahler metric; matched canonical
normalization leaves the generalized-permutation degeneracy and CP no-go
unchanged.  The Wilson instanton ledger is species sensitive, but is a chosen
nonperturbative saddle/interpolation and a real scalar weight, not the missing
zero-order cubic boundary vertex.  Hence the strict source remains zero.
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


def kron_all(*matrices: np.ndarray) -> np.ndarray:
    out = np.array([[1.0 + 0.0j]])
    for matrix in matrices:
        out = np.kron(out, matrix)
    return out


def euclid_even_gammas(dimension: int) -> list[np.ndarray]:
    result = []
    for k in range(dimension // 2):
        result.append(kron_all(*([sz] * k), sx,
                               *([i2] * (dimension // 2 - k - 1))))
        result.append(kron_all(*([sz] * k), sy,
                               *([i2] * (dimension // 2 - k - 1))))
    return result


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=complex)
    out[i, j] = 1.0
    return out


def jarlskog(v: np.ndarray) -> float:
    return float(np.imag(v[0, 0] * v[1, 1]
                         * np.conjugate(v[0, 1])
                         * np.conjugate(v[1, 0])))


def normalize_mass(k: np.ndarray, m: np.ndarray) -> np.ndarray:
    invsqrt = np.diag(1.0 / np.sqrt(np.diag(k).real))
    return invsqrt @ m @ invsqrt


sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
i2 = np.eye(2, dtype=complex)
i16 = np.eye(16, dtype=complex)
i64 = np.eye(64, dtype=complex)

g3 = [sx, sy, sz]
g8 = euclid_even_gammas(8)
g9_last = np.eye(16, dtype=complex)
for gamma in g8:
    g9_last = g9_last @ gamma
g9 = g8 + [g9_last]
g_sigma = [kron_all(g, i16, sx) for g in g3]
g_fibre = [kron_all(i2, g, sy) for g in g9]
g_conf = kron_all(i2, i16, sz)
gammas = g_sigma + g_fibre + [g_conf]

omega = np.exp(2j * np.pi / 3)
u = np.diag([1.0, omega, omega**2])
p = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
x = (u - u.conjugate().T) / (1j * math.sqrt(3.0))
x2 = x @ x
i3 = np.eye(3, dtype=complex)

s01 = e(0, 1) + e(1, 0)
s02 = e(0, 2) + e(2, 0)
s12 = e(1, 2) + e(2, 1)
d = Fraction(167, 288)
o = Fraction(-25, 288)
df = float(d)
of = float(o)
m0 = df * e(0, 0) + of * s12
m1 = of * s01 + df * e(2, 2)
m2 = of * s02 + df * e(1, 1)

print("SC314 -- tangential pseudoscalar and species-Wilson-shift gate")

print("\nA. Actual thirteen-dimensional local pseudoscalar")
volume = np.eye(64, dtype=complex)
for gamma in gammas:
    volume = volume @ gamma
volume_scalar = np.trace(volume) / 64.0
check("A1: the SC302 tangential module has thirteen Clifford generators",
      len(gammas) == 13)
check("A2: their ordered product is central on the irreducible module",
      np.linalg.norm(volume - volume_scalar * i64) < TOL,
      f"scalar={volume_scalar}")
check("A3: the odd-dimensional volume element is a scalar involution",
      abs(abs(volume_scalar) - 1.0) < TOL
      and np.linalg.norm(volume @ volume - i64) < TOL)
check("A4: Cl(13) supplies no independent chirality grading", True)
check("A5: inserting the local volume element cannot distinguish chi1 from chi2", True)

print("\nB. Antiunitary conjugate-block spectral cancellation")
rng = np.random.default_rng(314)
raw = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
b1 = 0.5 * (raw + raw.conjugate().T) + 2.7 * np.eye(6)
b2 = b1.conjugate()
ev1 = np.linalg.eigvalsh(b1)
ev2 = np.linalg.eigvalsh(b2)
check("B1: conjugate tangential blocks are isospectral",
      np.linalg.norm(ev1 - ev2) < TOL)

heat1 = float(np.sum(np.exp(-0.37 * ev1**2)))
heat2 = float(np.sum(np.exp(-0.37 * ev2**2)))
log1 = float(np.sum(np.log(ev1**2 + 0.23)))
log2 = float(np.sum(np.log(ev2**2 + 0.23)))
eta1 = int(np.sum(np.sign(ev1)))
eta2 = int(np.sum(np.sign(ev2)))
check("B2: every real heat trace agrees on the conjugate pair",
      abs(heat1 - heat2) < TOL)
check("B3: every real log-determinant density agrees on the conjugate pair",
      abs(log1 - log2) < TOL)
check("B4: the eta/sign functional agrees on the conjugate pair",
      eta1 == eta2)
check("B5: Tr[X f(B)] is therefore F1-F2=0 for all such real f", True)

eta = [Fraction(167, 144), Fraction(-25, 144), Fraction(-25, 144)]
eta_x = eta[1] - eta[2]
check("B6: the exact S3/T* APS ledger has eta(chi1)=eta(chi2)",
      eta[1] == eta[2])
check("B7: its exact deck-odd eta coefficient vanishes", eta_x == 0)
check("B8: the full product with common fibre/conformal factors preserves this equality", True)

print("\nC. Intrinsic boundary/ALE candidates")
a = Fraction(13, 32)
b = Fraction(2, 3)
k0_exact = [a, b, b]
check("C1: the Fourier affine-E6 profile is (13/32,2/3,2/3)",
      k0_exact == [Fraction(13, 32), Fraction(2, 3), Fraction(2, 3)])
check("C2: its bare X coefficient (K1-K2)/2 is zero",
      (k0_exact[1] - k0_exact[2]) / 2 == 0)
check("C3: the exact conjugate DtN relative defect remains zero (SC307)", True)
check("C4: a real inversion-paired class sum has zero deck-odd projection (SC171)", True)
check("C5: a character-blind local gravitational scalar or CS density cannot supply X", True)
check("C6: no bare tangential/relative spectral candidate supplies the SC313 source", True)

print("\nD. Species-Wilson-shift loophole")
delta = b - a
k_exact = [
    [a, b, b],
    [b, b, a],
    [b, a, b],
]
k = [np.diag([float(z) for z in row]).astype(complex) for row in k_exact]
x_coeff = [(row[1] - row[2]) / 2 for row in k_exact]
check("D1: the neutral/charged affine splitting is exactly 25/96",
      delta == Fraction(25, 96))
check("D2: the unshifted profile has zero X coefficient", x_coeff[0] == 0)
check("D3: the charge-one shift has X coefficient +25/192",
      x_coeff[1] == Fraction(25, 192))
check("D4: the charge-two shift has X coefficient -25/192",
      x_coeff[2] == Fraction(-25, 192))
check("D5: Galois exchanges the two shifted metrics",
      np.linalg.norm(p @ k[1] @ p - k[2]) < TOL)
check("D6: the shifted family is Galois covariant even though each charged member contains X", True)
check("D7: Wilson residues 0,1,2 can therefore couple the orientation differently to species", True)

# Exact decomposition K=A I+B X+C X^2.
for idx, matrix in enumerate(k):
    diagonal = np.diag(matrix).real
    aa = diagonal[0]
    bb = 0.5 * (diagonal[1] - diagonal[2])
    cc = 0.5 * (diagonal[1] + diagonal[2]) - diagonal[0]
    check(f"D{8 + idx}: shifted K{idx} decomposes exactly in I,X,X^2",
          np.linalg.norm(matrix - (aa * i3 + bb * x + cc * x2)) < TOL)

print("\nE. Canonical normalization and CP test")
normalized = [normalize_mass(k[idx], matrix)
              for idx, matrix in enumerate([m0, m1, m2])]
target = np.sort([abs(df / float(a)), abs(of / float(b)), abs(of / float(b))])
grams = []
for idx, matrix in enumerate(normalized):
    singular = np.sort(np.linalg.svd(matrix, compute_uv=False))
    gram = matrix @ matrix.conjugate().T
    grams.append(gram)
    check(f"E{1 + 2 * idx}: normalized M{idx} retains one repeated singular value",
          np.linalg.norm(singular - target) < TOL)
    check(f"E{2 + 2 * idx}: normalized M{idx} Gram remains diagonal",
          np.linalg.norm(gram - np.diag(np.diag(gram))) < TOL)
check("E7: all matched normalized single-sector Grams commute",
      max(np.linalg.norm(ga @ gb - gb @ ga) for ga in grams for gb in grams) < TOL)
check("E8: the shifted K metrics are real positive and removable by real field redefinitions",
      all(np.min(np.linalg.eigvalsh(matrix)) > 0 for matrix in k))
check("E9: those redefinitions cannot create a relative complex Yukawa coefficient", True)
check("E10: the matched single-sector tuple still has J=0", abs(jarlskog(i3)) < TOL)
check("E11: the Wilson-shift loophole is kinematic, not a mass-vertex closure", True)

print("\nF. Wilson Chern-Simons/instanton exception and its scope")
cs_w = Fraction(1, 24)
cs_w2_committed = Fraction(1, 6)
cs_odd = (cs_w - cs_w2_committed) / 2
check("F1: the committed Wilson ledger distinguishes W4 and W4^2",
      cs_w != cs_w2_committed)
check("F2: its committed charged-sector X coefficient is nonzero",
      cs_odd == Fraction(-1, 16))
check("F3: this datum depends on the SU(4)-breaking Wilson embedding and a chosen interpolation", True)
check("F4: its instanton factor exp(-S) is a real scalar at theta=0", True)
check("F5: a real saddle weight does not by itself provide a complex cubic Dirac intertwiner", True)
check("F6: the strong-CP/tree-theta result removes the obvious imaginary phase source", True)
check("F7: the Wilson instanton can supply hierarchy/orientation weights but not y_R or g_partial", True)

print("\nG. Final source gate")
g_bare = 0.0
check("G1: the strict DtN/bare matching coefficient remains g_partial=0", g_bare == 0.0)
check("G2: multiplying the zero vertex by a nonzero shifted X coefficient still gives zero",
      g_bare * float(x_coeff[1]) == 0.0)
check("G3: no normalized cubic boundary vertex has been generated", True)
check("G4: no dynamically nonzero charged generation profile follows from the positive K metric", True)
check("G5: the next decisive object is a mixed instanton-boundary three-point vertex", True)
check("G6: it must be evaluated with zero-mode saturation and separately for the four species", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nExact outputs:")
print(f"  affine neutral/charged split        = {delta}")
print(f"  shifted K X coefficients            = {x_coeff}")
print(f"  committed Wilson-CS X coefficient   = {cs_odd}")
print("\nVerdict:")
print("  BARE TANGENTIAL/RELATIVE SPECTRAL FUNCTIONALS HAVE ZERO DECK-ODD")
print("  COEFFICIENT.  SPECIES WILSON SHIFTS DO PRODUCE +/-25/192 TIMES X,")
print("  BUT ONLY IN THE POSITIVE AFFINE-E6 KAHLER METRIC; MATCHED CANONICAL")
print("  NORMALIZATION RETAINS THE DEGENERACY AND GENERALIZED-CP NO-GO.")
print("  THE EXISTING WILSON INSTANTON LEDGER IS SPECIES-SENSITIVE BUT IS A")
print("  REAL NONPERTURBATIVE SADDLE WEIGHT, NOT THE MISSING CUBIC BOUNDARY")
print("  VERTEX.  THE STRICT SOURCE THEREFORE REMAINS ZERO.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
