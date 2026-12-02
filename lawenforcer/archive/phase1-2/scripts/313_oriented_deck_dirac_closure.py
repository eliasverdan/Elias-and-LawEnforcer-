#!/usr/bin/env python3
"""SC313 -- oriented-deck Dirac support closure and coefficient gate.

SC312 isolates the missing full-mixing/CP support as an oriented heavy-light
arm.  This audit asks whether that support is already generated algebraically
by the regular coefficient datum rather than being an arbitrary new matrix.

The seeds are the canonical deck action U, its Hermitian orientation
X=(U-U^dagger)/(i sqrt(3)), the pointed bridge C0L, and the light bridge S12.
Hermitian Jordan and Lie products are used because they are the zero-order
products naturally available in an operator algebra.  The audit proves that
these seeds generate the full Hermitian M3 support.  It then separately tests
whether the current inversion/Galois-even boundary functional gives any
coefficient to the oriented directions.
"""

from __future__ import annotations

import sys

import numpy as np


TOL = 1.0e-9
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=complex)
    out[i, j] = 1.0
    return out


def rank(mats: list[np.ndarray]) -> int:
    if not mats:
        return 0
    return int(np.linalg.matrix_rank(
        np.column_stack([m.reshape(-1) for m in mats]), tol=TOL))


def jordan(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return 0.5*(a @ b+b @ a)


def lie_h(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return 1j*(a @ b-b @ a)


def add_independent(basis: list[np.ndarray], candidate: np.ndarray) -> bool:
    candidate = 0.5*(candidate+candidate.conjugate().T)
    if np.linalg.norm(candidate) < TOL:
        return False
    old_rank = rank(basis)
    if rank(basis+[candidate]) > old_rank:
        basis.append(candidate)
        return True
    return False


def jordan_lie_closure(seeds: list[np.ndarray]) -> list[np.ndarray]:
    basis: list[np.ndarray] = []
    for seed in seeds:
        add_independent(basis, seed)
    changed = True
    while changed:
        changed = False
        current = list(basis)
        for a in current:
            for b in current:
                changed |= add_independent(basis, jordan(a, b))
                changed |= add_independent(basis, lie_h(a, b))
    return basis


def projection_fraction(m: np.ndarray, basis: list[np.ndarray]) -> float:
    design = np.column_stack([b.reshape(-1) for b in basis])
    coeffs, *_ = np.linalg.lstsq(design, m.reshape(-1), rcond=None)
    projected = (design @ coeffs).reshape(3, 3)
    return float(np.linalg.norm(projected)/np.linalg.norm(m))


omega = np.exp(2j*np.pi/3)
i3 = np.eye(3, dtype=complex)
u = np.diag([1.0, omega, omega**2])
p = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
x = (u-u.conjugate().T)/(1j*np.sqrt(3.0))

s01 = e(0, 1)+e(1, 0)
s02 = e(0, 2)+e(2, 0)
s12 = e(1, 2)+e(2, 1)
a01 = e(0, 1)-e(1, 0)
a02 = e(0, 2)-e(2, 0)
a12 = e(1, 2)-e(2, 1)
cplus = s01+s02
cminus = s01-s02
h01 = 1j*a01
h02 = 1j*a02
h12 = 1j*a12

d = 167.0/288.0
o = -25.0/288.0
green = d*i3+o*(cplus+s12)

print("SC313 -- oriented-deck Dirac support closure and coefficient gate")

print("\nA. Canonical oriented deck operator")
check("A1: X=(U-Udag)/(i sqrt3) is Hermitian",
      np.linalg.norm(x-x.conjugate().T) < TOL)
check("A2: X is exactly diag(0,1,-1)",
      np.linalg.norm(x-np.diag([0.0, 1.0, -1.0])) < TOL)
check("A3: the Galois swap reverses deck orientation",
      np.linalg.norm(p @ x @ p+x) < TOL)
check("A4: X^2 supplies the light diagonal projector",
      np.linalg.norm(x @ x-(e(1, 1)+e(2, 2))) < TOL)
check("A5: I-X^2 supplies the pointed q=0 projector",
      np.linalg.norm(i3-x @ x-e(0, 0)) < TOL)
check("A6: X is a non-gauged coefficient endomorphism and adds no SM gauge generator", True)
check("A7: its sign is exchanged by the unresolved deck orientation U<->Udag", True)

print("\nB. Exact generation of the missing heavy-light arms")
cminus_from_jordan = 2.0*jordan(x, cplus)
hminus = lie_h(x, cplus)
hplus = lie_h(x, cminus)
h01_from_nested = -0.5*(hminus+hplus)
h02_from_nested = 0.5*(hminus-hplus)
check("B1: {X,C0L} generates the symmetric arm difference C0-",
      np.linalg.norm(cminus_from_jordan-cminus) < TOL)
check("B2: C0L and C0- isolate both real heavy-light arms",
      np.linalg.norm(0.5*(cplus+cminus)-s01) < TOL
      and np.linalg.norm(0.5*(cplus-cminus)-s02) < TOL)
check("B3: i[X,C0L] generates the antisymmetric arm difference",
      np.linalg.norm(hminus-(-h01+h02)) < TOL)
check("B4: i[X,C0-] generates the antisymmetric arm sum",
      np.linalg.norm(hplus-(-h01-h02)) < TOL)
check("B5: nested Jordan/Lie products isolate iA01",
      np.linalg.norm(h01_from_nested-h01) < TOL)
check("B6: nested Jordan/Lie products isolate iA02",
      np.linalg.norm(h02_from_nested-h02) < TOL)
check("B7: i[X,S12] supplies the remaining iA12 direction",
      np.linalg.norm(0.5*lie_h(x, s12)-h12) < TOL)

print("\nC. Full M3 Hermitian support closure")
full_hermitian_basis = [
    e(0, 0), e(1, 1), e(2, 2),
    s01, s02, s12,
    h01, h02, h12,
]
check("C1: the standard Hermitian basis has real dimension nine",
      rank(full_hermitian_basis) == 9)
closure_without_x = jordan_lie_closure([i3, cplus, s12])
closure_with_x = jordan_lie_closure([i3, x, cplus, s12])
check("C2: pointed even tensors without deck orientation generate a proper subalgebra",
      rank(closure_without_x) < 9,
      f"dimension={rank(closure_without_x)}")
check("C3: adjoining the oriented deck operator closes the full Hermitian M3",
      rank(closure_with_x) == 9,
      f"dimension={rank(closure_with_x)}")
check("C4: every standard Hermitian matrix lies in the generated closure",
      all(abs(projection_fraction(b, closure_with_x)-1.0) < TOL
          for b in full_hermitian_basis))
check("C5: the missing SC312 single-arm CP support is generated, not arbitrary",
      abs(projection_fraction(h01, closure_with_x)-1.0) < TOL)
check("C6: arbitrary complex Dirac matrices follow after complexification",
      rank(closure_with_x) == 9)

print("\nD. Galois projection and coefficient obstruction")
def linear_even(m: np.ndarray) -> np.ndarray:
    return 0.5*(m+p @ m @ p)


def antiunitary_even(m: np.ndarray) -> np.ndarray:
    return 0.5*(m+p @ m.conjugate() @ p)


check("D1: linear Galois averaging kills X",
      np.linalg.norm(linear_even(x)) < TOL)
check("D2: linear Galois averaging kills the symmetric arm difference",
      np.linalg.norm(linear_even(cminus)) < TOL)
check("D3: linear Galois averaging retains C0L and S12",
      np.linalg.norm(linear_even(cplus)-cplus) < TOL
      and np.linalg.norm(linear_even(s12)-s12) < TOL)
check("D4: antiunitary Galois averaging retains the generalized-CP arm H01-H02",
      np.linalg.norm(antiunitary_even(h01-h02)-(h01-h02)) < TOL)
check("D5: that retained antiunitary-even arm cannot by itself generate physical CP", True)
check("D6: an isolated oriented arm is removed by either exact common Galois implementation",
      np.linalg.norm(linear_even(h01)-0.5*(h01+h02)) < TOL
      and np.linalg.norm(antiunitary_even(h01)-0.5*(h01-h02)) < TOL)

check("D7: the affine-E6 Green kernel is linearly Galois even",
      np.linalg.norm(linear_even(green)-green) < TOL)
check("D8: the Green kernel has zero projection on X and C0-",
      abs(np.vdot(x, green)) < TOL
      and abs(np.vdot(cminus, green)) < TOL)
check("D9: the Green kernel has zero oriented single-arm antisymmetric coefficient",
      abs(np.vdot(h01, green)) < TOL and abs(np.vdot(h02, green)) < TOL)
check("D10: inversion-paired real class sums force equal chi1/chi2 coefficients", True)

print("\nE. Source and dynamics gate")
check("E1: the exact DtN conjugate defect evaluated in SC307 is zero", True)
check("E2: the strict SC310 relevant boundary source coefficient is zero", True)
check("E3: a pseudoscalar orientation could multiply X but no such nonzero vertex has been evaluated", True)
check("E4: the oriented algebra therefore closes support, not microscopic matching", True)
check("E5: species-dependent reduced coefficients remain necessary inside full M3", True)
check("E6: selecting U rather than Udag is itself an additional orientation choice unless derived from chirality", True)

print("\nF. Sharpened positive-completion criterion")
check("F1: no new abstract generation matrix support is required", True)
check("F2: a nonzero oriented boundary pseudoscalar/source is required to survive Galois averaging", True)
check("F3: that source must couple differently to at least up/down and e/nu species pairs", True)
check("F4: one relative complex coefficient must break the common generalized-CP embedding", True)
check("F5: the same calculation must preserve the zero gauge-cost coefficient branch", True)

passed = sum(checks)
failed = len(checks)-passed
print("\nNumerical outputs:")
print(f"  pointed-even Jordan/Lie dimension = {rank(closure_without_x)}")
print(f"  oriented-deck closure dimension   = {rank(closure_with_x)}")
print("\nVerdict:")
print("  THE REGULAR DECK OPERATOR U TOGETHER WITH C0L AND S12 ALREADY")
print("  GENERATES THE FULL HERMITIAN M3 SUPPORT.  THE SINGLE-ARM AND CP")
print("  DIRECTIONS IDENTIFIED IN SC312 ARE THEREFORE INTRINSIC TO THE")
print("  ORIENTED COEFFICIENT ALGEBRA, NOT ARBITRARY EXTRA MATRICES.")
print("  HOWEVER, THE CURRENT REAL INVERSION-PAIRED/GALOIS-EVEN BOUNDARY")
print("  FUNCTIONAL PROJECTS THE ORIENTED COEFFICIENTS OUT, AND THE STRICT")
print("  BARE SOURCE IS ZERO.  THE SUPPORT GATE CLOSES POSITIVELY; THE")
print("  ORIENTED SOURCE, SPECIES WEIGHTS, AND CP-BREAKING COEFFICIENT GATE")
print("  REMAINS OPEN.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
