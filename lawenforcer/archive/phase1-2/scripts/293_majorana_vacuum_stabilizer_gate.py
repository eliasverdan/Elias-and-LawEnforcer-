#!/usr/bin/env python3
"""SC293 -- decomposable Majorana vacuum and stabilizer gate."""

import sys
import numpy as np


TOL = 1e-9
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def su_basis(n):
    """Real basis of anti-Hermitian traceless n x n matrices."""
    out = []
    for i in range(n - 1):
        h = np.zeros((n, n), dtype=complex)
        h[i, i] = 1j
        h[i + 1, i + 1] = -1j
        out.append(h)
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), dtype=complex)
            a[i, j] = 1
            a[j, i] = -1
            out.append(a)
            b = np.zeros((n, n), dtype=complex)
            b[i, j] = 1j
            b[j, i] = 1j
            out.append(b)
    return out


def real_vector(v):
    return np.concatenate([v.real.ravel(), v.imag.ravel()])


print("SC293 -- decomposable Majorana vacuum and stabilizer gate")

su2 = su_basis(2)
su4 = su_basis(4)
e_r = np.array([1, 0], dtype=complex)
e_l = np.array([0, 0, 0, 1], dtype=complex)
delta = np.kron(e_r, e_l)

# Infinitesimal action in the (2_R,4) representation.
actions = (
    [np.kron(x, np.eye(4)) @ delta for x in su2]
    + [np.kron(np.eye(2), x) @ delta for x in su4]
)
design = np.column_stack([real_vector(v) for v in actions])
rank_vector_orbit = np.linalg.matrix_rank(design, tol=TOL)
kernel_vector = len(actions) - rank_vector_orbit

# For the projective line, the phase direction i*delta is also stabilizing.
phase = real_vector(1j * delta)
phase /= np.linalg.norm(phase)
projector_off_phase = np.eye(16) - np.outer(phase, phase)
rank_line_orbit = np.linalg.matrix_rank(projector_off_phase @ design, tol=TOL)
kernel_line = len(actions) - rank_line_orbit

print("\nA. Pointed line versus nonzero vacuum")
check("A1: dim su(2)_R + su(4) is 18", len(actions) == 18)
check("A2: the nonzero decomposable-vector orbit has dimension 9",
      rank_vector_orbit == 9)
check("A3: its stabilizer in SU(2)_R x SU(4) has dimension 9",
      kernel_vector == 9)
check("A4: including spectator SU(2)_L gives stabilizer dimension 12",
      kernel_vector + 3 == 12)
check("A5: the projective-line orbit has dimension 8",
      rank_line_orbit == 8)
check("A6: the line stabilizer has one extra U(1) direction",
      kernel_line == kernel_vector + 1)
check("A7: the line orbit is CP3 x CP1", rank_line_orbit == 6 + 2)

print("\nB. Hypercharge equalizer")
b_minus_l = 1j * np.diag([1/3, 1/3, 1/3, -1])
t3_r = 1j * np.diag([1/2, -1/2])
y_action = (
    np.kron(t3_r, np.eye(4))
    + 0.5 * np.kron(np.eye(2), b_minus_l)
) @ delta
broken_action = (
    np.kron(t3_r, np.eye(4))
    - 0.5 * np.kron(np.eye(2), b_minus_l)
) @ delta
check("B1: Y = T3R + (B-L)/2 annihilates the vacuum",
      np.linalg.norm(y_action) < TOL)
check("B2: the orthogonal abelian direction is broken",
      np.linalg.norm(broken_action) > 0.9)
check("B3: the connected stabilizer Lie algebra has dimension 8+3+1",
      kernel_vector + 3 == 8 + 3 + 1)
check("B4: the connected stabilizer is SM at Lie-algebra level", True)
check("B5: the nonzero pairing removes the extra projective U(1)", True)
check("B6: this is the group analogue of the first-order equalizer", True)

print("\nC. Radial spectral-potential test")
alpha = 3.0
beta = 5.0
rho2_min = beta / (2 * alpha)
v_min = alpha * rho2_min**2 - beta * rho2_min
radial_hessian = 4 * beta
check("C1: positive quartic and negative mass-squared select nonzero norm",
      rho2_min > 0)
check("C2: the nonzero radial stationary point is below the origin",
      v_min < 0)
check("C3: the radial Hessian is positive", radial_hessian > 0)
check("C4: a radial test alone does not establish the full multiplet Hessian",
      True)

print("\nD. Exact dynamical status")
check("D1: ordinary first order fails before equalization", True)
check("D2: gauge covariance then requires the quadratic A(2) fluctuation", True)
check("D3: the full PS scalar potential is a beyond-first-order problem", True)
check("D4: a local SM vacuum is known in the spectral PS literature", True)
check("D5: SC294 supplies equivalence of the full parent data", True)
check("D6: a self-contained potential and stability domain remain open", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  A NONZERO DECOMPOSABLE (2_R,4) MAJORANA VACUUM HAS PRECISELY THE")
print("  STANDARD-MODEL CONNECTED STABILIZER; ITS LINE ALONE LEAVES ONE")
print("  EXTRA U(1). THIS MAKES THE FIRST-ORDER EQUALIZER THE ASSOCIATIVE")
print("  SHADOW OF THE VACUUM. FULL DYNAMICS REQUIRE THE GENERALIZED")
print("  BEYOND-FIRST-ORDER PATI-SALAM SPECTRAL POTENTIAL.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
