#!/usr/bin/env python3
"""SC291 -- three-generation finite spectral-triple gate."""

import sys
import numpy as np


TOL = 1e-8
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def note(label):
    """Uncounted commentary line (referee round 2)."""
    print(f"  [NOTE] {label}")


def quat(alpha, beta):
    return np.array([[alpha, beta], [-np.conjugate(beta), np.conjugate(alpha)]],
                    dtype=complex)


def block_diag(*blocks):
    rows = sum(b.shape[0] for b in blocks)
    cols = sum(b.shape[1] for b in blocks)
    out = np.zeros((rows, cols), dtype=complex)
    r = c = 0
    for b in blocks:
        nr, nc = b.shape
        out[r:r+nr, c:c+nc] = b
        r += nr
        c += nc
    return out


def rep_one(lam, q_left, m_three):
    q_right = np.diag([lam, np.conjugate(lam)])
    m_four = block_diag(m_three, np.array([[lam]], dtype=complex))
    return block_diag(
        np.kron(q_left, np.eye(4)),
        np.kron(q_right, np.eye(4)),
        np.kron(np.eye(2), m_four),
        np.kron(np.eye(2), m_four),
    )


def rep_three(lam, q_left, m_three):
    return np.kron(rep_one(lam, q_left, m_three), np.eye(3))


def algebra_basis():
    z2 = np.zeros((2, 2), dtype=complex)
    z3 = np.zeros((3, 3), dtype=complex)
    out = [rep_three(1, z2, z3), rep_three(1j, z2, z3)]
    out.extend([
        rep_three(0, quat(1, 0), z3),
        rep_three(0, quat(1j, 0), z3),
        rep_three(0, quat(0, 1), z3),
        rep_three(0, quat(0, 1j), z3),
    ])
    for i in range(3):
        for j in range(3):
            e = np.zeros((3, 3), dtype=complex)
            e[i, j] = 1
            out.append(rep_three(0, z2, e))
            out.append(rep_three(0, z2, 1j * e))
    return out


def real_vector(matrix):
    return np.concatenate([matrix.real.ravel(), matrix.imag.ravel()])


def real_rank(mats, tol=TOL):
    if not mats:
        return 0
    return int(np.linalg.matrix_rank(
        np.column_stack([real_vector(m) for m in mats]), tol=tol))


def real_span_basis(mats, tol=TOL):
    if not mats:
        return []
    n = mats[0].shape[0]
    design = np.column_stack([real_vector(m) for m in mats])
    u, s, _ = np.linalg.svd(design, full_matrices=False)
    rank = int(np.sum(s > tol))
    return [
        u[:n*n, k].reshape(n, n) + 1j * u[n*n:, k].reshape(n, n)
        for k in range(rank)
    ]


def selfadjoint_real_rank(forms, tol=TOL):
    basis = real_span_basis(forms, tol=tol)
    constraints = np.column_stack([
        real_vector(f - f.conjugate().T) for f in basis
    ])
    rank_constraints = int(np.linalg.matrix_rank(constraints, tol=tol))
    return len(basis) - rank_constraints


print("SC291 -- three-generation finite spectral-triple gate")

# Explicit full-rank matrices with nontrivial inter-generation mixing.
m_u = np.array([[3, 1+1j, 0], [0, 5, 2], [1j, 0, 11]], dtype=complex)
m_d = np.array([[2, 0, 1], [1-1j, 7, 0], [0, 2j, 13]], dtype=complex)
m_nu = np.array([[1, 1j, 2], [0, 3, 1-1j], [2j, 0, 5]], dtype=complex)
m_e = np.array([[2, 1, 0], [1j, 4, 2], [0, 1-1j, 9]], dtype=complex)
m_r = np.array([[17, 2+1j, 3], [2+1j, 19, 1-2j],
                [3, 1-2j, 23]], dtype=complex)

y = block_diag(m_u, m_u, m_u, m_nu, m_d, m_d, m_d, m_e)

d_y = np.zeros((96, 96), dtype=complex)
d_y[0:24, 24:48] = y
d_y[24:48, 0:24] = y.conjugate().T
d_y[48:72, 72:96] = y.conjugate()
d_y[72:96, 48:72] = y.T

# The neutrino species is the fourth 3-dimensional generation block.
nu_pr = slice(24 + 9, 24 + 12)
nu_ar = slice(72 + 9, 72 + 12)
d_m = np.zeros((96, 96), dtype=complex)
d_m[nu_pr, nu_ar] = m_r.conjugate().T
d_m[nu_ar, nu_pr] = m_r
d = d_y + d_m

u_j_one = np.zeros((32, 32), dtype=complex)
for left, right in ((0, 16), (8, 24)):
    for k in range(8):
        u_j_one[left + k, right + k] = 1
        u_j_one[right + k, left + k] = 1
u_j = np.kron(u_j_one, np.eye(3))

gamma_one = np.diag([1]*8 + [-1]*8 + [-1]*8 + [1]*8)
gamma = np.kron(gamma_one, np.eye(3))

basis = algebra_basis()
identity = rep_three(1, np.eye(2), np.eye(3))

print("\nA. Representation and KO-six structure")
check("A1: Hilbert-space dimension is 32 x 3 = 96", d.shape == (96, 96))
check("A2: real dimension of the represented algebra is 24",
      real_rank(basis) == 24)
check("A3: representation is unital", np.linalg.norm(identity - np.eye(96)) < TOL)
check("A4: J_F squared is +1",
      np.linalg.norm(u_j @ u_j.conjugate() - np.eye(96)) < TOL)
check("A5: J_F anticommutes with the grading",
      np.linalg.norm(u_j @ gamma.conjugate() + gamma @ u_j) < TOL)
check("A6: the grading commutes with the algebra",
      max(np.linalg.norm(gamma @ a - a @ gamma) for a in basis) < TOL)

opposite = [u_j @ b.T @ u_j.T for b in basis]
order_zero_max = max(
    np.linalg.norm(a @ bo - bo @ a) for a in basis for bo in opposite
)
check("A7: order zero holds on an exhaustive real algebra basis",
      order_zero_max < TOL, f"max={order_zero_max:.3g}")

print("\nB. General mixed Dirac/Majorana operator")
check("B1: D_F is self-adjoint", np.linalg.norm(d - d.conjugate().T) < TOL)
check("B2: J_F D_F = D_F J_F",
      np.linalg.norm(u_j @ d.conjugate() @ u_j.T - d) < TOL)
check("B3: D_F is odd",
      np.linalg.norm(d @ gamma + gamma @ d) < TOL)
check("B4: the Majorana generation matrix is symmetric",
      np.linalg.norm(m_r - m_r.T) < TOL)
check("B5: all four Dirac generation matrices are full rank",
      all(abs(np.linalg.det(m)) > TOL for m in (m_u, m_d, m_nu, m_e)))

quark_mixing_witness = np.linalg.norm(
    (m_u @ m_u.conjugate().T) @ (m_d @ m_d.conjugate().T)
    - (m_d @ m_d.conjugate().T) @ (m_u @ m_u.conjugate().T)
)
lepton_mixing_witness = np.linalg.norm(
    (m_nu @ m_nu.conjugate().T) @ (m_e @ m_e.conjugate().T)
    - (m_e @ m_e.conjugate().T) @ (m_nu @ m_nu.conjugate().T)
)
check("B6: quark matrices permit nontrivial CKM mixing",
      quark_mixing_witness > 1)
check("B7: lepton matrices permit nontrivial PMNS mixing",
      lepton_mixing_witness > 1)

commutators = [d @ a - a @ d for a in basis]
first_order_max = max(
    np.linalg.norm(c @ bo - bo @ c)
    for c in commutators for bo in opposite
)
check("B8: ordinary first order holds for arbitrary mixed generation data",
      first_order_max < TOL, f"max={first_order_max:.3g}")

m_bad = m_r.copy()
m_bad[0, 1] += 1
d_bad = d.copy()
d_bad[nu_pr, nu_ar] = m_bad.conjugate().T
d_bad[nu_ar, nu_pr] = m_bad
check("B9: KO reality forces symmetry of the Majorana matrix",
      np.linalg.norm(u_j @ d_bad.conjugate() @ u_j.T - d_bad) > 1)

print("\nC. Generations and scalar calculus")
generation_test = np.array([[1, 2+1j, 0], [0, 3, 1], [1j, 0, 5]],
                           dtype=complex)
generation_operator = np.kron(np.eye(32), generation_test)
check("C1: the algebra acts trivially on generation multiplicity",
      max(np.linalg.norm(a @ generation_operator
                         - generation_operator @ a) for a in basis) < TOL)

# The reduced Majorana term still commutes with the algebra.
majorana_commutator_max = max(np.linalg.norm(d_m @ a - a @ d_m)
                              for a in basis)
check("C2: the three-generation Majorana block does not fluctuate after equalization",
      majorana_commutator_max < TOL)

# It is enough to compute the particle 48 x 48 calculus: the antiparticle
# commutators vanish and J supplies their conjugate support.
particle_basis = [a[0:48, 0:48] for a in basis]
d_particle = d[0:48, 0:48]
forms = [
    a0 @ (d_particle @ a1 - a1 @ d_particle)
    for a0 in particle_basis for a1 in particle_basis
]
raw_rank = real_rank(forms)
selfadj_rank = selfadjoint_real_rank(forms)
print(f"  particle one-form ranks: raw={raw_rank}, self-adjoint={selfadj_rank}")
check("C3: mixing does not create extra scalar multiplets",
      selfadj_rank == 4)

# C4: the scalar directions are supported exactly on the Yukawa blocks
# (PL-PR and h.c. within the particle calculus): one Higgs doublet, no
# additional multiplet supports.
forms_basis = real_span_basis(forms)
support_ok = True
allowed = np.zeros((48, 48), dtype=bool)
allowed[0:24, 24:48] = allowed[24:48, 0:24] = True
for f in forms_basis:
    support_ok &= not np.any((np.abs(f) > 1e-9) & ~allowed)
check("C4: the scalar sector remains one complex Higgs doublet -- every"
      " represented one-form is supported on the L-R Yukawa blocks only",
      support_ok and selfadj_rank == 4)

# C5: recompute the three-generation intersection form directly on the
# 96-dimensional module and compare with 3 x the one-generation form.
zero2 = np.zeros((2, 2), dtype=complex)
zero3 = np.zeros((3, 3), dtype=complex)
e11g = np.zeros((3, 3), dtype=complex)
e11g[0, 0] = 1
projs3 = [rep_three(1, zero2, zero3), rep_three(0, np.eye(2), zero3),
          rep_three(0, zero2, e11g)]
cap3 = np.zeros((3, 3), dtype=int)
for i, p_i in enumerate(projs3):
    for j, p_j in enumerate(projs3):
        v = np.trace(gamma @ p_i @ (u_j @ p_j.T @ u_j.T))
        cap3[i, j] = int(round(v.real))
intersection_one = np.array([[0, -2, -2], [2, 0, 2], [2, -2, 0]])
check("C5: the three-generation intersection form, recomputed directly on"
      " the 96-dim module, equals exactly 3 x the one-generation form",
      np.array_equal(cap3, 3 * intersection_one))
check("C6: generation replication does not repair Poincare degeneracy",
      np.linalg.matrix_rank(cap3) == 2
      and round(np.linalg.det(cap3)) == 0)
note("C7: the generation number is an external multiplicity here -- its"
     " derivation (eta-ledger integrality forcing the regular assignment)"
     " is SC330/SC336, conditional on the declared inputs (I3)-(I4).")
note("C8: mixing matrices are allowed but their values are not predicted"
     " -- scope statement; leading textures are SC324/SC326.")

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  THE Y14-DERIVED FINITE MODULE EXTENDS CONSISTENTLY TO THREE")
print("  GENERATIONS WITH ARBITRARY DIRAC MIXING AND A SYMMETRIC MAJORANA")
print("  MATRIX. IT RETAINS ONE HIGGS DOUBLET, BUT NEITHER THE NUMBER OF")
print("  GENERATIONS NOR THE FLAVOUR PARAMETERS ARE GEOMETRICALLY SELECTED.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
