#!/usr/bin/env python3
"""SC290 -- finite one-form calculus and Majorana fluctuation test."""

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
    n = sum(b.shape[0] for b in blocks)
    out = np.zeros((n, n), dtype=complex)
    offset = 0
    for b in blocks:
        k = b.shape[0]
        out[offset:offset+k, offset:offset+k] = b
        offset += k
    return out


def rep_sm(lam, q_left, m_three):
    q_right = np.diag([lam, np.conjugate(lam)])
    m_four = block_diag(m_three, np.array([[lam]], dtype=complex))
    return block_diag(
        np.kron(q_left, np.eye(4)),
        np.kron(q_right, np.eye(4)),
        np.kron(np.eye(2), m_four),
        np.kron(np.eye(2), m_four),
    )


def rep_pointed(lam_l, lam_r, q_left, m_three):
    q_right = np.diag([lam_r, np.conjugate(lam_r)])
    m_four = block_diag(m_three, np.array([[lam_l]], dtype=complex))
    return block_diag(
        np.kron(q_left, np.eye(4)),
        np.kron(q_right, np.eye(4)),
        np.kron(np.eye(2), m_four),
        np.kron(np.eye(2), m_four),
    )


def real_matrix_rank(mats, tol=1e-8):
    if not mats:
        return 0
    design = np.column_stack([
        np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats
    ])
    return int(np.linalg.matrix_rank(design, tol=tol))


def real_span_basis(mats, tol=1e-8):
    """Return matrices forming an orthonormal basis of the real span."""
    if not mats:
        return []
    n = mats[0].shape[0]
    design = np.column_stack([
        np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats
    ])
    u, s, _ = np.linalg.svd(design, full_matrices=False)
    rank = int(np.sum(s > tol))
    out = []
    for k in range(rank):
        vec = u[:, k]
        out.append(vec[:n*n].reshape(n, n) + 1j * vec[n*n:].reshape(n, n))
    return out


def algebra_basis_sm():
    z2 = np.zeros((2, 2), dtype=complex)
    z3 = np.zeros((3, 3), dtype=complex)
    out = [rep_sm(1, z2, z3), rep_sm(1j, z2, z3)]
    out.extend([
        rep_sm(0, quat(1, 0), z3),
        rep_sm(0, quat(1j, 0), z3),
        rep_sm(0, quat(0, 1), z3),
        rep_sm(0, quat(0, 1j), z3),
    ])
    for i in range(3):
        for j in range(3):
            e = np.zeros((3, 3), dtype=complex)
            e[i, j] = 1
            out.append(rep_sm(0, z2, e))
            out.append(rep_sm(0, z2, 1j * e))
    return out


def algebra_basis_pointed():
    z2 = np.zeros((2, 2), dtype=complex)
    z3 = np.zeros((3, 3), dtype=complex)
    out = [
        rep_pointed(1, 0, z2, z3),
        rep_pointed(1j, 0, z2, z3),
        rep_pointed(0, 1, z2, z3),
        rep_pointed(0, 1j, z2, z3),
    ]
    out.extend([
        rep_pointed(0, 0, quat(1, 0), z3),
        rep_pointed(0, 0, quat(1j, 0), z3),
        rep_pointed(0, 0, quat(0, 1), z3),
        rep_pointed(0, 0, quat(0, 1j), z3),
    ])
    for i in range(3):
        for j in range(3):
            e = np.zeros((3, 3), dtype=complex)
            e[i, j] = 1
            out.append(rep_pointed(0, 0, z2, e))
            out.append(rep_pointed(0, 0, z2, 1j * e))
    return out


def one_forms(basis, d):
    return [a0 @ (d @ a1 - a1 @ d) for a0 in basis for a1 in basis]


def selfadjoint_real_one_forms(forms, tol=1e-8):
    """Self-adjoint part of the real (not complexified) one-form span."""
    basis = real_span_basis(forms, tol=tol)
    if not basis:
        return []
    constraints = []
    for f in basis:
        anti = f - f.conjugate().T
        constraints.append(np.concatenate([anti.real.ravel(), anti.imag.ravel()]))
    constraint_matrix = np.column_stack(constraints)
    _, s, vh = np.linalg.svd(constraint_matrix, full_matrices=True)
    rank = int(np.sum(s > tol))
    null_vectors = vh[rank:, :]
    return [sum(v[k] * basis[k] for k in range(len(basis)))
            for v in null_vectors]


def completed_selfadjoint_fluctuations(forms, u_j):
    candidates = []
    for h in selfadjoint_real_one_forms(forms):
        candidates.append(h + u_j @ h.conjugate() @ u_j.T)
    return candidates


print("SC290 -- finite one-form and Majorana fluctuation gate")

u_j = np.zeros((32, 32), dtype=complex)
for left, right in ((0, 16), (8, 24)):
    for k in range(8):
        u_j[left + k, right + k] = 1
        u_j[right + k, left + k] = 1

# Generic one-family Dirac block.
y = np.diag([2, 2, 2, 3,
             5, 5, 5, 7]).astype(complex)
d_dirac = np.zeros((32, 32), dtype=complex)
d_dirac[0:8, 8:16] = y
d_dirac[8:16, 0:8] = y.conjugate().T
d_dirac[16:24, 24:32] = y.conjugate()
d_dirac[24:32, 16:24] = y.T

nu_p, nu_a = 8 + 3, 24 + 3
d_majorana = np.zeros((32, 32), dtype=complex)
d_majorana[nu_p, nu_a] = 11
d_majorana[nu_a, nu_p] = 11
d_total = d_dirac + d_majorana

print("\nA. Reduced Standard Model calculus")
basis_sm = algebra_basis_sm()
check("A1: real dimension of A_SM is 24", len(basis_sm) == 24)
majorana_commutators_sm = [
    d_majorana @ a - a @ d_majorana for a in basis_sm
]
check("A2: the Majorana block commutes with the equalized SM algebra",
      max(np.linalg.norm(c) for c in majorana_commutators_sm) < TOL)

forms_dirac = one_forms(basis_sm, d_dirac)
forms_total = one_forms(basis_sm, d_total)
rank_dirac = real_matrix_rank(forms_dirac)
rank_total = real_matrix_rank(forms_total)
print(f"  raw real one-form rank: Dirac={rank_dirac}, total={rank_total}")
check("A3: adding D_M does not enlarge the represented one-form space",
      rank_total == rank_dirac)

fluc_sm = completed_selfadjoint_fluctuations(forms_total, u_j)
rank_fluc_sm = real_matrix_rank(fluc_sm)
print(f"  real rank of J-completed Hermitian finite fluctuations = {rank_fluc_sm}")
check("A4: reduced finite fluctuation space has four real scalar directions",
      rank_fluc_sm == 4)

# Check support: only ordinary L/R Dirac channels, no particle-antiparticle
# Majorana channel.
majorana_channel_size = max(
    abs(f[nu_p, nu_a]) + abs(f[nu_a, nu_p]) for f in fluc_sm
)
check("A5: reduced inner fluctuations contain no Majorana singlet channel",
      majorana_channel_size < TOL)

# A6: the four real directions form one irreducible weak doublet: the space
# is invariant under the adjoint action of the represented SU(2)_L and the
# orbit of a single generic element already spans it.
rng290 = np.random.default_rng(290)
fluc_basis = real_span_basis(fluc_sm)


def su2_unitary():
    a = rng290.normal() + 1j * rng290.normal()
    b = rng290.normal() + 1j * rng290.normal()
    n = np.sqrt(abs(a) ** 2 + abs(b) ** 2)
    return quat(a / n, b / n)


unitaries = []
for _ in range(6):
    u_left = rep_sm(1, su2_unitary(), np.eye(3, dtype=complex))
    unitaries.append(u_left @ (u_j @ u_left.conj() @ u_j.T))
inv_ok = True
for u in unitaries:
    for f in fluc_basis:
        g = u @ f @ u.conj().T
        coef, _, _, _ = np.linalg.lstsq(
            np.column_stack([np.concatenate([x.real.ravel(), x.imag.ravel()])
                             for x in fluc_basis]),
            np.concatenate([g.real.ravel(), g.imag.ravel()]), rcond=None)
        recon = sum(c * x for c, x in zip(coef, fluc_basis))
        inv_ok &= np.abs(recon - g).max() < 1e-7
f0 = fluc_basis[0]
orbit = [u @ f0 @ u.conj().T for u in unitaries] + [f0]
orbit_rank = real_matrix_rank(orbit)
check("A6: the four real directions are one weak doublet: the fluctuation"
      " space is invariant under the full bimodule gauge action"
      " U = pi(u) J pi(u) J^-1 of SU(2)_L and the orbit of a single"
      f" generic element spans all four directions (orbit rank {orbit_rank})",
      inv_ok and orbit_rank == 4)

print("\nB. Pre-equalizer pointed algebra")
basis_p = algebra_basis_pointed()
check("B1: real dimension of A_N is 26", len(basis_p) == 26)
majorana_commutators_p = [
    d_majorana @ a - a @ d_majorana for a in basis_p
]
check("B2: D_M does not commute when C_l and C_R remain separate",
      max(np.linalg.norm(c) for c in majorana_commutators_p) > 1)

forms_p = one_forms(basis_p, d_total)
fluc_p = completed_selfadjoint_fluctuations(forms_p, u_j)
rank_fluc_p = real_matrix_rank(fluc_p)
print(f"  real rank of pointed J-completed Hermitian fluctuations = {rank_fluc_p}")
check("B3: pointed calculus is larger than the SM Higgs calculus",
      rank_fluc_p > rank_fluc_sm)
majorana_channel_p = max(
    abs(f[nu_p, nu_a]) + abs(f[nu_a, nu_p]) for f in fluc_p
)
check("B4: pointed calculus contains a fluctuating Majorana singlet channel",
      majorana_channel_p > 1)

# Ordinary first order fails for the pointed algebra with D_M.
sample_a = rep_pointed(2+1j, 3-2j, quat(1+1j, 2), np.eye(3))
sample_b = rep_pointed(1-2j, 4+1j, quat(2-1j, 1+1j),
                       np.diag([1, 2, 3]))
b_op = u_j @ sample_b.T @ u_j.T
fo = ((d_total @ sample_a - sample_a @ d_total) @ b_op
      - b_op @ (d_total @ sample_a - sample_a @ d_total))
check("B5: nonzero D_M violates ordinary first order on A_N",
      np.linalg.norm(fo) > 1)

print("\nC. Consequences for breaking")

# C1: iterating the fluctuation does not open the Majorana channel either:
# fluctuate D once by a generic element of the fluctuation space, recompute
# the calculus, and verify the channel is still absent with the same rank.
coefs = rng290.normal(size=len(fluc_basis))
F0 = sum(c * f for c, f in zip(coefs, fluc_basis))
F0 = 0.5 * (F0 + F0.conj().T)
d_prime = d_total + F0
forms_prime = one_forms(basis_sm, d_prime)
fluc_prime = completed_selfadjoint_fluctuations(forms_prime, u_j)
rank_prime = real_matrix_rank(fluc_prime)
channel_prime = max(abs(f[nu_p, nu_a]) + abs(f[nu_a, nu_p])
                    for f in fluc_prime)
check("C1: the reduced triple cannot generate its own order parameter at"
      " second order either -- after fluctuating D by a generic element of"
      " the Higgs space, the recomputed calculus still has rank 4 and no"
      f" Majorana channel (rank {rank_prime}, channel {channel_prime:.1e})",
      rank_prime == 4 and channel_prime < TOL)

# C2: the fluctuation space is supported exactly on the Dirac (Yukawa)
# blocks PL-PR and AL-AR (plus adjoints): the electroweak Higgs sector.
support_ok = True
for f in fluc_basis:
    m = np.abs(f) > 1e-9
    allowed = np.zeros((32, 32), dtype=bool)
    allowed[0:8, 8:16] = allowed[8:16, 0:8] = True
    allowed[16:24, 24:32] = allowed[24:32, 16:24] = True
    support_ok &= not np.any(m & ~allowed)
check("C2: the finite inner fluctuation is supported exactly on the"
      " particle and CPT Yukawa blocks -- the electroweak Higgs sector"
      " and nothing else", support_ok)

note("C3: a fluctuating Majorana scalar requires the unequal-character"
     " parent stage -- computed above: the pointed calculus has the"
     " channel (B4), the equalized calculus does not (A5).")
note("C4: the parent stage with nonzero D_M lies beyond ordinary first"
     " order -- computed in B5; the beyond-first-order framework is the"
     " CCvS setting cited in the paper.")
note("C5: scope -- algebra selection (SC298/SC348/SC300) and spontaneous"
     " breaking (SC323-SC325, SC331, SC334-SC335) are distinct claims,"
     " certified by distinct scripts.")

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  AFTER THE MAJORANA EQUALIZER, D_M COMMUTES WITH A_SM AND DOES NOT")
print("  FLUCTUATE. THE REDUCED TRIPLE HAS EXACTLY ONE COMPLEX HIGGS DOUBLET.")
print("  A DYNAMICAL NON-WILSON MAJORANA BREAKING FIELD EXISTS ONLY BEFORE")
print("  EQUALIZATION, WHERE ORDINARY FIRST ORDER FAILS.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
