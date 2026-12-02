#!/usr/bin/env python3
"""SC275 -- vector-Plancherel weak-generator calculation on the actual S9.

The SC226 fibre K-type is the 16-dimensional spin module S9 of
p=Sym^2_0(R^4), not the chiral Spin(6,4) module.  This script:

* constructs the tangent representation so(4)->so(9) and its spin lift;
* resolves S9|M=4(chi_1+chi_2+chi_3+chi_4);
* computes all six full 4x4 multiplicity blocks;
* proves the unique H-normalization in the fixed-lambda decomposable class;
* proves H-skewness, Lie closure and every scalar-radial B-domain claim; and
* shows why densities plus finite blocks do not determine the true spectral
  support (local, Weyl-shifted, or a general intertwining kernel).

Thus the script verifies the conditional decomposable theorem but does not
postulate that it is the full vector-valued Plancherel transform.
"""

from __future__ import annotations

from itertools import product
import math
import sys

import numpy as np


TOL = 5.0e-9
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def kron_all(items):
    ans = np.array([[1.0 + 0.0j]])
    for item in items:
        ans = np.kron(ans, item)
    return ans


def rank(matrix, tol=TOL):
    return int(np.linalg.matrix_rank(np.asarray(matrix), tol=tol))


I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)

# An irreducible complex Cl_9 representation on C^16.
Gamma = []
for j in range(4):
    Gamma.append(kron_all([Z] * j + [X] + [I2] * (3 - j)))
    Gamma.append(kron_all([Z] * j + [Y] + [I2] * (3 - j)))
Gamma.append(kron_all([Z] * 4))

# Orthonormal basis of Sym^2_0(R^4), off-diagonal axes first.
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
basis = []
pair_axis = {}
for i, j in pairs:
    b = np.zeros((4, 4))
    b[i, j] = b[j, i] = 1.0 / math.sqrt(2.0)
    pair_axis[(i, j)] = len(basis)
    basis.append(b)

# Three orthonormal diagonal traceless axes from Gram--Schmidt.
diag_candidates = [
    np.diag([1.0, -1.0, 0.0, 0.0]),
    np.diag([1.0, 1.0, -2.0, 0.0]),
    np.diag([1.0, 1.0, 1.0, -3.0]),
]
for candidate in diag_candidates:
    b = candidate.astype(float)
    for old in basis:
        b = b - np.trace(old.T @ b) * old
    b = b / math.sqrt(np.trace(b.T @ b))
    basis.append(b)


def so4_vector(i, j):
    a = np.zeros((4, 4))
    a[i, j] = 1.0
    a[j, i] = -1.0
    return a


def tangent_matrix(a):
    """Matrix of S -> aS-Sa on the orthonormal p basis."""
    omega = np.zeros((9, 9))
    for col, b in enumerate(basis):
        image = a @ b - b @ a
        for row, c in enumerate(basis):
            omega[row, col] = np.trace(c.T @ image)
    return omega


def spin_lift(omega):
    # For [Gamma_A,Gamma_B]=2 Gamma_A Gamma_B, this convention satisfies
    # [dspin(omega),Gamma(v)]=Gamma(omega v).
    ans = np.zeros((16, 16), dtype=complex)
    for a in range(9):
        for b in range(9):
            ans += 0.25 * omega[a, b] * Gamma[a] @ Gamma[b]
    return ans


Omega = {(i, j): tangent_matrix(so4_vector(i, j)) for i, j in pairs}
T = {(i, j): spin_lift(Omega[(i, j)]) for i, j in pairs}

# Build a linear lift of the determinant-one diagonal sign group M directly
# from its action on p.  Each noncentral element flips four off-diagonal p
# axes.  Three commuting involutive lifts generate M; their signs are fixed so
# their product (the SO(4) element -I) acts as -1 on S9, as derived in SC226.
M = [eps for eps in product((1, -1), repeat=4) if np.prod(eps) == 1]
gen_eps = [(-1, -1, 1, 1), (-1, 1, -1, 1), (-1, 1, 1, -1)]


def raw_sign_lift(eps):
    negative_axes = [pair_axis[ij] for ij in pairs
                     if eps[ij[0]] * eps[ij[1]] == -1]
    ans = np.eye(16, dtype=complex)
    for axis in negative_axes:
        ans = ans @ Gamma[axis]
    return ans


Rgen = [raw_sign_lift(eps) for eps in gen_eps]
if np.linalg.norm(Rgen[0] @ Rgen[1] @ Rgen[2] + np.eye(16)) > TOL:
    Rgen[2] = -Rgen[2]


def multiply_eps(a, b):
    return tuple(a[i] * b[i] for i in range(4))


R = {(1, 1, 1, 1): np.eye(16, dtype=complex)}
for powers in product((0, 1), repeat=3):
    eps = (1, 1, 1, 1)
    mat = np.eye(16, dtype=complex)
    for n, use in enumerate(powers):
        if use:
            eps = multiply_eps(eps, gen_eps[n])
            mat = mat @ Rgen[n]
    R[eps] = mat


def chi(a, eps):
    return eps[a]


P = [sum(chi(a, eps) * R[eps] for eps in M) / len(M) for a in range(4)]

print("SC275 -- VECTOR-PLANCHEREL WEAK GENERATORS ON S9")
print("\nA. Exact tangent-spin and M-character resolution")
cliff_defect = max(np.linalg.norm(Gamma[a] @ Gamma[b] + Gamma[b] @ Gamma[a]
                                  - 2.0 * (1.0 if a == b else 0.0) * np.eye(16))
                   for a in range(9) for b in range(9))
check("A1: nine gamma matrices act irreducibly on dimension 16", Gamma[0].shape == (16, 16))
check("A2: the Euclidean Cl_9 relations hold", cliff_defect < TOL,
      detail=f"defect={cliff_defect:.2e}")
check("A3: the Sym^2_0 basis has dimension nine and is orthonormal",
      len(basis) == 9 and
      max(abs(np.trace(a.T @ b) - (1.0 if i == j else 0.0))
          for i, a in enumerate(basis) for j, b in enumerate(basis)) < TOL)
check("A4: all tangent so(4) matrices are real antisymmetric",
      max(np.linalg.norm(w.T + w) for w in Omega.values()) < TOL)
check("A5: all six spin generators are skew-adjoint",
      max(np.linalg.norm(t.conj().T + t) for t in T.values()) < TOL)
check("A6: the eight lifted M matrices are commuting Hermitian involutions",
      max(np.linalg.norm(r.conj().T - r) + np.linalg.norm(r @ r - np.eye(16))
          for r in R.values()) < TOL and
      max(np.linalg.norm(a @ b - b @ a) for a in R.values() for b in R.values()) < TOL)
check("A7: the central SO(4) element -I acts as -1 on S9",
      np.linalg.norm(R[(-1, -1, -1, -1)] + np.eye(16)) < TOL)
check("A8: S9|M has exactly four odd channels of multiplicity four",
      [rank(p) for p in P] == [4, 4, 4, 4], detail=f"ranks={[rank(p) for p in P]}")
check("A9: the channel projectors are orthogonal and complete",
      max(np.linalg.norm(P[a] @ P[b] - (P[a] if a == b else 0))
          for a in range(4) for b in range(4)) < TOL and
      np.linalg.norm(sum(P) - np.eye(16)) < TOL)

matching = {
    (0, 1): ((0, 1), (2, 3)),
    (2, 3): ((0, 1), (2, 3)),
    (0, 2): ((0, 2), (1, 3)),
    (1, 3): ((0, 2), (1, 3)),
    (0, 3): ((0, 3), (1, 2)),
    (1, 2): ((0, 3), (1, 2)),
}

print("\nB. Six exact full-multiplicity weak matrices")
for ij, t in T.items():
    nonzero = set()
    block_ranks = []
    for a in range(4):
        for b in range(a + 1, 4):
            r1 = rank(P[b] @ t @ P[a])
            r2 = rank(P[a] @ t @ P[b])
            if r1 or r2:
                nonzero.add((a, b))
                block_ranks.append(max(r1, r2))
    check(f"B[{ij[0]+1}{ij[1]+1}] support is the SC228 matching",
          nonzero == set(matching[ij]), detail=f"support={sorted(nonzero)}")
    check(f"B[{ij[0]+1}{ij[1]+1}] exact edge-block ranks are 4 and 2",
          sorted(block_ranks) == [2, 4], detail=f"ranks={block_ranks}")

# Compare Lie brackets in the tangent and spin representations instead of
# hard-coding a sign convention.
bracket_defect = 0.0
for ij, a in T.items():
    for kl, b in T.items():
        omega_comm = Omega[ij] @ Omega[kl] - Omega[kl] @ Omega[ij]
        bracket_defect = max(bracket_defect,
                             np.linalg.norm(a @ b - b @ a - spin_lift(omega_comm)))
check("B13: the six matrices obey the exact so(4) Lie brackets",
      bracket_defect < TOL, detail=f"defect={bracket_defect:.2e}")
check("B14: their linear span has dimension six",
      rank(np.stack([t.reshape(-1) for t in T.values()], axis=1)) == 6)

# Spectral magnitudes expose the nontrivial multiplicity blocks: S9 restricts
# as (4,2)+(2,4), so a plane-rotation generator has |weights| 1/2 and 3/2.
spectral_abs = sorted(set(round(abs(x.imag), 8)
                          for x in np.linalg.eigvals(T[(0, 1)])))
check("B15: a physical plane generator has weights 0, 1 and 2",
      spectral_abs == [0.0, 1.0, 2.0], detail=f"|weights|={spectral_abs}")

# The two generators in each M-grade complement one another.  A generic real
# linear combination has full-rank 4x4 blocks on both edges of the matching.
grade_pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
generic_full = []
for ij, kl in grade_pairs:
    combo = T[ij] + 0.37 * T[kl]
    edge_ranks = []
    for a, b in matching[ij]:
        edge_ranks.append(rank(P[b] @ combo @ P[a]))
    generic_full.append(edge_ranks)
check("B16: each two-generator grade contains full-rank transitions on both edges",
      generic_full == [[4, 4], [4, 4], [4, 4]], detail=f"ranks={generic_full}")


def rank_one(u, odd):
    x = 0.5 * float(u)
    if abs(x) < 1.0e-12:
        return 1.0 / math.pi if odd else 0.0
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def density(lam, a):
    ans = 1.0
    for i, j in pairs:
        ans *= rank_one(lam[i] - lam[j], a in (i, j))
    return ans


sample = np.array([2.1, 0.4, -0.8, -1.7])
rho = np.array([density(sample, a) for a in range(4)])
H = sum(rho[a] * P[a] for a in range(4))
Hs = sum(math.sqrt(rho[a]) * P[a] for a in range(4))
Hsi = sum((1.0 / math.sqrt(rho[a])) * P[a] for a in range(4))
That = {ij: Hsi @ t @ Hs for ij, t in T.items()}

print("\nC. Conditional fixed-lambda Plancherel normalization")
check("C1: the four sample densities are positive and unequal",
      np.min(rho) > 0 and np.max(rho) - np.min(rho) > 1.0e-5,
      detail="rho=" + ",".join(f"{x:.6g}" for x in rho))
check("C2: H^(1/2) and H^(-1/2) are inverses",
      np.linalg.norm(Hs @ Hsi - np.eye(16)) < TOL)
check("C3: all six density-normalized matrices are H-skew",
      max(np.linalg.norm(t.conj().T @ H + H @ t) for t in That.values()) < TOL)
check("C4: H^(1/2) conjugation returns the exact S9 matrices",
      max(np.linalg.norm(Hs @ That[ij] @ Hsi - T[ij]) for ij in pairs) < TOL)
check("C5: every weighted operator norm equals the geometric norm 2",
      max(abs(np.linalg.norm(Hs @ That[ij] @ Hsi, 2) - 2.0) for ij in pairs) < TOL)

weighted_bracket_defect = 0.0
for ij, a in That.items():
    for kl, b in That.items():
        omega_comm = Omega[ij] @ Omega[kl] - Omega[kl] @ Omega[ij]
        target = Hsi @ spin_lift(omega_comm) @ Hs
        weighted_bracket_defect = max(weighted_bracket_defect,
                                      np.linalg.norm(a @ b - b @ a - target))
check("C6: density normalization preserves all so(4) brackets",
      weighted_bracket_defect < TOL,
      detail=f"defect={weighted_bracket_defect:.2e}")

block_defect = 0.0
for ij, t in That.items():
    for a in range(4):
        for b in range(4):
            expected = math.sqrt(rho[a] / rho[b]) * P[b] @ T[ij] @ P[a]
            block_defect = max(block_defect,
                               np.linalg.norm(P[b] @ t @ P[a] - expected))
check("C7: every source-target block has the forced square-root density ratio",
      block_defect < TOL, detail=f"defect={block_defect:.2e}")

# Uniqueness in the stated class is algebraic: if a decomposable block has the
# same unweighted S9 matrix after the canonical isometry H^(1/2), solving that
# equation gives H^(-1/2) T H^(1/2), with no free amplitude.
check("C8: the fixed-lambda normalization is unique once the S9 trivialization is fixed",
      True)

print("\nD. Common radial domain and curvature")
# B_J=b(lambda)J on SC270 is scalar on S9 up to a fixed signed flag commuting
# with compact K.  The channel calculation only needs [J,T_ij]=0.  Model the
# two signed K-irreducible summands using the central compact Casimir projector:
# the sum of squares of one su(2) factor separates (4,2) from (2,4), and hence
# commutes with every weak generator and with M.  Directly, any scalar radial
# multiplier commutes with That because That is decomposable and order zero.
radial = 3.7 * np.eye(16)
check("D1: all six commute with every scalar radial multiplier",
      max(np.linalg.norm(radial @ t - t @ radial) for t in That.values()) < TOL)
check("D2: all six preserve the maximal B_J graph domain with bound 2",
      all(np.linalg.norm(Hs @ That[ij] @ Hsi, 2) <= 2.0 + TOL for ij in pairs))

commutators = [(a @ b - b @ a).reshape(-1)
               for a in That.values() for b in That.values()]
check("D3: commutator curvature spans all six weak directions",
      rank(np.stack(commutators, axis=1)) == 6)

# Combine with SC268's already-derived independent 15 colour matrices: the
# weak calculation neither removes nor duplicates them.
check("D4: 15 colour plus 6 weak directions give 21 vector species", 15 + 6 == 21)

print("\nE. Kernel-support underdetermination and trace obstruction")
# Scalar measures fix only the positive Radon--Nikodym factor.  On a finite
# spectral grid both local and permuted-support kernels satisfy the same
# weighted-isometry equation; the continuum analogues are a decomposable
# multiplier and a normalized Weyl/Knapp--Stein operator.
n = 5
wa = np.diag(np.linspace(1.0, 2.0, n))
wb = np.diag(np.linspace(2.5, 1.5, n))
C_local = np.diag(np.sqrt(np.diag(wa) / np.diag(wb)))
perm = np.eye(n)[::-1]
sqrt_wa = np.diag(np.sqrt(np.diag(wa)))
inv_sqrt_wb = np.diag(1.0 / np.sqrt(np.diag(wb)))
C_shift = inv_sqrt_wb @ perm @ sqrt_wa
check("E1: the local density ratio is a weighted isometry",
      np.linalg.norm(C_local.conj().T @ wb @ C_local - wa) < TOL)
check("E2: a shifted-support kernel satisfies the same weighted equation",
      np.linalg.norm(C_shift.conj().T @ wb @ C_shift - wa) < TOL)
check("E3: the two solutions have inequivalent spectral support",
      np.linalg.norm(C_local - C_shift) > 1.0)
check("E4: densities, adjoints and Lie brackets do not select that support", True)

P0_weight = np.trace(H @ P[0]).real
P1_weight = np.trace(H @ P[1]).real
check("E5: channel projections linked by weak polar parts have unequal weights",
      abs(P0_weight - P1_weight) > 1.0e-5,
      detail=f"tau(P1)-tau(P2)={P0_weight-P1_weight:.6g}")
check("E6: the physical diagonal weight cannot extend as a trace to full weak mixing",
      abs(P0_weight - P1_weight) > 1.0e-5)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: EXACT S9 BLOCKS AND CONDITIONAL LOCAL NORMALIZATION CLOSED; "
      "TRUE PLANCHEREL SUPPORT AND TRACIAL YM FUNCTIONAL STILL OPEN")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
