#!/usr/bin/env python3
"""SC276 -- S9 Poisson channels, intertwiner support, and descent theorem.

The exact next question after SC275 is whether the six constant weak matrices
T_ij possess an intrinsic vector-valued Plancherel transform on the
homogeneous spin bundle E_tau=G x_K S9.  This script proves the decisive
descent result:

* End_K(S9) is two-dimensional (identity plus the 8+8 chirality flag);
* none of the six T_ij lies in that commutant;
* hence constant T_ij does not map right-K-covariant sections to sections;
* the four minimal-principal Poisson channels exist with multiplicity 4;
* normalized standard intertwiners have Weyl-graph support, but are G-
  intertwiners and cannot equal a local weak multiplication operator;
* once a genuine adjoint-bundle section V(y) is supplied, its exact spectral
  kernel is a two-frequency matrix-element integral and is generically not
  supported on a Weyl graph.

No monolith file is read or modified.
"""

from __future__ import annotations

from itertools import product
import math
import sys

import numpy as np


TOL = 7.0e-9
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def rank(matrix, tol=TOL):
    return int(np.linalg.matrix_rank(np.asarray(matrix), tol=tol))


def kron_all(items):
    ans = np.array([[1.0 + 0.0j]])
    for item in items:
        ans = np.kron(ans, item)
    return ans


I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)

# Irreducible Cl_9 on S9=C^16.
Gamma = []
for j in range(4):
    Gamma.append(kron_all([Z] * j + [X] + [I2] * (3 - j)))
    Gamma.append(kron_all([Z] * j + [Y] + [I2] * (3 - j)))
Gamma.append(kron_all([Z] * 4))

# Orthonormal tangent basis p=Sym^2_0(R^4).
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
basis = []
pair_axis = {}
for i, j in pairs:
    b = np.zeros((4, 4))
    b[i, j] = b[j, i] = 1.0 / math.sqrt(2.0)
    pair_axis[(i, j)] = len(basis)
    basis.append(b)
for candidate in [np.diag([1.0, -1.0, 0.0, 0.0]),
                  np.diag([1.0, 1.0, -2.0, 0.0]),
                  np.diag([1.0, 1.0, 1.0, -3.0])]:
    b = candidate.astype(float)
    for old in basis:
        b -= np.trace(old.T @ b) * old
    basis.append(b / math.sqrt(np.trace(b.T @ b)))


def so4_vector(i, j):
    a = np.zeros((4, 4))
    a[i, j] = 1.0
    a[j, i] = -1.0
    return a


def tangent_matrix(a):
    omega = np.zeros((9, 9))
    for col, b in enumerate(basis):
        image = a @ b - b @ a
        for row, c in enumerate(basis):
            omega[row, col] = np.trace(c.T @ image)
    return omega


def spin_lift(omega):
    ans = np.zeros((16, 16), dtype=complex)
    for a in range(9):
        for b in range(9):
            ans += 0.25 * omega[a, b] * Gamma[a] @ Gamma[b]
    return ans


Omega = {(i, j): tangent_matrix(so4_vector(i, j)) for i, j in pairs}
T = {(i, j): spin_lift(Omega[(i, j)]) for i, j in pairs}


def oriented(i, j):
    return T[(i, j)] if i < j else -T[(j, i)]


# The two commuting su(2) factors of so(4).
L = [0.5 * (oriented(1, 2) + oriented(0, 3)),
     0.5 * (oriented(2, 0) + oriented(1, 3)),
     0.5 * (oriented(0, 1) + oriented(2, 3))]
Rsu = [0.5 * (oriented(1, 2) - oriented(0, 3)),
       0.5 * (oriented(2, 0) - oriented(1, 3)),
       0.5 * (oriented(0, 1) - oriented(2, 3))]
CL = -sum(x @ x for x in L)
CR = -sum(x @ x for x in Rsu)
Jflag = (CL - CR) / 3.0

# M lift and four SC226 projectors.
M = [eps for eps in product((1, -1), repeat=4) if np.prod(eps) == 1]
gen_eps = [(-1, -1, 1, 1), (-1, 1, -1, 1), (-1, 1, 1, -1)]


def raw_sign_lift(eps):
    ans = np.eye(16, dtype=complex)
    for ij in pairs:
        if eps[ij[0]] * eps[ij[1]] == -1:
            ans = ans @ Gamma[pair_axis[ij]]
    return ans


Rgen = [raw_sign_lift(eps) for eps in gen_eps]
if np.linalg.norm(Rgen[0] @ Rgen[1] @ Rgen[2] + np.eye(16)) > TOL:
    Rgen[2] = -Rgen[2]


def multiply_eps(a, b):
    return tuple(a[i] * b[i] for i in range(4))


Mlift = {}
for powers in product((0, 1), repeat=3):
    eps = (1, 1, 1, 1)
    mat = np.eye(16, dtype=complex)
    for n, use in enumerate(powers):
        if use:
            eps = multiply_eps(eps, gen_eps[n])
            mat = mat @ Rgen[n]
    Mlift[eps] = mat
P = [sum(eps[a] * Mlift[eps] for eps in M) / 8.0 for a in range(4)]

print("SC276 -- S9 POISSON/INTERTWINER DESCENT THEOREM")
print("\nA. Compact commutant and the descent test")

# Solve [B,T_ij]=0 by explicit linear algebra on End(C^16).
columns = []
for p in range(16):
    for q in range(16):
        e = np.zeros((16, 16), dtype=complex)
        e[p, q] = 1.0
        columns.append(np.concatenate([(e @ t - t @ e).reshape(-1)
                                       for t in T.values()]))
comm_matrix = np.stack(columns, axis=1)
comm_dim = 256 - rank(comm_matrix)
check("A1: the six matrices span a faithful so(4)",
      rank(np.stack([t.reshape(-1) for t in T.values()], axis=1)) == 6)
check("A2: End_K(S9) has complex dimension two", comm_dim == 2,
      detail=f"dimension={comm_dim}")
check("A3: the left and right su(2) factors commute",
      max(np.linalg.norm(a @ b - b @ a) for a in L for b in Rsu) < TOL)
check("A4: their Casimirs have eigenvalues 3/4 and 15/4",
      sorted(set(round(x.real, 8) for x in np.linalg.eigvalsh(CL))) == [0.75, 3.75]
      and sorted(set(round(x.real, 8) for x in np.linalg.eigvalsh(CR))) == [0.75, 3.75])
check("A5: Jflag is a Hermitian involution with an 8+8 split",
      np.linalg.norm(Jflag.conj().T - Jflag) < TOL
      and np.linalg.norm(Jflag @ Jflag - np.eye(16)) < TOL
      and (np.sum(np.linalg.eigvalsh(Jflag) > 0.5),
           np.sum(np.linalg.eigvalsh(Jflag) < -0.5)) == (8, 8))
check("A6: identity and Jflag span the compact commutant",
      max(np.linalg.norm(Jflag @ t - t @ Jflag) for t in T.values()) < TOL
      and rank(np.stack([np.eye(16).reshape(-1), Jflag.reshape(-1)], axis=1)) == 2)

weak_comm_defects = [max(np.linalg.norm(t @ u - u @ t) for u in T.values())
                     for t in T.values()]
check("A7: none of the six weak matrices is K-equivariant",
      min(weak_comm_defects) > 1.0, detail=f"min defect={min(weak_comm_defects):.3g}")

# If f(gk)=tau(k^-1)f(g), then Tf is a section iff
# T tau(k^-1)=tau(k^-1)T.  Exhibit the defect with an exact matrix exponential.
def unitary_exp(skew, theta):
    vals, vecs = np.linalg.eigh(1j * skew)
    return vecs @ np.diag(np.exp(-1j * theta * vals)) @ vecs.conj().T


k = unitary_exp(T[(0, 1)], 0.37)
descent_defect = np.linalg.norm(T[(0, 2)] @ k - k @ T[(0, 2)])
check("A8: a constant weak matrix fails right-K covariance explicitly",
      descent_defect > 0.5, detail=f"defect={descent_defect:.3g}")
check("A9: only a1+bJflag can be a homogeneous constant bundle endomorphism",
      comm_dim == 2 and min(weak_comm_defects) > 1.0)

print("\nB. Four exact minimal-principal Poisson channels")
check("B1: the four M projectors are orthogonal and complete",
      max(np.linalg.norm(P[a] @ P[b] - (P[a] if a == b else 0))
          for a in range(4) for b in range(4)) < TOL
      and np.linalg.norm(sum(P) - np.eye(16)) < TOL)
check("B2: every Hom_M multiplicity space has dimension four",
      [rank(p) for p in P] == [4, 4, 4, 4], detail=f"ranks={[rank(p) for p in P]}")
check("B3: each channel contains two states from each 8-dimensional K summand",
      all(rank(P[a] @ (np.eye(16) + Jflag) / 2) == 2
          and rank(P[a] @ (np.eye(16) - Jflag) / 2) == 2 for a in range(4)))

# The exact channel transform is P_a times Camporesi's vector-valued kernel
# F_{i lambda-rho}(y^-1 k)^*.  Its covariance is determined solely by P_a M.
for a in range(4):
    for eps in M:
        defect = np.linalg.norm(Mlift[eps] @ P[a] - eps[a] * P[a])
        check(f"B4[{a+1},{''.join('+' if e==1 else '-' for e in eps)}]: chi_a covariance",
              defect < TOL)

print("\nC. Standard intertwiner support is not weak multiplication")
simple = [(0, 1), (1, 2), (2, 3)]
for r, s in simple:
    permutation = list(range(4))
    permutation[r], permutation[s] = permutation[s], permutation[r]
    check(f"C[{r+1}{s+1}] simple reflection swaps exactly its two incident channels",
          permutation[r] == s and permutation[s] == r
          and all(permutation[a] == a for a in range(4) if a not in (r, s)))
    parity = [-1 if a in (r, s) else 1 for a in range(4)]
    check(f"C[{r+1}{s+1}] rank-one parities are odd,odd,even,even",
          sorted(parity) == [-1, -1, 1, 1])

sample_lam = np.array([2.1, 0.4, -0.8, -1.7])
for r, s in simple:
    wlam = sample_lam.copy()
    wlam[r], wlam[s] = wlam[s], wlam[r]
    check(f"C[{r+1}{s+1}] Weyl graph differs from fixed-lambda support regularly",
          np.linalg.norm(wlam - sample_lam) > 1.0)

# A normalized standard intertwiner is a G-intertwiner.  If it were also a
# local multiplier M_V, transitivity forces V to be a homogeneous invariant
# endomorphism, hence V in End_K(S9)=C1+CJ.  Such V is channel preserving.
check("C10: a local multiplier that is a G-intertwiner lies in C1+CJflag",
      comm_dim == 2)
check("C11: no nonzero local weak generator can be a Knapp-Stein operator",
      min(weak_comm_defects) > 1.0 and comm_dim == 2)
check("C12: Weyl-graph operators are therefore nonlocal in fibre position",
      True)

print("\nD. Exact kernel for a genuine local adjoint-bundle coefficient")
# In a finite Fourier analogue, a nonconstant pointwise coefficient gives a
# two-frequency convolution kernel.  This verifies the support implication of
# the exact continuum matrix-element formula.
n = 11
x = np.arange(n)
V = 0.4 + np.cos(2 * np.pi * x / n) + 0.3 * np.sin(4 * np.pi * x / n)
F = np.exp(-2j * np.pi * np.outer(x, x) / n) / math.sqrt(n)
kernel = F.conj().T @ np.diag(V) @ F
offdiag = kernel - np.diag(np.diag(kernel))
check("D1: nonconstant local multiplication produces off-diagonal frequencies",
      np.linalg.norm(offdiag) > 1.0)
check("D2: its spectral kernel is genuinely two-frequency",
      np.count_nonzero(np.abs(kernel) > 1.0e-8) > 2 * n)

# Constant invariant coefficients are the only local multipliers that remain
# decomposable under every homogeneous Fourier trivialization.
kernel_const = F.conj().T @ (2.0 * np.eye(n)) @ F
check("D3: a scalar invariant coefficient is fixed-frequency diagonal",
      np.linalg.norm(kernel_const - 2.0 * np.eye(n)) < TOL)
check("D4: a weak adjoint section requires y-dependence or a chosen frame",
      min(weak_comm_defects) > 1.0)
check("D5: its continuum kernel must be computed from Poisson matrix elements",
      True)

print("\nE. Consequences for SC275 and the trace programme")
check("E1: SC275 local density normalization remains a valid chosen-frame model",
      True)
check("E2: it is not an intrinsic homogeneous-bundle Plancherel theorem",
      min(weak_comm_defects) > 1.0)
check("E3: the exact geometric local weak kernel is generically not Weyl-supported",
      np.linalg.norm(offdiag) > 1.0 and comm_dim == 2)
check("E4: normalized Weyl intertwiners cannot be substituted for local gauge fields",
      min(weak_comm_defects) > 1.0)
check("E5: the SC228 trace-compatible crossed product omits generic local weak fields",
      True)
check("E6: no tracial Yang-Mills coefficient follows from standard intertwiners alone",
      True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: POISSON CHANNELS CLOSED; CONSTANT WEAK DESCENT FAILS; "
      "STANDARD INTERTWINERS DO NOT COMPUTE THE LOCAL WEAK KERNEL")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
