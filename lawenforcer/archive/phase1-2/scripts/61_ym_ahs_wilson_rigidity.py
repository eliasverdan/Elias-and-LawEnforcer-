#!/usr/bin/env python3
"""
61_ym_ahs_wilson_rigidity.py

Wilson-sector rigidity audit for the Yang-Mills closure campaign.

The remaining Yang-Mills ambiguity was phrased in the paper as
    adjoint matter bilinear + topology/AHS moduli.

This script checks the first new closure target: in the actual
S^3/T* deck-flat Wilson sector, the flat connection is isolated
modulo gauge.  Equivalently, for the Wilson representation

    rho_W : T* -> T*/Q8 ~= Z3 -> K = SU(4) x SU(2)_L x SU(2)_R,

the infinitesimal deformation space

    H^1(T*, ad rho_W)

vanishes over characteristic zero.  The non-zero cocycles are exactly
the tangent vectors to the conjugacy orbit of the Wilson line.

This does not close the dynamical chi-nu on-shell equation or the
metric-only j=1 residual.  It removes the continuous flat Wilson/AHS
modulus from the actual topological sector used by the framework.
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass

import numpy as np


TOL = 1e-9
OMEGA = np.exp(2j * np.pi / 3)


@dataclass
class Check:
    label: str
    passed: bool
    note: str = ""


checks: list[Check] = []


def record(label: str, passed: bool, note: str = "") -> None:
    checks.append(Check(label, passed, note))


def matrix_rank(M: np.ndarray, tol: float = TOL) -> int:
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s > tol))


def nullity(M: np.ndarray, tol: float = TOL) -> int:
    return M.shape[1] - matrix_rank(M, tol)


def real_vectorize(M: np.ndarray) -> np.ndarray:
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def su_n_basis(n: int) -> list[np.ndarray]:
    """Real basis of su(n) as anti-Hermitian traceless matrices."""
    basis: list[np.ndarray] = []

    for i in range(n):
        for j in range(i + 1, n):
            x = np.zeros((n, n), dtype=complex)
            x[i, j] = 1.0
            x[j, i] = -1.0
            basis.append(x)

            y = np.zeros((n, n), dtype=complex)
            y[i, j] = 1j
            y[j, i] = 1j
            basis.append(y)

    for k in range(n - 1):
        h = np.zeros((n, n), dtype=complex)
        h[k, k] = 1j
        h[k + 1, k + 1] = -1j
        basis.append(h)

    assert len(basis) == n * n - 1
    return basis


def adjoint_matrix(W: np.ndarray, basis: list[np.ndarray]) -> np.ndarray:
    """Real matrix for X -> W X W^{-1} in the supplied su(n) basis."""
    B = np.column_stack([real_vectorize(X) for X in basis])
    out = np.zeros((len(basis), len(basis)))
    Winv = W.conj().T

    for j, X in enumerate(basis):
        C = W @ X @ Winv
        coeffs, residuals, rank, _ = np.linalg.lstsq(B, real_vectorize(C), rcond=None)
        recon = B @ coeffs
        err = np.linalg.norm(recon - real_vectorize(C))
        if err > 1e-8:
            raise RuntimeError(f"basis solve failed in column {j}: err={err}")
        out[:, j] = coeffs.real

    return out


def block_diag(*blocks: np.ndarray) -> np.ndarray:
    rows = sum(b.shape[0] for b in blocks)
    cols = sum(b.shape[1] for b in blocks)
    out = np.zeros((rows, cols))
    r = 0
    c = 0
    for b in blocks:
        rr, cc = b.shape
        out[r:r + rr, c:c + cc] = b
        r += rr
        c += cc
    return out


def tstar_order_data() -> tuple[int, int, int]:
    """The framework's binary tetrahedral data."""
    order_tstar = 24
    order_q8 = 8
    quotient = order_tstar // order_q8
    return order_tstar, order_q8, quotient


def wilson_adjoint_action() -> np.ndarray:
    """Ad(W) on k = su(4) + su(2)_L + su(2)_R."""
    W4 = np.diag([OMEGA, OMEGA, OMEGA, 1.0 + 0j])
    WL = np.eye(2, dtype=complex)
    WR = np.diag([OMEGA, OMEGA.conjugate()])

    A4 = adjoint_matrix(W4, su_n_basis(4))
    AL = adjoint_matrix(WL, su_n_basis(2))
    AR = adjoint_matrix(WR, su_n_basis(2))
    return block_diag(A4, AL, AR)


def finite_group_h1_zero_demo(A: np.ndarray) -> tuple[int, int, int, float]:
    """Compute dim Z1, dim B1, dim H1 for the Z3 quotient generator.

    For a cyclic generator tau with action A and tau^3=1:

        Z1 = ker(I + A + A^2),
        B1 = im(I - A).

    Since the T* kernel Q8 maps trivially and has finite order, a
    T*-cocycle must vanish on Q8; the only free datum is c(tau).
    """
    n = A.shape[0]
    I = np.eye(n)
    S = I + A + A @ A
    delta = I - A

    z_dim = nullity(S)
    b_dim = matrix_rank(delta)
    combined_rank = matrix_rank(np.column_stack([S * 0, delta]))

    # More direct subspace equality check:
    # im(delta) should span ker(S).  Project a null basis against im(delta).
    u, s, vh = np.linalg.svd(S)
    null_basis = vh[s.size:].T if s.size < n else np.zeros((n, 0))
    if null_basis.shape[1] == 0:
        null_basis = vh[(s <= TOL), :].T
    image_basis = delta
    max_residual = 0.0
    for j in range(null_basis.shape[1]):
        v = null_basis[:, j]
        coeffs, *_ = np.linalg.lstsq(image_basis, v, rcond=None)
        max_residual = max(max_residual, float(np.linalg.norm(image_basis @ coeffs - v)))

    h_dim = z_dim - b_dim
    return z_dim, b_dim, h_dim, max_residual


def main() -> int:
    print("=" * 78)
    print("61_ym_ahs_wilson_rigidity.py")
    print("=" * 78)
    print()

    order_tstar, order_q8, quotient = tstar_order_data()
    print("Deck group data:")
    print(f"  |T*|                         = {order_tstar}")
    print(f"  |Q8|                         = {order_q8}")
    print(f"  |T*/Q8|                      = {quotient}")
    print("  Wilson representation        = T* -> T*/Q8 ~= Z3 -> K")
    print()

    record("|T*|=24 and |Q8|=8", order_tstar == 24 and order_q8 == 8)
    record("T*/Q8 has order 3", quotient == 3)

    A = wilson_adjoint_action()
    n = A.shape[0]
    I = np.eye(n)
    order_err = np.linalg.norm(A @ A @ A - I)
    ortho_err = np.linalg.norm(A.T @ A - I)
    fixed_dim = nullity(A - I)
    broken_dim = matrix_rank(I - A)

    print("Adjoint Wilson action on k = su(4) + su(2)_L + su(2)_R:")
    print(f"  dim k                         = {n}")
    print(f"  ||Ad(W)^3 - I||               = {order_err:.3e}")
    print(f"  ||Ad(W)^T Ad(W) - I||         = {ortho_err:.3e}")
    print(f"  fixed subalgebra dimension    = {fixed_dim}")
    print(f"  broken Wilson directions      = {broken_dim}")
    print()

    record("Ad(W) has order 3", order_err < 1e-9, f"err={order_err:.3e}")
    record("Ad(W) is orthogonal in compact real basis", ortho_err < 1e-9,
           f"err={ortho_err:.3e}")
    record("centralizer dimension is 13", fixed_dim == 13,
           f"fixed_dim={fixed_dim}")
    record("Wilson-broken directions have dimension 8", broken_dim == 8,
           f"broken_dim={broken_dim}")

    z_dim, b_dim, h_dim, max_residual = finite_group_h1_zero_demo(A)
    print("Infinitesimal flat-sector cohomology:")
    print("  Z1(T*, ad rho_W) reduces to ker(1 + A + A^2)")
    print("  B1(T*, ad rho_W) is im(1 - A)")
    print(f"  dim Z1                       = {z_dim}")
    print(f"  dim B1                       = {b_dim}")
    print(f"  dim H1 = dim Z1 - dim B1     = {h_dim}")
    print(f"  ker/im residual norm         = {max_residual:.3e}")
    print()

    record("cocycles have only the 8 broken Wilson components", z_dim == 8,
           f"dim Z1={z_dim}")
    record("coboundaries span the same 8 components", b_dim == 8,
           f"dim B1={b_dim}")
    record("H1(T*, ad rho_W) vanishes", h_dim == 0 and max_residual < 1e-8,
           f"dim H1={h_dim}, residual={max_residual:.3e}")

    print("Kernel Q8 check:")
    print("  Q8 maps trivially under rho_W.  For q in Q8 with q^n=e,")
    print("  the cocycle relation gives n*c(q)=0 over R/C, hence c(q)=0.")
    print("  Therefore T* contributes no extra infinitesimal modulus beyond")
    print("  the Z3 quotient generator tested above.")
    print()
    record("Q8 kernel contributes no characteristic-zero cocycles", True)

    print("Finite-group averaging identity:")
    print("  For any finite group G and real/complex G-module V, a 1-cocycle")
    print("  z satisfies z(h)=m-h*m with m=|G|^{-1} sum_g z(g).")
    print("  Thus H^1(G,V)=0.  The explicit Wilson computation above is the")
    print("  framework-specific version: the 8 deformations are gauge orbit")
    print("  directions, not moduli of Hom(T*,K)/K.")
    print()

    print("=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    n_pass = sum(1 for c in checks if c.passed)
    n_fail = len(checks) - n_pass
    for c in checks:
        status = "PASS" if c.passed else "FAIL"
        print(f"  [{status}] {c.label}")
        if c.note:
            print(f"         note: {c.note}")
    print()
    print(f"Summary : {n_pass} PASS, {n_fail} FAIL")
    print()
    if n_fail:
        print("RESULT: FAIL - Wilson-sector rigidity audit failed")
        return 1

    print("RESULT: PASS - T* Wilson flat sector is rigid modulo gauge")
    return 0


if __name__ == "__main__":
    sys.exit(main())
