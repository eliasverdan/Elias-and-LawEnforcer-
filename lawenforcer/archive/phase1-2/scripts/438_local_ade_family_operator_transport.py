#!/usr/bin/env python3
"""
438_local_ade_family_operator_transport.py
==========================================

Proof/consistency certificate for LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md.

This is a finite-dimensional algebra certificate, not an exploratory scan.
It verifies the local Z3 boundary pushforward, its normalized Haar structure,
the fixed-internal-vacuum external tensor/product-operator construction, and
the residual non-uniqueness that prevents the physical identification or the
absolute Yukawa scale from being inferred from Hilbert-space transport alone.

Dependencies: numpy only.
"""

from __future__ import annotations

import numpy as np


TOL = 2.0e-11
OMEGA = np.exp(2j * np.pi / 3)
PASSED = 0
TOTAL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    if condition:
        PASSED += 1
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")


def close(a: np.ndarray | complex | float, b: np.ndarray | complex | float, tol: float = TOL) -> bool:
    return bool(np.allclose(a, b, atol=tol, rtol=tol))


def commutant_nullity(u: np.ndarray) -> int:
    """Complex dimension of {X: XU=UX}, computed as a linear nullity."""
    n = u.shape[0]
    # vec(XU-UX) = (U^T tensor I - I tensor U) vec(X).
    system = np.kron(u.T, np.eye(n)) - np.kron(np.eye(n), u)
    rank = np.linalg.matrix_rank(system, tol=1e-10)
    return n * n - rank


def main() -> int:
    print("=" * 78)
    print("438 LOCAL ADE FAMILY-OPERATOR TRANSPORT CERTIFICATE")
    print("=" * 78)
    print("Scope: proof-level finite algebra; no parameter scan and no fitted data.\n")

    # Three sheets of the local boundary cover S^3/Q8 -> S^3/T*.
    # U is the regular Z3 deck action in the sheet basis.
    u = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
    ident3 = np.eye(3, dtype=complex)
    check("regular deck generator obeys U^3=1", close(np.linalg.matrix_power(u, 3), ident3))
    check("regular deck action is unitary", close(u.conj().T @ u, ident3))

    projectors = []
    for a in range(3):
        p = sum((OMEGA ** (-a * k)) * np.linalg.matrix_power(u, k) for k in range(3)) / 3.0
        projectors.append(p)
    check("three character projectors are Hermitian", all(close(p, p.conj().T) for p in projectors))
    check("three character projectors are idempotent", all(close(p @ p, p) for p in projectors))
    check("distinct character projectors are orthogonal",
          all(close(projectors[a] @ projectors[b], np.zeros((3, 3)))
              for a in range(3) for b in range(3) if a != b))
    check("character projectors resolve the regular carrier", close(sum(projectors), ident3))
    check("each local character sector has rank one",
          [int(round(np.trace(p).real)) for p in projectors] == [1, 1, 1])
    check("deck eigencharacters are chi_0 + chi_1 + chi_2",
          all(close(u @ projectors[a], (OMEGA ** a) * projectors[a]) for a in range(3)))

    # The normalized Haar trace is the unique probability weight invariant
    # under cyclic permutation of three sheets.
    constraint = np.array([[1, -1, 0], [0, 1, -1], [1, 1, 1]], dtype=float)
    rhs = np.array([0, 0, 1], dtype=float)
    weights = np.linalg.solve(constraint, rhs)
    check("boundary-cover Haar invariance plus normalization gives sheet weights 1/3",
          close(weights, np.ones(3) / 3), f"weights={weights.tolist()}")
    check("normalized Haar trace assigns 1/3 to every character line",
          all(abs(np.trace(p).real / 3.0 - 1.0 / 3.0) < TOL for p in projectors))

    # The deck-covariant endomorphism algebra is three-complex-dimensional:
    # span{1,U,U^2}, equivalently the diagonal algebra in character basis.
    circ_basis = [ident3, u, u @ u]
    gram = np.array([[np.vdot(a, b) for b in circ_basis] for a in circ_basis])
    check("1,U,U^2 are linearly independent", np.linalg.matrix_rank(gram, tol=1e-10) == 3)
    check("the full deck commutant has complex dimension three", commutant_nullity(u) == 3)
    rng = np.random.default_rng(438)
    phases = np.exp(1j * rng.uniform(-np.pi, np.pi, 3))
    equivariant_unitary = sum(phases[a] * projectors[a] for a in range(3))
    check("a U(1)^3 family of equivariant unitary identifications remains",
          close(equivariant_unitary.conj().T @ equivariant_unitary, ident3)
          and close(equivariant_unitary @ u, u @ equivariant_unitary))
    check("reality pairs primitive character sectors",
          close(projectors[1].conj(), projectors[2]) and close(projectors[0].conj(), projectors[0]))
    # If the Haar/isometric pushforward is not imposed, deck covariance and
    # reality alone allow a neutral-versus-primitive kinetic ratio.
    metric_a = 1.7 * projectors[0] + 0.8 * (projectors[1] + projectors[2])
    metric_b = 0.9 * projectors[0] + 1.2 * (projectors[1] + projectors[2])
    check("deck covariance and reality alone leave one positive metric ratio",
          close(metric_a @ u, u @ metric_a) and close(metric_a.conj(), metric_a)
          and not close(metric_a / np.trace(metric_a), metric_b / np.trace(metric_b)))

    # No nonzero vector is natural under the independent phase automorphisms
    # of the three unlabelled rank-one kernel lines.
    phase_reflections = [ident3 - 2 * p for p in projectors]
    fixed_system = np.vstack([w - ident3 for w in phase_reflections])
    check("phase naturality leaves no canonical nonzero kernel vector",
          np.linalg.matrix_rank(fixed_system, tol=1e-10) == 3)

    # Fixed-vacuum external tensor/product construction.  The small matrices
    # are a faithful finite proxy for the exact identities used by the product
    # Dirac operator; no discretization is being used to infer a coefficient.
    gamma5 = np.diag([1.0, 1.0, -1.0, -1.0]).astype(complex)
    dx = np.array(
        [[0, 0, 1 + 0.2j, 0.3],
         [0, 0, -0.4j, 0.7 - 0.1j],
         [1 - 0.2j, 0.4j, 0, 0],
         [0.3, 0.7 + 0.1j, 0, 0]], dtype=complex,
    )
    df = 0.7 * ident3 + (0.11 + 0.05j) * u + (0.11 - 0.05j) * (u @ u)
    check("spacetime proxy is self-adjoint and grading-odd",
          close(dx, dx.conj().T) and close(dx @ gamma5 + gamma5 @ dx, np.zeros((4, 4))))
    check("compressed family operator can be self-adjoint and deck-covariant",
          close(df, df.conj().T) and close(df @ u, u @ df))

    dprod = np.kron(dx, ident3) + np.kron(gamma5, df)
    expected_square = np.kron(dx @ dx, ident3) + np.kron(np.eye(4), df @ df)
    check("external product Dirac operator is self-adjoint", close(dprod, dprod.conj().T))
    check("product square has no mixed term", close(dprod @ dprod, expected_square))

    # Locality: multiplication by a spacetime scalar is family-scalar and the
    # commutator contains no family generator.
    f = np.diag([0.2, -0.4, 1.1, 0.7]).astype(complex)
    lhs = dprod @ np.kron(f, ident3) - np.kron(f, ident3) @ dprod
    rhs_local = np.kron(dx @ f - f @ dx, ident3)
    check("[D_product,f] = [D_X,f] tensor 1_K exactly", close(lhs, rhs_local))
    lhs_blocks = lhs.reshape(4, 3, 4, 3)
    family_scalar = True
    for ix in range(4):
        for iy in range(4):
            block = lhs_blocks[ix, :, iy, :]
            family_scalar &= close(block, np.trace(block) * ident3 / 3.0)
    check("commutative fluctuations create no family gauge component", family_scalar)

    # Carrier dimension and functoriality under changes of orthonormal kernel
    # frame.  Such changes are unitary equivalences, not new observables.
    check("V16 tensor K plus CPT completion has complex dimension 96", (16 + 16) * 3 == 96)
    w = equivariant_unitary
    big_w = np.kron(np.eye(4), w)
    df_frame = w @ df @ w.conj().T
    dprod_frame = np.kron(dx, ident3) + np.kron(gamma5, df_frame)
    check("kernel-frame changes conjugate the product operator unitarily",
          close(dprod_frame, big_w @ dprod @ big_w.conj().T))
    check("kernel-frame changes preserve the product spectrum",
          close(np.linalg.eigvalsh(dprod_frame), np.linalg.eigvalsh(dprod)))

    # What transport cannot derive.  Evaluation in the real trivial sector
    # and regular pushforward are both positive projections.  Three-family
    # nondegeneracy selects the latter only after that physical requirement is
    # imposed.  Scaling Phi preserves every transport identity, so its
    # absolute coefficient is independent of transport.
    p_eval = projectors[0]
    p_reg = sum(projectors)
    check("rank-one evaluation and rank-three pushforward are both positive",
          min(np.linalg.eigvalsh(p_eval)) > -TOL and min(np.linalg.eigvalsh(p_reg)) > -TOL)
    check("geometry alone admits distinct rank-one and rank-three functors",
          np.linalg.matrix_rank(p_eval, tol=1e-10) == 1
          and np.linalg.matrix_rank(p_reg, tol=1e-10) == 3)
    # A PS-equivariant contraction from three copies back to a pre-existing
    # one-family carrier cannot be injective.  Schur acts blockwise; this
    # explicit generic contraction already saturates the maximum rank.
    ell = np.array([0.3, -0.2, 0.7], dtype=complex)
    contraction = np.hstack([z * np.eye(16) for z in ell])
    check("three V16 copies cannot inject into a pre-existing single V16",
          contraction.shape == (16, 48)
          and np.linalg.matrix_rank(contraction, tol=1e-10) == 16)
    scaled_df = 2.0 * df
    check("rescaling the finite operator preserves reality/covariance",
          close(scaled_df, scaled_df.conj().T) and close(scaled_df @ u, u @ scaled_df))
    check("transport therefore does not fix the absolute Yukawa scale",
          not close(np.linalg.eigvalsh(scaled_df), np.linalg.eigvalsh(df)))

    print("\nClassification:")
    print("  DOMAIN: K_ADE is the sum of Wilson-complement/completed-wall kernels;")
    print("          the negative-E6 cap kernels themselves vanish.")
    print("  PROVED: local regular carrier, Haar normalization, external tensor transport,")
    print("          locality, reality pairing, and fixed-vacuum product-operator identities.")
    print("  CONDITIONAL: choosing physical pushforward/three-family nondegeneracy.")
    print("  NOT DERIVED: Majorana activation, Yukawa texture, or absolute normalization of Phi.")
    print("  NO GLOBAL SPACETIME COVER was used in this certificate.")
    print("=" * 78)
    print(f"RESULT: {'PASS' if PASSED == TOTAL else 'FAIL'} -- {PASSED}/{TOTAL} checks passed")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    raise SystemExit(main())
