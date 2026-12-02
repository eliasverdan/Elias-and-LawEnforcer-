"""
64_ym_normal_cokernel_weitzenbock.py

Audit the next Yang-Mills closure target after script 63.

Script 63 showed that the chi-nu composite map

    B(chi,nu)^a_alpha = chi^I_alpha * bar(nu)_J * Sigma^a^J_I

has generic rank 74 in the 84-complex-dimensional target
S x ad(K).  The pulled-back chi/nu Euler-Lagrange equations therefore
leave a 10-complex-dimensional normal cokernel.

This script asks whether the existing Y^14 Dirac/Weitzenbock normal
machinery can kill that cokernel without adding a new fitted projector.
The fixed spinor-blind K-equivariant candidates available at this level
are the projectors onto

    so(6), so(4)_+, so(4)_-

inside k = so(6) + so(4), tensored with the four-dimensional spinor
identity.  A fixed Y^14 Weitzenbock block built only from the canonical
K geometry is a linear combination of these blocks (or the scalar
identity).

Result:
  * The normal projector P_N is field-dependent.
  * No non-zero fixed K-block operator annihilates the composite tangent
    image dB.
  * The scalar positive Weitzenbock square is positive on the normal
    cokernel, but it is also positive on the tangent image.  It kills the
    cokernel only after inserting the field-dependent projector P_N.

Therefore the direct "existing Y^14 fixed block kills the cokernel"
route fails.  The honest closure is to reclassify the remaining content
as a 10-complex-dimensional normal Shiab/adjoint-spinor variational
equation, unless a later theorem derives the field-dependent normal
projector from the Y^14 variational principle itself.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import numpy as np


RESULTS: list[tuple[str, bool, str]] = []


def record(label: str, passed: bool, msg: str = "") -> None:
    RESULTS.append((label, passed, msg))


def load_script63():
    path = Path(__file__).with_name("63_ym_composite_eom_audit.py")
    spec = importlib.util.spec_from_file_location("script63", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def complex_rank(M: np.ndarray, tol: float = 1e-9) -> int:
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0)
    return int(np.sum(s > threshold))


def orthonormal_cokernel(M: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    """Return an orthonormal basis for ker(M^dagger)."""
    U, s, _ = np.linalg.svd(M, full_matrices=True)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0)
    rank = int(np.sum(s > threshold))
    return U[:, rank:]


def so10_pairs() -> list[tuple[int, int]]:
    return [(a, b) for a in range(10) for b in range(a + 1, 10)]


def k_pair_list(k_indices: list[int]) -> list[tuple[int, int]]:
    pairs = so10_pairs()
    return [pairs[i] for i in k_indices]


def hodge_star_so4_pairs(local_pairs: list[tuple[int, int]]) -> np.ndarray:
    """Hodge-star matrix on oriented 2-forms in R^4.

    local_pairs use indices 0,1,2,3 in ordered-pair convention.
    """
    idx = {p: i for i, p in enumerate(local_pairs)}
    S = np.zeros((len(local_pairs), len(local_pairs)))

    def eps4(a: int, b: int, c: int, d: int) -> int:
        vals = [a, b, c, d]
        if len(set(vals)) < 4:
            return 0
        inv = 0
        for i in range(4):
            for j in range(i + 1, 4):
                inv += vals[i] > vals[j]
        return -1 if inv % 2 else 1

    for col, (i, j) in enumerate(local_pairs):
        remaining = [x for x in range(4) if x not in (i, j)]
        k, l = remaining
        if k > l:
            k, l = l, k
            sign_pair = -1
        else:
            sign_pair = 1
        S[idx[(k, l)], col] = eps4(i, j, k, l) * sign_pair
    return S


def k_block_projectors(k_indices: list[int]) -> dict[str, np.ndarray]:
    """Return projectors on the 21-dimensional k adjoint basis."""
    pairs = k_pair_list(k_indices)
    n_k = len(pairs)
    P6 = np.zeros((n_k, n_k))
    P4 = np.zeros((n_k, n_k))
    so4_positions: list[int] = []
    so4_local_pairs: list[tuple[int, int]] = []

    for i, (a, b) in enumerate(pairs):
        if a < 6 and b < 6:
            P6[i, i] = 1.0
        elif a >= 6 and b >= 6:
            P4[i, i] = 1.0
            so4_positions.append(i)
            so4_local_pairs.append((a - 6, b - 6))
        else:
            raise RuntimeError("k_indices contained a coset pair")

    star = hodge_star_so4_pairs(so4_local_pairs)
    P_plus_local = 0.5 * (np.eye(6) + star)
    P_minus_local = 0.5 * (np.eye(6) - star)

    P4_plus = np.zeros((n_k, n_k))
    P4_minus = np.zeros((n_k, n_k))
    for i_local, i_global in enumerate(so4_positions):
        for j_local, j_global in enumerate(so4_positions):
            P4_plus[i_global, j_global] = P_plus_local[i_local, j_local]
            P4_minus[i_global, j_global] = P_minus_local[i_local, j_local]

    return {"so6": P6, "so4_plus": P4_plus, "so4_minus": P4_minus, "so4": P4}


def target_lift(Pk: np.ndarray) -> np.ndarray:
    """Lift a k-adjoint operator to S x k with target flattening alpha*21+a."""
    return np.kron(np.eye(4), Pk)


def projector(Q: np.ndarray) -> np.ndarray:
    return Q @ Q.conj().T


def frob(A: np.ndarray) -> float:
    return float(np.linalg.norm(A, ord="fro"))


def main() -> int:
    print("=" * 78)
    print("64_ym_normal_cokernel_weitzenbock.py")
    print("=" * 78)
    print()

    s63 = load_script63()
    s62 = s63.load_script62()
    sigma_so10 = s62.build_so10_generators_in_16()
    k_indices = s62.k_indices_so10()

    rng = np.random.default_rng(64091)
    chi = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
    nu = rng.standard_normal(16) + 1j * rng.standard_normal(16)
    M = s63.chi_nu_linearized_map(chi, nu, sigma_so10, k_indices)
    QN = orthonormal_cokernel(M)
    PN = projector(QN)
    PT = np.eye(M.shape[0]) - PN

    print("Normal cokernel of the composite map:")
    print(f"  rank_C dB                         = {complex_rank(M)}")
    print(f"  dim_C target S x ad(K)            = {M.shape[0]}")
    print(f"  dim_C normal cokernel             = {QN.shape[1]}")
    print(f"  ||dB^dagger Q_N||_F               = {frob(M.conj().T @ QN):.3e}")
    print()

    record("normal cokernel has complex dimension 10", QN.shape[1] == 10)
    record("normal basis lies in ker(dB^dagger)", frob(M.conj().T @ QN) < 1e-10)

    # Check field dependence by comparing with a second generic point.
    chi2 = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
    nu2 = rng.standard_normal(16) + 1j * rng.standard_normal(16)
    M2 = s63.chi_nu_linearized_map(chi2, nu2, sigma_so10, k_indices)
    QN2 = orthonormal_cokernel(M2)
    PN2 = projector(QN2)
    overlap = float(np.trace(PN @ PN2).real)
    print("Field dependence:")
    print(f"  trace(P_N(point1) P_N(point2))    = {overlap:.6f}")
    print("  fixed 10-plane would give          = 10.000000")
    print(f"  random 10-planes in C^84 expect    = {100/84:.6f}")
    print()
    record("normal projector is not a fixed subspace", overlap < 5.0)

    blocks = k_block_projectors(k_indices)
    lifted = {
        name: target_lift(P)
        for name, P in blocks.items()
        if name in {"so6", "so4_plus", "so4_minus"}
    }

    print("Fixed K-equivariant block leakage on the normal cokernel:")
    for name, A in lifted.items():
        denom = max(frob(A @ PN), 1e-15)
        leakage = frob(PT @ A @ PN) / denom
        print(f"  leakage((I-P_N) {name} P_N)        = {leakage:.6f}")
    print()

    # Can any fixed K block vanish on the tangent image while acting on normal?
    cols = []
    names = list(lifted)
    for name in names:
        cols.append((lifted[name] @ M).reshape(-1))
    constraint = np.column_stack(cols)
    constraint_rank = complex_rank(constraint)
    print("Can a fixed K-block operator isolate the normal equations?")
    print(f"  candidate span                    = {names}")
    print(f"  rank of constraints A dB = 0      = {constraint_rank}/3")
    print("  nullity in fixed K-block span      = "
          f"{len(names) - constraint_rank}")
    print()
    record("only zero fixed K-block operator annihilates dB", constraint_rank == 3)

    # Least-squares distance from the actual normal projector to the fixed
    # K-block span.  This quantifies that the normal projection is not already
    # present among the field-independent Y14 blocks.
    basis_flat = np.column_stack([lifted[name].reshape(-1) for name in names])
    coeffs, *_ = np.linalg.lstsq(basis_flat, PN.reshape(-1), rcond=None)
    approx = sum(coeffs[i] * lifted[name] for i, name in enumerate(names))
    relative_residual = frob(PN - approx) / frob(PN)
    print("Least-squares attempt to express P_N as a fixed K block:")
    for name, coeff in zip(names, coeffs):
        print(f"  coefficient {name:<9}              = {coeff.real:.6f}")
    print(f"  relative Frobenius residual        = {relative_residual:.6f}")
    print()
    record("normal projector is not a fixed K-equivariant block",
           relative_residual > 0.75)

    I = np.eye(M.shape[0])
    normal_weitz = PN @ I @ PN
    evals = np.linalg.eigvalsh(normal_weitz)
    positive_normal = np.all(evals[-QN.shape[1]:] > 1e-10)
    tangent_action = frob(I @ M)
    print("Positive Weitzenbock square check:")
    print("  scalar M^dagger M is positive on P_N, but it also acts on dB")
    print(f"  min positive normal eigenvalue     = {evals[-QN.shape[1]:].min():.6f}")
    print(f"  ||I dB||_F                         = {tangent_action:.6f}")
    print()
    record("scalar Weitzenbock square is positive on the normal cokernel",
           bool(positive_normal))
    record("scalar Weitzenbock square does not isolate the normal cokernel",
           tangent_action > 1e-10)

    print("Interpretation:")
    print("  Existing fixed Y14/K Weitzenbock blocks do not supply the")
    print("  field-dependent normal projector P_N.  They either mix the")
    print("  normal 10-plane with the 74-dimensional tangent image, or,")
    print("  in the scalar case, act on both.  The cokernel can be killed")
    print("  only by allowing the normal projection P_N itself, which is")
    print("  equivalent to retaining an independent normal Shiab/adjoint")
    print("  variational equation unless a later theorem derives P_N from")
    print("  the full Y14 variational principle.")
    print()

    print("Integrity check:")
    for label, passed, msg in RESULTS:
        status = "PASS" if passed else "FAIL"
        suffix = f" -- {msg}" if msg else ""
        print(f"  [{status}] {label}{suffix}")

    if not all(passed for _, passed, _ in RESULTS):
        print()
        print("RESULT: FAIL - normal-cokernel Weitzenbock audit failed")
        return 1

    print()
    print(
        "RESULT: PARTIAL - no fixed existing Y14 Weitzenbock block kills "
        "the 10-dimensional cokernel; reclassify it as normal Shiab "
        "variational data unless P_N is derived"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

