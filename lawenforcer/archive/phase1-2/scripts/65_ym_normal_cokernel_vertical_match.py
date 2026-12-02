"""
65_ym_normal_cokernel_vertical_match.py

Structural audit of the 10-complex-dimensional normal cokernel left by
the chi-nu composite map.

Questions:
  1. Is the normal cokernel more structured than a raw SVD nullspace?
  2. Is it controlled by the stabilizer of nu under the K action?
  3. Does it match the canonical Y14 vertical Clifford vector
     candidates coming from the 10 = 6 + 4 fibre representation?
  4. What happens for generic nu, a pure SU(5)-singlet nu_R proxy, and
     pure SU(5) 5bar/Higgs-component proxies?

Main outcome:
  * For generic nu, the normal cokernel is exactly

        (S x stab_K(nu)) cap (projected delta-nu image)^perp.

    Numerically: dim stab_K(nu)=6, so S x stab has dimension 24; the
    projected delta-nu image has rank 14; the normal cokernel has
    dimension 24 - 14 = 10.

  * The canonical vertical Clifford vector candidates do not span this
    cokernel.  Odd Clifford multiplication by the 10 vertical vectors
    flips the internal chirality, and the adjoint/K 2-form projector is
    even.  The direct vertical-vector-to-adjoint projection is therefore
    zero.

  * Pure SU(5) singlet and 5bar basis proxies are nongeneric for this
    map: rank_C dB drops to 35 and the cokernel jumps to 49.  Thus the
    rank-74/normal-10 statement is a generic-field statement, not a
    statement at a pure nu_R or single-component Higgs background.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np


RESULTS: list[tuple[str, bool, str]] = []


def record(label: str, passed: bool, msg: str = "") -> None:
    RESULTS.append((label, passed, msg))


def matrix_rank(M: np.ndarray, tol: float = 1e-9) -> int:
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0)
    return int(np.sum(s > threshold))


def orthonormal_image(M: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    if M.size == 0:
        return np.zeros((M.shape[0], 0), dtype=complex)
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0)
    r = int(np.sum(s > threshold))
    return U[:, :r]


def nullspace(M: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    """Return an orthonormal basis for ker(M)."""
    _, s, Vh = np.linalg.svd(M, full_matrices=True)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0) if s.size else tol
    r = int(np.sum(s > threshold))
    return Vh.conj().T[:, r:]


def cokernel(M: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    """Return an orthonormal basis for ker(M^dagger)."""
    return nullspace(M.conj().T, tol=tol)


def projector(Q: np.ndarray) -> np.ndarray:
    return Q @ Q.conj().T


def frob(M: np.ndarray) -> float:
    return float(np.linalg.norm(M, ord="fro"))


@dataclass(frozen=True)
class Cl10Data:
    gammas: list[np.ndarray]
    sigma_full: list[np.ndarray]
    sigma_plus: list[np.ndarray]
    p_plus: np.ndarray
    p_minus: np.ndarray
    plus_indices: np.ndarray
    minus_indices: np.ndarray
    pairs: list[tuple[int, int]]
    k_indices: list[int]


def build_cl10_data() -> Cl10Data:
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    i2 = np.eye(2, dtype=complex)

    def kron_list(mats: list[np.ndarray]) -> np.ndarray:
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    gammas = []
    for k in range(5):
        gammas.append(kron_list([s3] * k + [s1] + [i2] * (4 - k)))
        gammas.append(kron_list([s3] * k + [s2] + [i2] * (4 - k)))

    g11 = -1j * gammas[0]
    for g in gammas[1:]:
        g11 = g11 @ g
    if not np.allclose(g11 @ g11, np.eye(32)):
        g11 = 1j * gammas[0]
        for g in gammas[1:]:
            g11 = g11 @ g
    if not np.allclose(g11 @ g11, np.eye(32)):
        raise RuntimeError("gamma_11 should square to I")

    diag = np.diag(g11)
    if frob(g11 - np.diag(diag)) > 1e-12:
        raise RuntimeError("expected diagonal chirality in tensor basis")

    plus_indices = np.where(diag.real > 0.5)[0]
    minus_indices = np.where(diag.real < -0.5)[0]
    p_plus = np.eye(32, dtype=complex)[:, plus_indices]
    p_minus = np.eye(32, dtype=complex)[:, minus_indices]

    sigma_full = []
    sigma_plus = []
    pairs = []
    for a in range(10):
        for b in range(a + 1, 10):
            S = 0.25 * (gammas[a] @ gammas[b] - gammas[b] @ gammas[a])
            sigma_full.append(S)
            sigma_plus.append(p_plus.conj().T @ S @ p_plus)
            pairs.append((a, b))

    k_indices = [
        i for i, (a, b) in enumerate(pairs)
        if (a < 6 and b < 6) or (a >= 6 and b >= 6)
    ]

    return Cl10Data(
        gammas=gammas,
        sigma_full=sigma_full,
        sigma_plus=sigma_plus,
        p_plus=p_plus,
        p_minus=p_minus,
        plus_indices=plus_indices,
        minus_indices=minus_indices,
        pairs=pairs,
        k_indices=k_indices,
    )


def chi_nu_linearized_map(
    chi: np.ndarray,
    nu: np.ndarray,
    sigma_plus: list[np.ndarray],
    k_indices: list[int],
) -> np.ndarray:
    n_spin = 4
    n_internal = 16
    n_k = len(k_indices)
    nu_bar = nu.conj()
    M = np.zeros((n_spin * n_k, n_spin * n_internal + n_internal), dtype=complex)

    for alpha in range(n_spin):
        for I in range(n_internal):
            col = alpha * n_internal + I
            for k, a_idx in enumerate(k_indices):
                M[alpha * n_k + k, col] = (sigma_plus[a_idx].T @ nu_bar)[I]

    for J in range(n_internal):
        col = n_spin * n_internal + J
        eJ = np.zeros(n_internal, dtype=complex)
        eJ[J] = 1.0
        for k, a_idx in enumerate(k_indices):
            coeff = chi @ (sigma_plus[a_idx].T @ eJ)
            for alpha in range(n_spin):
                M[alpha * n_k + k, col] = coeff[alpha]
    return M


def orbit_map(nu: np.ndarray, sigma_plus: list[np.ndarray], k_indices: list[int]) -> np.ndarray:
    """K orbit map k_C -> S_F^+, X |-> X nu."""
    return np.column_stack([sigma_plus[a_idx] @ nu for a_idx in k_indices])


def lift_k_subspace_to_target(Z: np.ndarray) -> np.ndarray:
    """Lift a k-subspace basis Z (21 x d) to S x k (84 x 4d)."""
    n_spin = 4
    n_k, d = Z.shape
    out = np.zeros((n_spin * n_k, n_spin * d), dtype=complex)
    for alpha in range(n_spin):
        out[alpha * n_k:(alpha + 1) * n_k, alpha * d:(alpha + 1) * d] = Z
    return out


def vertical_clifford_candidates(
    chi: np.ndarray,
    nu: np.ndarray,
    data: Cl10Data,
) -> np.ndarray:
    """Try the direct vertical-vector Clifford candidates.

    For a vertical vector e_r, gamma_r maps the positive internal spinor
    nu to negative chirality.  The adjoint/K projector is an even
    Clifford 2-form, so this direct projection should vanish.
    """
    n_spin = 4
    n_k = len(data.k_indices)
    chi_full = [data.p_plus @ chi[alpha, :] for alpha in range(n_spin)]
    nu_full = data.p_plus @ nu
    V = np.zeros((n_spin * n_k, 10), dtype=complex)
    for r, gamma_r in enumerate(data.gammas):
        eta = gamma_r @ nu_full
        for alpha in range(n_spin):
            for k, a_idx in enumerate(data.k_indices):
                # Same-chirality adjoint/K projection tested in full 32 space.
                V[alpha * n_k + k, r] = eta.conj().T @ data.sigma_full[a_idx] @ chi_full[alpha]
    return V


def coord_for_full_index(data: Cl10Data, full_index: int) -> int:
    loc = np.where(data.plus_indices == full_index)[0]
    if len(loc) != 1:
        raise ValueError(f"full index {full_index} is not in positive chirality")
    return int(loc[0])


def basis_nu(data: Cl10Data, full_index: int) -> np.ndarray:
    nu = np.zeros(16, dtype=complex)
    nu[coord_for_full_index(data, full_index)] = 1.0
    return nu


def degree(full_index: int) -> int:
    return int(bin(full_index).count("1"))


@dataclass
class BackgroundResult:
    label: str
    rank_dB: int
    cokernel_dim: int
    orbit_rank: int
    stab_dim: int
    projected_dnu_rank: int
    structural_dim: int
    normal_in_stab_error: float
    structural_projector_error: float
    vertical_rank: int
    vertical_rank_in_normal: int
    vertical_norm: float


def analyze_background(
    label: str,
    chi: np.ndarray,
    nu: np.ndarray,
    data: Cl10Data,
) -> BackgroundResult:
    M = chi_nu_linearized_map(chi, nu, data.sigma_plus, data.k_indices)
    M_chi = M[:, :64]
    M_nu = M[:, 64:]
    rank_dB = matrix_rank(M)
    QN = cokernel(M)
    PN = projector(QN)

    O = orbit_map(nu, data.sigma_plus, data.k_indices)
    Z_stab = nullspace(O)
    Q_stab_target = lift_k_subspace_to_target(Z_stab)
    Q_stab_target = orthonormal_image(Q_stab_target)
    P_stab_target = projector(Q_stab_target)

    projected_dnu = P_stab_target @ M_nu
    Q_projected_dnu = orthonormal_image(projected_dnu)
    P_projected_dnu = projector(Q_projected_dnu)
    P_structural = P_stab_target - P_projected_dnu

    V = vertical_clifford_candidates(chi, nu, data)
    rank_V = matrix_rank(V)
    rank_VN = matrix_rank(QN.conj().T @ V)

    return BackgroundResult(
        label=label,
        rank_dB=rank_dB,
        cokernel_dim=QN.shape[1],
        orbit_rank=matrix_rank(O),
        stab_dim=Z_stab.shape[1],
        projected_dnu_rank=matrix_rank(projected_dnu),
        structural_dim=matrix_rank(P_structural),
        normal_in_stab_error=frob((np.eye(84) - P_stab_target) @ QN),
        structural_projector_error=frob(PN - P_structural),
        vertical_rank=rank_V,
        vertical_rank_in_normal=rank_VN,
        vertical_norm=frob(V),
    )


def print_background(result: BackgroundResult) -> None:
    print(f"Background: {result.label}")
    print(f"  rank_C dB                         = {result.rank_dB}")
    print(f"  cokernel dimension                = {result.cokernel_dim}")
    print(f"  rank_C orbit map k -> S_F+        = {result.orbit_rank}")
    print(f"  dim_C stab_K(nu)                  = {result.stab_dim}")
    print(f"  rank_C projected delta-nu image   = {result.projected_dnu_rank}")
    print(f"  dim_C structural normal           = {result.structural_dim}")
    print(f"  ||(1-P_stab) N||_F                = {result.normal_in_stab_error:.3e}")
    print(f"  ||P_N - P_struct||_F              = {result.structural_projector_error:.3e}")
    print(f"  vertical Clifford candidate rank  = {result.vertical_rank}")
    print(f"  rank after projection to N        = {result.vertical_rank_in_normal}")
    print(f"  vertical candidate Frobenius norm = {result.vertical_norm:.3e}")
    print()


def main() -> int:
    print("=" * 78)
    print("65_ym_normal_cokernel_vertical_match.py")
    print("=" * 78)
    print()

    data = build_cl10_data()
    print("Internal spinor convention:")
    print(f"  positive chirality full indices    = {data.plus_indices.tolist()}")
    print("  positive chirality degrees         = "
          f"{[degree(int(i)) for i in data.plus_indices]}")
    print("  SU(5)-proxy split in S+            = degree 0: 1, degree 2: 10, degree 4: 5bar")
    print()

    rng = np.random.default_rng(65091)
    chi = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
    nu_generic = rng.standard_normal(16) + 1j * rng.standard_normal(16)

    # SU(5) exterior-algebra proxies in the canonical even Fock basis.
    nu_r_proxy = basis_nu(data, 0)        # degree 0 singlet
    nu_h1_proxy = basis_nu(data, 15)      # degree 4, one 5bar component
    nu_h2_proxy = basis_nu(data, 23)      # another degree 4 component
    nu_h_doublet_proxy = (nu_h1_proxy + 1j * nu_h2_proxy) / math.sqrt(2.0)

    backgrounds = [
        ("generic nu", nu_generic),
        ("pure SU5-singlet nu_R proxy", nu_r_proxy),
        ("pure SU5-5bar/Higgs proxy 1", nu_h1_proxy),
        ("pure SU5-5bar/Higgs proxy 2", nu_h2_proxy),
        ("two-component Higgs-doublet proxy", nu_h_doublet_proxy),
    ]

    results = [analyze_background(label, chi, nu, data) for label, nu in backgrounds]
    for result in results:
        print_background(result)

    generic = results[0]
    record("generic cokernel has dimension 10", generic.cokernel_dim == 10)
    record("generic stabilizer has dimension 6", generic.stab_dim == 6)
    record("generic normal lies in S x stab_K(nu)",
           generic.normal_in_stab_error < 1e-10)
    record("generic normal equals structural stabilizer complement",
           generic.structural_projector_error < 1e-10)
    record("generic projected delta-nu image cuts 24 down to 10",
           generic.projected_dnu_rank == 14 and generic.structural_dim == 10)
    record("direct vertical Clifford vectors do not span the generic normal",
           generic.vertical_rank_in_normal == 0 and generic.vertical_norm < 1e-10)

    special_ok = all(r.rank_dB < 74 and r.cokernel_dim > 10 for r in results[1:])
    record("pure SU5 proxy backgrounds are nongeneric for rank-74 closure",
           special_ok)

    print("Interpretation:")
    print("  The generic normal cokernel is structural, but not vertical.")
    print("  It is the part of S x stab_K(nu) left after the projected")
    print("  delta-nu equations are imposed: 4*6 - 14 = 10.")
    print("  The direct 10 vertical Clifford vectors flip internal chirality")
    print("  and have zero adjoint/K 2-form projection, so the tempting")
    print("  '10 normal = 10 fibre' match fails in the current operator.")
    print("  Pure SU5 singlet and 5bar proxies are nongeneric; at those")
    print("  backgrounds the cokernel is 49, not 10.")
    print()

    print("Integrity check:")
    for label, passed, msg in RESULTS:
        status = "PASS" if passed else "FAIL"
        suffix = f" -- {msg}" if msg else ""
        print(f"  [{status}] {label}{suffix}")

    if not all(passed for _, passed, _ in RESULTS):
        print()
        print("RESULT: FAIL - normal-cokernel vertical-match audit failed")
        return 1

    print()
    print(
        "RESULT: PARTIAL - generic normal cokernel equals the stabilizer "
        "structural complement, but not the Y14 vertical Clifford 10"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

