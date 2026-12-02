#!/usr/bin/env python3
"""
62_ym_chi_nu_residual_source.py

Residual-source audit for the Yang-Mills closure campaign.

Script 61 removed the continuous flat Wilson modulus.  The next issue is
whether the existing matter bilinear

    psi^a_alpha = chi^I_alpha * bar(nu)_J * (Sigma^a)^J_I

actually couples to the 3-dimensional residual j=1 subspace found by
script 22.  This script checks two finite-dimensional shadows of the
full on-shell problem:

  1. The chi-nu bilinear has full projection rank onto the residual
     adjoint triplet for generic chi,nu.

  2. The v85 twisted Clifford map mu_psi remains injective after the
     connection variation delta A is restricted to
         T*X tensor R_residual
     where dim R_residual=3.  Equivalently, the 12 residual connection
     variations are visible to the adjoint Dirac equation.

This is not yet the PDE theorem that chi and nu on-shell imply
eq:shiab-dirac.  It is the rank/source prerequisite for that theorem.
"""

from __future__ import annotations

import importlib.util
import sys
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import numpy as np


TOL = 1e-8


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


def realify(M: np.ndarray) -> np.ndarray:
    return np.vstack([M.real, M.imag])


def real_basis_from_complex(B: np.ndarray, tol: float = TOL) -> np.ndarray:
    """Convert a complex basis to a real orthonormal basis for its real span."""
    C = np.column_stack([B.real, B.imag])
    U, s, _ = np.linalg.svd(C, full_matrices=False)
    r = int(np.sum(s > tol))
    return U[:, :r]


def load_script22():
    here = Path(__file__).resolve().parent
    path = here / "22_unfilled_directions.py"
    spec = importlib.util.spec_from_file_location("script22_unfilled", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def residual_basis_from_script22() -> tuple[np.ndarray, dict[str, float]]:
    """Return a 21 x 3 real orthonormal basis of the residual adjoint triplet."""
    s22 = load_script22()

    gens_R4 = s22.lorentz_generators()
    gens_S = [s22.lift_sym2(g) for g in gens_R4]
    G = s22.G_matrix(lam=-0.5)
    U_n, U_n_inv, _ = s22.standardise(gens_S, G)
    rho_new = [U_n_inv @ R @ U_n for R in gens_S]

    all_gens, all_types = s22.so64_basis()
    A_mat = np.stack([X.flatten() for X in all_gens], axis=1)

    P_k = np.zeros((45, 45))
    for i in range(21):
        P_k[i, i] = 1.0

    P_so6 = np.zeros((45, 45))
    P_so4 = np.zeros((45, 45))
    for i, t in enumerate(all_types):
        if t == "so6":
            P_so6[i, i] = 1.0
        if t == "so4":
            P_so4[i, i] = 1.0

    ad_J = [s22.ad_on_so64(rho_new[i], all_gens, A_mat) for i in range(3)]
    ad_K = [s22.ad_on_so64(rho_new[i + 3], all_gens, A_mat) for i in range(3)]
    ad_JL = [(ad_J[i] - 1j * ad_K[i]) / 2 for i in range(3)]
    ad_JR = [(ad_J[i] + 1j * ad_K[i]) / 2 for i in range(3)]
    Cas_L = -sum(M @ M for M in ad_JL)
    Cas_R = -sum(M @ M for M in ad_JR)
    Cas_tot = Cas_L + Cas_R

    evals_tot, evecs_tot = np.linalg.eig(Cas_tot)
    rounded = [round(v.real, 2) for v in evals_tot]
    idxs_2112 = [i for i, v in enumerate(rounded) if v == 8.0]
    sub_2112 = evecs_tot[:, idxs_2112]
    sub_2112_k = s22.find_cap_k(sub_2112, P_k)

    _, residual_45 = s22.order4_image_in_21_12_k(sub_2112_k, ad_J)
    residual_k_complex = residual_45[:21, :]
    residual_k = real_basis_from_complex(residual_k_complex)

    so6_weight = float(np.trace(residual_k.T @ P_so6[:21, :21] @ residual_k))
    so4_weight = float(np.trace(residual_k.T @ P_so4[:21, :21] @ residual_k))
    total_weight = float(np.trace(residual_k.T @ residual_k))

    return residual_k, {
        "so6_fraction": so6_weight / total_weight,
        "so4_fraction": so4_weight / total_weight,
        "total_weight": total_weight,
    }


def build_so10_generators_in_16() -> list[np.ndarray]:
    """Build the 45 so(10) generators acting on the positive 16."""
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    def kron_list(mats: list[np.ndarray]) -> np.ndarray:
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    gammas = []
    for k in range(5):
        gammas.append(kron_list([s3] * k + [s1] + [I2] * (4 - k)))
        gammas.append(kron_list([s3] * k + [s2] + [I2] * (4 - k)))

    g11 = -1j * gammas[0]
    for g in gammas[1:]:
        g11 = g11 @ g
    if not np.allclose(g11 @ g11, np.eye(32)):
        g11 = 1j * gammas[0]
        for g in gammas[1:]:
            g11 = g11 @ g
    if not np.allclose(g11 @ g11, np.eye(32)):
        raise RuntimeError("gamma_11 should square to I")

    eigvals, eigvecs = np.linalg.eigh(g11)
    pos = np.where(eigvals > 0.5)[0]
    P_plus = eigvecs[:, pos]
    if P_plus.shape != (32, 16):
        raise RuntimeError(f"bad chiral projector shape {P_plus.shape}")

    Sigma = []
    for a in range(10):
        for b in range(a + 1, 10):
            S = 0.25 * (gammas[a] @ gammas[b] - gammas[b] @ gammas[a])
            Sigma.append(P_plus.conj().T @ S @ P_plus)
    return Sigma


def k_indices_so10() -> list[int]:
    ab_indices = []
    for a in range(10):
        for b in range(a + 1, 10):
            ab_indices.append((a, b))

    def is_k(idx: int) -> bool:
        a, b = ab_indices[idx]
        return (a < 6 and b < 6) or (a >= 6 and b >= 6)

    return [i for i in range(45) if is_k(i)]


def chi_nu_psi(
    chi: np.ndarray,
    nu: np.ndarray,
    Sigma_so10: list[np.ndarray],
    K_indices: list[int],
) -> np.ndarray:
    """Build psi_alpha^a as a 4 x 21 complex matrix."""
    nu_bar = nu.conj()
    psi = np.zeros((4, 21), dtype=complex)
    for k, a_idx in enumerate(K_indices):
        Sa = Sigma_so10[a_idx]
        psi[:, k] = chi @ (Sa.T @ nu_bar)
    return psi


def so_n_basis(n: int) -> list[np.ndarray]:
    basis = []
    for i, j in combinations(range(n), 2):
        E = np.zeros((n, n))
        E[i, j] = 1.0
        E[j, i] = -1.0
        basis.append(E)
    return basis


def build_adjoint_matrices(generators: list[np.ndarray]) -> list[np.ndarray]:
    m = len(generators)
    G = np.zeros((m, m))
    for i in range(m):
        for j in range(m):
            G[i, j] = np.trace(generators[i].T @ generators[j])
    G_inv = np.linalg.inv(G)

    ad = []
    for a in range(m):
        ad_a = np.zeros((m, m))
        for b in range(m):
            comm = generators[a] @ generators[b] - generators[b] @ generators[a]
            traces = np.array([np.trace(generators[d].T @ comm) for d in range(m)])
            coeff = G_inv @ traces
            ad_a[:, b] = coeff
        ad.append(ad_a)
    return ad


def combined_adjoint_matrices() -> list[np.ndarray]:
    so6_basis = so_n_basis(6)
    so4_basis = so_n_basis(4)
    ad_so6 = build_adjoint_matrices(so6_basis)
    ad_so4 = build_adjoint_matrices(so4_basis)
    n6 = len(ad_so6)
    n4 = len(ad_so4)

    out = []
    for a in range(n6 + n4):
        A = np.zeros((n6 + n4, n6 + n4))
        if a < n6:
            A[:n6, :n6] = ad_so6[a]
        else:
            A[n6:, n6:] = ad_so4[a - n6]
        out.append(A)
    return out


def gamma_matrices_4() -> list[np.ndarray]:
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)

    def block(A, B, C, D):
        return np.block([[A, B], [C, D]])

    return [
        block(Z2, -1j * s1, 1j * s1, Z2),
        block(Z2, -1j * s2, 1j * s2, Z2),
        block(Z2, -1j * s3, 1j * s3, Z2),
        block(Z2, I2, I2, Z2),
    ]


def mu_restricted_matrix(
    psi: np.ndarray,
    residual_basis: np.ndarray,
    ad_combined: list[np.ndarray],
    gammas4: list[np.ndarray],
) -> np.ndarray:
    """Real matrix for mu_psi restricted to T*X tensor residual."""
    cols = []
    for mu in range(4):
        for j in range(residual_basis.shape[1]):
            coeff = residual_basis[:, j]
            ad_v = sum(coeff[a] * ad_combined[a] for a in range(21))
            result = gammas4[mu] @ (psi @ ad_v.T)
            flat = result.ravel()
            cols.append(np.concatenate([flat.real, flat.imag]))
    return np.array(cols).T


def adjoint_current(
    psi: np.ndarray,
    ad_combined: list[np.ndarray],
    gammas4: list[np.ndarray],
) -> np.ndarray:
    """Adjoint-fermion current proxy J_mu^a = f^a_bc psi_b^dag gamma_mu psi_c."""
    J = np.zeros((4, 21), dtype=complex)
    for mu, gamma in enumerate(gammas4):
        spinor_bilinear = psi.conj().T @ gamma @ psi  # b,c
        for a in range(21):
            val = 0.0 + 0.0j
            for b in range(21):
                # ad(T_b)^a_c = f^a_{bc}
                val += np.sum(ad_combined[b][a, :] * spinor_bilinear[b, :])
            J[mu, a] = val
    return J


def main() -> int:
    print("=" * 78)
    print("62_ym_chi_nu_residual_source.py")
    print("=" * 78)
    print()

    residual_basis, residual_meta = residual_basis_from_script22()
    print("Residual j=1 subspace from script 22:")
    print(f"  residual basis shape                 = {residual_basis.shape}")
    print(f"  residual basis rank                  = {matrix_rank(residual_basis)}")
    print(f"  so(6) fraction                       = {residual_meta['so6_fraction']:.6f}")
    print(f"  so(4) fraction                       = {residual_meta['so4_fraction']:.6f}")
    print()

    record("residual basis is 21 x 3", residual_basis.shape == (21, 3))
    record("residual basis has rank 3", matrix_rank(residual_basis) == 3)
    record("residual is mixed across so(6) and so(4)",
           residual_meta["so6_fraction"] > 0.05 and residual_meta["so4_fraction"] > 0.05)

    print("Building chi-nu source machinery:")
    Sigma_so10 = build_so10_generators_in_16()
    K_indices = k_indices_so10()
    ad_combined = combined_adjoint_matrices()
    gammas4 = gamma_matrices_4()
    print(f"  so(10) generators in 16             = {len(Sigma_so10)}")
    print(f"  K indices                           = {len(K_indices)}")
    print(f"  adjoint matrices                    = {len(ad_combined)}")
    print()

    record("so(10) generator count is 45", len(Sigma_so10) == 45)
    record("K generator count is 21", len(K_indices) == 21)

    rng = np.random.default_rng(6200)
    trials = 30
    psi_proj_full = 0
    mu_res_full = 0
    current_full = 0
    min_mu_rank = 10**9
    min_proj_rank = 10**9
    min_current_rank = 10**9
    example = None

    for _ in range(trials):
        chi = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
        nu = rng.standard_normal(16) + 1j * rng.standard_normal(16)
        psi = chi_nu_psi(chi, nu, Sigma_so10, K_indices)

        psi_res = residual_basis.T @ psi.T  # 3 x 4
        proj_rank = matrix_rank(psi_res)

        mu_res = mu_restricted_matrix(psi, residual_basis, ad_combined, gammas4)
        mu_rank = matrix_rank(mu_res, tol=1e-7)

        current = adjoint_current(psi, ad_combined, gammas4)
        current_res = residual_basis.T @ current.T  # 3 x 4
        current_rank = matrix_rank(current_res, tol=1e-7)

        min_proj_rank = min(min_proj_rank, proj_rank)
        min_mu_rank = min(min_mu_rank, mu_rank)
        min_current_rank = min(min_current_rank, current_rank)
        psi_proj_full += int(proj_rank == 3)
        mu_res_full += int(mu_rank == 12)
        current_full += int(current_rank == 3)

        if example is None:
            example = (proj_rank, mu_rank, current_rank,
                       float(np.linalg.svd(mu_res, compute_uv=False)[-1]),
                       float(np.linalg.svd(current_res, compute_uv=False)[-1]))

    print("Generic chi-nu residual source audit:")
    print(f"  trials                               = {trials}")
    print(f"  rank(P_res psi) = 3                 = {psi_proj_full}/{trials}")
    print(f"  rank(mu_psi | T*X x R_res) = 12     = {mu_res_full}/{trials}")
    print(f"  rank(P_res J_mu[psi]) = 3           = {current_full}/{trials}")
    print(f"  minimum residual psi rank            = {min_proj_rank}")
    print(f"  minimum restricted mu rank           = {min_mu_rank}")
    print(f"  minimum residual current rank        = {min_current_rank}")
    if example:
        print(f"  example ranks (psi, mu, current)     = {example[0]}, {example[1]}, {example[2]}")
        print(f"  example min singular mu/current      = {example[3]:.3e}, {example[4]:.3e}")
    print()

    record("generic chi-nu psi spans residual adjoint triplet",
           psi_proj_full == trials, f"{psi_proj_full}/{trials}")
    record("residual connection variations are seen by mu_psi",
           mu_res_full == trials, f"{mu_res_full}/{trials}")
    record("adjoint current proxy has residual rank 3",
           current_full == trials, f"{current_full}/{trials}")

    print("Interpretation:")
    print("  The residual j=1 triplet is not invisible to the existing")
    print("  chi-nu adjoint spinor.  Generic chi,nu data project onto all")
    print("  three residual directions, and the v85 map mu_psi is injective")
    print("  on the 12-dimensional residual connection-variation subspace.")
    print("  This is the finite-dimensional rank prerequisite for the")
    print("  remaining PDE theorem: on-shell chi,nu,A must satisfy the")
    print("  adjoint Dirac/Shiab equation, not merely the algebraic rank test.")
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
        print("RESULT: FAIL - chi-nu residual source audit failed")
        return 1
    print("RESULT: PASS - chi-nu bilinear sources the residual j=1 sector")
    return 0


if __name__ == "__main__":
    sys.exit(main())
