"""
63_ym_composite_eom_audit.py

Audit the dynamical step in the Yang-Mills closure campaign.

The chi-nu construction defines an adjoint spinor

    psi^a_alpha = chi^I_alpha * bar(nu)_J * (Sigma^a)^J_I,

with a restricted to ad(K), dim K = 21.  The remaining question is
whether the coupled on-shell Euler-Lagrange equations for chi, nu, and A
force the full adjoint Dirac/Shiab residual

    E_psi = i gamma^mu D_mu psi - (1/(4 Lambda)) cl(F)[T, psi]
            - y [epsilon, psi]

to vanish.

If psi is a composite rather than an independently varied field, the
chain rule gives only the pullback equation

    dB_(chi,nu)^* E_psi = 0,

where B(chi,nu)=psi.  Therefore the decisive point is the rank of the
pointwise linearized composite map

    dB_(chi,nu): delta chi plus delta bar(nu) -> delta psi.

This script verifies that, generically,

    rank_C dB = 74 < dim_C(S x ad K) = 84,

so the chi and nu Euler-Lagrange equations impose a projected adjoint
Dirac/Shiab equation but do not imply the full equation.  It also checks
that the residual j=1 triplet from script 62 is fully covered by dB, so
this obstruction is not the old residual-triplet problem.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import numpy as np


RESULTS: list[tuple[str, bool, str]] = []


def record(label: str, passed: bool, msg: str = "") -> None:
    RESULTS.append((label, passed, msg))


def load_script62():
    path = Path(__file__).with_name("62_ym_chi_nu_residual_source.py")
    spec = importlib.util.spec_from_file_location("script62", path)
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
    if s.size == 0:
        return 0
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0)
    return int(np.sum(s > threshold))


def chi_nu_linearized_map(
    chi: np.ndarray,
    nu: np.ndarray,
    sigma_so10: list[np.ndarray],
    k_indices: list[int],
) -> np.ndarray:
    """Return the complex matrix for dB_(chi,nu).

    Domain:
        delta chi      in C^(4 x 16), flattened first 64 columns,
        delta bar(nu)  in C^16,       flattened final 16 columns.

    Target:
        delta psi      in C^(4 x 21), flattened by (alpha, a).

    We vary bar(nu) rather than nu because the composite uses bar(nu)
    linearly.  In the real variational problem nu and bar(nu) are treated
    as independent complex variables before imposing reality conditions.
    """
    n_spin = 4
    n_internal = 16
    n_k = len(k_indices)
    nu_bar = nu.conj()

    M = np.zeros((n_spin * n_k, n_spin * n_internal + n_internal), dtype=complex)

    # delta chi contribution:
    # delta psi_alpha^a = delta chi_alpha^I (Sigma^a)^J_I bar(nu)_J.
    for alpha in range(n_spin):
        for I in range(n_internal):
            col = alpha * n_internal + I
            for k, a_idx in enumerate(k_indices):
                Sa = sigma_so10[a_idx]
                coeff = (Sa.T @ nu_bar)[I]
                M[alpha * n_k + k, col] = coeff

    # delta bar(nu) contribution:
    # delta psi_alpha^a = chi_alpha^I (Sigma^a)^J_I delta bar(nu)_J.
    for J in range(n_internal):
        col = n_spin * n_internal + J
        eJ = np.zeros(n_internal, dtype=complex)
        eJ[J] = 1.0
        for k, a_idx in enumerate(k_indices):
            Sa = sigma_so10[a_idx]
            coeff_by_spin = chi @ (Sa.T @ eJ)
            for alpha in range(n_spin):
                M[alpha * n_k + k, col] = coeff_by_spin[alpha]

    return M


def residual_projection(residual_basis: np.ndarray) -> np.ndarray:
    """Project C^(4 x 21) to C^(4 x dim residual)."""
    n_spin = 4
    n_k, n_res = residual_basis.shape
    P = np.zeros((n_spin * n_res, n_spin * n_k), dtype=complex)
    for alpha in range(n_spin):
        for j in range(n_res):
            for a in range(n_k):
                P[alpha * n_res + j, alpha * n_k + a] = residual_basis[a, j]
    return P


def product_rule_statement() -> str:
    return (
        "i gamma^mu D_mu psi^a = "
        "(i gamma^mu D_mu chi^I) bar(nu)_J Sigma^a^J_I "
        "+ i gamma^mu chi^I (D_mu bar(nu))_J Sigma^a^J_I"
    )


def main() -> int:
    print("=" * 78)
    print("63_ym_composite_eom_audit.py")
    print("=" * 78)
    print()

    s62 = load_script62()
    sigma_so10 = s62.build_so10_generators_in_16()
    k_indices = s62.k_indices_so10()
    residual_basis, residual_meta = s62.residual_basis_from_script22()

    print("Composite target and variation dimensions:")
    print(f"  dim_C target S x ad(K)             = {4 * len(k_indices)}")
    print(f"  dim_C delta chi                    = {4 * 16}")
    print(f"  dim_C delta bar(nu)                = {16}")
    print(f"  dim_C composite variation domain   = {4 * 16 + 16}")
    print()

    record("K generator count is 21", len(k_indices) == 21)
    record("residual basis is 21 x 3", residual_basis.shape == (21, 3))

    rng = np.random.default_rng(63091)
    trials = 30
    expected_rank = 74
    expected_cokernel = 10
    full_expected_rank = 0
    full_residual_rank = 0
    ranks: list[int] = []
    chi_block_ranks: list[int] = []
    nu_block_ranks: list[int] = []
    block_intersections: list[int] = []
    residual_ranks: list[int] = []
    cokernels: list[int] = []

    P_res = residual_projection(residual_basis)

    for _ in range(trials):
        chi = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
        nu = rng.standard_normal(16) + 1j * rng.standard_normal(16)
        M = chi_nu_linearized_map(chi, nu, sigma_so10, k_indices)
        r = complex_rank(M)
        r_chi = complex_rank(M[:, : 4 * 16])
        r_nu = complex_rank(M[:, 4 * 16 :])
        block_intersections.append(r_chi + r_nu - r)
        rr = complex_rank(P_res @ M)
        ranks.append(r)
        chi_block_ranks.append(r_chi)
        nu_block_ranks.append(r_nu)
        residual_ranks.append(rr)
        cokernels.append(M.shape[0] - r)
        full_expected_rank += int(r == expected_rank)
        full_residual_rank += int(rr == P_res.shape[0])

    print("Generic pointwise linearized composite map:")
    print(f"  rank_C dB = {expected_rank:<2}                    = {full_expected_rank}/{trials}")
    print(f"  minimum rank_C dB                 = {min(ranks)}")
    print(f"  rank_C delta-chi block            = {min(chi_block_ranks)}..{max(chi_block_ranks)}")
    print(f"  rank_C delta-bar(nu) block        = {min(nu_block_ranks)}..{max(nu_block_ranks)}")
    print(f"  chi/nu block intersection         = {min(block_intersections)}..{max(block_intersections)}")
    print(f"  target dim - rank dB              = {min(cokernels)}..{max(cokernels)}")
    print(f"  rank_C P_res dB = 12              = {full_residual_rank}/{trials}")
    print(f"  residual so(6) fraction           = {residual_meta['so6_fraction']:.6f}")
    print(f"  residual so(4) fraction           = {residual_meta['so4_fraction']:.6f}")
    print()

    record(
        "generic dB has expected complex rank 74",
        full_expected_rank == trials,
        f"{full_expected_rank}/{trials}",
    )
    record(
        "dB is not surjective onto S x ad(K)",
        all(c == expected_cokernel for c in cokernels),
        f"cokernel dimensions {sorted(set(cokernels))}",
    )
    record(
        "residual j=1 sector is covered by composite variations",
        full_residual_rank == trials,
        f"{full_residual_rank}/{trials}",
    )

    print("Euler-Lagrange chain-rule implication:")
    print("  Let E_psi be the adjoint Dirac/Shiab residual.")
    print("  Composite variation gives dB_(chi,nu)^* E_psi = 0.")
    print("  Since rank_C dB = 74 and dim_C target = 84, this leaves")
    print("  a 10-complex-dimensional normal cokernel.  Thus chi and nu")
    print("  on shell imply the projected adjoint equation, not E_psi=0.")
    print()

    print("Gauge-covariant product rule:")
    print(f"  {product_rule_statement()}")
    print("  To become the Shiab equation, the chi/nu EOM would need to")
    print("  generate the Pauli term cl(F)[T,psi]/(4 Lambda) and the")
    print("  coset commutator y[epsilon,psi] in precisely this projection.")
    print("  The existing kinetic chi equation plus scalar nu equation do")
    print("  not supply the missing 10-complex normal equations.")
    print()

    print("Integrity check:")
    for label, passed, msg in RESULTS:
        status = "PASS" if passed else "FAIL"
        suffix = f" -- {msg}" if msg else ""
        print(f"  [{status}] {label}{suffix}")

    if not all(passed for _, passed, _ in RESULTS):
        print()
        print("RESULT: FAIL - composite EOM audit encountered an internal error")
        return 1

    print()
    print(
        "RESULT: PARTIAL - chi, nu, and A on shell give the projected "
        "adjoint Dirac/Shiab equation, but not the full equation"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
