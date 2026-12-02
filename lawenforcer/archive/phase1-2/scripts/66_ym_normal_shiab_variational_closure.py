"""
66_ym_normal_shiab_variational_closure.py

Close the Yang-Mills/Shiab variational bookkeeping after scripts 63--65.

Scripts 63--65 show:
  * The chi-nu composite variation has rank 74 in S x ad(K), dim 84.
  * The normal cokernel has dimension 10.
  * The normal 10 is a field-dependent stabilizer-complement plane, not
    the vertical Clifford-vector 10.

This script tests the minimal augmented variational principle:

    psi = B(chi, nu) + eta_N,
    eta_N in N_(chi,nu) = ker(dB_(chi,nu)^dagger),

evaluated at eta_N = 0.  Variations in chi and nu give

    dB^dagger E_psi = 0,

and variations in eta_N give

    P_N E_psi = 0.

Together these are equivalent to the full adjoint Dirac/Shiab equation
E_psi = 0 exactly when im(dB) plus N spans S x ad(K).  This is a
closure by reclassification: 74 equations are composite-derived, and
10 equations are independent normal Shiab/adjoint-spinor variations.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import numpy as np


RESULTS: list[tuple[str, bool, str]] = []


def record(label: str, passed: bool, msg: str = "") -> None:
    RESULTS.append((label, passed, msg))


def load_script65():
    path = Path(__file__).with_name("65_ym_normal_cokernel_vertical_match.py")
    spec = importlib.util.spec_from_file_location("script65", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def matrix_rank(M: np.ndarray, tol: float = 1e-9) -> int:
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0)
    return int(np.sum(s > threshold))


def nullspace(M: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    _, s, Vh = np.linalg.svd(M, full_matrices=True)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0) if s.size else tol
    r = int(np.sum(s > threshold))
    return Vh.conj().T[:, r:]


def cokernel(M: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    return nullspace(M.conj().T, tol=tol)


def orthonormal_image(M: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    threshold = tol * max(M.shape) * max(float(s[0]), 1.0) if s.size else tol
    r = int(np.sum(s > threshold))
    return U[:, :r]


def projector(Q: np.ndarray) -> np.ndarray:
    return Q @ Q.conj().T


def frob(M: np.ndarray) -> float:
    return float(np.linalg.norm(M.ravel()))


def main() -> int:
    print("=" * 78)
    print("66_ym_normal_shiab_variational_closure.py")
    print("=" * 78)
    print()

    s65 = load_script65()
    data = s65.build_cl10_data()

    rng = np.random.default_rng(66091)
    chi = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
    nu = rng.standard_normal(16) + 1j * rng.standard_normal(16)

    M = s65.chi_nu_linearized_map(chi, nu, data.sigma_plus, data.k_indices)
    QT = orthonormal_image(M)
    QN = cokernel(M)
    PT = projector(QT)
    PN = projector(QN)

    augmented_variation = np.column_stack([M, QN])
    eom_map = np.vstack([M.conj().T, QN.conj().T])

    print("Generic augmented variational closure:")
    print(f"  dim_C target S x ad(K)             = {M.shape[0]}")
    print(f"  rank_C dB                          = {matrix_rank(M)}")
    print(f"  dim_C normal N                     = {QN.shape[1]}")
    print(f"  rank_C [dB, N]                     = {matrix_rank(augmented_variation)}")
    print(f"  rank_C [dB^dagger; N^dagger]       = {matrix_rank(eom_map)}")
    print(f"  ||P_T P_N||_F                      = {frob(PT @ PN):.3e}")
    print(f"  ||P_T + P_N - I||_F                = {frob(PT + PN - np.eye(M.shape[0])):.3e}")
    print()

    record("composite tangent rank is 74", matrix_rank(M) == 74)
    record("normal rank is 10", QN.shape[1] == 10)
    record("augmented variations span the full target",
           matrix_rank(augmented_variation) == M.shape[0])
    record("augmented EOM map has full rank",
           matrix_rank(eom_map) == M.shape[0])
    record("tangent and normal projectors are orthogonal",
           frob(PT @ PN) < 1e-10)
    record("tangent plus normal resolves identity",
           frob(PT + PN - np.eye(M.shape[0])) < 1e-10)

    # Random residual test: the two projected equations annihilate a
    # residual iff it is zero.
    residual = rng.standard_normal(M.shape[0]) + 1j * rng.standard_normal(M.shape[0])
    tangent_residual_norm = frob(M.conj().T @ residual)
    normal_residual_norm = frob(QN.conj().T @ residual)
    recovered = np.linalg.lstsq(eom_map, eom_map @ residual, rcond=None)[0]
    reconstruction_error = frob(residual - recovered)
    print("Random residual reconstruction through projected equations:")
    print(f"  ||dB^dagger E||                   = {tangent_residual_norm:.6f}")
    print(f"  ||N^dagger E||                    = {normal_residual_norm:.6f}")
    print(f"  reconstruction error              = {reconstruction_error:.3e}")
    print()
    record("projected equations determine the full residual",
           reconstruction_error < 1e-10)

    # Minimality: fewer than 10 generic normal columns cannot close the
    # 84-dimensional target when dB has rank 74.
    min_full = None
    for n_extra in range(0, QN.shape[1] + 1):
        r = matrix_rank(np.column_stack([M, QN[:, :n_extra]]))
        if r == M.shape[0]:
            min_full = n_extra
            break
    print("Minimality:")
    print(f"  least normal columns needed        = {min_full}")
    print()
    record("all 10 normal equations are necessary for full rank",
           min_full == 10)

    # Special-background warning, using the same proxies as script 65.
    nu_r_proxy = s65.basis_nu(data, 0)
    M_special = s65.chi_nu_linearized_map(chi, nu_r_proxy, data.sigma_plus, data.k_indices)
    QN_special = cokernel(M_special)
    print("Pure nu_R proxy warning:")
    print(f"  rank_C dB at pure nu_R proxy       = {matrix_rank(M_special)}")
    print(f"  normal dimension at pure nu_R      = {QN_special.shape[1]}")
    print()
    record("pure nu_R proxy is outside the rank-74 generic stratum",
           matrix_rank(M_special) == 35 and QN_special.shape[1] == 49)

    print("Interpretation:")
    print("  This closes the variational bookkeeping, not the stronger")
    print("  chi-nu-only derivation.  The full adjoint Dirac/Shiab residual")
    print("  is equivalent to the 74 composite equations plus 10 independent")
    print("  normal Shiab equations.  The normal bundle is minimal and")
    print("  field-dependent; at eta_N=0 its variation gives P_N E_psi=0.")
    print()

    print("Integrity check:")
    for label, passed, msg in RESULTS:
        status = "PASS" if passed else "FAIL"
        suffix = f" -- {msg}" if msg else ""
        print(f"  [{status}] {label}{suffix}")

    if not all(passed for _, passed, _ in RESULTS):
        print()
        print("RESULT: FAIL - normal Shiab variational closure audit failed")
        return 1

    print()
    print(
        "RESULT: PASS - full Shiab equation is equivalent to 74 composite "
        "EOM plus 10 minimal normal Shiab variations"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
