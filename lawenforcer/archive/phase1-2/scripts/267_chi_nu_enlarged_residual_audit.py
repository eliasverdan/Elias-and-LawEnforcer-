#!/usr/bin/env python3
"""
267_chi_nu_enlarged_residual_audit.py

Follow-up to script 266 (order-3 reach Casimir audit).

Script 266 shows prop:order3-lands-in-11 is false: the Casimir spectra of
A = grad(S) in V (x) Sym^2_0  ({1.5, 4.5, 7.5}) and of n ({4, 8}) are disjoint,
so every so(1,3)-equivariant map A -> n is zero and the order-3 reach into n
VANISHES -- including into the (1,1) summand.

Consequence for prop:gap-localisation-corrected: order 3 no longer saturates
(1,1)_k.  The residual gap is therefore NOT the 3-dim j=1 subspace of
((2,1)+(1,2))_k alone, but the 6-dim space

    R'_res  =  R_res  (+)  (1,1)_k
            =  [ j=1 inside ((2,1)+(1,2))_k, Cas=8 ]  (+)  [ (1,1)_k, Cas=4 ]

This script asks whether prop:ym-chi-nu-residual-source survives on R'_res,
reusing script 22's projector machinery and script 62's chi-nu bilinear verbatim.

Three ranks are re-tested on the enlarged residual:
  (1) rank_C(P'_res psi)                    -- was 3 on the 3-dim residual
  (2) rank_R(mu_psi | T*X (x) R'_res)       -- was 12 = 4*3
  (3) rank_C(P'_res J_mu)                   -- was 3

Note the a-priori bound: psi and J carry a 4-component Dirac index, so
P'_res psi is a 6x4 matrix and rank_C <= 4 < 6. Statements (1) and (3) therefore
CANNOT reach 6 for dimensional reasons. Statement (2) is the load-bearing one
(mu_psi injective on residual connection variations) and is unobstructed:
T*X (x) R'_res is 24-dim inside the 84-dim S (x) k.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-8


def load(name: str, mod: str):
    spec = importlib.util.spec_from_file_location(mod, HERE / name)
    m = importlib.util.module_from_spec(spec)
    sys.modules[mod] = m  # needed so @dataclass in the loaded module resolves
    spec.loader.exec_module(m)
    return m


s22 = load("22_unfilled_directions.py", "script22_unfilled")
s62 = load("62_ym_chi_nu_residual_source.py", "script62_chinu")


def build_residuals():
    """Return (R_res 21x3, ONE_ONE_k 21x3, R_enlarged 21x6) real orthonormal."""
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

    ad_J = [s22.ad_on_so64(rho_new[i], all_gens, A_mat) for i in range(3)]
    ad_K = [s22.ad_on_so64(rho_new[i + 3], all_gens, A_mat) for i in range(3)]
    ad_JL = [(ad_J[i] - 1j * ad_K[i]) / 2 for i in range(3)]
    ad_JR = [(ad_J[i] + 1j * ad_K[i]) / 2 for i in range(3)]
    Cas_tot = (-sum(M @ M for M in ad_JL)) + (-sum(M @ M for M in ad_JR))

    evals, evecs = np.linalg.eig(Cas_tot)
    rounded = [round(v.real, 2) for v in evals]

    # (2,1)+(1,2) : Cas = 8  -> order-4 image fills 12, leaving the 3-dim R_res
    idx8 = [i for i, v in enumerate(rounded) if v == 8.0]
    sub8_k = s22.find_cap_k(evecs[:, idx8], P_k)
    _, residual_45 = s22.order4_image_in_21_12_k(sub8_k, ad_J)
    R_res = s62.real_basis_from_complex(residual_45[:21, :])

    # (1,1) : Cas = 4  -> its compact cap is (1,1)_k, dim 3.
    # Under the corrected order-3 result this is UNREACHED, hence residual.
    idx4 = [i for i, v in enumerate(rounded) if v == 4.0]
    sub4_k = s22.find_cap_k(evecs[:, idx4], P_k)
    ONE_ONE_k = s62.real_basis_from_complex(np.asarray(sub4_k)[:21, :])

    # enlarge + re-orthonormalise
    stacked = np.column_stack([R_res, ONE_ONE_k])
    U, s, _ = np.linalg.svd(stacked, full_matrices=False)
    R_enl = U[:, : int(np.sum(s > TOL))]
    return R_res, ONE_ONE_k, R_enl


def fractions(basis, all_types):
    P6 = np.diag([1.0 if all_types[i] == "so6" else 0.0 for i in range(21)])
    P4 = np.diag([1.0 if all_types[i] == "so4" else 0.0 for i in range(21)])
    tot = float(np.trace(basis.T @ basis))
    return (float(np.trace(basis.T @ P6 @ basis)) / tot,
            float(np.trace(basis.T @ P4 @ basis)) / tot)


def composite_dB(chi, nu, Sigma, K_idx):
    """Jacobian of B(chi,nu)^a_alpha = chi^I_alpha bar(nu)_J (Sigma^a)^J_I.

    Treats (delta chi, delta bar-nu) as independent complex variables:
    domain 4*16 + 16 = 80 complex, codomain S (x) k = 4*21 = 84 complex.
    Reproduces the paper's rank 74 / coker 10 (prop:ym-composite-eom-projection).
    """
    nu_bar = nu.conj()
    cols = []
    # d/d(chi)
    for a in range(4):
        for I in range(16):
            dchi = np.zeros((4, 16), dtype=complex)
            dchi[a, I] = 1.0
            dpsi = np.zeros((4, 21), dtype=complex)
            for k, ai in enumerate(K_idx):
                dpsi[:, k] = dchi @ (Sigma[ai].T @ nu_bar)
            cols.append(dpsi.ravel())
    # d/d(bar nu)
    for J in range(16):
        dnb = np.zeros(16, dtype=complex)
        dnb[J] = 1.0
        dpsi = np.zeros((4, 21), dtype=complex)
        for k, ai in enumerate(K_idx):
            dpsi[:, k] = chi @ (Sigma[ai].T @ dnb)
        cols.append(dpsi.ravel())
    return np.array(cols).T  # 84 x 80


def project_out(dB, basis):
    """Project the S (x) k output of dB onto S (x) span(basis)."""
    # dB rows are indexed (alpha, a) flattened from a 4 x 21 array
    P = basis @ basis.T                      # 21 x 21 projector onto span
    big = np.kron(np.eye(4), P)              # acts on the flattened 4x21
    return big @ dB


def main() -> int:
    print("=" * 78)
    print("267: chi-nu source audit on the ENLARGED (6-dim) residual")
    print("=" * 78)
    print()

    _, all_types = s22.so64_basis()
    R_res, ONE_ONE_k, R_enl = build_residuals()

    print("Residual spaces:")
    print(f"  R_res  (j=1 in ((2,1)+(1,2))_k, Cas=8)   shape={R_res.shape} rank={s62.matrix_rank(R_res)}")
    f6, f4 = fractions(R_res, all_types)
    print(f"      so(6) fraction = {f6:.4f}   so(4) fraction = {f4:.4f}")
    print(f"  (1,1)_k                (Cas=4)           shape={ONE_ONE_k.shape} rank={s62.matrix_rank(ONE_ONE_k)}")
    f6b, f4b = fractions(ONE_ONE_k, all_types)
    print(f"      so(6) fraction = {f6b:.4f}   so(4) fraction = {f4b:.4f}")
    print(f"  R'_res = R_res (+) (1,1)_k               shape={R_enl.shape} rank={s62.matrix_rank(R_enl)}")
    f6c, f4c = fractions(R_enl, all_types)
    print(f"      so(6) fraction = {f6c:.4f}   so(4) fraction = {f4c:.4f}")
    print()

    ok_dim = R_enl.shape[1] == 6
    print(f"  enlarged residual is 6-dimensional: {'YES' if ok_dim else 'NO -- ' + str(R_enl.shape)}")
    print()

    Sigma = s62.build_so10_generators_in_16()
    K_idx = s62.k_indices_so10()
    ad_comb = s62.combined_adjoint_matrices()
    g4 = s62.gamma_matrices_4()

    rng = np.random.default_rng(26700)
    trials = 30
    stats = {k: [] for k in ("psi3", "psi6", "mu12", "mu24", "J3", "J6",
                             "dB", "dB_res3", "dB_res6")}

    for _ in range(trials):
        chi = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
        nu = rng.standard_normal(16) + 1j * rng.standard_normal(16)
        psi = s62.chi_nu_psi(chi, nu, Sigma, K_idx)

        stats["psi3"].append(s62.matrix_rank(R_res.T @ psi.T))
        stats["psi6"].append(s62.matrix_rank(R_enl.T @ psi.T))

        stats["mu12"].append(s62.matrix_rank(
            s62.mu_restricted_matrix(psi, R_res, ad_comb, g4), tol=1e-7))
        stats["mu24"].append(s62.matrix_rank(
            s62.mu_restricted_matrix(psi, R_enl, ad_comb, g4), tol=1e-7))

        J = s62.adjoint_current(psi, ad_comb, g4)
        stats["J3"].append(s62.matrix_rank(R_res.T @ J.T, tol=1e-7))
        stats["J6"].append(s62.matrix_rank(R_enl.T @ J.T, tol=1e-7))

        dB = composite_dB(chi, nu, Sigma, K_idx)
        stats["dB"].append(s62.matrix_rank(dB, tol=1e-7))
        stats["dB_res3"].append(s62.matrix_rank(project_out(dB, R_res), tol=1e-7))
        stats["dB_res6"].append(s62.matrix_rank(project_out(dB, R_enl), tol=1e-7))

    def rep(key):
        v = stats[key]
        return f"min={min(v)} max={max(v)}"

    print(f"Ranks over {trials} random Gaussian (chi,nu) trials:")
    print()
    print("  BASELINE (3-dim residual, reproduces script 62):")
    print(f"    rank_C(P_res psi)                  {rep('psi3'):<18} (paper: 3)")
    print(f"    rank_R(mu_psi | T*X x R_res)       {rep('mu12'):<18} (paper: 12 = 4*3)")
    print(f"    rank_C(P_res J_mu)                 {rep('J3'):<18} (paper: 3)")
    print()
    print("  ENLARGED (6-dim residual R'_res):")
    print(f"    rank_C(P'_res psi)                 {rep('psi6'):<18} (would need 6; bound = min(6,4) = 4)")
    print(f"    rank_R(mu_psi | T*X x R'_res)      {rep('mu24'):<18} (would need 24 = 4*6)")
    print(f"    rank_C(P'_res J_mu)                {rep('J6'):<18} (would need 6; bound = 4)")
    print()
    print("  COMPOSITE variation map dB (prop:ym-composite-eom-projection):")
    print(f"    rank_C(dB)                         {rep('dB'):<18} (paper: 74, coker 10 of 84)")
    print(f"    rank_C(P_res  dB)  3-dim residual  {rep('dB_res3'):<18} (paper: 12 = dim S x R_res)")
    print(f"    rank_C(P'_res dB)  6-dim residual  {rep('dB_res6'):<18} (needs 24 = dim S x R'_res)")
    print()

    mu24_ok = all(r == 24 for r in stats["mu24"])
    psi6_full = all(r == 6 for r in stats["psi6"])
    J6_full = all(r == 6 for r in stats["J6"])
    psi6_at_bound = all(r == 4 for r in stats["psi6"])

    print("=" * 78)
    print("VERDICT")
    print("=" * 78)
    print(f"  mu_psi injective on T*X (x) R'_res (rank 24): {'YES' if mu24_ok else 'NO'}")
    print(f"  P'_res psi spans all 6 residual directions:   {'YES' if psi6_full else 'NO'}")
    print(f"  P'_res J   spans all 6 residual directions:   {'YES' if J6_full else 'NO'}")
    print()
    if mu24_ok and not psi6_full:
        print("  => SPLIT VERDICT.")
        print("     The load-bearing statement SURVIVES: mu_psi remains injective on")
        print("     the enlarged 24-dim residual connection-variation subspace, so the")
        print("     adjoint Dirac equation still sees every residual direction and the")
        print("     chi-nu reduction's thesis (connection is matter-sourced) stands.")
        print("     The pointwise SPANNING statements do NOT survive as stated: psi and")
        print("     J carry only a 4-component Dirac index, so their projections onto a")
        print("     6-dim residual have rank <= 4 < 6 for dimensional reasons.")
        if psi6_at_bound:
            print("     Observed rank is exactly 4 = the a-priori bound (generic, not degenerate).")
        print("     => prop:ym-chi-nu-residual-source must be restated: keep the mu_psi")
        print("        injectivity as the source statement; drop or rescope the")
        print("        'full residual rank' spanning clauses.")
    elif mu24_ok and psi6_full:
        print("  => The proposition extends verbatim to the 6-dim residual.")
    else:
        print("  => mu_psi is NOT injective on the enlarged residual: the chi-nu")
        print("     reduction genuinely fails to source part of the corrected gap.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
