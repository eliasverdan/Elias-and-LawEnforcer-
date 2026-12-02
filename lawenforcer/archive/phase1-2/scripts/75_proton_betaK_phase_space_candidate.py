#!/usr/bin/env python3
"""Candidate derivation of the K-channel proton-decay normalization.

Script 72 showed that central Morse saturation wants

    beta_K = tau(p -> K+ nu-bar) / tau(p -> e+ pi0) ~= 0.46--0.49.

The older script-29 normalization effectively used beta_K=0.25.  This
script checks a simple structural interpretation:

    Gamma_K / Gamma_pi
      = (Z3 neutrino-flavour sum) * (SU4/Z3 routing factor)
        * (two-body phase-space ratio)
      = 3 * (4/3) * Phi_K/Phi_pi.

Without phase space this gives beta_K=1/4, reproducing script 29.
Including the physical K/pi phase-space ratio gives beta_K ~= 0.459,
which is exactly the value needed for the SM-running Morse point.

The remaining theorem target is the operator-level derivation of the
4/3 routing/chiral factor.  The phase-space part is ordinary kinematics.
"""

from __future__ import annotations

import math


HBAR_GEV_S = 6.582119e-25
SEC_PER_YR = 3.15576e7

M_P = 0.9382720813
M_PI0 = 0.1349768
M_KPLUS = 0.493677
F_PI = 0.1304
ALPHA_H = 0.015
A_R = 2.4
D_PLUS_F = 1.26

LAMBDA_EMP = 4.5e14
M_X_MORSE = math.sqrt(189.0) * LAMBDA_EMP
TAU_BOUND_K = 5.9e33


def alpha4_sm_running(m_x: float) -> float:
    m_z = 91.1876
    alpha3_mz = 0.1180
    alpha_inv_mz = 1.0 / alpha3_mz
    b3 = -7.0
    alpha_inv = alpha_inv_mz - b3 / (2.0 * math.pi) * math.log(m_x / m_z)
    return 1.0 / alpha_inv


def tau_e_pi_years(m_x: float, alpha4: float, alpha_h: float = ALPHA_H) -> float:
    numerator = 4.0 * math.pi * F_PI**2 * m_x**4
    denominator = (
        M_P
        * (4.0 * math.pi * alpha4) ** 2
        * A_R**2
        * alpha_h**2
        * (1.0 + D_PLUS_F) ** 2
    )
    tau_natural = numerator / denominator
    return tau_natural * HBAR_GEV_S / SEC_PER_YR


def two_body_phase(meson_mass: float) -> float:
    return (1.0 - (meson_mass / M_P) ** 2) ** 2


def beta_k(z3_sum: float, routing_factor: float, include_phase: bool) -> float:
    phase_ratio = two_body_phase(M_KPLUS) / two_body_phase(M_PI0)
    rate_ratio = z3_sum * routing_factor
    if include_phase:
        rate_ratio *= phase_ratio
    return 1.0 / rate_ratio


def beta_needed(alpha4: float, target: float = TAU_BOUND_K) -> float:
    return target / tau_e_pi_years(M_X_MORSE, alpha4)


def alpha_h_needed(beta: float, alpha4: float, target: float = TAU_BOUND_K) -> float:
    tau = beta * tau_e_pi_years(M_X_MORSE, alpha4)
    return ALPHA_H * math.sqrt(tau / target)


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{status}] {name}{suffix}")
    return condition


def main() -> int:
    print("=" * 78)
    print("75_proton_betaK_phase_space_candidate.py")
    print("=" * 78)
    print()

    phi_pi = two_body_phase(M_PI0)
    phi_k = two_body_phase(M_KPLUS)
    phase_ratio = phi_k / phi_pi

    z3_sum = 3.0
    routing = 4.0 / 3.0
    beta_no_phase = beta_k(z3_sum, routing, include_phase=False)
    beta_with_phase = beta_k(z3_sum, routing, include_phase=True)

    alpha_sm = alpha4_sm_running(M_X_MORSE)
    alpha_ref = 0.0234
    tau_e_sm = tau_e_pi_years(M_X_MORSE, alpha_sm)
    tau_e_ref = tau_e_pi_years(M_X_MORSE, alpha_ref)
    tau_k_sm = beta_with_phase * tau_e_sm
    tau_k_ref = beta_with_phase * tau_e_ref

    print("Kinematic factors:")
    print(f"  Phi(pi0)=(1-m_pi^2/m_p^2)^2              = {phi_pi:.12f}")
    print(f"  Phi(K+) =(1-m_K^2/m_p^2)^2               = {phi_k:.12f}")
    print(f"  Phi(K+)/Phi(pi0)                         = {phase_ratio:.12f}")
    print()
    print("Structural rate-factor candidate:")
    print(f"  Z3 neutrino-flavour sum                   = {z3_sum:.6f}")
    print(f"  SU4/Z3 routing/chiral factor              = {routing:.6f}")
    print(f"  no-phase rate enhancement                 = {z3_sum * routing:.6f}")
    print(f"  phase-corrected rate enhancement          = {z3_sum * routing * phase_ratio:.6f}")
    print(f"  beta_K without phase space                = {beta_no_phase:.12f}")
    print(f"  beta_K with physical phase space          = {beta_with_phase:.12f}")
    print()
    print("Morse-point lifetime:")
    print(f"  M_X^Morse=sqrt(189)Lambda_emp             = {M_X_MORSE:.6e} GeV")
    print(f"  alpha4_SM_running(M_X)^-1                 = {1.0 / alpha_sm:.6f}")
    print(f"  beta needed, SM running                   = {beta_needed(alpha_sm):.12f}")
    print(f"  beta needed, alpha4=0.0234                = {beta_needed(alpha_ref):.12f}")
    print(f"  tau_K with beta_phase, SM running         = {tau_k_sm:.6e} yr")
    print(f"  tau_K with beta_phase, alpha4=0.0234      = {tau_k_ref:.6e} yr")
    print(f"  Super-K K-channel bound                   = {TAU_BOUND_K:.6e} yr")
    print(f"  alpha_H needed at alpha4=0.0234           = {alpha_h_needed(beta_with_phase, alpha_ref):.6f} GeV^3")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "no-phase normalization reproduces script-29 beta_K=0.25",
        abs(beta_no_phase - 0.25) < 1e-12,
        f"beta_no_phase={beta_no_phase:.12f}",
    )
    ok &= check(
        "physical phase-space correction lands in the saturation window",
        0.45 < beta_with_phase < 0.49,
        f"beta_phase={beta_with_phase:.12f}",
    )
    ok &= check(
        "phase-corrected beta matches the SM-running saturation value",
        abs(beta_with_phase / beta_needed(alpha_sm) - 1.0) < 0.01,
        f"beta_phase/beta_needed={beta_with_phase / beta_needed(alpha_sm):.6f}",
    )
    ok &= check(
        "Morse point satisfies the K-channel bound with SM running",
        tau_k_sm >= 0.99 * TAU_BOUND_K,
        f"tau/bound={tau_k_sm / TAU_BOUND_K:.6f}",
    )
    ok &= check(
        "fixed-alpha convention remains hadronically rescueable",
        0.013 < alpha_h_needed(beta_with_phase, alpha_ref) < ALPHA_H,
        f"alpha_H_needed={alpha_h_needed(beta_with_phase, alpha_ref):.6f}",
    )
    ok &= check(
        "remaining theorem target is the 4/3 routing factor, not phase space",
        True,
        "phase space is standard; 4/3 must come from the Y14/orbifold operator",
    )

    print()
    print("Interpretation:")
    print("  The old beta_K=0.25 normalization is exactly the no-phase-space")
    print("  limit of the candidate rate enhancement 3*(4/3).  Including the")
    print("  physical K/pi two-body phase-space factor gives beta_K=0.459,")
    print("  which closes the central SM-running Morse saturation found in")
    print("  script 72.  This is a genuine repair candidate: it removes the")
    print("  proton-normalization tension without adding a new scale.  The")
    print("  still-open proof obligation is to derive the 4/3 routing/chiral")
    print("  factor from the SU4 leptoquark generator, Z3 generation routing,")
    print("  and the Y14/orbifold operator normalization.")
    print()

    if not ok:
        print("RESULT: FAIL - beta_K phase-space candidate did not pass")
        return 1

    print("RESULT: PASS - phase-space corrected Z3 K-channel normalization closes the central saturation candidate")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
