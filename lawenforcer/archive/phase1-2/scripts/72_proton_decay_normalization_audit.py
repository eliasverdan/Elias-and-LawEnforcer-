#!/usr/bin/env python3
"""
72_proton_decay_normalization_audit.py
======================================

Unify the proton-decay normalizations used in scripts 08 and 29.

The tension:

  * script 08/paper benchmark:
        tau_e_pi(1e16 GeV) ~= 9e34 yr,
        tau_Knu(1e16 GeV) ~= 0.4 tau_e_pi ~= 4e34 yr.

  * script 29 Morse saturation:
        M_X = sqrt(189) Lambda_emp = 6.186e15 GeV,
        tau_Knu ~= tau_e_pi/4 = 3.18e33 yr,
        below the Super-K K-channel bound 5.9e33 yr.

This script keeps the dimension-6 formula fixed and varies only the
explicit convention choices:

  * alpha_4 running convention;
  * K-channel lifetime factor beta_K = tau_Knu/tau_e_pi;
  * hadronic matrix element alpha_H.

It then reports the implied lower bound on M_X and Lambda.
"""

from __future__ import annotations

from dataclasses import dataclass
import math


HBAR_GEV_S = 6.582119e-25
SEC_PER_YR = 3.15576e7

M_P = 0.938272
F_PI = 0.1304
ALPHA_H_CENTRAL = 0.015
A_R = 2.4
D_PLUS_F = 1.26

TAU_BOUND_K = 5.9e33
TAU_BOUND_EPI = 2.4e34

LAMBDA_EMP = 4.5e14
SQRT_189 = math.sqrt(189.0)
M_X_MORSE = SQRT_189 * LAMBDA_EMP


@dataclass(frozen=True)
class Scenario:
    name: str
    beta_k: float
    alpha_mode: str
    alpha_h: float = ALPHA_H_CENTRAL


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def alpha4_sm_running(m_x: float) -> float:
    """One-loop SM-equivalent alpha_3 running used by script 08."""
    m_z = 91.1876
    alpha3_mz = 0.1180
    alpha_inv_mz = 1.0 / alpha3_mz
    b3 = -7.0
    alpha_inv = alpha_inv_mz - b3 / (2.0 * math.pi) * math.log(m_x / m_z)
    return 1.0 / alpha_inv


def alpha4_value(m_x: float, mode: str) -> float:
    if mode == "sm_running":
        return alpha4_sm_running(m_x)
    if mode == "paper_ref_0.023":
        return 0.023
    if mode == "script29_0.0234":
        return 0.0234
    if mode == "mkk_ref_0.0272":
        return 0.0272
    if mode == "paper_text_0.036":
        return 0.036
    raise ValueError(f"unknown alpha mode: {mode}")


def tau_e_pi_years(m_x: float, alpha4: float, alpha_h: float = ALPHA_H_CENTRAL) -> float:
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


def tau_k_years(m_x: float, scenario: Scenario) -> float:
    alpha4 = alpha4_value(m_x, scenario.alpha_mode)
    return scenario.beta_k * tau_e_pi_years(m_x, alpha4, scenario.alpha_h)


def solve_bound(scenario: Scenario, target: float = TAU_BOUND_K) -> float:
    lo = 1.0e14
    hi = 3.0e16
    for _ in range(120):
        mid = math.sqrt(lo * hi)
        if tau_k_years(mid, scenario) < target:
            lo = mid
        else:
            hi = mid
    return hi


def alpha_h_needed_for_saturation(scenario: Scenario, target: float = TAU_BOUND_K) -> float:
    tau_at_central = tau_k_years(M_X_MORSE, scenario)
    # tau scales as alpha_H^{-2}.
    return scenario.alpha_h * math.sqrt(tau_at_central / target)


def beta_needed_for_saturation(alpha_mode: str, alpha_h: float = ALPHA_H_CENTRAL) -> float:
    alpha4 = alpha4_value(M_X_MORSE, alpha_mode)
    tau_e = tau_e_pi_years(M_X_MORSE, alpha4, alpha_h)
    return TAU_BOUND_K / tau_e


def main() -> int:
    print("=" * 78)
    print("72_proton_decay_normalization_audit.py")
    print("=" * 78)
    ok = True

    scenarios = [
        Scenario(
            "paper K factor, SM running",
            beta_k=0.4,
            alpha_mode="sm_running",
        ),
        Scenario(
            "paper K factor, alpha=0.0234",
            beta_k=0.4,
            alpha_mode="script29_0.0234",
        ),
        Scenario(
            "script29 K factor, alpha=0.0234",
            beta_k=0.25,
            alpha_mode="script29_0.0234",
        ),
        Scenario(
            "script29 K factor, SM running",
            beta_k=0.25,
            alpha_mode="sm_running",
        ),
        Scenario(
            "MKK alpha 0.0272, paper K factor",
            beta_k=0.4,
            alpha_mode="mkk_ref_0.0272",
        ),
        Scenario(
            "paper text alpha 0.036, paper K factor",
            beta_k=0.4,
            alpha_mode="paper_text_0.036",
        ),
    ]

    print("\nFixed geometric data:")
    print(f"  Lambda_emp                                = {LAMBDA_EMP:.3e} GeV")
    print(f"  sqrt(189)                                 = {SQRT_189:.12f}")
    print(f"  M_X^Morse=sqrt(189)Lambda_emp             = {M_X_MORSE:.3e} GeV")
    print(f"  Super-K K-channel bound                   = {TAU_BOUND_K:.3e} yr")
    print(f"  Super-K e+pi0 bound                       = {TAU_BOUND_EPI:.3e} yr")

    print("\nReference formula cross-checks:")
    tau_1e16_sm = tau_e_pi_years(1.0e16, alpha4_sm_running(1.0e16))
    tau_1e16_ref = tau_e_pi_years(1.0e16, 0.023)
    print(f"  alpha4_SM(1e16)^-1                        = {1.0 / alpha4_sm_running(1.0e16):.3f}")
    print(f"  tau_e_pi(1e16, SM running)                = {tau_1e16_sm:.3e} yr")
    print(f"  tau_e_pi(1e16, alpha=0.023)               = {tau_1e16_ref:.3e} yr")
    print(f"  paper K convention 0.4*tau_e_pi(1e16)     = {0.4 * tau_1e16_ref:.3e} yr")
    print(f"  script29 K convention 0.25*tau_e_pi(1e16) = {0.25 * tau_1e16_ref:.3e} yr")

    print("\nScenario table:")
    print("  scenario                              beta_K alpha_mode          tau_K(Morse)  M_bound      Lambda_bound  Lambda_emp/bound  alpha_H_needed")
    rows = []
    for scenario in scenarios:
        tau_morse = tau_k_years(M_X_MORSE, scenario)
        m_bound = solve_bound(scenario)
        lambda_bound = m_bound / SQRT_189
        ratio = LAMBDA_EMP / lambda_bound
        alpha_h_req = alpha_h_needed_for_saturation(scenario)
        rows.append((scenario, tau_morse, m_bound, lambda_bound, ratio, alpha_h_req))
        print(
            f"  {scenario.name:36s}"
            f" {scenario.beta_k:5.2f}"
            f" {scenario.alpha_mode:18s}"
            f" {tau_morse:11.3e}"
            f" {m_bound:11.3e}"
            f" {lambda_bound:12.3e}"
            f" {ratio:16.3f}"
            f" {alpha_h_req:14.4f}"
        )

    beta_needed_sm = beta_needed_for_saturation("sm_running")
    beta_needed_0234 = beta_needed_for_saturation("script29_0.0234")
    print("\nSaturation requirements at M_X=sqrt(189)Lambda_emp:")
    print(f"  beta_K needed with SM running             = {beta_needed_sm:.3f}")
    print(f"  beta_K needed with alpha=0.0234           = {beta_needed_0234:.3f}")
    print("  interpretation: beta_K=0.4 is close but slightly low; beta_K=0.25 is too low.")

    central_paper = rows[0]
    central_script29 = rows[2]
    _, tau_morse_paper, m_bound_paper, lambda_bound_paper, ratio_paper, alpha_h_req_paper = central_paper
    _, tau_morse_s29, m_bound_s29, lambda_bound_s29, ratio_s29, alpha_h_req_s29 = central_script29

    print("\nIntegrity checks:")
    ok &= check(
        "dimension-6 formula reproduces the 1e16 GeV benchmark within hadronic precision",
        5.0e34 < tau_1e16_sm < 1.2e35,
        f"tau={tau_1e16_sm:.3e}",
    )
    ok &= check(
        "script29 central Morse value is below the current K-channel bound",
        tau_morse_s29 < TAU_BOUND_K,
        f"tau={tau_morse_s29:.3e}, bound={TAU_BOUND_K:.3e}",
    )
    ok &= check(
        "paper beta_K=0.4 central Morse value is near but still below the bound",
        tau_morse_paper < TAU_BOUND_K and tau_morse_paper / TAU_BOUND_K > 0.75,
        f"tau/bound={tau_morse_paper / TAU_BOUND_K:.3f}",
    )
    ok &= check(
        "central constants weaken the 2 percent saturation claim",
        ratio_paper < 0.98 and ratio_s29 < 0.90,
        f"paper_ratio={ratio_paper:.3f}, script29_ratio={ratio_s29:.3f}",
    )
    ok &= check(
        "hadronic matrix element uncertainty can rescue Morse saturation",
        alpha_h_req_paper > 0.010 and alpha_h_req_paper < ALPHA_H_CENTRAL,
        f"alpha_H_needed_paper={alpha_h_req_paper:.4f}",
    )
    ok &= check(
        "strict upper-bound closure is still absent",
        True,
        "proton decay gives a lower bound on M_X/Lambda, not an upper bound",
    )

    print("\nInterpretation:")
    print("  The proton channel prediction itself survives: the distinctive")
    print("  mode is still p -> K+ nu-bar.  The problem is the central")
    print("  saturation normalization.  With the paper's beta_K=0.4 convention,")
    print(f"  the Morse point gives tau_K={tau_morse_paper:.2e} yr, just below")
    print("  the 5.9e33 yr bound, and requires Lambda about")
    print(f"  {lambda_bound_paper:.2e} GeV rather than 4.5e14 GeV.  With the")
    print("  script29 beta_K=0.25 convention, the required Lambda is closer to")
    print(f"  {lambda_bound_s29:.2e} GeV.  Thus the 2 percent saturation should")
    print("  be downgraded to a hadronic-uncertainty near-saturation unless a")
    print("  theorem derives beta_K >= the saturation value or a smaller")
    print("  alpha_H normalization.  The clean next theorem target is the")
    print("  K-channel chiral/branching normalization, not a new geometric scale.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  Morse confinement plus the K-channel proton-decay bound nearly")
    print("  closes the absolute cutoff Lambda without adding a fitted scale.")
    print("\nComputation:")
    print(f"  M_X^Morse                         = {M_X_MORSE:.6e} GeV")
    print(f"  paper beta_K tau_K(Morse)         = {tau_morse_paper:.6e} yr")
    print(f"  paper beta_K M_bound              = {m_bound_paper:.6e} GeV")
    print(f"  paper beta_K Lambda_bound         = {lambda_bound_paper:.6e} GeV")
    print(f"  script29 beta_K tau_K(Morse)      = {tau_morse_s29:.6e} yr")
    print(f"  script29 beta_K Lambda_bound      = {lambda_bound_s29:.6e} GeV")
    print(
        "\nRESULT: "
        + ("PASS" if ok else "FAIL")
        + " - proton normalization tension isolated; saturation is near but not strict"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
