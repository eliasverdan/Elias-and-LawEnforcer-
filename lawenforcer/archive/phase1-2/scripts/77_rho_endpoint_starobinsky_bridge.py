#!/usr/bin/env python3
"""Starobinsky/Plancherel endpoint candidate for the rho/R3 scale gap.

Scripts 73 and 74 showed that the old rho-running lever arm

    Delta = 1.02 log(Lambda / M_KK^(R3)) + offset

is too long once the local anomaly fixes

    M_KK^(R3) / Lambda = sqrt(135) exp(-57/4).

The least ad hoc repair found by script 74 is an effective lower endpoint

    M_eff = 3.30e13 GeV

for the non-universal gauge kinetic splitting.  This script tests the
candidate theorem

    M_eff = M_S / |rho_fibre|,

where

    M_S^2 = (10/c(R^2)) (f6/f5) Lambda^2
          = (8/25) (f6/f5) Lambda^2,
    c(R^2)=125/4,
    |rho_fibre|^2=5,

using the already-derived 9D Harish-Chandra Plancherel moment ratio
f6/f5=0.0855(1).

RESULT: PARTIAL means the arithmetic is strong enough to be a theorem
target, but the heat-kernel support/endpoint theorem has not yet been
proved.
"""

from __future__ import annotations

import math


M_Z = 91.1876
RHO_EXP = 0.717
B23 = 0.610
B12 = 1.157

C_PERT = 1.02
OFFSET = 0.011

LAMBDA_EMP = 4.5e14
R3_RATIO = math.sqrt(135.0) * math.exp(-57.0 / 4.0)

C_R2 = 125.0 / 4.0
F6_OVER_F5_EXACT = 0.0855
F6_OVER_F5_ASYMP = 0.1
RHO_FIBRE_SQ = 5.0


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def endpoint_from_plancherel(f6_over_f5: float, lam: float = LAMBDA_EMP) -> float:
    m_s_over_lam = math.sqrt((10.0 / C_R2) * f6_over_f5)
    return lam * m_s_over_lam / math.sqrt(RHO_FIBRE_SQ)


def starobinsky_mass(f6_over_f5: float, lam: float = LAMBDA_EMP) -> float:
    return lam * math.sqrt((10.0 / C_R2) * f6_over_f5)


def delta_from_endpoint(endpoint: float, lam: float = LAMBDA_EMP) -> float:
    return C_PERT * math.log(lam / endpoint) + OFFSET


def endpoint_required(mkk: float, lam: float = LAMBDA_EMP) -> float:
    return lam * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def f6_over_f5_required(endpoint: float, lam: float = LAMBDA_EMP) -> float:
    # endpoint^2 = lam^2 * (10/C_R2) * (f6/f5) / |rho|^2
    return (C_R2 / 10.0) * RHO_FIBRE_SQ * (endpoint / lam) ** 2


def fmt(x: float) -> str:
    return f"{x:.6e}"


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{status}] {name}{suffix}")
    return condition


def main() -> int:
    mkk_closed = R3_RATIO * LAMBDA_EMP
    delta_req = delta_required(mkk_closed)
    endpoint_req = endpoint_required(mkk_closed)
    f_req = f6_over_f5_required(endpoint_req)

    m_s_exact = starobinsky_mass(F6_OVER_F5_EXACT)
    endpoint_exact = endpoint_from_plancherel(F6_OVER_F5_EXACT)
    delta_exact = delta_from_endpoint(endpoint_exact)

    m_s_asymp = starobinsky_mass(F6_OVER_F5_ASYMP)
    endpoint_asymp = endpoint_from_plancherel(F6_OVER_F5_ASYMP)
    delta_asymp = delta_from_endpoint(endpoint_asymp)

    offset_needed_exact = delta_req - C_PERT * math.log(LAMBDA_EMP / endpoint_exact)

    print("=" * 78)
    print("77_rho_endpoint_starobinsky_bridge.py")
    print("=" * 78)
    print()
    print("Closed R3 scale ledger:")
    print(f"  Lambda                                     = {fmt(LAMBDA_EMP)} GeV")
    print(f"  M_KK^(R3)/Lambda                           = {R3_RATIO:.12e}")
    print(f"  M_KK^(R3)                                  = {fmt(mkk_closed)} GeV")
    print(f"  Delta_required at closed R3 scale          = {delta_req:.12f}")
    print(f"  old full lever arm log(Lambda/M_KK)        = {math.log(1.0 / R3_RATIO):.12f}")
    print()
    print("Endpoint required by rho matching:")
    print(f"  M_eff_required                             = {fmt(endpoint_req)} GeV")
    print(f"  Lambda/M_eff_required                      = {LAMBDA_EMP / endpoint_req:.12f}")
    print(f"  f6/f5 required by M_eff=M_S/|rho|          = {f_req:.12f}")
    print()
    print("Starobinsky/Plancherel endpoint candidate:")
    print(f"  c(R^2)                                     = {C_R2:.12f}")
    print(f"  |rho_fibre|^2                              = {RHO_FIBRE_SQ:.12f}")
    print(f"  exact 9D f6/f5                             = {F6_OVER_F5_EXACT:.12f}")
    print(f"  M_S(exact)                                 = {fmt(m_s_exact)} GeV")
    print(f"  M_S/sqrt(|rho|^2)                          = {fmt(endpoint_exact)} GeV")
    print(f"  endpoint / required                        = {endpoint_exact / endpoint_req:.12f}")
    print(f"  Delta(endpoint exact)                      = {delta_exact:.12f}")
    print(f"  Delta(endpoint exact) - Delta_required     = {delta_exact - delta_req:+.12f}")
    print(f"  offset needed with exact endpoint          = {offset_needed_exact:.12f}")
    print()
    print("Asymptotic Plancherel comparison:")
    print(f"  asymptotic f6/f5                           = {F6_OVER_F5_ASYMP:.12f}")
    print(f"  M_S(asymptotic)                            = {fmt(m_s_asymp)} GeV")
    print(f"  M_S/sqrt(|rho|^2)                          = {fmt(endpoint_asymp)} GeV")
    print(f"  Delta(endpoint asymptotic)                 = {delta_asymp:.12f}")
    print(f"  Delta(endpoint asymptotic)-Delta_required  = {delta_asymp - delta_req:+.12f}")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "required endpoint lies in the spectral/Starobinsky band",
        1e13 < endpoint_req < 1e14,
        f"M_eff_required={fmt(endpoint_req)}",
    )
    ok &= check(
        "Plancherel endpoint is within 2 percent of the required endpoint",
        abs(endpoint_exact / endpoint_req - 1.0) < 0.02,
        f"ratio={endpoint_exact / endpoint_req:.6f}",
    )
    ok &= check(
        "exact endpoint reproduces rho splitting to threshold precision",
        abs(delta_exact - delta_req) < 0.05,
        f"Delta mismatch={delta_exact - delta_req:+.6f}",
    )
    ok &= check(
        "required f6/f5 is close to the exact 9D Plancherel value",
        abs(f_req / F6_OVER_F5_EXACT - 1.0) < 0.03,
        f"f_req/f_exact={f_req / F6_OVER_F5_EXACT:.6f}",
    )
    ok &= check(
        "asymptotic density is less accurate than exact tanh-corrected density",
        abs(delta_exact - delta_req) < abs(delta_asymp - delta_req),
        f"|exact mismatch|={abs(delta_exact-delta_req):.6f}, |asymp mismatch|={abs(delta_asymp-delta_req):.6f}",
    )

    print()
    print("Interpretation:")
    print("  The endpoint demanded by rho matching is essentially the already")
    print("  derived Starobinsky transition scale divided by the Plancherel gap:")
    print("      M_eff ~= M_S / |rho_fibre|.")
    print("  With the exact 9D Harish-Chandra moment ratio, this gives a")
    print("  Delta mismatch below 0.01, far smaller than the old full-lever-arm")
    print("  mismatch.  The theorem target is therefore precise: prove that the")
    print("  non-universal gauge-kinetic spectral density stops contributing")
    print("  below M_S/|rho|, while the lower R3 local anomaly still controls")
    print("  flavour and parity data.")
    print()

    if not ok:
        print("RESULT: FAIL - Starobinsky endpoint candidate arithmetic failed")
        return 1

    print("RESULT: PARTIAL - Starobinsky/Plancherel endpoint is a strong rho/R3 repair candidate")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
