#!/usr/bin/env python3
"""Synthesis of the two strongest rho/R3 repair candidates.

Scripts 77 and 78 identify two independent near-closures:

  A. radial/spectral endpoint:
       M_rad = M_S / |rho_fibre|;

  B. angular/rank projection endpoint:
       M_ang = Lambda (M_KK^(R3)/Lambda)^(2/9).

Individually these miss the required rho endpoint by about one percent,
with opposite signs.  This script tests the log-symmetric synthesis

       M_eff^2 = M_rad * M_ang,

equivalently

       log(Lambda/M_eff)
       = 1/2 [ log(Lambda/M_rad) + log(Lambda/M_ang) ].

The candidate theorem would say that the post-local-anomaly
non-universal gauge splitting is controlled by both:

  * radial support of the spectral density at M_S/|rho|;
  * angular projection of the gauge-splitting tensor onto a rank-2
    subspace inside the 9D traceless fibre shell.

RESULT: PARTIAL means the synthesis closes numerically, but the
log-symmetric heat-kernel support theorem has not yet been proved.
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
RHO_FIBRE_SQ = 5.0
PROJECTION = 2.0 / 9.0


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def endpoint_required(mkk: float) -> float:
    return LAMBDA_EMP * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def delta_from_endpoint(endpoint: float) -> float:
    return C_PERT * math.log(LAMBDA_EMP / endpoint) + OFFSET


def endpoint_radial() -> float:
    return LAMBDA_EMP * math.sqrt((10.0 / C_R2) * F6_OVER_F5_EXACT / RHO_FIBRE_SQ)


def endpoint_angular() -> float:
    return LAMBDA_EMP * (R3_RATIO ** PROJECTION)


def implied_f6_over_f5(endpoint: float) -> float:
    return (C_R2 / 10.0) * RHO_FIBRE_SQ * (endpoint / LAMBDA_EMP) ** 2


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

    m_rad = endpoint_radial()
    m_ang = endpoint_angular()
    m_geo = math.sqrt(m_rad * m_ang)
    m_arith = 0.5 * (m_rad + m_ang)

    delta_rad = delta_from_endpoint(m_rad)
    delta_ang = delta_from_endpoint(m_ang)
    delta_geo = delta_from_endpoint(m_geo)
    delta_arith = delta_from_endpoint(m_arith)

    f_geo = implied_f6_over_f5(m_geo)

    print("=" * 78)
    print("79_rho_endpoint_projection_synthesis.py")
    print("=" * 78)
    print()
    print("Closed R3 scale ledger:")
    print(f"  Lambda                                     = {fmt(LAMBDA_EMP)} GeV")
    print(f"  M_KK^(R3)                                  = {fmt(mkk_closed)} GeV")
    print(f"  Delta_required                             = {delta_req:.12f}")
    print(f"  M_eff_required                             = {fmt(endpoint_req)} GeV")
    print()
    print("Independent endpoint candidates:")
    print(f"  radial M_rad=M_S/|rho|                     = {fmt(m_rad)} GeV")
    print(f"  angular M_ang=Lambda*r^(2/9)               = {fmt(m_ang)} GeV")
    print(f"  Delta_radial                               = {delta_rad:.12f}")
    print(f"  Delta_angular                              = {delta_ang:.12f}")
    print(f"  radial mismatch                            = {delta_rad - delta_req:+.12f}")
    print(f"  angular mismatch                           = {delta_ang - delta_req:+.12f}")
    print()
    print("Log-symmetric synthesis:")
    print(f"  M_geo=sqrt(M_rad*M_ang)                    = {fmt(m_geo)} GeV")
    print(f"  M_arithmetic=(M_rad+M_ang)/2               = {fmt(m_arith)} GeV")
    print(f"  M_geo / M_eff_required                     = {m_geo / endpoint_req:.12f}")
    print(f"  M_arithmetic / M_eff_required              = {m_arith / endpoint_req:.12f}")
    print(f"  Delta_geo                                  = {delta_geo:.12f}")
    print(f"  Delta_geo - Delta_required                 = {delta_geo - delta_req:+.12f}")
    print(f"  Delta_arithmetic - Delta_required          = {delta_arith - delta_req:+.12f}")
    print(f"  implied f6/f5 for M_geo                    = {f_geo:.12f}")
    print(f"  exact 9D f6/f5                             = {F6_OVER_F5_EXACT:.12f}")
    print()
    print("Equivalent theorem statement:")
    print("  log(Lambda/M_eff) = 1/2 * [")
    print("      (2/9) log(Lambda/M_KK^(R3))")
    print("      + log(Lambda |rho_fibre| / M_S)")
    print("  ]")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "required endpoint is bracketed by angular and radial endpoints",
        m_ang < endpoint_req < m_rad,
        f"M_ang={fmt(m_ang)}, M_req={fmt(endpoint_req)}, M_rad={fmt(m_rad)}",
    )
    ok &= check(
        "radial and angular mismatches have opposite signs",
        (delta_rad - delta_req) * (delta_ang - delta_req) < 0.0,
        f"rad={delta_rad-delta_req:+.6f}, ang={delta_ang-delta_req:+.6f}",
    )
    ok &= check(
        "geometric mean endpoint closes the required endpoint below 0.1 percent",
        abs(m_geo / endpoint_req - 1.0) < 1e-3,
        f"ratio={m_geo / endpoint_req:.9f}",
    )
    ok &= check(
        "geometric mean reproduces Delta below 0.001",
        abs(delta_geo - delta_req) < 1e-3,
        f"Delta mismatch={delta_geo-delta_req:+.9f}",
    )
    ok &= check(
        "synthesis keeps f6/f5 within the exact Plancherel neighbourhood",
        abs(f_geo / F6_OVER_F5_EXACT - 1.0) < 0.03,
        f"f_geo/f_exact={f_geo / F6_OVER_F5_EXACT:.6f}",
    )

    print()
    print("Interpretation:")
    print("  The two structurally motivated repairs do not merely land in the")
    print("  same decade: they bracket the endpoint required by rho matching,")
    print("  and their geometric mean closes the rho/R3 ledger at the 2e-4")
    print("  level in the endpoint and below 2e-4 in Delta.  This is the best")
    print("  current theorem target.  Its burden is also clear: derive a")
    print("  log-symmetric heat-kernel support rule combining radial Plancherel")
    print("  cutoff with angular rank projection.  Without that proof, this")
    print("  remains a sharp conjecture, not a closure.")
    print()

    if not ok:
        print("RESULT: FAIL - endpoint/projection synthesis arithmetic failed")
        return 1

    print("RESULT: PARTIAL - endpoint/projection synthesis nearly closes rho + R3")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
