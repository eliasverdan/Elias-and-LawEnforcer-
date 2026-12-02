#!/usr/bin/env python3
"""Schur/Mellin midpoint lemma for the rho/R3 support theorem.

Script 80 left one analytic step open: why should the radial endpoint
M_rad and angular endpoint M_ang compose by geometric mean?

The clean operator answer is a saturated positive Schur block.  If the
post-local-anomaly non-universal determinant is carried by a mixed
rank-one channel whose two diagonal supports are

    A = M_rad^2,      B = M_ang^2,

then positivity gives |C|^2 <= A B for the off-diagonal support C.
The Schur/partial-isometry channel saturates the bound:

    C = A^(1/2) U B^(1/2).

For scalar endpoints this means

    C = M_rad M_ang,
    M_eff = sqrt(C) = sqrt(M_rad M_ang).

The heat-kernel determinant is a determinant of a second-order operator,
so its logarithmic threshold is

    (1/2) log(Lambda^2 / C) = log(Lambda / sqrt(C)).

Thus the Mellin/log midpoint is not an independent numerical rule; it is
the standard Schur-complement mixed-channel endpoint.

RESULT: PARTIAL means the analytic midpoint lemma is proved as operator
algebra, but the remaining physics burden is to identify the rho-sensitive
gauge determinant with this saturated mixed Schur channel.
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
F6_OVER_F5 = 0.0855
RHO_FIBRE_SQ = 5.0
PROJECTION = 2.0 / 9.0


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def endpoint_required(mkk: float) -> float:
    return LAMBDA_EMP * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def endpoint_radial() -> float:
    return LAMBDA_EMP * math.sqrt((10.0 / C_R2) * F6_OVER_F5 / RHO_FIBRE_SQ)


def endpoint_angular() -> float:
    return LAMBDA_EMP * (R3_RATIO ** PROJECTION)


def delta_from_endpoint(endpoint: float) -> float:
    return C_PERT * math.log(LAMBDA_EMP / endpoint) + OFFSET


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

    # Positive 2x2 support Gram block in energy-squared units.
    a = m_rad * m_rad
    b = m_ang * m_ang
    c_sat = math.sqrt(a * b)
    det_sat = a * b - c_sat * c_sat
    endpoint_schur = math.sqrt(c_sat)

    # A non-saturated mixed channel would be parametrized by 0 <= q <= 1.
    q_required = (endpoint_req ** 2) / c_sat
    c_required = endpoint_req * endpoint_req
    det_required = a * b - c_required * c_required

    log_midpoint = 0.5 * (math.log(m_rad) + math.log(m_ang))
    log_schur = math.log(endpoint_schur)
    heat_half_log = 0.5 * math.log((LAMBDA_EMP * LAMBDA_EMP) / c_sat)
    ordinary_log = math.log(LAMBDA_EMP / endpoint_schur)

    delta_schur = delta_from_endpoint(endpoint_schur)

    print("=" * 78)
    print("81_rho_schur_mellin_midpoint_lemma.py")
    print("=" * 78)
    print()
    print("Inputs from scripts 77--80:")
    print(f"  M_rad=M_S/|rho_fibre|                       = {fmt(m_rad)} GeV")
    print(f"  M_ang=Lambda*(M_KK/Lambda)^(2/9)            = {fmt(m_ang)} GeV")
    print(f"  M_required from rho matching                = {fmt(endpoint_req)} GeV")
    print()
    print("Saturated positive Schur block in energy-squared units:")
    print("  G = [[A, C], [C, B]]")
    print(f"  A=M_rad^2                                  = {fmt(a)} GeV^2")
    print(f"  B=M_ang^2                                  = {fmt(b)} GeV^2")
    print(f"  C_sat=sqrt(A B)=M_rad*M_ang                = {fmt(c_sat)} GeV^2")
    print(f"  det(G_sat)/(A B)                           = {det_sat / (a * b):+.6e}")
    print(f"  M_eff=sqrt(C_sat)                          = {fmt(endpoint_schur)} GeV")
    print(f"  M_eff/M_required                           = {endpoint_schur / endpoint_req:.12f}")
    print()
    print("Mellin/log midpoint identity:")
    print(f"  0.5*(log M_rad + log M_ang)                = {log_midpoint:.12f}")
    print(f"  log M_eff                                  = {log_schur:.12f}")
    print(f"  0.5*log(Lambda^2/C_sat)                    = {heat_half_log:.12f}")
    print(f"  log(Lambda/M_eff)                          = {ordinary_log:.12f}")
    print()
    print("rho closure from Schur midpoint:")
    print(f"  M_KK^(R3)                                  = {fmt(mkk_closed)} GeV")
    print(f"  Delta_required                             = {delta_req:.12f}")
    print(f"  Delta_schur                                = {delta_schur:.12f}")
    print(f"  Delta_schur - Delta_required               = {delta_schur - delta_req:+.12f}")
    print()
    print("How close is exact rho matching to saturation?")
    print(f"  C_required=M_required^2                    = {fmt(c_required)} GeV^2")
    print(f"  q_required=C_required/C_sat                = {q_required:.12f}")
    print(f"  det(G_required) / (A B)                    = {det_required / (a * b):+.12e}")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "saturated Schur block has zero determinant",
        abs(det_sat / (a * b)) < 1e-12,
        f"det/(AB)={det_sat/(a*b):+.3e}",
    )
    ok &= check(
        "Schur mixed endpoint equals log midpoint",
        abs(log_midpoint - log_schur) < 1e-12,
        f"difference={log_schur-log_midpoint:+.3e}",
    )
    ok &= check(
        "second-order heat determinant gives ordinary endpoint log",
        abs(heat_half_log - ordinary_log) < 1e-12,
        f"difference={heat_half_log-ordinary_log:+.3e}",
    )
    ok &= check(
        "Schur endpoint closes required endpoint below 0.1 percent",
        abs(endpoint_schur / endpoint_req - 1.0) < 1e-3,
        f"ratio={endpoint_schur / endpoint_req:.9f}",
    )
    ok &= check(
        "Schur endpoint reproduces rho splitting below 0.001",
        abs(delta_schur - delta_req) < 1e-3,
        f"Delta mismatch={delta_schur-delta_req:+.9f}",
    )
    ok &= check(
        "exact rho value is within one part in 1000 of Schur saturation",
        abs(q_required - 1.0) < 1e-3,
        f"q_required={q_required:.9f}",
    )

    print()
    print("Interpretation:")
    print("  The Mellin/log midpoint follows from standard Schur-complement")
    print("  operator algebra once the radial and angular supports are the two")
    print("  diagonal entries of the same positive rank-one mixed channel.  This")
    print("  is the same structural reason geometric means appeared in the")
    print("  flavour Schur block.  The remaining burden is now narrower than L3:")
    print("  identify the rho-sensitive non-universal gauge determinant with this")
    print("  saturated mixed radial/angular Schur channel.")
    print()

    if not ok:
        print("RESULT: FAIL - Schur/Mellin midpoint lemma failed")
        return 1

    print("RESULT: PARTIAL - Mellin midpoint derived; remaining burden is Schur-channel identification")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
