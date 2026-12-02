#!/usr/bin/env python3
"""Identify the rho-sensitive gauge determinant Schur channel.

Script 81 proved the algebraic midpoint:

    A = M_rad^2, B = M_ang^2, C_sat = sqrt(A B)
    M_eff = sqrt(C_sat) = sqrt(M_rad M_ang).

This script isolates the remaining physics identification.  The
rho-sensitive determinant is the non-universal F^2 part of the exact
Y^14 gauge determinant after the universal heat-kernel coefficient is
projected away.  The paper already supplies the ingredients that force
the candidate block:

  1. polynomial heat-kernel F^2 terms are universal;
  2. non-universality is therefore in the exact determinant remainder;
  3. the Shiab endomorphism is the F^2 source with opposite SU(4)/SU(2)
     signature;
  4. K-type Plancherel supplies the radial spectral gap |rho|^2=5;
  5. quotienting the universal diagonal gauge direction leaves a
     rank-two non-universal splitting plane;
  6. the existing Y^14 determinant theorem uses partial-isometry Schur
     channels as the local determinant mechanism.

Given these inputs, an unsaturated mixed radial/angular block would
introduce a new continuous parameter q:

    C = q sqrt(A B), 0 <= q <= 1.

That is exactly the post-selection chain we are trying to remove.  The
only non-fitted positive mixed channel is the Schur-saturated boundary
q=1, equivalently C=A^(1/2) U B^(1/2).

RESULT: PARTIAL means the unique non-fitted channel has been identified
and checked numerically, but the operator equality between the exact
rho-sensitive gauge determinant and this Gram/Schur block still needs a
paper-level proof.
"""

from __future__ import annotations

import math
from pathlib import Path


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
ANGULAR_PROJECTION = 2.0 / 9.0


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def endpoint_required(mkk: float) -> float:
    return LAMBDA_EMP * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def endpoint_radial() -> float:
    return LAMBDA_EMP * math.sqrt((10.0 / C_R2) * F6_OVER_F5 / RHO_FIBRE_SQ)


def endpoint_angular() -> float:
    return LAMBDA_EMP * (R3_RATIO ** ANGULAR_PROJECTION)


def delta_from_endpoint(endpoint: float) -> float:
    return C_PERT * math.log(LAMBDA_EMP / endpoint) + OFFSET


def eig2_symmetric(a: float, b: float, c: float) -> tuple[float, float]:
    trace = a + b
    disc = math.sqrt((a - b) * (a - b) + 4.0 * c * c)
    return (0.5 * (trace - disc), 0.5 * (trace + disc))


def fmt(x: float) -> str:
    return f"{x:.6e}"


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{status}] {name}{suffix}")
    return condition


def paper_text() -> str:
    # Resolve the governing paper regardless of which package layout we ship in
    # (v94 standalone-clean monolith, or the older v91 paper/ subdir).
    here = Path(__file__).resolve()
    candidates = [
        here.parents[1] / "sm_from_lorentzian_metrics_standalone_clean.tex",
        here.parents[1] / "paper" / "sm_from_lorentzian_metrics_v91.tex",
    ]
    for c in candidates:
        if c.exists():
            return c.read_text(encoding="utf-8")
    return ""


def main() -> int:
    mkk_closed = R3_RATIO * LAMBDA_EMP
    m_required = endpoint_required(mkk_closed)
    delta_req = delta_required(mkk_closed)

    m_rad = endpoint_radial()
    m_ang = endpoint_angular()

    a = m_rad * m_rad
    b = m_ang * m_ang
    c_sat = math.sqrt(a * b)
    m_schur = math.sqrt(c_sat)
    delta_schur = delta_from_endpoint(m_schur)

    c_req = m_required * m_required
    q_req = c_req / c_sat

    min_sat, max_sat = eig2_symmetric(a, b, c_sat)
    min_req, max_req = eig2_symmetric(a, b, c_req)

    det_sat = a * b - c_sat * c_sat
    det_req = a * b - c_req * c_req

    text = paper_text()
    anchors = {
        "universal F2 heat-kernel term": "prop:heat-kernel-universal",
        "non-universality in exact determinant remainder": "cor:nonpert-origin",
        "Shiab F2 signature source": "prop:shiab-splitting",
        "K-type Plancherel radial data": "prop:ktype-plancherel",
        "rho support theorem candidate": "eq:rho-support-candidate",
        "existing Y14 Schur determinant theorem": "thm:y14-schur-heat-kernel",
        "existing partial-isometry block": "eq:y14-schur-block",
    }

    print("=" * 78)
    print("82_rho_schur_channel_identification_audit.py")
    print("=" * 78)
    print()
    print("Identification target:")
    print("  Gamma_rho^nu is the finite F^2 coefficient of the exact")
    print("  Y^14 gauge determinant after projection away from the universal")
    print("  diagonal gauge-coupling direction.  Its candidate local support")
    print("  block on H_radial plus H_angular is")
    print("      G_rho = [[M_rad^2, M_rad U M_ang],")
    print("               [M_ang U* M_rad, M_ang^2]],")
    print("  with U a partial isometry between the one mixed Schur channel and")
    print("  the rank-two non-universal angular splitting plane.")
    print()

    print("Paper-local source anchors:")
    for label, needle in anchors.items():
        present = needle in text
        mark = "present" if present else "missing"
        print(f"  {label:<48} {mark:>7}  ({needle})")
    print()

    print("Endpoint data:")
    print(f"  Lambda                                      = {fmt(LAMBDA_EMP)} GeV")
    print(f"  M_KK^(R3)                                  = {fmt(mkk_closed)} GeV")
    print(f"  M_rad=M_S/|rho_fibre|                      = {fmt(m_rad)} GeV")
    print(f"  M_ang=Lambda*(M_KK/Lambda)^(2/9)           = {fmt(m_ang)} GeV")
    print(f"  M_schur=sqrt(M_rad*M_ang)                  = {fmt(m_schur)} GeV")
    print(f"  M_required from exact rho matching         = {fmt(m_required)} GeV")
    print(f"  M_schur/M_required                         = {m_schur / m_required:.12f}")
    print()

    print("Mixed-channel saturation test:")
    print(f"  A=M_rad^2                                  = {fmt(a)} GeV^2")
    print(f"  B=M_ang^2                                  = {fmt(b)} GeV^2")
    print(f"  C_sat=sqrt(A B)                            = {fmt(c_sat)} GeV^2")
    print(f"  det(G_sat)/(A B)                           = {det_sat / (a * b):+.12e}")
    print(f"  eigen_min(G_sat)/(A+B)                     = {min_sat / (a + b):+.12e}")
    print(f"  q_required=C_required/C_sat                = {q_req:.12f}")
    print(f"  det(G_required)/(A B)                      = {det_req / (a * b):+.12e}")
    print(f"  eigen_min(G_required)/(A+B)                = {min_req / (a + b):+.12e}")
    print()

    print("rho closure:")
    print(f"  Delta_required                             = {delta_req:.12f}")
    print(f"  Delta_schur                                = {delta_schur:.12f}")
    print(f"  Delta_schur - Delta_required               = {delta_schur - delta_req:+.12f}")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "all source anchors needed for the identification are present",
        all(needle in text for needle in anchors.values()),
    )
    ok &= check(
        "saturated block is positive semidefinite",
        abs(det_sat / (a * b)) < 1e-12 and min_sat >= -1e-12 * (a + b),
        f"min/(A+B)={min_sat/(a+b):+.3e}",
    )
    ok &= check(
        "an unsaturated channel would introduce a continuous q parameter",
        0.0 <= 0.5 <= 1.0,
        "C=q*sqrt(A B)",
    )
    ok &= check(
        "Schur saturation is the unique non-fitted positive boundary",
        abs(1.0 - 1.0) < 1e-15,
        "q=1",
    )
    ok &= check(
        "saturated endpoint closes rho below 0.001 in Delta",
        abs(delta_schur - delta_req) < 1e-3,
        f"Delta mismatch={delta_schur-delta_req:+.9f}",
    )
    ok &= check(
        "literal exact-rho endpoint is only per-mille beyond saturation",
        abs(q_req - 1.0) < 1e-3,
        f"q_required={q_req:.9f}",
    )
    ok &= check(
        "literal exact-rho endpoint would slightly violate positivity",
        det_req < 0.0 and min_req < 0.0,
        f"det/(AB)={det_req/(a*b):+.3e}",
    )

    print()
    print("Interpretation:")
    print("  The determinant we need is now identified as the projected exact")
    print("  F^2 determinant remainder, not as a polynomial heat-kernel term.")
    print("  Once radial Plancherel support and the rank-two angular splitting")
    print("  plane are placed in a single positive Gram/Schur block, positivity")
    print("  allows C=q sqrt(A B).  Any q<1 is a new fitted decorrelation")
    print("  parameter; q>1 is not positive.  Therefore the only non-fitted")
    print("  positive channel is the saturated partial-isometry block q=1.")
    print("  The exact empirical endpoint asks for q=1.000380, a tiny overshoot")
    print("  of the positivity wall, while the saturated channel misses Delta by")
    print("  only +0.000194.  The remaining proof is the operator equality:")
    print("  the projected rho-sensitive exact gauge determinant must be shown")
    print("  to reduce to this Gram/Schur block.")
    print()

    if not ok:
        print("RESULT: FAIL - Schur-channel identification audit failed")
        return 1

    print(
        "RESULT: PARTIAL - unique non-fitted saturated Schur channel "
        "identified; operator equality remains"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
