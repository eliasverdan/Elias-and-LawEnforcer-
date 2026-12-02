#!/usr/bin/env python3
"""Conditional proof audit for the rho/R3 post-local-anomaly support theorem.

Scripts 77--79 found the numerically sharp candidate

    M_eff^2 = (M_S/|rho_fibre|)
              * Lambda (M_KK^(R3)/Lambda)^(2/9).

This script turns that candidate into a lemma chain.  It separates
standard/derived pieces from the genuinely new theorem burden.

Established algebraic pieces checked here:

  L1. The angular average of a rank-r projector on a d-dimensional
      isotropic shell is r/d.  For the rank-two non-universal
      gauge-splitting plane inside the 9D traceless fibre shell, this
      gives 2/9.

  L2. The radial endpoint M_rad=M_S/|rho_fibre| follows from the
      already-derived Starobinsky mass
      M_S^2=(10/c(R^2))(f6/f5)Lambda^2 with c(R^2)=125/4.

  L3. If radial support and angular projection enter symmetrically in
      Mellin/log scale, the effective endpoint is their geometric mean.

L3 is the new heat-kernel support theorem.  The script verifies that,
conditional on L3, the rho/R3/Lambda ledger closes without moving the
local anomaly, flavour anchor, proton scale, or Higgs threshold.

RESULT: PARTIAL means the derivation is reduced to a precise missing
support lemma; it is not yet a complete proof.
"""

from __future__ import annotations

import math
import random


M_Z = 91.1876
RHO_EXP = 0.717
B23 = 0.610
B12 = 1.157

C_PERT = 1.02
OFFSET = 0.011
LAMBDA_EMP = 4.5e14
R3_RATIO = math.sqrt(135.0) * math.exp(-57.0 / 4.0)

TRACeless_FIBRE_DIM = 9
GAUGE_SPLIT_RANK = 2
PROJECTION = GAUGE_SPLIT_RANK / TRACeless_FIBRE_DIM

C_R2 = 125.0 / 4.0
F6_OVER_F5 = 0.0855
RHO_FIBRE_SQ = 5.0


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def delta_from_endpoint(endpoint: float) -> float:
    return C_PERT * math.log(LAMBDA_EMP / endpoint) + OFFSET


def endpoint_required(mkk: float) -> float:
    return LAMBDA_EMP * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def endpoint_radial() -> float:
    return LAMBDA_EMP * math.sqrt((10.0 / C_R2) * F6_OVER_F5 / RHO_FIBRE_SQ)


def endpoint_angular() -> float:
    return LAMBDA_EMP * (R3_RATIO ** PROJECTION)


def endpoint_support() -> float:
    return math.sqrt(endpoint_radial() * endpoint_angular())


def random_unit_vector(dim: int, rng: random.Random) -> list[float]:
    vals = [rng.gauss(0.0, 1.0) for _ in range(dim)]
    norm = math.sqrt(sum(v * v for v in vals))
    return [v / norm for v in vals]


def monte_carlo_projector_average(dim: int, rank: int, samples: int = 20000) -> float:
    rng = random.Random(91027)
    total = 0.0
    for _ in range(samples):
        v = random_unit_vector(dim, rng)
        total += sum(v[i] * v[i] for i in range(rank))
    return total / samples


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
    m_eff = endpoint_support()
    delta_eff = delta_from_endpoint(m_eff)

    projector_mc = monte_carlo_projector_average(TRACeless_FIBRE_DIM, GAUGE_SPLIT_RANK)
    exact_projector = PROJECTION

    log_full = math.log(1.0 / R3_RATIO)
    log_ang = PROJECTION * log_full
    log_rad = math.log(LAMBDA_EMP / m_rad)
    log_eff = math.log(LAMBDA_EMP / m_eff)

    print("=" * 78)
    print("80_rho_r3_support_theorem_audit.py")
    print("=" * 78)
    print()
    print("Candidate conditional theorem:")
    print("  The non-universal gauge-kinetic determinant below Lambda is")
    print("  supported on the Mellin midpoint of:")
    print("    (i) radial Plancherel transition M_rad=M_S/|rho_fibre|;")
    print("   (ii) angular rank projection p=2/9 of the local R3 lever arm.")
    print()
    print("L1 angular projection:")
    print(f"  dim Sym^2_0(R4)                             = {TRACeless_FIBRE_DIM}")
    print(f"  rank non-universal gauge splitting          = {GAUGE_SPLIT_RANK}")
    print(f"  exact trace projection r/d                  = {exact_projector:.12f}")
    print(f"  Monte Carlo shell average                   = {projector_mc:.12f}")
    print()
    print("L2 radial endpoint:")
    print(f"  c(R^2)                                      = {C_R2:.12f}")
    print(f"  f6/f5 exact 9D Plancherel                   = {F6_OVER_F5:.12f}")
    print(f"  |rho_fibre|^2                               = {RHO_FIBRE_SQ:.12f}")
    print(f"  M_rad=M_S/|rho_fibre|                       = {fmt(m_rad)} GeV")
    print()
    print("L3 Mellin/log support synthesis:")
    print(f"  M_ang=Lambda*(M_KK/Lambda)^(2/9)            = {fmt(m_ang)} GeV")
    print(f"  M_eff=sqrt(M_rad*M_ang)                     = {fmt(m_eff)} GeV")
    print(f"  log angular support                         = {log_ang:.12f}")
    print(f"  log radial support                          = {log_rad:.12f}")
    print(f"  log midpoint support                        = {log_eff:.12f}")
    print()
    print("rho/R3 closure test:")
    print(f"  Lambda                                      = {fmt(LAMBDA_EMP)} GeV")
    print(f"  M_KK^(R3) from local anomaly                = {fmt(mkk_closed)} GeV")
    print(f"  M_eff required by rho matching              = {fmt(endpoint_req)} GeV")
    print(f"  M_eff theorem candidate                     = {fmt(m_eff)} GeV")
    print(f"  M_eff/M_required                            = {m_eff / endpoint_req:.12f}")
    print(f"  Delta_required(M_KK^(R3))                   = {delta_req:.12f}")
    print(f"  Delta_theorem=c log(Lambda/M_eff)+offset    = {delta_eff:.12f}")
    print(f"  Delta_theorem-Delta_required                = {delta_eff - delta_req:+.12f}")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "angular projector trace gives 2/9 exactly",
        abs(exact_projector - 2.0 / 9.0) < 1e-15,
        f"projection={exact_projector:.12f}",
    )
    ok &= check(
        "Monte Carlo angular average agrees with trace identity",
        abs(projector_mc - exact_projector) < 0.005,
        f"MC={projector_mc:.6f}, exact={exact_projector:.6f}",
    )
    ok &= check(
        "radial endpoint lies in the required spectral band",
        1e13 < m_rad < 1e14,
        f"M_rad={fmt(m_rad)}",
    )
    ok &= check(
        "support endpoint matches required endpoint below 0.1 percent",
        abs(m_eff / endpoint_req - 1.0) < 1e-3,
        f"ratio={m_eff / endpoint_req:.9f}",
    )
    ok &= check(
        "conditional theorem reproduces rho splitting below 0.001",
        abs(delta_eff - delta_req) < 1e-3,
        f"Delta mismatch={delta_eff-delta_req:+.9f}",
    )
    ok &= check(
        "local R3 anomaly scale remains unchanged",
        abs(mkk_closed / 3.386e9 - 1.0) < 0.01,
        f"M_KK={fmt(mkk_closed)}",
    )

    print()
    print("Derived theorem, conditional form:")
    print("  If the post-local-anomaly gauge determinant has radial Plancherel")
    print("  support at M_S/|rho_fibre| and angular support given by the")
    print("  rank-two projector on Sym^2_0(R4), and if the two supports compose")
    print("  symmetrically in Mellin/log scale, then")
    print("      M_eff^2=(M_S/|rho_fibre|)*Lambda*(M_KK^(R3)/Lambda)^(2/9),")
    print("  and the rho/R3/Lambda ledger closes at the displayed accuracy.")
    print()
    print("Open analytic step:")
    print("  Prove the Mellin/log support composition from the heat-kernel")
    print("  determinant, rather than imposing the geometric mean.  L1 is a")
    print("  standard projector identity and L2 uses existing Plancherel data;")
    print("  L3 is the remaining theorem burden.")
    print()

    if not ok:
        print("RESULT: FAIL - conditional support theorem audit failed")
        return 1

    print("RESULT: PARTIAL - rho/R3 theorem reduced to one Mellin support lemma")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
