#!/usr/bin/env python3
"""2/9 projection candidate for the rho/R3 scale gap.

Script 74 found that the old rho lever arm would close at the anomaly
R3 scale if the effective perturbative coefficient were

    c_eff = 0.225890...,

instead of c_pert=1.02.  The ratio c_eff/c_pert is

    0.221461...,

which is almost 2/9.  This script tests the candidate theorem

    post-local-anomaly non-universal gauge running
      = ordinary beta lever arm projected onto a rank-2 coupling-splitting
        subspace inside the 9D traceless fibre Plancherel shell.

Equivalently,

    log(Lambda/M_eff) = (2/9) log(Lambda/M_KK^(R3)),
    M_eff = Lambda (M_KK^(R3)/Lambda)^(2/9).

The output compares this projection endpoint with both the endpoint
required by rho matching and the Starobinsky/Plancherel endpoint from
script 77.

RESULT: PARTIAL means the arithmetic strongly selects the projection,
but the heat-kernel angular-projection theorem is not yet proved.
"""

from __future__ import annotations

from fractions import Fraction
import math


M_Z = 91.1876
RHO_EXP = 0.717
B23 = 0.610
B12 = 1.157

C_PERT = 1.02
OFFSET = 0.011
LAMBDA_EMP = 4.5e14
R3_RATIO = math.sqrt(135.0) * math.exp(-57.0 / 4.0)

FIBRE_DIM = 9
SPLITTING_RANK = 2
PROJECTION = SPLITTING_RANK / FIBRE_DIM

C_R2 = 125.0 / 4.0
F6_OVER_F5_EXACT = 0.0855
RHO_FIBRE_SQ = 5.0


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def required_projection(mkk: float) -> float:
    return (delta_required(mkk) - OFFSET) / (C_PERT * math.log(1.0 / R3_RATIO))


def endpoint_required(mkk: float) -> float:
    return LAMBDA_EMP * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def endpoint_from_projection(p: float) -> float:
    return LAMBDA_EMP * (R3_RATIO ** p)


def delta_from_projection(p: float) -> float:
    return C_PERT * p * math.log(1.0 / R3_RATIO) + OFFSET


def endpoint_starobinsky() -> float:
    return LAMBDA_EMP * math.sqrt((10.0 / C_R2) * F6_OVER_F5_EXACT / RHO_FIBRE_SQ)


def implied_f6_over_f5(endpoint: float) -> float:
    return (C_R2 / 10.0) * RHO_FIBRE_SQ * (endpoint / LAMBDA_EMP) ** 2


def fmt(x: float) -> str:
    return f"{x:.6e}"


def rational_candidates(target: float, max_num: int = 6, max_den: int = 18) -> list[tuple[Fraction, float]]:
    out: list[tuple[Fraction, float]] = []
    seen: set[Fraction] = set()
    for den in range(2, max_den + 1):
        for num in range(1, min(max_num, den - 1) + 1):
            frac = Fraction(num, den)
            if frac in seen:
                continue
            seen.add(frac)
            out.append((frac, abs(float(frac) - target)))
    return sorted(out, key=lambda item: item[1])[:8]


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{status}] {name}{suffix}")
    return condition


def main() -> int:
    mkk_closed = R3_RATIO * LAMBDA_EMP
    delta_req = delta_required(mkk_closed)
    full_log = math.log(1.0 / R3_RATIO)
    p_req = required_projection(mkk_closed)
    c_eff_req = C_PERT * p_req
    c_eff_projection = C_PERT * PROJECTION

    endpoint_req = endpoint_required(mkk_closed)
    endpoint_proj = endpoint_from_projection(PROJECTION)
    endpoint_star = endpoint_starobinsky()

    delta_proj = delta_from_projection(PROJECTION)
    f_proj = implied_f6_over_f5(endpoint_proj)

    print("=" * 78)
    print("78_rho_projection_2over9_candidate.py")
    print("=" * 78)
    print()
    print("Closed R3 scale ledger:")
    print(f"  Lambda                                     = {fmt(LAMBDA_EMP)} GeV")
    print(f"  M_KK^(R3)                                  = {fmt(mkk_closed)} GeV")
    print(f"  log(Lambda/M_KK)                           = {full_log:.12f}")
    print(f"  Delta_required                             = {delta_req:.12f}")
    print()
    print("Projection required by rho matching:")
    print(f"  p_required=(Delta_req-offset)/(c*log)      = {p_req:.12f}")
    print(f"  c_eff_required                             = {c_eff_req:.12f}")
    print(f"  d_eff if p=2/d                             = {SPLITTING_RANK / p_req:.12f}")
    print()
    print("Candidate structural projection:")
    print(f"  splitting rank                             = {SPLITTING_RANK}")
    print(f"  traceless fibre Plancherel dimension       = {FIBRE_DIM}")
    print(f"  p_structural=2/9                           = {PROJECTION:.12f}")
    print(f"  c_eff_structural                           = {c_eff_projection:.12f}")
    print(f"  Delta_projected                            = {delta_proj:.12f}")
    print(f"  Delta_projected - Delta_required           = {delta_proj - delta_req:+.12f}")
    print()
    print("Equivalent endpoint comparison:")
    print(f"  M_eff_required                             = {fmt(endpoint_req)} GeV")
    print(f"  M_eff_projection=Lambda*r^(2/9)            = {fmt(endpoint_proj)} GeV")
    print(f"  M_eff_Starobinsky=M_S/|rho|                = {fmt(endpoint_star)} GeV")
    print(f"  projection / required                      = {endpoint_proj / endpoint_req:.12f}")
    print(f"  projection / Starobinsky                   = {endpoint_proj / endpoint_star:.12f}")
    print(f"  implied f6/f5 from projection endpoint     = {f_proj:.12f}")
    print(f"  exact 9D f6/f5                             = {F6_OVER_F5_EXACT:.12f}")
    print()
    print("Small rational scan near p_required:")
    for frac, err in rational_candidates(p_req):
        print(f"  {frac.numerator:>2d}/{frac.denominator:<2d} = {float(frac):.12f}   abs error={err:.6e}")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "required projection is within 0.5 percent absolute of 2/9",
        abs(p_req - PROJECTION) < 0.005,
        f"p_req={p_req:.6f}, 2/9={PROJECTION:.6f}",
    )
    ok &= check(
        "2/d inversion recovers the 9D traceless fibre dimension",
        abs((SPLITTING_RANK / p_req) - FIBRE_DIM) < 0.05,
        f"d_eff={SPLITTING_RANK / p_req:.6f}",
    )
    ok &= check(
        "projected lever arm matches rho splitting to threshold precision",
        abs(delta_proj - delta_req) < 0.02,
        f"Delta mismatch={delta_proj - delta_req:+.6f}",
    )
    ok &= check(
        "projection endpoint is within 2 percent of required endpoint",
        abs(endpoint_proj / endpoint_req - 1.0) < 0.02,
        f"ratio={endpoint_proj / endpoint_req:.6f}",
    )
    ok &= check(
        "projection endpoint is within 2 percent of Starobinsky endpoint",
        abs(endpoint_proj / endpoint_star - 1.0) < 0.02,
        f"ratio={endpoint_proj / endpoint_star:.6f}",
    )
    ok &= check(
        "implied Plancherel moment remains close to exact f6/f5",
        abs(f_proj / F6_OVER_F5_EXACT - 1.0) < 0.04,
        f"f_proj/f_exact={f_proj / F6_OVER_F5_EXACT:.6f}",
    )

    print()
    print("Interpretation:")
    print("  The number required to repair the rho/R3 ledger is almost exactly")
    print("  2/9.  This has a natural candidate source: two independent")
    print("  non-universal coupling-splitting directions among the three")
    print("  gauge couplings, averaged over the nine traceless metric-fibre")
    print("  Plancherel directions.  It also produces the same effective")
    print("  endpoint as the Starobinsky/Plancherel route to within 2 percent.")
    print("  The theorem target is an angular heat-kernel projection statement,")
    print("  not a manual rescaling of beta functions.")
    print()

    if not ok:
        print("RESULT: FAIL - 2/9 projection candidate arithmetic failed")
        return 1

    print("RESULT: PARTIAL - 2/9 projection is a strong rho/R3 repair candidate")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
