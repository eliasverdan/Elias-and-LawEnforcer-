#!/usr/bin/env python3
"""Resolution scan for the v91 rho/R3/Lambda scale ledger.

Script 73 showed that the displayed rho-matching lever arm and the
local-anomaly R3 closure are inconsistent when naively combined.  This
script tries the obvious non-fitted repair classes:

* convention changes in the R3 anomaly formula;
* replacing the total dimension 14 by nearby geometric dimensions;
* using the Witten gap sqrt(189) instead of the anomaly gap sqrt(135);
* omitting the stationary +1/4 term;
* absorbing the mismatch into the perturbative coefficient, additive
  threshold, or an effective lower end of the gauge-running interval.

PASS/PARTIAL semantics:

* PASS checks verify arithmetic and identify what would be required.
* RESULT: PARTIAL means no currently justified convention-only repair
  closes the ledger; a new theorem is needed.
"""

from __future__ import annotations

from dataclasses import dataclass
import math


M_Z = 91.1876
M_PL = 1.2209e19

RHO_EXP = 0.717
B23 = 0.610
B12 = 1.157

C_PERT = 1.02
OFFSET = 0.011

LAMBDA_EMP = 4.5e14
MKK_FLAVOUR = 3.752e9

SQRT_135 = math.sqrt(135.0)
SQRT_189 = math.sqrt(189.0)


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def delta_spectral(lam_over_mkk: float, c_pert: float = C_PERT, offset: float = OFFSET) -> float:
    return c_pert * math.log(lam_over_mkk) + offset


def lambda_on_rho_curve(mkk: float, c_pert: float = C_PERT, offset: float = OFFSET) -> float:
    return mkk * math.exp((delta_required(mkk) - offset) / c_pert)


def common_solution_lambda(ratio_mkk_over_lambda: float, c_pert: float = C_PERT, offset: float = OFFSET) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    ds = delta_spectral(1.0 / ratio_mkk_over_lambda, c_pert, offset)
    return (M_Z / ratio_mkk_over_lambda) * math.exp(ds / coeff)


def required_effective_c(mkk: float, lam: float, offset: float = OFFSET) -> float:
    return (delta_required(mkk) - offset) / math.log(lam / mkk)


def required_offset(mkk: float, lam: float, c_pert: float = C_PERT) -> float:
    return delta_required(mkk) - c_pert * math.log(lam / mkk)


def required_effective_endpoint(mkk_for_delta: float, lam: float, c_pert: float = C_PERT, offset: float = OFFSET) -> float:
    """Lower endpoint M_eff making c log(lam/M_eff)+offset match Delta_required(mkk)."""
    return lam * math.exp(-(delta_required(mkk_for_delta) - offset) / c_pert)


def required_dimension_for_ratio(ratio_mkk_over_lambda: float, prefactor: float = SQRT_135, quarter: float = 0.25) -> float:
    # prefactor * exp[-(d + quarter)] = ratio
    return math.log(prefactor / ratio_mkk_over_lambda) - quarter


def fmt(x: float) -> str:
    return f"{x:.6e}"


@dataclass(frozen=True)
class R3Variant:
    name: str
    prefactor: float
    dimension: float
    quarter: float = 0.25

    @property
    def ratio(self) -> float:
        return self.prefactor * math.exp(-(self.dimension + self.quarter))


def classify_variant(v: R3Variant) -> tuple[str, float, float, float, float]:
    mkk = v.ratio * LAMBDA_EMP
    d_req = delta_required(mkk)
    d_spec = delta_spectral(1.0 / v.ratio)
    mismatch = d_spec - d_req
    flavour_factor = mkk / MKK_FLAVOUR
    common_lam = common_solution_lambda(v.ratio)
    convention_ok = (
        1.0 / 3.0 < flavour_factor < 3.0
        and abs(mismatch) < 0.5
        and common_lam < M_PL
    )
    label = "candidate" if convention_ok else "no"
    return label, mkk, d_req, d_spec, common_lam


def main() -> int:
    baseline = R3Variant("baseline d=14, sqrt135, +1/4", SQRT_135, 14.0, 0.25)
    mkk_closed = baseline.ratio * LAMBDA_EMP
    lam_rho_at_closed = lambda_on_rho_curve(mkk_closed)

    print("=" * 78)
    print("74_rho_r3_resolution_scan.py")
    print("=" * 78)
    print()
    print("Baseline conflict from script 73:")
    print(f"  R3 closure ratio M_KK/Lambda                 = {baseline.ratio:.12e}")
    print(f"  M_KK at Lambda=4.5e14                        = {fmt(mkk_closed)} GeV")
    print(f"  Delta_required(M_KK_closed)                  = {delta_required(mkk_closed):.12f}")
    print(f"  Delta_spectral(old lever arm)                = {delta_spectral(1/baseline.ratio):.12f}")
    print(f"  Lambda on rho curve at M_KK_closed           = {fmt(lam_rho_at_closed)} GeV")
    print()

    variants = [
        baseline,
        R3Variant("omit stationary +1/4", SQRT_135, 14.0, 0.0),
        R3Variant("Witten gap sqrt189", SQRT_189, 14.0, 0.25),
        R3Variant("unit prefactor", 1.0, 14.0, 0.25),
        R3Variant("inverse sqrt135 prefactor", 1.0 / SQRT_135, 14.0, 0.25),
        R3Variant("fibre dimension d=9", SQRT_135, 9.0, 0.25),
        R3Variant("metric fibre dimension d=10", SQRT_135, 10.0, 0.25),
        R3Variant("base dimension d=4", SQRT_135, 4.0, 0.25),
        R3Variant("total minus base d=10 no +1/4", SQRT_135, 10.0, 0.0),
        R3Variant("nearby d=13", SQRT_135, 13.0, 0.25),
        R3Variant("nearby d=15", SQRT_135, 15.0, 0.25),
    ]

    print("Convention-variant scan at fixed Lambda=4.5e14:")
    print(
        "  variant                              M_KK          flav.fac  "
        "Delta_req  Delta_spec mismatch  Lambda_common/M_Pl verdict"
    )
    found_convention_candidate = False
    for v in variants:
        label, mkk, d_req, d_spec, common_lam = classify_variant(v)
        found_convention_candidate |= label == "candidate"
        print(
            f"  {v.name:35s}"
            f" {mkk:11.3e}"
            f" {mkk / MKK_FLAVOUR:9.3e}"
            f" {d_req:10.3f}"
            f" {d_spec:11.3f}"
            f" {d_spec - d_req:9.3f}"
            f" {common_lam / M_PL:18.3e}"
            f" {label}"
        )

    req_c = required_effective_c(mkk_closed, LAMBDA_EMP)
    req_offset = required_offset(mkk_closed, LAMBDA_EMP)
    req_endpoint = required_effective_endpoint(mkk_closed, LAMBDA_EMP)
    req_dim_closed = required_dimension_for_ratio(lambda_on_rho_curve(mkk_closed) / LAMBDA_EMP)
    req_dim_flavour = required_dimension_for_ratio(MKK_FLAVOUR / LAMBDA_EMP)

    print()
    print("What a repair would have to supply at the closed R3 scale:")
    print(f"  required perturbative coefficient c_eff      = {req_c:.12f}")
    print(f"  displayed c_pert                             = {C_PERT:.12f}")
    print(f"  c_eff / c_pert                               = {req_c / C_PERT:.3f}")
    print(f"  required additive offset with c=1.02         = {req_offset:.12f}")
    print(f"  displayed small offset                       = {OFFSET:.12f}")
    print(f"  required effective lower endpoint M_eff      = {fmt(req_endpoint)} GeV")
    print(f"  Lambda / M_eff                               = {LAMBDA_EMP / req_endpoint:.3f}")
    print()
    print("Equivalent anomaly-dimension diagnostics:")
    print(f"  dimension needed for rho curve at M_KK_closed = {req_dim_closed:.3f}")
    print(f"  dimension needed for flavour anchor           = {req_dim_flavour:.3f}")
    print(f"  v91 local-anomaly dimension                   = 14.000")
    print()

    known_scales = [
        ("R3 flavour/closed", mkk_closed),
        ("required M_eff", req_endpoint),
        ("Starobinsky observed mass", 5.3e13),
        ("Starobinsky geometric mass", 7.1e13),
        ("Lambda cutoff", LAMBDA_EMP),
        ("R1 anomaly scale sqrt135 Lambda", SQRT_135 * LAMBDA_EMP),
        ("Morse Witten gap sqrt189 Lambda", SQRT_189 * LAMBDA_EMP),
    ]
    print("Known-scale comparison for the required effective endpoint:")
    for name, scale in known_scales:
        print(f"  {name:34s} {scale:11.3e} GeV   ratio to M_eff = {scale / req_endpoint:10.3e}")
    print()

    checks = [
        (
            "baseline reproduces flavour-scale R3 closure",
            abs(mkk_closed / 3.386e9 - 1.0) < 0.01,
            f"M_KK={fmt(mkk_closed)}",
        ),
        (
            "no convention-only variant closes both flavour and rho",
            not found_convention_candidate,
            "scan found no candidate satisfying flavour, mismatch, and sub-Planck gates",
        ),
        (
            "additive threshold repair would need an O(10) negative offset",
            req_offset < -5.0,
            f"offset={req_offset:.3f}",
        ),
        (
            "coefficient repair would need an order-one suppression of the old beta lever arm",
            req_c / C_PERT < 0.30,
            f"c_eff/c={req_c / C_PERT:.3f}",
        ),
        (
            "effective-endpoint repair points to an intermediate scale, not R3",
            1e13 < req_endpoint < 1e14,
            f"M_eff={fmt(req_endpoint)}",
        ),
        (
            "rho-compatible anomaly dimension is not the total Y14 dimension",
            abs(req_dim_closed - 14.0) > 1.0,
            f"d_needed={req_dim_closed:.3f}",
        ),
        (
            "flavour-compatible anomaly dimension remains near 14",
            abs(req_dim_flavour - 14.0) < 0.25,
            f"d_needed={req_dim_flavour:.3f}",
        ),
    ]

    print("Integrity checks:")
    for label, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {label} -- {detail}")

    print()
    print("Interpretation:")
    print("  The R3 anomaly formula is good at reproducing the flavour anchor:")
    print("  the dimension needed for the flavour scale is close to 14.  The")
    print("  problem is that the old rho lever arm then runs over too many")
    print("  decades.  Simple convention changes do not fix this.  A viable")
    print("  repair would need one of three new theorem-level ingredients:")
    print("    (A) a post-local-anomaly beta/leverage coefficient c_eff ~= 0.226;")
    print("    (B) a large negative threshold offset, about -9.37, currently")
    print("        far outside the instanton/Shiab inventory; or")
    print("    (C) an effective gauge-running endpoint M_eff ~= 3.3e13 GeV,")
    print("        which is near inflationary/spectral scales but is not")
    print("        currently identified with the Pati-Salam breaking scale.")
    print("  Until one of these is derived, the combined rho/R3/Lambda ledger")
    print("  should be downgraded rather than presented as closed.")
    print()
    print("RESULT: PARTIAL - no non-fitted convention repair closes rho + R3")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
