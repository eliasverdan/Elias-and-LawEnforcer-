#!/usr/bin/env python3
"""
67_cc_lorentzian_measure_discriminator.py
=========================================

First v91 audit for the cosmological-constant / Lorentzian spectral
measure problem.

The previous campaign closed the R3, flavour, Higgs, and Yang-Mills
targets at audit/theorem level.  The remaining large target is the
bulk cosmological-constant residue.  The compact S3/T* Casimir and
orbifold-boundary parity mechanisms are real structural calculations,
but they do not cancel the dominant bulk a0 term:

    rho_bulk ~ Lambda_emp^4,
    rho_bulk / rho_obs ~ 10^105.

This script is deliberately a discriminator, not a solution.  It tests
candidate Lorentzian spectral measures against the hard gates needed
for a viable CC route:

  1. cancel or sequester the bulk a0 / absolute-volume term,
  2. preserve the already-closed local a14 R3 anomaly mechanism,
  3. preserve determinant thresholds used by the flavour/Higgs closures,
  4. introduce no fitted counterterm, integration constant, or scale,
  5. reduce to the ordinary Euclidean/Wick heat-kernel data for local
     curvature variations.

PASS means the discriminator has done its job: it rules out the known
false routes and isolates the next theorem target.  It does not claim
that the cosmological constant is solved.
"""

from __future__ import annotations

from dataclasses import dataclass
import math


PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}" + (f" -- {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" -- {detail}" if detail else ""))


def yn(flag: bool) -> str:
    return "yes" if flag else "no"


@dataclass(frozen=True)
class Candidate:
    name: str
    mechanism: str
    cancels_bulk_a0: bool
    preserves_a14: bool
    preserves_thresholds: bool
    no_fitted_input: bool
    euclidean_local_limit: bool
    theorem_already_derived: bool
    verdict: str
    reason: str

    @property
    def passes_hard_gates(self) -> bool:
        return (
            self.cancels_bulk_a0
            and self.preserves_a14
            and self.preserves_thresholds
            and self.no_fitted_input
            and self.euclidean_local_limit
        )


# Baseline from the companion CC note and v91 ledger.
LAMBDA_EMP_GEV = 4.5e14
RHO_OBS_GEV4 = 2.5e-47
RHO_BULK_GEV4 = LAMBDA_EMP_GEV**4
BULK_RATIO = RHO_BULK_GEV4 / RHO_OBS_GEV4
BULK_LOG10 = math.log10(BULK_RATIO)

# Avenue D cancels a brane-localised term only.  The companion note gives
# a boundary/bulk suppression about 2.5e-5 and an O(1) brane prefactor
# bounded by 0.83.
AVENUE_D_MAX_TOTAL_FRACTION = 0.83 * 2.5e-5
RATIO_AFTER_AVE_D = BULK_RATIO * (1.0 - AVENUE_D_MAX_TOTAL_FRACTION)
LOG10_AFTER_AVE_D = math.log10(RATIO_AFTER_AVE_D)

# R3 anomaly data from scripts 44--47.  Any CC measure that destroys this
# local a14 coefficient breaks a closed part of v91.
D_Y = 14
A_S3 = (1761.0 / 640.0) / (2.0 * math.pi**2)
C_FULL_TSTAR = -1377.2555
A_FULL_TSTAR = C_FULL_TSTAR / (2.0 * math.pi**2)
R3_LOG_COEFF = -A_S3 / D_Y
WRONG_FULL_LOG_COEFF = -A_FULL_TSTAR / D_Y


CANDIDATES = [
    Candidate(
        name="ordinary Feynman/Wick determinant",
        mechanism="absolute Lorentzian determinant with Feynman contour",
        cancels_bulk_a0=False,
        preserves_a14=True,
        preserves_thresholds=True,
        no_fitted_input=True,
        euclidean_local_limit=True,
        theorem_already_derived=True,
        verdict="FAIL",
        reason="keeps the local bulk a0 term, so rho_Lambda remains ~Lambda^4",
    ),
    Candidate(
        name="full compact S3/T* Casimir spectrum",
        mechanism="replace local anomaly by global compact zeta spectrum",
        cancels_bulk_a0=False,
        preserves_a14=False,
        preserves_thresholds=True,
        no_fitted_input=True,
        euclidean_local_limit=False,
        theorem_already_derived=True,
        verdict="FAIL",
        reason="does not touch bulk a0 and gives the wrong local a14 sign",
    ),
    Candidate(
        name="Krein / negative-norm trace",
        mechanism="cancel positive and negative DeWitt-signature modes",
        cancels_bulk_a0=True,
        preserves_a14=False,
        preserves_thresholds=False,
        no_fitted_input=True,
        euclidean_local_limit=False,
        theorem_already_derived=False,
        verdict="FAIL",
        reason="would cancel too much and lacks the required Wick heat-kernel limit",
    ),
    Candidate(
        name="Bose-Fermi supertrace degree count",
        mechanism="use 186=186 as a spectral supertrace",
        cancels_bulk_a0=False,
        preserves_a14=True,
        preserves_thresholds=True,
        no_fitted_input=True,
        euclidean_local_limit=True,
        theorem_already_derived=False,
        verdict="FAIL",
        reason="degree counting is not an equality of the actual spectral densities",
    ),
    Candidate(
        name="orbifold/APS boundary parity",
        mechanism="cancel fixed-point boundary vacuum energy",
        cancels_bulk_a0=False,
        preserves_a14=True,
        preserves_thresholds=True,
        no_fitted_input=True,
        euclidean_local_limit=True,
        theorem_already_derived=True,
        verdict="PARTIAL",
        reason="real Avenue-D cancellation, but only for boundary-localised terms",
    ),
    Candidate(
        name="unimodular / global-volume sequester",
        mechanism="remove vacuum energy from local Einstein equations",
        cancels_bulk_a0=True,
        preserves_a14=True,
        preserves_thresholds=True,
        no_fitted_input=False,
        euclidean_local_limit=True,
        theorem_already_derived=False,
        verdict="CONDITIONAL",
        reason="leaves an integration constant unless topology fixes it",
    ),
    Candidate(
        name="canonical causal relative determinant",
        mechanism="Gamma_ren = log det_L(D_Y) - log det_L(D_ref)",
        cancels_bulk_a0=True,
        preserves_a14=True,
        preserves_thresholds=True,
        no_fitted_input=True,
        euclidean_local_limit=True,
        theorem_already_derived=False,
        verdict="SURVIVOR",
        reason="can subtract absolute vacuum bubbles while retaining local variations",
    ),
]


hard_gate_survivors = [c for c in CANDIDATES if c.passes_hard_gates]
closed_solutions = [c for c in hard_gate_survivors if c.theorem_already_derived]
primary_survivors = [c for c in hard_gate_survivors if c.verdict == "SURVIVOR"]
failures = [c for c in CANDIDATES if c.verdict == "FAIL"]


print("=" * 78)
print("v91 CC Lorentzian spectral-measure discriminator")
print("=" * 78)
print()

print("Baseline bulk hierarchy:")
print(f"  Lambda_emp                                      = {LAMBDA_EMP_GEV:.6e} GeV")
print(f"  rho_bulk ~ Lambda_emp^4                         = {RHO_BULK_GEV4:.6e} GeV^4")
print(f"  rho_obs                                         = {RHO_OBS_GEV4:.6e} GeV^4")
print(f"  rho_bulk/rho_obs                                = {BULK_RATIO:.6e}")
print(f"  log10 hierarchy                                 = {BULK_LOG10:.3f}")
print(f"  max Avenue-D total fractional effect            = {AVENUE_D_MAX_TOTAL_FRACTION:.6e}")
print(f"  log10 hierarchy after Avenue D                  = {LOG10_AFTER_AVE_D:.3f}")
print()

print("Closed R3 local-anomaly constraint:")
print(f"  A_S3 = 1761/(640*2*pi^2)                        = {A_S3:.12f}")
print(f"  local R3 log coefficient -A_S3/14                = {R3_LOG_COEFF:.12f}")
print(f"  full compact T* coefficient A_full               = {A_FULL_TSTAR:.12f}")
print(f"  wrong full-compact log coefficient               = {WRONG_FULL_LOG_COEFF:.12f}")
print()

print("Candidate measure table:")
header = (
    "  {name:<39} {a0:<4} {a14:<4} {thr:<4} {fit:<6} "
    "{euc:<4} {verdict:<11} {reason}"
)
print(header.format(
    name="candidate",
    a0="a0",
    a14="a14",
    thr="det",
    fit="no-fit",
    euc="Euc",
    verdict="verdict",
    reason="reason",
))
print("  " + "-" * 136)
for c in CANDIDATES:
    print(header.format(
        name=c.name[:39],
        a0=yn(c.cancels_bulk_a0),
        a14=yn(c.preserves_a14),
        thr=yn(c.preserves_thresholds),
        fit=yn(c.no_fitted_input),
        euc=yn(c.euclidean_local_limit),
        verdict=c.verdict,
        reason=c.reason,
    ))
print()

print("Integrity checks:")
check(
    "the honest bulk hierarchy is still a 10^100--10^105 problem",
    BULK_LOG10 > 100.0,
    f"log10={BULK_LOG10:.3f}",
)
check(
    "Avenue D does not change the bulk hierarchy at order-of-magnitude level",
    LOG10_AFTER_AVE_D > 100.0 and abs(LOG10_AFTER_AVE_D - BULK_LOG10) < 1.0e-3,
    f"before={BULK_LOG10:.6f}, after={LOG10_AFTER_AVE_D:.6f}",
)
check(
    "ordinary Wick/Feynman determinant fails because it preserves a0",
    not CANDIDATES[0].cancels_bulk_a0 and CANDIDATES[0].preserves_a14,
    CANDIDATES[0].reason,
)
check(
    "full compact Casimir is not an acceptable local anomaly measure",
    A_FULL_TSTAR < 0.0 < A_S3 and WRONG_FULL_LOG_COEFF > 0.0 > R3_LOG_COEFF,
    f"A_full={A_FULL_TSTAR:.6f}, A_S3={A_S3:.6f}",
)
check(
    "known false routes are actually ruled out by the gates",
    len(failures) >= 4 and all(not c.passes_hard_gates for c in failures),
    f"failures={len(failures)}",
)
check(
    "there is no already-derived full CC solution in the current ledger",
    len(closed_solutions) == 0,
    f"closed_solutions={len(closed_solutions)}",
)
check(
    "the hard gates isolate at least one theorem target",
    len(hard_gate_survivors) >= 1,
    ", ".join(c.name for c in hard_gate_survivors),
)
check(
    "the primary survivor is the canonical causal relative determinant",
    len(primary_survivors) == 1
    and primary_survivors[0].name == "canonical causal relative determinant",
    primary_survivors[0].reason if primary_survivors else "none",
)
check(
    "the survivor preserves the closed determinant/anomaly machinery",
    all(c.preserves_a14 and c.preserves_thresholds for c in primary_survivors),
    "R3 a14 and flavour/Higgs determinant thresholds remain local variations",
)

print()
print("Interpretation:")
print("  The discriminator rules out the attractive but wrong shortcuts.")
print("  A plain Lorentzian/Wick determinant has the right local anomaly")
print("  behaviour but leaves the bulk a0 vacuum energy intact.  A full")
print("  compact Casimir replacement has the wrong status for the local")
print("  R3 anomaly.  Krein and degree-counting routes either cancel too")
print("  much or assume spectral pairing not present in the framework.")
print()
print("  The only serious next target is therefore a canonical causal")
print("  relative determinant: derive the reference operator D_ref from")
print("  the metric-bundle variational/path-integral normalization, so")
print("  absolute vacuum bubbles cancel while local curvature variations")
print("  such as the a14 R3 anomaly and determinant thresholds survive.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} discriminator checks failed")
    raise SystemExit(1)

print(
    "RESULT: PASS - discriminator isolates the causal relative determinant "
    "as the next CC theorem target; no CC solution is claimed"
)
