#!/usr/bin/env python3
"""
69_cc_post_subtraction_finite_remainder.py
==========================================

Audit the finite cosmological-constant remainder after script 68.

Script 68 derives the relative determinant reference

    D_ref[g](y) = i Gamma^A e_A^M(y) partial_M

and cancels the absolute zero-point a0 term while preserving local
a14/determinant threshold variations.  This script asks what is left:

  * local curvature terms,
  * compact/topological and boundary terms,
  * Lorentzian state-dependent contributions.

The goal is not to fit today's dark energy.  The goal is to separate
terms that are genuine sqrt(|g|)-only vacuum energies from terms that
are curvature functionals, state choices, or finite compact potentials.

PASS means the post-subtraction finite remainder is classified and the
next target is sharpened.  It does not claim the observed cosmological
constant is predicted.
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


def log10_ratio(value: float, reference: float) -> float:
    if value <= 0.0:
        return float("-inf")
    return math.log10(value / reference)


def sci(value: float) -> str:
    if value == 0.0:
        return "0"
    return f"{value:.3e}"


@dataclass(frozen=True)
class RemainderTerm:
    name: str
    rho_abs_gev4: float | None
    structure: str
    sqrtg_only: bool
    requires_cosmo_state_input: bool
    verdict: str
    reason: str

    def log_ratio(self) -> float | None:
        if self.rho_abs_gev4 is None:
            return None
        return log10_ratio(abs(self.rho_abs_gev4), RHO_OBS_GEV4)

    def predicts_observed_cc(self) -> bool:
        if self.rho_abs_gev4 is None:
            return False
        return (
            self.sqrtg_only
            and not self.requires_cosmo_state_input
            and abs(self.log_ratio() or 0.0) < 1.0
            and self.verdict == "PREDICTIVE"
        )


# ---------------------------------------------------------------------------
# Shared v91 constants.
# ---------------------------------------------------------------------------

RHO_OBS_GEV4 = 2.5e-47
LAMBDA_EMP_GEV = 4.5e14
MKK_R3_GEV = 3.386e9
H0_GEV = 1.44e-42
MPL_REDUCED_GEV = 2.435e18

D_Y = 14
A_S3 = (1761.0 / 640.0) / (2.0 * math.pi**2)
A_FULL_ABS = abs(-1377.2555 / (2.0 * math.pi**2))

# Script 68 effective local determinant ledger.
DELTA_A0_REL = 0.0
A14_R3 = -A_S3 / D_Y
DELTA_S_Y14 = 1.126
DELTA_LAMBDA_HIGGS = (31.0 / 36.0) * math.log(189.0) / (16.0 * math.pi**2)

# Compact finite potentials.
RHO_POLY_CASIMIR = A_S3 * MKK_R3_GEV**4
RHO_FULL_CASIMIR = A_FULL_ABS * MKK_R3_GEV**4
RHO_R3_MIN_ABS = (A_S3 / (4.0 * D_Y)) * MKK_R3_GEV**4

# Large-scale topology/state terms.
RHO_MKK2_H02 = A_S3 * MKK_R3_GEV**2 * H0_GEV**2
RHO_H04 = H0_GEV**4
RHO_TRACE_ANOMALY = H0_GEV**4 / (16.0 * math.pi**2)
RHO_EH_ON_COSM = 3.0 * MPL_REDUCED_GEV**2 * H0_GEV**2

# Boundary parity from the v82 Avenue-D note: leading brane-localised
# effect is at most this fraction of the pre-subtraction bulk term.
AVENUE_D_FRACTION = 0.83 * 2.5e-5
RHO_AVE_D_PRE_SUB_UPPER = AVENUE_D_FRACTION * LAMBDA_EMP_GEV**4


TERMS = [
    RemainderTerm(
        name="local polynomial a2/a4 curvature",
        rho_abs_gev4=None,
        structure="sqrt(g) times R, R^2, Ric^2, gauge curvature",
        sqrtg_only=False,
        requires_cosmo_state_input=False,
        verdict="NOT_CC",
        reason="renormalizes EH/curvature terms; no pure volume term after a0",
    ),
    RemainderTerm(
        name="S3/T* polynomial compact Casimir",
        rho_abs_gev4=RHO_POLY_CASIMIR,
        structure="finite compact vacuum potential A_S3 M_KK^4",
        sqrtg_only=True,
        requires_cosmo_state_input=False,
        verdict="HUGE",
        reason="finite but about 10^84 above observation",
    ),
    RemainderTerm(
        name="S3/T* full compact zeta Casimir",
        rho_abs_gev4=RHO_FULL_CASIMIR,
        structure="finite global compact spectrum",
        sqrtg_only=True,
        requires_cosmo_state_input=False,
        verdict="HUGE_WRONG_SIGN_AMBIG",
        reason="finite but about 10^87 above observation and regulator-sign ambiguous",
    ),
    RemainderTerm(
        name="R3 anomaly potential value at minimum",
        rho_abs_gev4=RHO_R3_MIN_ABS,
        structure="additive value of modulus-stabilizing determinant potential",
        sqrtg_only=True,
        requires_cosmo_state_input=False,
        verdict="HUGE_OFFSET",
        reason="derivatives close R3, but the vacuum value is still an additive CC",
    ),
    RemainderTerm(
        name="orbifold/boundary parity leading term",
        rho_abs_gev4=0.0,
        structure="brane-localised a0 fixed-point contribution",
        sqrtg_only=True,
        requires_cosmo_state_input=False,
        verdict="CANCELLED_PARTIAL",
        reason="Avenue D cancels the leading boundary piece; it never touched bulk",
    ),
    RemainderTerm(
        name="Avenue-D pre-subtraction upper scale",
        rho_abs_gev4=RHO_AVE_D_PRE_SUB_UPPER,
        structure="upper bound on uncancelled boundary-sized contribution",
        sqrtg_only=True,
        requires_cosmo_state_input=False,
        verdict="NOT_POST_SUB_PREDICTION",
        reason="documents why boundary parity was partial, not a finite dark-energy prediction",
    ),
    RemainderTerm(
        name="matter Lichnerowicz M_KK^2 H0^2",
        rho_abs_gev4=RHO_MKK2_H02,
        structure="large-scale topology cross term",
        sqrtg_only=False,
        requires_cosmo_state_input=True,
        verdict="TOO_SMALL_STATE_DEP",
        reason="uses H0 input and is about 18-19 orders below observation",
    ),
    RemainderTerm(
        name="light-field topology/state H0^4",
        rho_abs_gev4=RHO_H04,
        structure="Casimir/trace-anomaly scale of cosmological state",
        sqrtg_only=False,
        requires_cosmo_state_input=True,
        verdict="TOO_SMALL_STATE_DEP",
        reason="H0^4 is about 121 orders below observation",
    ),
    RemainderTerm(
        name="one-loop de Sitter trace anomaly",
        rho_abs_gev4=RHO_TRACE_ANOMALY,
        structure="curvature-squared anomaly on cosmological background",
        sqrtg_only=False,
        requires_cosmo_state_input=True,
        verdict="TOO_SMALL_STATE_DEP",
        reason="same H0^4 scaling with loop suppression",
    ),
    RemainderTerm(
        name="Einstein-Hilbert on cosmological background",
        rho_abs_gev4=RHO_EH_ON_COSM,
        structure="M_Pl^2 H0^2 value of the kinetic curvature term",
        sqrtg_only=False,
        requires_cosmo_state_input=True,
        verdict="CIRCULAR_NOT_CC",
        reason="near rho_obs only because H0 is inserted; it is the Friedmann identity",
    ),
    RemainderTerm(
        name="Hadamard state stress tensor",
        rho_abs_gev4=None,
        structure="state-dependent conserved <T_mn>_ren",
        sqrtg_only=False,
        requires_cosmo_state_input=True,
        verdict="EXTERNAL_STATE_INPUT",
        reason="can be chosen by the Lorentzian state but is not fixed by Y14 geometry",
    ),
]


predictive_terms = [term for term in TERMS if term.predicts_observed_cc()]
huge_terms = [term for term in TERMS if term.log_ratio() is not None and (term.log_ratio() or 0) > 80]
too_small_terms = [term for term in TERMS if term.log_ratio() is not None and (term.log_ratio() or 0) < -15]
circular_terms = [term for term in TERMS if term.verdict == "CIRCULAR_NOT_CC"]


print("=" * 78)
print("v91 CC post-subtraction finite-remainder audit")
print("=" * 78)
print()

print("Relative determinant baseline:")
print(f"  Delta a0 after D_ref subtraction              = {DELTA_A0_REL:.1f}")
print(f"  local R3 a14 coefficient preserved            = {A14_R3:.12f}")
print(f"  Y14 Schur Delta S preserved                   = {DELTA_S_Y14:.12f}")
print(f"  Higgs Delta lambda preserved                  = {DELTA_LAMBDA_HIGGS:.12f}")
print()

print("Scales:")
print(f"  rho_obs                                       = {RHO_OBS_GEV4:.6e} GeV^4")
print(f"  M_KK(R3)                                      = {MKK_R3_GEV:.6e} GeV")
print(f"  H0                                            = {H0_GEV:.6e} GeV")
print(f"  reduced M_Pl                                  = {MPL_REDUCED_GEV:.6e} GeV")
print()

print("Finite remainder ledger:")
header = "  {name:<44} {rho:<12} {log:<9} {kind:<7} {state:<5} {verdict:<20} {reason}"
print(header.format(
    name="term",
    rho="|rho| GeV4",
    log="log10/obs",
    kind="sqrtg",
    state="state",
    verdict="verdict",
    reason="reason",
))
print("  " + "-" * 154)
for term in TERMS:
    log_value = term.log_ratio()
    log_text = "n/a" if log_value is None else f"{log_value:.2f}"
    rho_text = "n/a" if term.rho_abs_gev4 is None else sci(abs(term.rho_abs_gev4))
    print(header.format(
        name=term.name[:44],
        rho=rho_text,
        log=log_text,
        kind="yes" if term.sqrtg_only else "no",
        state="yes" if term.requires_cosmo_state_input else "no",
        verdict=term.verdict,
        reason=term.reason,
    ))
print()

print("Integrity checks:")
check(
    "relative determinant has removed the only local sqrt(g)-only a0 term",
    abs(DELTA_A0_REL) < 1e-14,
    f"Delta a0={DELTA_A0_REL:.3e}",
)
check(
    "local curvature terms are not pure cosmological-constant terms",
    all(not term.sqrtg_only for term in TERMS if term.name.startswith("local polynomial")),
    "a2/a4 carry R, R^2, Ric^2, or curvature insertions",
)
check(
    "compact finite Casimir remainders are far too large if kept as vacuum energy",
    all((term.log_ratio() or 0.0) > 80.0 for term in huge_terms[:3])
    and len(huge_terms) >= 3,
    ", ".join(f"{term.name}: {term.log_ratio():.1f}" for term in huge_terms[:3]),
)
check(
    "large-scale topology and trace-anomaly terms are far too small",
    any(term.name == "light-field topology/state H0^4" and (term.log_ratio() or 0.0) < -100.0 for term in TERMS)
    and any(term.name == "matter Lichnerowicz M_KK^2 H0^2" and (term.log_ratio() or 0.0) < -15.0 for term in TERMS),
    (
        f"MKK^2H0^2 log={log10_ratio(RHO_MKK2_H02, RHO_OBS_GEV4):.1f}, "
        f"H0^4 log={log10_ratio(RHO_H04, RHO_OBS_GEV4):.1f}"
    ),
)
check(
    "the M_Pl^2 H0^2 near-match is circular and not a CC term",
    len(circular_terms) == 1
    and 0.0 < (circular_terms[0].log_ratio() or 0.0) < 1.0
    and not circular_terms[0].sqrtg_only
    and circular_terms[0].requires_cosmo_state_input,
    f"log10 ratio={circular_terms[0].log_ratio():.3f}",
)
check(
    "no post-subtraction finite term predicts rho_obs from Y14 geometry",
    len(predictive_terms) == 0,
    f"predictive_terms={len(predictive_terms)}",
)
check(
    "the remaining open problem is finite vacuum normalization/state selection",
    any(term.verdict == "HUGE_OFFSET" for term in TERMS)
    and any(term.verdict == "EXTERNAL_STATE_INPUT" for term in TERMS),
    "compact additive offset plus Lorentzian state remain",
)

print()
print("Interpretation:")
print("  After the relative determinant, the absolute bulk a0 zero-point")
print("  term is gone.  The local polynomial curvature terms that remain")
print("  are not sqrt(|g|)-only CC terms.  The finite compact determinant")
print("  values are genuine additive vacuum-potential offsets, but their")
print("  natural scale is M_KK^4, so they are 10^82--10^87 above rho_obs")
print("  if kept as physical vacuum energy.")
print()
print("  Conversely, large-scale topology, trace-anomaly, and Hadamard-state")
print("  terms at the H0 scale are either far too small or use H0 as an")
print("  external cosmological input.  The familiar M_Pl^2 H0^2 scale is")
print("  close to rho_obs only because it is the Einstein-Hilbert/Friedmann")
print("  identity evaluated on the observed universe; it is not a derived")
print("  sqrt(|g|)-only vacuum term.")
print()
print("  The next target is therefore not another compact Casimir estimate.")
print("  It is a finite-normalization/state-selection theorem: either show")
print("  that the relative determinant is normalized at the stabilized Y14")
print("  vacuum so compact additive constants are unphysical, or derive a")
print("  Lorentzian state principle that fixes a finite residual without")
print("  inserting H0 or rho_obs by hand.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} finite-remainder checks failed")
    raise SystemExit(1)

print(
    "RESULT: PASS - post-subtraction finite remainder classified; "
    "no finite term yet predicts observed dark energy"
)
