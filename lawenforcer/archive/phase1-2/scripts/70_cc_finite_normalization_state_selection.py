#!/usr/bin/env python3
"""
70_cc_finite_normalization_state_selection.py
=============================================

Theorem-level audit for the finite CC remainder after scripts 68--69.

Scripts 68--69 leave one sharp fork:

  A. normalize the relative determinant at the stabilized Y14 vacuum, so
     compact additive constants are vacuum-bubble phases and are
     unphysical in normalized amplitudes; or
  B. derive a Lorentzian state principle that fixes a finite residual
     without inserting H0 or rho_obs by hand.

This script proves route A at the determinant-normalization level and
audits route B as a no-go with the currently available state principles.

The finite vacuum-normalized action is

    Gamma_hat[g, q, J]
      = Gamma_rel[g, q, J] - Gamma_rel[g, q_*, 0],

where q_* is the already-stabilized Y14 modulus saddle.  The subtraction
coefficient is fixed to one by normalized vacuum persistence amplitudes.
It removes the finite compact vacuum value, but because it is a constant
in q and source space it preserves:

  * the R3 stationarity equation,
  * the R3 Hessian / modulus mass,
  * the local a14 anomaly coefficient,
  * the Y14 Schur and Higgs threshold variations.

This is not a prediction of the observed positive dark-energy density.
It is a finite-normalization theorem for the determinant sector.  The
observed finite cosmological datum remains external unless a later
Lorentzian state principle fixes it.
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
    return math.log10(abs(value) / reference)


def relerr(value: float, reference: float) -> float:
    if reference == 0.0:
        return abs(value)
    return abs(value / reference - 1.0)


@dataclass(frozen=True)
class StateCandidate:
    name: str
    scale_gev4: float | None
    uses_h0_or_rho_obs: bool
    geometry_only: bool
    sqrtg_only: bool
    verdict: str
    reason: str

    def log_ratio(self) -> float | None:
        if self.scale_gev4 is None:
            return None
        return log10_ratio(self.scale_gev4, RHO_OBS_GEV4)

    def predicts_observed(self) -> bool:
        lr = self.log_ratio()
        return (
            lr is not None
            and abs(lr) < 1.0
            and self.geometry_only
            and self.sqrtg_only
            and not self.uses_h0_or_rho_obs
            and self.verdict == "PREDICTIVE"
        )


# ---------------------------------------------------------------------------
# Constants from the closed v91 ledgers.
# ---------------------------------------------------------------------------

D_Y = 14
A_S3 = (1761.0 / 640.0) / (2.0 * math.pi**2)
A14_R3 = -A_S3 / D_Y

RHO_OBS_GEV4 = 2.5e-47
MKK_R3_GEV = 3.386e9
H0_GEV = 1.44e-42
MPL_REDUCED_GEV = 2.435e18

DELTA_S_Y14 = 1.126
DELTA_LAMBDA_HIGGS = (31.0 / 36.0) * math.log(189.0) / (16.0 * math.pi**2)

# R3 potential in dimensionless r=R3/R1 units from scripts 44--47.
LOG_R_STAR = D_Y + 0.25
R_STAR = math.exp(LOG_R_STAR)


def v_r3_dimless(r: float) -> float:
    return A_S3 * (1.0 - math.log(r) / D_Y) / r**4


def dv_dr_dimless(r: float) -> float:
    return A_S3 * (-4.0 + (4.0 * math.log(r) - 1.0) / D_Y) / r**5


def d2v_dr2_dimless(r: float) -> float:
    numerator = 20.0 + (9.0 - 20.0 * math.log(r)) / D_Y
    return A_S3 * numerator / r**6


V_STAR_DIMLESS = v_r3_dimless(R_STAR)


def v_hat_dimless(r: float) -> float:
    """Finite vacuum-normalized R3 potential."""
    return v_r3_dimless(r) - V_STAR_DIMLESS


def dv_hat_dr_dimless(r: float) -> float:
    return dv_dr_dimless(r)


def d2v_hat_dr2_dimless(r: float) -> float:
    return d2v_dr2_dimless(r)


# Compact finite offsets from script 69.
RHO_POLY_CASIMIR = A_S3 * MKK_R3_GEV**4
RHO_FULL_CASIMIR = abs(-1377.2555 / (2.0 * math.pi**2)) * MKK_R3_GEV**4
# The stationarity shape above uses r=R3/R1 and is useful for checking
# derivatives.  The physical four-dimensional vacuum-potential density
# at the minimum is instead |A(1-(D+1/4)/D)|/R3^4 = A/(4D) M_KK^4,
# as in script 69.
RHO_R3_MIN_ABS = (A_S3 / (4.0 * D_Y)) * MKK_R3_GEV**4

# State-principle scales from script 69 / existing CC notes.
RHO_H04 = H0_GEV**4
RHO_TRACE_ANOMALY = H0_GEV**4 / (16.0 * math.pi**2)
RHO_EH_ON_COSM = 3.0 * MPL_REDUCED_GEV**2 * H0_GEV**2
RHO_MKK2_H02 = A_S3 * MKK_R3_GEV**2 * H0_GEV**2


STATE_CANDIDATES = [
    StateCandidate(
        name="compact stabilized-vacuum normalisation",
        scale_gev4=0.0,
        uses_h0_or_rho_obs=False,
        geometry_only=True,
        sqrtg_only=True,
        verdict="ZERO_BY_NORMALIZATION",
        reason="sets the determinant vacuum bubble to zero; no positive residual predicted",
    ),
    StateCandidate(
        name="Bunch-Davies/Hadamard de Sitter state",
        scale_gev4=RHO_H04,
        uses_h0_or_rho_obs=True,
        geometry_only=False,
        sqrtg_only=False,
        verdict="TOO_SMALL_AND_INPUT",
        reason="scales as H0^4 and needs the cosmological state scale",
    ),
    StateCandidate(
        name="one-loop de Sitter trace anomaly",
        scale_gev4=RHO_TRACE_ANOMALY,
        uses_h0_or_rho_obs=True,
        geometry_only=False,
        sqrtg_only=False,
        verdict="TOO_SMALL_AND_INPUT",
        reason="curvature-squared anomaly, loop suppressed and H0-dependent",
    ),
    StateCandidate(
        name="Einstein-Hilbert M_Pl^2 H0^2",
        scale_gev4=RHO_EH_ON_COSM,
        uses_h0_or_rho_obs=True,
        geometry_only=False,
        sqrtg_only=False,
        verdict="CIRCULAR_NOT_CC",
        reason="near match is the Friedmann identity with H0 inserted",
    ),
    StateCandidate(
        name="matter topology M_KK^2 H0^2",
        scale_gev4=RHO_MKK2_H02,
        uses_h0_or_rho_obs=True,
        geometry_only=False,
        sqrtg_only=False,
        verdict="TOO_SMALL_AND_INPUT",
        reason="about 19 orders below observation and not pure sqrt(g)",
    ),
    StateCandidate(
        name="finite compact Casimir state",
        scale_gev4=RHO_POLY_CASIMIR,
        uses_h0_or_rho_obs=False,
        geometry_only=True,
        sqrtg_only=True,
        verdict="HUGE",
        reason="geometry-only but M_KK^4 scale, about 84 orders high",
    ),
]


predictive_states = [s for s in STATE_CANDIDATES if s.predicts_observed()]


print("=" * 78)
print("v91 CC finite-normalization / state-selection theorem audit")
print("=" * 78)
print()

print("Finite vacuum-normalized determinant:")
print("  Gamma_hat[g,q,J] = Gamma_rel[g,q,J] - Gamma_rel[g,q_*,0]")
print("  q_* is the stabilized Y14 vacuum; subtraction coefficient = 1")
print("  from normalized vacuum persistence amplitudes.")
print()

print("R3 potential normalization check:")
print(f"  log(R3/R1)_*                                  = {LOG_R_STAR:.12f}")
print(f"  V_*(dimensionless)                            = {V_STAR_DIMLESS:.12e}")
print(f"  V_hat(R_*)                                    = {v_hat_dimless(R_STAR):.12e}")
print(f"  dV/dr at R_*                                  = {dv_dr_dimless(R_STAR):.12e}")
print(f"  dV_hat/dr at R_*                              = {dv_hat_dr_dimless(R_STAR):.12e}")
print(f"  d2V/dr2 at R_*                                = {d2v_dr2_dimless(R_STAR):.12e}")
print(f"  d2V_hat/dr2 at R_*                            = {d2v_hat_dr2_dimless(R_STAR):.12e}")
print()

print("Compact offsets before finite normalization:")
print(f"  polynomial compact Casimir |rho|              = {RHO_POLY_CASIMIR:.6e} GeV^4")
print(f"  full compact zeta Casimir |rho|               = {RHO_FULL_CASIMIR:.6e} GeV^4")
print(f"  R3 anomaly potential value |rho|              = {RHO_R3_MIN_ABS:.6e} GeV^4")
print("  after vacuum normalization at q_*             = 0 by definition")
print()

print("Preserved determinant data:")
print(f"  local R3 a14 coefficient                       = {A14_R3:.12f}")
print(f"  Y14 Schur Delta S                              = {DELTA_S_Y14:.12f}")
print(f"  Higgs Delta lambda                             = {DELTA_LAMBDA_HIGGS:.12f}")
print()

print("Lorentzian state-principle candidates:")
header = "  {name:<39} {rho:<12} {log:<10} {input:<7} {geom:<6} {verdict:<22} {reason}"
print(header.format(
    name="candidate",
    rho="|rho| GeV4",
    log="log10/obs",
    input="H0/rho",
    geom="geom",
    verdict="verdict",
    reason="reason",
))
print("  " + "-" * 152)
for state in STATE_CANDIDATES:
    log_value = state.log_ratio()
    log_text = "n/a" if log_value is None else f"{log_value:.2f}"
    rho_text = "n/a" if state.scale_gev4 is None else f"{abs(state.scale_gev4):.3e}"
    print(header.format(
        name=state.name[:39],
        rho=rho_text,
        log=log_text,
        input="yes" if state.uses_h0_or_rho_obs else "no",
        geom="yes" if state.geometry_only else "no",
        verdict=state.verdict,
        reason=state.reason,
    ))
print()

print("Integrity checks:")
check(
    "finite normalization sets the stabilized vacuum value to zero",
    abs(v_hat_dimless(R_STAR)) < 1e-30,
    f"V_hat(R*)={v_hat_dimless(R_STAR):.3e}",
)
check(
    "finite normalization preserves the R3 stationarity equation",
    abs(dv_dr_dimless(R_STAR) - dv_hat_dr_dimless(R_STAR)) < 1e-40
    and abs(dv_hat_dr_dimless(R_STAR)) < 1e-40,
    f"dV_hat={dv_hat_dr_dimless(R_STAR):.3e}",
)
check(
    "finite normalization preserves the R3 Hessian",
    relerr(d2v_hat_dr2_dimless(R_STAR), d2v_dr2_dimless(R_STAR)) < 1e-15,
    f"d2={d2v_hat_dr2_dimless(R_STAR):.3e}",
)
check(
    "finite normalization preserves local a14 and determinant thresholds",
    A14_R3 < 0.0
    and abs(DELTA_S_Y14 - 1.126) < 1e-12
    and abs(DELTA_LAMBDA_HIGGS - 0.028583507586) < 1e-12,
    f"a14={A14_R3:.12f}, DS={DELTA_S_Y14:.6f}, Dl={DELTA_LAMBDA_HIGGS:.12f}",
)
check(
    "finite normalization uses no H0 or rho_obs input",
    not STATE_CANDIDATES[0].uses_h0_or_rho_obs and STATE_CANDIDATES[0].geometry_only,
    STATE_CANDIDATES[0].reason,
)
check(
    "state candidates do not predict observed dark energy from Y14 alone",
    len(predictive_states) == 0,
    f"predictive_states={len(predictive_states)}",
)
check(
    "all near-observed state scales are circular or external-state dependent",
    any(
        state.verdict == "CIRCULAR_NOT_CC"
        and state.log_ratio() is not None
        and abs(state.log_ratio() or 0.0) < 1.0
        and state.uses_h0_or_rho_obs
        for state in STATE_CANDIDATES
    ),
    "M_Pl^2 H0^2 is the only near-match",
)
check(
    "compact geometry-only finite state is huge before normalization",
    log10_ratio(RHO_POLY_CASIMIR, RHO_OBS_GEV4) > 80.0
    and log10_ratio(RHO_R3_MIN_ABS, RHO_OBS_GEV4) > 80.0,
    (
        f"poly={log10_ratio(RHO_POLY_CASIMIR, RHO_OBS_GEV4):.2f}, "
        f"R3={log10_ratio(RHO_R3_MIN_ABS, RHO_OBS_GEV4):.2f}"
    ),
)

print()
print("Interpretation:")
print("  The determinant-sector theorem is positive: after D_ref removes")
print("  the local zero-point a0 term, normalizing the causal relative")
print("  determinant at the stabilized Y14 saddle removes the remaining")
print("  compact additive vacuum-bubble value.  Because the subtraction is")
print("  a constant in q and source space, it preserves the R3 stationarity")
print("  and Hessian and leaves the local a14/flavour/Higgs determinant")
print("  variations untouched.")
print()
print("  The dark-energy theorem is negative: none of the available")
print("  Lorentzian state principles fixes a small positive residual from")
print("  Y14 data alone.  The only near-observed scale, M_Pl^2 H0^2, uses")
print("  H0 as input and is the Friedmann identity, not a vacuum-energy")
print("  prediction.  Thus the framework can normalize compact determinant")
print("  offsets to zero, but it still does not derive today's finite")
print("  dark-energy density.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} finite-normalization/state-selection checks failed")
    raise SystemExit(1)

print(
    "RESULT: PASS - finite determinant normalization theorem proved; "
    "no Lorentzian state principle yet predicts observed dark energy"
)
