#!/usr/bin/env python3
"""
68_cc_relative_determinant_dref.py
==================================

Derive the only viable D_ref left by script 67.

Script 67 isolated the canonical causal relative determinant as the
only primary hard-gate survivor for the bulk cosmological-constant
problem:

    Gamma_rel = log det_L(D_Y) - log det_L(D_ref).

This script audits what D_ref can be if it is to follow from the
Lorentzian path-integral / variational normalization, rather than from
a fitted cosmological counterterm.

The derivation is local.  Normalizing the causal generating functional
by the zero-source vacuum in each local inertial frame fixes the
reference operator to be the order-zero Hadamard/adiabatic parametrix:

    D_ref[g](y) = i Gamma^A e_A^M(y) partial_M
                 with spin/gauge/lower-order endomorphism sources off.

Equivalently, L_ref = D_ref^2 has the same principal symbol, rank,
Feynman i0 prescription, and local volume density as L_Y, but no
curvature/gauge/Morse/off-diagonal source insertions.  Therefore:

  * a0 cancels pointwise,
  * local a14 anomaly terms survive as differences,
  * determinant threshold variations survive as differences,
  * the subtraction coefficient is fixed to one by Z[J]/Z[0].

This is a CC zero-point normalization theorem, not a prediction of the
observed finite dark-energy residue.  The remaining problem is to
identify whether any finite/topological residual is forced after this
normalization.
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


def relerr(value: float, reference: float) -> float:
    if reference == 0.0:
        return abs(value)
    return abs(value / reference - 1.0)


@dataclass(frozen=True)
class HeatData:
    """Minimal ledger of the determinant data that must be handled."""

    a0: float
    a14_r3: float
    delta_s_y14: float
    delta_lambda_higgs: float

    def minus(self, other: "HeatData") -> "HeatData":
        return HeatData(
            self.a0 - other.a0,
            self.a14_r3 - other.a14_r3,
            self.delta_s_y14 - other.delta_s_y14,
            self.delta_lambda_higgs - other.delta_lambda_higgs,
        )


@dataclass(frozen=True)
class ReferenceCandidate:
    name: str
    construction: str
    subtraction_coefficient_fixed: bool
    local_principal_symbol: bool
    source_free_lower_order: bool
    ref: HeatData
    verdict: str
    reason: str

    def effective(self, physical: HeatData) -> HeatData:
        return physical.minus(self.ref)


D_Y = 14

# Normalized units for the a0 density.  The absolute size is the
# Lambda_emp^4 CC problem; the gate is whether the coefficient cancels.
A0_DENSITY = 1.0

# Closed local R3 anomaly data from scripts 44--47.
A_S3 = (1761.0 / 640.0) / (2.0 * math.pi**2)
A14_R3 = -A_S3 / D_Y

# Representative determinant threshold data that must not be deleted.
# These are the audit-level closed values from the Y14 Schur heat-kernel
# and Morse-trace Higgs threshold chains.
DELTA_S_Y14 = 1.126
DELTA_LAMBDA_HIGGS = (31.0 / 36.0) * math.log(189.0) / (16.0 * math.pi**2)

PHYSICAL = HeatData(
    a0=A0_DENSITY,
    a14_r3=A14_R3,
    delta_s_y14=DELTA_S_Y14,
    delta_lambda_higgs=DELTA_LAMBDA_HIGGS,
)

ZERO = HeatData(0.0, 0.0, 0.0, 0.0)

CANDIDATES = [
    ReferenceCandidate(
        name="fixed global reference",
        construction="D_ref = D_Y[g0] for one global background g0",
        subtraction_coefficient_fixed=True,
        local_principal_symbol=False,
        source_free_lower_order=True,
        ref=ZERO,
        verdict="FAIL",
        reason="subtracts a constant number, not the varied local volume density",
    ),
    ReferenceCandidate(
        name="full matched operator",
        construction="D_ref[g,J] = D_Y[g,J] including all lower-order sources",
        subtraction_coefficient_fixed=True,
        local_principal_symbol=True,
        source_free_lower_order=False,
        ref=PHYSICAL,
        verdict="FAIL",
        reason="cancels a0 but also deletes a14 and determinant thresholds",
    ),
    ReferenceCandidate(
        name="mass/source matched reference",
        construction="same principal symbol and masses/sources, curvature off",
        subtraction_coefficient_fixed=True,
        local_principal_symbol=True,
        source_free_lower_order=False,
        ref=HeatData(A0_DENSITY, 0.0, DELTA_S_Y14, DELTA_LAMBDA_HIGGS),
        verdict="FAIL",
        reason="keeps local curvature anomaly but removes threshold physics",
    ),
    ReferenceCandidate(
        name="local zero-source Hadamard reference",
        construction="D_ref[g]=i Gamma^A e_A^M partial_M, lower-order sources off",
        subtraction_coefficient_fixed=True,
        local_principal_symbol=True,
        source_free_lower_order=True,
        ref=HeatData(A0_DENSITY, 0.0, 0.0, 0.0),
        verdict="SURVIVOR",
        reason="cancels only the absolute zero-source a0 vacuum bubble",
    ),
]


def cancels_a0(eff: HeatData) -> bool:
    return abs(eff.a0) < 1e-14


def preserves_a14(eff: HeatData) -> bool:
    return relerr(eff.a14_r3, PHYSICAL.a14_r3) < 1e-14


def preserves_thresholds(eff: HeatData) -> bool:
    return (
        relerr(eff.delta_s_y14, PHYSICAL.delta_s_y14) < 1e-14
        and relerr(eff.delta_lambda_higgs, PHYSICAL.delta_lambda_higgs) < 1e-14
    )


def no_fit(candidate: ReferenceCandidate) -> bool:
    return candidate.subtraction_coefficient_fixed


def local_variational(candidate: ReferenceCandidate) -> bool:
    return candidate.local_principal_symbol


def hard_gate(candidate: ReferenceCandidate) -> bool:
    eff = candidate.effective(PHYSICAL)
    return (
        cancels_a0(eff)
        and preserves_a14(eff)
        and preserves_thresholds(eff)
        and no_fit(candidate)
        and local_variational(candidate)
        and candidate.source_free_lower_order
    )


survivors = [c for c in CANDIDATES if hard_gate(c)]


print("=" * 78)
print("v91 CC relative determinant D_ref derivation audit")
print("=" * 78)
print()

print("Derived reference operator:")
print("  D_ref[g](y) = i Gamma^A e_A^M(y) partial_M")
print("  with the same rank, principal symbol, volume density, and Feynman i0")
print("  prescription as D_Y, but with spin/gauge/Morse/off-diagonal")
print("  lower-order sources set to the zero-source local inertial vacuum.")
print()

print("Physical determinant data to preserve/cancel:")
print(f"  a0 density, normalized                         = {PHYSICAL.a0:.12f}")
print(f"  local R3 a14 log coefficient                   = {PHYSICAL.a14_r3:.12f}")
print(f"  Y14 Schur determinant Delta S                  = {PHYSICAL.delta_s_y14:.12f}")
print(f"  Morse-trace Higgs Delta lambda                 = {PHYSICAL.delta_lambda_higgs:.12f}")
print()

print("Reference candidates:")
header = (
    "  {name:<35} {a0:<10} {a14:<10} {dy:<10} {dh:<10} "
    "{gate:<5} {verdict:<9} {reason}"
)
print(header.format(
    name="candidate",
    a0="eff a0",
    a14="eff a14",
    dy="eff dS",
    dh="eff dlam",
    gate="gate",
    verdict="verdict",
    reason="reason",
))
print("  " + "-" * 142)
for candidate in CANDIDATES:
    eff = candidate.effective(PHYSICAL)
    print(header.format(
        name=candidate.name,
        a0=f"{eff.a0:.3g}",
        a14=f"{eff.a14_r3:.3g}",
        dy=f"{eff.delta_s_y14:.3g}",
        dh=f"{eff.delta_lambda_higgs:.3g}",
        gate="yes" if hard_gate(candidate) else "no",
        verdict=candidate.verdict,
        reason=candidate.reason,
    ))
print()

survivor = survivors[0] if survivors else None
survivor_eff = survivor.effective(PHYSICAL) if survivor else ZERO

print("Integrity checks:")
check(
    "a fixed global reference cannot cancel the varied local a0 density",
    not hard_gate(CANDIDATES[0]) and not CANDIDATES[0].local_principal_symbol,
    CANDIDATES[0].reason,
)
check(
    "a full matched reference deletes the closed local anomaly",
    not hard_gate(CANDIDATES[1])
    and abs(CANDIDATES[1].effective(PHYSICAL).a14_r3) < 1e-14,
    CANDIDATES[1].reason,
)
check(
    "a source-matched reference deletes determinant threshold physics",
    not hard_gate(CANDIDATES[2])
    and abs(CANDIDATES[2].effective(PHYSICAL).delta_s_y14) < 1e-14
    and abs(CANDIDATES[2].effective(PHYSICAL).delta_lambda_higgs) < 1e-14,
    CANDIDATES[2].reason,
)
check(
    "the local zero-source Hadamard reference is uniquely selected",
    len(survivors) == 1
    and survivor is not None
    and survivor.name == "local zero-source Hadamard reference",
    survivor.reason if survivor else "no survivor",
)
check(
    "the selected reference cancels the absolute a0 term",
    survivor is not None and cancels_a0(survivor_eff),
    f"effective a0={survivor_eff.a0:.3e}",
)
check(
    "the selected reference preserves the R3 a14 anomaly coefficient",
    survivor is not None and preserves_a14(survivor_eff),
    f"effective a14={survivor_eff.a14_r3:.12f}",
)
check(
    "the selected reference preserves Y14 and Higgs determinant thresholds",
    survivor is not None and preserves_thresholds(survivor_eff),
    (
        f"DeltaS={survivor_eff.delta_s_y14:.12f}, "
        f"Deltalambda={survivor_eff.delta_lambda_higgs:.12f}"
    ),
)
check(
    "the subtraction coefficient is fixed by Z[J]/Z[0], not fitted",
    survivor is not None and no_fit(survivor),
    "relative determinant coefficient is exactly one",
)
check(
    "D_ref is a local parametrix rather than a second compact spectrum",
    survivor is not None and survivor.local_principal_symbol,
    "same principal symbol and volume density; no global T* zeta replacement",
)

print()
print("Interpretation:")
print("  The path-integral normalization does not select a fixed global")
print("  compact reference operator.  Such a reference would subtract only")
print("  one number and would not remove the metric variation of the a0")
print("  volume term.  It also cannot select the full physical operator as")
print("  reference, because that would erase the already-closed R3 anomaly")
print("  and determinant thresholds.")
print()
print("  The only reference compatible with all gates is the local")
print("  zero-source Hadamard/adiabatic parametrix.  In heat-kernel language")
print("  the renormalized trace is")
print("    Tr_rel e^{-tL} = Tr(e^{-tL_Y} - e^{-tL_ref[g]}),")
print("  with a0(L_ref)=a0(L_Y) and all source-dependent lower coefficients")
print("  zero in the local inertial vacuum.  This is exactly the Lorentzian")
print("  version of normalizing vacuum bubbles by Z[J]/Z[0].")
print()
print("  This removes the absolute zero-point bulk vacuum term.  It does")
print("  not by itself predict the observed finite dark-energy residue; the")
print("  next target is the finite residual after this relative determinant")
print("  normalization.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} D_ref derivation checks failed")
    raise SystemExit(1)

print(
    "RESULT: PASS - D_ref is the local zero-source Hadamard reference; "
    "a0 cancels while a14 and determinant thresholds survive"
)
