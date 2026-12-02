#!/usr/bin/env python3
"""
71_theta23_subleading_a4_deformation.py
=======================================

Audit-level scan for a sub-leading A4/Y14 atmospheric-angle deformation.

The leading Schur/A4 theorem fixes

    U_PMNS^(0) = R12(-theta_d) R23(pi/4),
    theta_d = atan((20 exp(1/12))^(-1/2)).

This gives the successful reactor prediction, but the physical standard
angle extracted from the leading matrix is

    sin^2(theta23) = 0.488758...

rather than the NuFIT-preferred lower-octant value near 0.47.

The natural candidate is the already-derived charged down/lepton CKM-23
block

    eps_23 = |V_cb| = theta_d^2 exp(-1/12),

placed as a charged-lepton row rotation:

    U_PMNS = R23(-eps) R12(-theta_d) R23(pi/4).

This placement preserves the first row of U_PMNS, so it does not disturb
the reactor angle or the separate A4 solar block.  The question is which
discrete A4/Y14 component of eps_23 is allowed to act in the atmospheric
row sector.  The canonical A4 adjoint scalar moment gives a natural
projection factor 1/3.

This script scans primitive direct/inverse A4 factors and simple
products of the existing theta_d, theta_u rotations.  It is not a fit:
the allowed amplitudes are the already-used determinant cells and
geometric projection factors.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np


VUS = 0.2257
DOWN_LEDGER_MS_OVER_MD = 20.0
A4_CELL = 1.0 / 12.0

# NuFIT 6.1 reference values used for this audit.  The theta23 value is
# deliberately treated as a target, not an input to any fitted amplitude.
TARGET_SIN2_THETA12 = 0.3088
SIGMA_SIN2_THETA12 = 0.0067
TARGET_SIN2_THETA13 = 0.02248
SIGMA_SIN2_THETA13 = 0.00055
TARGET_SIN2_THETA23_LOWER = 0.470
SIGMA_SIN2_THETA23_LOWER = 0.015
TARGET_SIN2_THETA23_UPPER = 0.550
SIGMA_SIN2_THETA23_UPPER = 0.018


@dataclass(frozen=True)
class Amplitude:
    name: str
    epsilon: float
    formula: str
    theorem_status: str


@dataclass(frozen=True)
class Candidate:
    placement: str
    amplitude: Amplitude
    sign: int
    epsilon: float
    sin2_theta13: float
    sin2_theta23: float
    reactor_shift: float
    lower_score: float
    upper_score: float
    preserves_reactor: bool
    note: str


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def r12(theta: float) -> np.ndarray:
    c = math.cos(theta)
    s = math.sin(theta)
    return np.array(
        [
            [c, s, 0.0],
            [-s, c, 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=float,
    )


def r23(theta: float) -> np.ndarray:
    c = math.cos(theta)
    s = math.sin(theta)
    return np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, c, s],
            [0.0, -s, c],
        ],
        dtype=float,
    )


def r13(theta: float) -> np.ndarray:
    c = math.cos(theta)
    s = math.sin(theta)
    return np.array(
        [
            [c, 0.0, s],
            [0.0, 1.0, 0.0],
            [-s, 0.0, c],
        ],
        dtype=float,
    )


def pmns_standard_angles(u: np.ndarray) -> tuple[float, float, float]:
    sin2_13 = float(abs(u[0, 2]) ** 2)
    sin2_12 = float(abs(u[0, 1]) ** 2 / (1.0 - sin2_13))
    sin2_23 = float(abs(u[1, 2]) ** 2 / (1.0 - sin2_13))
    return sin2_12, sin2_13, sin2_23


def score(value: float, target: float, sigma: float) -> float:
    return abs(value - target) / sigma


def build_pmns(placement: str, theta_d: float, epsilon: float) -> np.ndarray:
    base = r12(-theta_d) @ r23(math.pi / 4.0)
    if placement == "charged_row_23":
        # Charged-lepton sub-leading left rotation.  This preserves the
        # first row, hence preserves theta13 and the solar row data.
        return r23(-epsilon) @ base
    if placement == "neutrino_23":
        return r12(-theta_d) @ r23(math.pi / 4.0 + epsilon)
    if placement == "between_12_and_23":
        return r12(-theta_d) @ r23(-epsilon) @ r23(math.pi / 4.0)
    if placement == "charged_row_13":
        return r13(-epsilon) @ base
    raise ValueError(f"unknown placement: {placement}")


def main() -> int:
    print("=" * 78)
    print("71_theta23_subleading_a4_deformation.py")
    print("=" * 78)
    ok = True

    eta = math.exp(A4_CELL)
    inv_eta = math.exp(-A4_CELL)
    r_ds = DOWN_LEDGER_MS_OVER_MD * eta
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    theta_c = math.asin(VUS)
    theta_u = theta_c - theta_d

    v_cb = theta_d * theta_d * inv_eta
    v_ub = theta_d * theta_u * eta
    solar_a4 = inv_eta / 3.0

    base = r12(-theta_d) @ r23(math.pi / 4.0)
    _, sin2_13_base, sin2_23_base = pmns_standard_angles(base)

    amplitudes = [
        Amplitude(
            "A4 scalar-moment CKM23",
            v_cb / 3.0,
            "(1/3) theta_d^2 exp(-1/12)",
            "canonical A4 adjoint second moment",
        ),
        Amplitude(
            "half CKM23",
            v_cb / 2.0,
            "(1/2) theta_d^2 exp(-1/12)",
            "possible chiral/Majorana half-cell; needs theorem",
        ),
        Amplitude(
            "full CKM23",
            v_cb,
            "theta_d^2 exp(-1/12)",
            "already-derived charged down/lepton 23 block",
        ),
        Amplitude(
            "two-moment CKM23",
            2.0 * v_cb / 3.0,
            "(2/3) theta_d^2 exp(-1/12)",
            "two A4 scalar components; less minimal",
        ),
        Amplitude(
            "primitive mixed CKM13",
            v_ub,
            "theta_d theta_u exp(+1/12)",
            "already-derived mixed up/down 13 block",
        ),
        Amplitude(
            "inverse mixed CKM13",
            theta_d * theta_u * inv_eta,
            "theta_d theta_u exp(-1/12)",
            "inverse mixed cell control",
        ),
        Amplitude(
            "residual up 12",
            theta_u,
            "theta_u = theta_C - theta_d",
            "existing residual up rotation",
        ),
    ]

    placements = [
        "charged_row_23",
        "neutrino_23",
        "between_12_and_23",
        "charged_row_13",
    ]

    candidates: list[Candidate] = []
    for placement in placements:
        for amp in amplitudes:
            for sign in (-1, 1):
                epsilon = sign * amp.epsilon
                u = build_pmns(placement, theta_d, epsilon)
                _, sin2_13, sin2_23 = pmns_standard_angles(u)
                reactor_shift = sin2_13 - sin2_13_base
                preserves_reactor = abs(reactor_shift) < 5.0e-5
                lower_score = score(
                    sin2_23,
                    TARGET_SIN2_THETA23_LOWER,
                    SIGMA_SIN2_THETA23_LOWER,
                )
                upper_score = score(
                    sin2_23,
                    TARGET_SIN2_THETA23_UPPER,
                    SIGMA_SIN2_THETA23_UPPER,
                )
                if placement == "charged_row_23":
                    note = "first row unchanged"
                elif abs(reactor_shift) > SIGMA_SIN2_THETA13:
                    note = "spoils reactor at O(1 sigma) or worse"
                else:
                    note = "reactor shift tolerable but not protected"
                candidates.append(
                    Candidate(
                        placement=placement,
                        amplitude=amp,
                        sign=sign,
                        epsilon=epsilon,
                        sin2_theta13=sin2_13,
                        sin2_theta23=sin2_23,
                        reactor_shift=reactor_shift,
                        lower_score=lower_score,
                        upper_score=upper_score,
                        preserves_reactor=preserves_reactor,
                        note=note,
                    )
                )

    protected = [c for c in candidates if c.placement == "charged_row_23"]
    best_lower = min(protected, key=lambda c: c.lower_score)
    a4_scalar_lower = next(
        c
        for c in protected
        if c.amplitude.name == "A4 scalar-moment CKM23" and c.sign == 1
    )
    best_upper = min(protected, key=lambda c: c.upper_score)
    best_all_lower = min(candidates, key=lambda c: c.lower_score + (0.0 if c.preserves_reactor else 10.0))

    print("\nLeading Schur/A4 data:")
    print(f"  exp(+1/12)                                = {eta:.12f}")
    print(f"  exp(-1/12)                                = {inv_eta:.12f}")
    print(f"  r_ds=20 exp(1/12)                         = {r_ds:.12f}")
    print(f"  theta_d                                   = {theta_d:.12f} rad")
    print(f"  theta_u                                   = {theta_u:.12f} rad")
    print(f"  |V_cb|=theta_d^2 exp(-1/12)               = {v_cb:.12f}")
    print(f"  |V_ub|=theta_d theta_u exp(+1/12)         = {v_ub:.12f}")
    print(f"  A4 solar block exp(-1/12)/3               = {solar_a4:.12f}")

    print("\nBaseline physical PMNS extraction from U0=R12(-theta_d)R23(pi/4):")
    print(f"  sin^2(theta13)                            = {sin2_13_base:.12f}")
    print(f"  sin^2(theta23)                            = {sin2_23_base:.12f}")
    print("  note: theta23 is not exactly 0.5 after charged 12 rotation.")

    print("\nCurrent reference targets used as filters:")
    print(f"  sin^2(theta12) solar A4 target comparison = {TARGET_SIN2_THETA12:.6f} +/- {SIGMA_SIN2_THETA12:.6f}")
    print(f"  sin^2(theta13)                            = {TARGET_SIN2_THETA13:.6f} +/- {SIGMA_SIN2_THETA13:.6f}")
    print(f"  sin^2(theta23) lower-octant target        = {TARGET_SIN2_THETA23_LOWER:.6f} +/- {SIGMA_SIN2_THETA23_LOWER:.6f}")
    print(f"  sin^2(theta23) upper-octant target        = {TARGET_SIN2_THETA23_UPPER:.6f} +/- {SIGMA_SIN2_THETA23_UPPER:.6f}")

    print("\nProtected charged-row 23 candidates:")
    print("  placement             amplitude                 sign   eps(rad)      sin2_13       sin2_23       lower_sigma  upper_sigma")
    for c in sorted(protected, key=lambda item: item.lower_score)[:10]:
        print(
            f"  {c.placement:20s} {c.amplitude.name:25s} {c.sign:+d} "
            f" {c.epsilon:+.9f}  {c.sin2_theta13:.9f}  {c.sin2_theta23:.9f}"
            f"  {c.lower_score:10.3f}  {c.upper_score:10.3f}"
        )

    print("\nBest protected lower-octant candidate:")
    print(f"  amplitude                                  = {best_lower.amplitude.name}")
    print(f"  formula                                    = {best_lower.amplitude.formula}")
    print(f"  status                                     = {best_lower.amplitude.theorem_status}")
    print(f"  sign                                       = {best_lower.sign:+d}")
    print(f"  epsilon                                    = {best_lower.epsilon:+.12f} rad")
    print(f"  sin^2(theta13)                             = {best_lower.sin2_theta13:.12f}")
    print(f"  sin^2(theta23)                             = {best_lower.sin2_theta23:.12f}")
    print(f"  lower-octant residual                      = {best_lower.sin2_theta23 - TARGET_SIN2_THETA23_LOWER:+.12f}")
    print(f"  reactor shift                              = {best_lower.reactor_shift:+.3e}")

    print("\nCanonical A4 scalar-moment candidate:")
    print(f"  amplitude                                  = {a4_scalar_lower.amplitude.name}")
    print(f"  formula                                    = {a4_scalar_lower.amplitude.formula}")
    print(f"  status                                     = {a4_scalar_lower.amplitude.theorem_status}")
    print(f"  sign                                       = {a4_scalar_lower.sign:+d}")
    print(f"  epsilon                                    = {a4_scalar_lower.epsilon:+.12f} rad")
    print(f"  sin^2(theta13)                             = {a4_scalar_lower.sin2_theta13:.12f}")
    print(f"  sin^2(theta23)                             = {a4_scalar_lower.sin2_theta23:.12f}")
    print(f"  lower-octant residual                      = {a4_scalar_lower.sin2_theta23 - TARGET_SIN2_THETA23_LOWER:+.12f}")
    print(f"  lower-octant sigma score                   = {a4_scalar_lower.lower_score:.3f}")

    print("\nBest protected upper-octant candidate:")
    print(f"  amplitude                                  = {best_upper.amplitude.name}")
    print(f"  formula                                    = {best_upper.amplitude.formula}")
    print(f"  sign                                       = {best_upper.sign:+d}")
    print(f"  sin^2(theta23)                             = {best_upper.sin2_theta23:.12f}")
    print(f"  upper-octant residual                      = {best_upper.sin2_theta23 - TARGET_SIN2_THETA23_UPPER:+.12f}")

    print("\nNon-protected placement warning examples:")
    warning_rows = [
        c
        for c in candidates
        if c.placement != "charged_row_23"
        and c.amplitude.name in {"A4 scalar-moment CKM23", "full CKM23"}
        and c.sign == 1
    ]
    for c in warning_rows:
        print(
            f"  {c.placement:20s} {c.amplitude.name:25s}"
            f" sin2_13={c.sin2_theta13:.9f}"
            f" shift={c.reactor_shift:+.3e}"
            f" sin2_23={c.sin2_theta23:.9f}"
            f" note={c.note}"
        )

    print("\nIntegrity checks:")
    ok &= check(
        "A4 solar block remains within the current solar range",
        abs(solar_a4 - TARGET_SIN2_THETA12) < SIGMA_SIN2_THETA12,
        f"pred={solar_a4:.12f}, target={TARGET_SIN2_THETA12:.12f}",
    )
    ok &= check(
        "baseline reactor remains within the current reactor range",
        abs(sin2_13_base - TARGET_SIN2_THETA13) < SIGMA_SIN2_THETA13,
        f"pred={sin2_13_base:.12f}, target={TARGET_SIN2_THETA13:.12f}",
    )
    ok &= check(
        "charged-row 23 placement preserves reactor exactly at matrix level",
        all(abs(c.reactor_shift) < 1e-14 for c in protected),
    )
    ok &= check(
        "canonical A4 scalar moment gives an acceptable lower-octant improvement",
        a4_scalar_lower.lower_score < 0.5
        and a4_scalar_lower.sin2_theta23 < sin2_23_base,
        f"sin2_theta23={a4_scalar_lower.sin2_theta23:.12f}",
    )
    ok &= check(
        "best central lower-octant hit is a half-cell and therefore needs a new theorem",
        best_lower.amplitude.name == "half CKM23" and best_lower.lower_score < a4_scalar_lower.lower_score,
        f"best={best_lower.sin2_theta23:.12f}, A4={a4_scalar_lower.sin2_theta23:.12f}",
    )
    ok &= check(
        "full charged CKM23 block overshoots the lower-octant target",
        any(
            c.amplitude.name == "full CKM23"
            and c.sign == 1
            and c.sin2_theta23 < TARGET_SIN2_THETA23_LOWER - SIGMA_SIN2_THETA23_LOWER
            for c in protected
        ),
    )
    ok &= check(
        "single protected primitive set does not naturally hit the upper-octant central value",
        best_upper.upper_score > 1.0,
        f"best_upper={best_upper.sin2_theta23:.12f}",
    )
    ok &= check(
        "best reactor-safe scan candidate is the protected charged-row placement",
        best_all_lower.placement == "charged_row_23",
        f"placement={best_all_lower.placement}",
    )

    print("\nInterpretation:")
    print("  The clean sub-leading route is not a new continuous angle.  It is")
    print("  the existing inverse A4 charged down/lepton CKM-23 block, placed as")
    print("  a charged-lepton row rotation.  The canonical A4 scalar moment I_3/3")
    print("  gives the conservative theorem candidate")
    print("      Delta theta_23^ell = (1/3) theta_d^2 exp(-1/12),")
    print("  with the lower-octant orientation sign.  This yields")
    print(f"      sin^2(theta23)={a4_scalar_lower.sin2_theta23:.6f},")
    print("  while preserving the first row and therefore the reactor closure.")
    print("  A half-cell would hit the current lower-octant central value more")
    print("  closely, but it requires an additional chiral/Majorana projection")
    print("  theorem.  Without a projection, the full CKM-23 block overshoots.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  A sub-leading A4/Y14 determinant block can reduce the atmospheric")
    print("  mixing tension without spoiling the already-closed reactor/solar")
    print("  and CKM determinant ledger.")
    print("\nComputation:")
    print(f"  baseline sin^2 theta23        = {sin2_23_base:.12f}")
    print(f"  A4 scalar correction epsilon  = {a4_scalar_lower.epsilon:.12f}")
    print(f"  A4 scalar sin^2 theta23       = {a4_scalar_lower.sin2_theta23:.12f}")
    print(f"  best half-cell sin^2 theta23  = {best_lower.sin2_theta23:.12f}")
    print(f"  sin^2 theta13 unchanged       = {a4_scalar_lower.sin2_theta13:.12f}")
    print(
        "\nRESULT: "
        + ("PASS" if ok else "FAIL")
        + " - candidate A4/Y14 atmospheric deformation isolated"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
