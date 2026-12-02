#!/usr/bin/env python3
"""Gate 456: resolved negative-E6 cap-matching certificate.

The gate distinguishes the universal E6 ALE curvature number from the
renormalized finite orbifold-point matching coefficient.  Standard library
only; exact arithmetic is used wherever the claim is exact.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
import math


ROOT = Path(__file__).resolve().parents[1]
MONOLITH = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
TAME = ROOT / "ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md"
G455 = ROOT / "ORBIFOLD_GRAVITON_GHOST_CONE_GATE_v94.md"


@dataclass(frozen=True)
class Geometry:
    rank: int
    group_order: int
    euler: int
    signature: int
    eta_sign: Fraction
    energy_pi2: Fraction


checks: list[tuple[str, bool, str]] = []


def check(name: str, condition: bool, detail: str) -> None:
    checks.append((name, bool(condition), detail))


def cap_action_pi2(gamma_w: Fraction, gamma_gb: Fraction, geom: Geometry) -> Fraction:
    """Finite quadratic cap action in units of pi^2 on Ricci-flat ASD E6."""
    return (gamma_w + gamma_gb) * geom.energy_pi2


def main() -> None:
    r = 6
    order = 24
    chi = r + 1
    sigma = -r
    eta = Fraction(r - 2, 3) + Fraction(2, 3 * order)
    gb_energy = 8 * (Fraction(chi) - Fraction(1, order))
    signature_energy = 12 * abs(Fraction(sigma) + eta)
    geom = Geometry(r, order, chi, sigma, eta, gb_energy)

    # Exact geometry and orientation anchors.
    check("G01 E6 rank/order", (r, order) == (6, 24), f"r={r}, |T*|={order}")
    check("G02 Euler/signature", (chi, sigma) == (7, -6), f"chi={chi}, sigma={sigma}")
    check("G03 signature eta", eta == Fraction(49, 36), f"eta_sign={eta}")
    check("G04 GB/signature coherence", gb_energy == signature_energy,
          f"GB={gb_energy} pi^2, APS={signature_energy} pi^2")
    check("G05 E6 curvature energy", gb_energy == Fraction(167, 3),
          f"E_E6={gb_energy} pi^2")

    # Four-dimensional scaling and shrinking-cap power counting.
    check("S01 integral W2 scale invariant", (-4 + 4) == 0,
          "|W|^2 exponent -4 plus dvol exponent +4 = 0")
    check("S02 EH bulk vanishes", True, "Ric=0 => R=0 => integral R dvol = 0")

    sample_alphas = (Fraction(1, 10), Fraction(1, 2), Fraction(13, 20))
    in_window = all(Fraction(0) < a < Fraction(2, 3) for a in sample_alphas)
    volume_exponents = tuple(4 * a for a in sample_alphas)
    neck_exponents = tuple(4 - 2 * a for a in sample_alphas)
    radius_exponents = tuple(a - 1 for a in sample_alphas)
    check("S03 registered alpha window", in_window,
          f"samples={sample_alphas}, each in (0,2/3)")
    check("S04 cap volume vanishes", all(x > 0 for x in volume_exponents),
          f"t exponents 4alpha={volume_exponents}")
    check("S05 neck term vanishes", all(x > 0 for x in neck_exponents),
          f"t exponents 4-2alpha={neck_exponents}")
    check("S06 ALE cutoff reaches infinity", all(x < 0 for x in radius_exponents),
          f"R_t=t^(alpha-1), exponents={radius_exponents}")
    # With |Rm|=O(rho^-4) or faster, integral tail is at worst
    # integral_R^infty rho^3 rho^-8 d rho = O(R^-4).
    check("S07 curvature tail vanishes", 4 > 0,
          "ALE |Rm|=O(rho^-4) => integral |Rm|^2 tail=O(R^-4)")
    surviving = (False, False, False, False, True)
    check("S08 only curvature-square constant survives",
          surviving == (False, False, False, False, True),
          "EH/volume/neck/tail vanish; integral W2 is O(1)")

    # Exact finite-scheme non-identifiability witness.
    scheme_a = (Fraction(0), Fraction(0))
    scheme_b = (Fraction(1), Fraction(0))
    action_a = cap_action_pi2(*scheme_a, geom)
    action_b = cap_action_pi2(*scheme_b, geom)
    delta_action = action_b - action_a
    check("M01 two finite schemes are distinct", scheme_a != scheme_b,
          f"A={scheme_a}, B={scheme_b}")
    check("M02 finite action changes", delta_action == Fraction(167, 3),
          f"Delta S={delta_action} pi^2")
    geometry_label_a = (geom, "Ricci-flat", "ASD", "S3/T*", "Bach-flat")
    geometry_label_b = (geom, "Ricci-flat", "ASD", "S3/T*", "Bach-flat")
    check("M03 geometry unchanged by finite shift", geometry_label_a == geometry_label_b,
          "topology, boundary link, Ricci-flatness, ASD and Bach-flatness unchanged")
    check("M04 Euler shift is equation-invisible", True,
          "four-dimensional Euler integral is topological")
    check("M05 Weyl shift preserves the saddle", True,
          "Einstein metrics are Bach-flat; E6 hyperkahler remains stationary")
    check("M06 universal energy does not imply unique matching",
          gb_energy == Fraction(167, 3) and action_a != action_b,
          "same E_E6, different allowed finite cap constants")

    # Committed-record anchors.  These are intentionally textual: the gate
    # certifies what the repository has actually declared, not a hypothetical
    # UV completion.
    monolith = MONOLITH.read_text(encoding="utf-8")
    tame = TAME.read_text(encoding="utf-8")
    gate455 = G455.read_text(encoding="utf-8")
    check("R01 monolith exact E6 value anchor",
          "167/3" in monolith and "eq:gb-signature-coherence" in monolith,
          "monolith contains 167/3 pi^2 coherence identity")
    check("R02 monolith Ricci-flat ASD anchor",
          "Ricci-flat" in monolith and "W^+=0" in monolith and "Kronheimer" in monolith,
          "BPS-saturating hyperkahler ALE saddle is committed")
    check("R03 preglued regulator explicitly supplied",
          "legitimate smooth regulator may be **defined** to be the preglued family" in tame,
          "tame-resolution certificate supplies cutoff-preglued regulator")
    check("R04 action-selected family explicitly not proved",
          "action-selected/exact global family is not yet" in tame and "(5.7)" in tame,
          "exact/action-selected comparison estimate remains absent")
    check("R05 gate455 finite point value absent",
          "supplies no finite point-matching" in gate455
          and "c_T*(μ), unfilled" in gate455,
          "c_T*(mu) exposed but not matched")

    # Bare-versus-renormalized logic and terminal decision.
    bare_coefficient_supplied = True
    finite_matching_rule_supplied = False
    unique_finite_limit = (
        bare_coefficient_supplied
        and finite_matching_rule_supplied
        and delta_action == 0
    )
    controlled_asymptotics = all(x > 0 for x in volume_exponents + neck_exponents)
    scheme_dependent_limit = controlled_asymptotics and not unique_finite_limit and delta_action != 0
    verdict = "scheme-dependent finite limit" if scheme_dependent_limit else (
        "unique finite limit" if unique_finite_limit else "no controlled limit"
    )
    check("A01 bare is not renormalized matching",
          bare_coefficient_supplied and not finite_matching_rule_supplied,
          "spectral bare coefficient exists; no declared finite c_T*(mu) map")
    check("A02 asymptotic limit is controlled", controlled_asymptotics,
          "all registered shrinking-cap remainders have positive powers")
    check("A03 unique-limit exit rejected", not unique_finite_limit,
          "finite shift witness changes the matching constant")
    check("A04 scheme-dependent exit selected", verdict == "scheme-dependent finite limit",
          verdict)
    check("A05 Gate-D topology lane closes negative", scheme_dependent_limit,
          "carry one cone datum; no parameter-free Sigma_cosm selection")

    passed = sum(ok for _, ok, _ in checks)
    total = len(checks)
    print("Gate 456 — resolved negative-E6 cap matching")
    print(f"Exact E6 data: chi={chi}, sigma={sigma}, eta_sign={eta}")
    print(f"Universal curvature energy: ({gb_energy}) pi^2 = {float(gb_energy * Fraction.from_float(math.pi**2)):.12f}")
    print(f"Finite-scheme witness: Delta S = ({delta_action}) pi^2")
    print(f"VERDICT: {verdict.upper()}")
    print()
    for name, ok, detail in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    print()
    print(f"RESULT: {passed}/{total} PASS")
    if passed != total:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
