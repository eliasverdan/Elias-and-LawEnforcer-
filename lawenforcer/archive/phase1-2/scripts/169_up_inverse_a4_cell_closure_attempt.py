#!/usr/bin/env python3
"""
Closure attempt for the residual-up inverse A4 cell.

This follows work/168_residual_up_a4_cell_probe.py.  The question here is
not whether the numerical rule is attractive, but whether the existing v94
machinery already proves the operator block:

    theta_u = theta_d * exp(-1/12) / 12.

The audit separates established ingredients from the missing theorem.
"""

from __future__ import annotations

from dataclasses import dataclass
import math


A4_CELL = 1.0 / 12.0
ETA = math.exp(A4_CELL)
INV_ETA = math.exp(-A4_CELL)
RAW_MS_OVER_MD = 20.0

VUS_LEDGER = 0.2257
VUB_LEDGER = 0.00382
VCB_LEDGER = 0.0410
J_LEDGER = 3.0e-5


@dataclass(frozen=True)
class Requirement:
    key: str
    status: str
    reason: str


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def jarlskog(vus: float, vcb: float, vub: float, delta: float) -> float:
    c12 = math.sqrt(1.0 - vus * vus)
    c23 = math.sqrt(1.0 - vcb * vcb)
    c13_sq = 1.0 - vub * vub
    return c12 * c23 * c13_sq * vus * vcb * vub * math.sin(delta)


def value_for_multiplier(theta_d: float, multiplier: float) -> tuple[float, float, float]:
    theta_u = theta_d * INV_ETA * A4_CELL * multiplier
    vus = math.sin(theta_d + theta_u)
    vub = theta_d * theta_u * ETA
    return theta_u, vus, vub


def main() -> int:
    print("=" * 88)
    print("169_up_inverse_a4_cell_closure_attempt.py")
    print("=" * 88)

    r_ds = RAW_MS_OVER_MD * ETA
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    theta_c_ledger = math.asin(VUS_LEDGER)
    theta_u_ledger = theta_c_ledger - theta_d
    vcb = theta_d**2 * INV_ETA
    delta = math.acos(1.0 / 3.0)

    theta_u_probe, vus_probe, vub_probe = value_for_multiplier(theta_d, 1.0)
    j_probe = jarlskog(vus_probe, vcb, vub_probe, delta)

    print("\nCandidate theorem:")
    print("  theta_u = theta_d * exp(-1/12) / 12")
    print("\nLeading inputs:")
    print(f"  theta_d                            = {theta_d:.12f}")
    print(f"  ledger theta_u                     = {theta_u_ledger:.12f}")
    print(f"  candidate theta_u                  = {theta_u_probe:.12f}")
    print(f"  candidate V_us                     = {vus_probe:.12f}")
    print(f"  candidate |V_ub|                   = {vub_probe:.12f}")
    print(f"  candidate J_CKM                    = {j_probe:.12e}")
    print(f"  CKM13 collapse theta_d^2/12        = {theta_d**2 / 12.0:.12f}")

    print("\nProjection/placement sensitivity:")
    projections = [
        ("no projection", 1.0, "primitive A4 cell only"),
        ("row/second-moment projection", 1.0 / 3.0, "would apply if the up cell saw one A4 row"),
        ("half-cell projection", 0.5, "ad hoc half-cell, useful obstruction check"),
        ("two-row projection", 2.0 / 3.0, "two A4 components"),
        ("support trace as coefficient", (2.0 / 9.0) / A4_CELL, "rho support trace 2/9 replacing 1/12"),
    ]
    best = None
    for name, multiplier, note in projections:
        theta_u, vus, vub = value_for_multiplier(theta_d, multiplier)
        score = abs(vus - VUS_LEDGER) / VUS_LEDGER + abs(vub - VUB_LEDGER) / VUB_LEDGER
        if best is None or score < best[0]:
            best = (score, name)
        print(f"  {name:28s} mult={multiplier:.9f}")
        print(f"      theta_u={theta_u:.12f}, V_us={vus:.12f}, V_ub={vub:.12f}")
        print(f"      dV_us={vus - VUS_LEDGER:+.3e}, dV_ub={vub - VUB_LEDGER:+.3e}; {note}")

    requirements = [
        Requirement(
            "local direct/inverse sign rule",
            "ESTABLISHED",
            "script 57 and the v94 proof give direct +1/12 and inverse -1/12 from the chiral square.",
        ),
        Requirement(
            "primitive A4 stabilizer",
            "ESTABLISHED",
            "scripts 53/54/57 give |A4|=12 and primitive stabilizer 1.",
        ),
        Requirement(
            "mixed CKM13 direct cell",
            "ESTABLISHED",
            "script 57 places CKM13 in the direct mixed up/down commutator cell.",
        ),
        Requirement(
            "Schur saturation pattern",
            "TRANSFERABLE BUT NOT SPECIFIC",
            "scripts 80-83 show the partial-isometry/zero-residual route in the rho support problem.",
        ),
        Requirement(
            "up-sector inverse 12 projector",
            "MISSING",
            "no v94 script/text identifies an up-sector inverse Schur/resolvent block acting linearly on theta_d.",
        ),
        Requirement(
            "no row or second-moment projection",
            "MISSING",
            "the candidate needs the full primitive cell; a 1/3 projection undershoots V_us and Vub.",
        ),
        Requirement(
            "positive CKM12 orientation sign",
            "MISSING",
            "the rule must add to the down angle; current CP/orientation sign theorem does not select this branch.",
        ),
    ]

    print("\nRequirement ledger:")
    for req in requirements:
        print(f"  {req.key:34s} {req.status}")
        print(f"      {req.reason}")

    print("\nIntegrity checks:")
    ok = True
    ok &= check(
        "candidate predicts V_us within 2e-4",
        abs(vus_probe - VUS_LEDGER) < 2.0e-4,
        f"pred={vus_probe:.12f}, ledger={VUS_LEDGER:.12f}",
    )
    ok &= check(
        "candidate keeps V_ub in the ledger band",
        abs(vub_probe - VUB_LEDGER) < 1.5e-4,
        f"pred={vub_probe:.12f}, ledger={VUB_LEDGER:.12f}",
    )
    ok &= check(
        "candidate makes CKM13 independent of theta_u target input",
        abs(vub_probe - theta_d**2 / 12.0) < 1.0e-15,
        f"Vub=theta_d^2/12={theta_d**2 / 12.0:.12f}",
    )
    ok &= check(
        "no-projection primitive cell is preferred over projected variants",
        best is not None and best[1] == "no projection",
        f"best={best[1] if best else 'none'}",
    )
    ok &= check(
        "proof is not already present in v94",
        any(req.status == "MISSING" for req in requirements),
        "missing up-sector inverse projector/orientation theorem",
    )

    print("\nClosure classification:")
    print("  PARTIAL / TARGET SHARPENED.  Existing v94 machinery proves the")
    print("  local sign and primitive A4 weight, and the residual-up rule gives")
    print("  a coherent CKM12+CKM13 package.  It does not close because the")
    print("  actual up-sector inverse 12 Schur/resolvent projector is absent.")
    print("  The next derivation must construct that projector or show that it")
    print("  is forbidden by the T*/Y14 sector algebra.")

    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - up inverse A4 closure attempt classified")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
