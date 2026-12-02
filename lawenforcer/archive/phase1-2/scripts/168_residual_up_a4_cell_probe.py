#!/usr/bin/env python3
"""
Residual-up A4-cell probe.

The current v94 leading Schur/A4 theorem fixes theta_d but still obtains
theta_u from the measured Cabibbo angle.  This script tests the first
low-complexity replacement:

    theta_u = theta_d * exp(-1/12) / 12.

The point is not to declare a theorem.  The point is to check whether this
single inverse primitive A4 cell coherently closes CKM12 and the already
audited CKM13 mixed-cell formula.
"""

from __future__ import annotations

from dataclasses import dataclass
import math


A4_CELL = 1.0 / 12.0
ETA = math.exp(A4_CELL)
INV_ETA = math.exp(-A4_CELL)

VUS_LEDGER = 0.2257
VUB_LEDGER = 0.00382
VCB_LEDGER = 0.0410
J_LEDGER = 3.0e-5

RAW_MS_OVER_MD = 20.0
TARGET_SIN2_THETA13 = 0.0220


@dataclass(frozen=True)
class Candidate:
    name: str
    theta_u: float
    rationale: str


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def jarlskog(vus: float, vcb: float, vub: float, delta: float) -> float:
    # Standard leading CKM expression in the same approximation used by
    # scripts 56/57; enough for comparing candidate residual-up rules.
    c12 = math.sqrt(1.0 - vus * vus)
    c23 = math.sqrt(1.0 - vcb * vcb)
    c13_sq = 1.0 - vub * vub
    return c12 * c23 * c13_sq * vus * vcb * vub * math.sin(delta)


def main() -> int:
    ok = True

    print("=" * 84)
    print("168_residual_up_a4_cell_probe.py")
    print("=" * 84)

    r_ds = RAW_MS_OVER_MD * ETA
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    theta_c_ledger = math.asin(VUS_LEDGER)
    theta_u_ledger = theta_c_ledger - theta_d
    sin2_theta13 = 0.5 * math.sin(theta_d) ** 2
    vcb = theta_d**2 * INV_ETA
    delta = math.acos(1.0 / 3.0)

    candidates = [
        Candidate(
            "ledger input",
            theta_u_ledger,
            "theta_u = asin(V_us) - theta_d (current v94)",
        ),
        Candidate(
            "pure primitive cell",
            theta_d / 12.0,
            "theta_u = theta_d / 12",
        ),
        Candidate(
            "inverse primitive cell",
            theta_d * INV_ETA / 12.0,
            "theta_u = theta_d exp(-1/12) / 12",
        ),
        Candidate(
            "direct primitive cell",
            theta_d * ETA / 12.0,
            "theta_u = theta_d exp(+1/12) / 12",
        ),
        Candidate(
            "inverse cell deficit",
            theta_d * (1.0 - INV_ETA),
            "theta_u = theta_d (1 - exp(-1/12))",
        ),
        Candidate(
            "direct cell surplus",
            theta_d * (ETA - 1.0),
            "theta_u = theta_d (exp(+1/12) - 1)",
        ),
    ]

    print("\nFixed leading Schur/A4 inputs:")
    print(f"  exp(+1/12)                         = {ETA:.12f}")
    print(f"  exp(-1/12)                         = {INV_ETA:.12f}")
    print(f"  r_ds=20 exp(+1/12)                 = {r_ds:.12f}")
    print(f"  theta_d                            = {theta_d:.12f} rad")
    print(f"  sin^2 theta13_PMNS                 = {sin2_theta13:.12f}")
    print(f"  |V_cb|=theta_d^2 exp(-1/12)        = {vcb:.12f}")
    print(f"  delta_CKM=arccos(1/3)              = {delta:.12f} rad")
    print(f"  target-fed theta_u                 = {theta_u_ledger:.12f} rad")

    print("\nNatural one-cell residual-up candidates:")
    rows: list[tuple[float, Candidate, float, float, float, float]] = []
    for cand in candidates:
        vus = math.sin(theta_d + cand.theta_u)
        vub = theta_d * cand.theta_u * ETA
        j = jarlskog(vus, vcb, vub, delta)
        score = abs(vus - VUS_LEDGER) / VUS_LEDGER + abs(vub - VUB_LEDGER) / VUB_LEDGER
        rows.append((score, cand, vus, vub, j, cand.theta_u / theta_d))

    rows_sorted = sorted(rows, key=lambda x: x[0])
    for score, cand, vus, vub, j, rel in rows_sorted:
        print(f"  {cand.name:24s}  theta_u={cand.theta_u:.12f}  theta_u/theta_d={rel:.9f}")
        print(f"      V_us={vus:.12f}  dV_us={vus - VUS_LEDGER:+.3e}")
        print(f"      V_ub={vub:.12f}  dV_ub={vub - VUB_LEDGER:+.3e}  J={j:.12e}")
        print(f"      rule: {cand.rationale}; combined ledger score={score:.4e}")

    inverse = next(row for row in rows if row[1].name == "inverse primitive cell")
    _, _, vus_inv, vub_inv, j_inv, rel_inv = inverse
    theta_u_inv = theta_d * INV_ETA / 12.0
    vub_collapsed = theta_d**2 / 12.0

    print("\nInverse-cell structural consequences:")
    print(f"  theta_u/theta_d                    = {rel_inv:.12f}")
    print(f"  exp(-1/12)/12                      = {INV_ETA/12.0:.12f}")
    print(f"  predicted V_us                     = {vus_inv:.12f}")
    print(f"  predicted |V_ub|                   = {vub_inv:.12f}")
    print(f"  theta_d^2/12                       = {vub_collapsed:.12f}")
    print(f"  predicted J_CKM                    = {j_inv:.12e}")

    primitive_variants = [r for r in rows if "primitive cell" in r[1].name]
    best_primitive = min(primitive_variants, key=lambda x: abs(x[2] - VUS_LEDGER))

    print("\nIntegrity checks:")
    ok &= check(
        "leading Schur/A4 reactor value remains closed",
        abs(sin2_theta13 - TARGET_SIN2_THETA13) < 2.0e-5,
        f"pred={sin2_theta13:.12f}",
    )
    ok &= check(
        "inverse primitive cell is the best V_us candidate among +/- primitive variants",
        best_primitive[1].name == "inverse primitive cell",
        f"best={best_primitive[1].name}",
    )
    ok &= check(
        "inverse primitive cell predicts V_us within 2e-4",
        abs(vus_inv - VUS_LEDGER) < 2.0e-4,
        f"pred={vus_inv:.12f}, ledger={VUS_LEDGER:.12f}",
    )
    ok &= check(
        "inverse primitive cell keeps CKM13 in the ledger band",
        abs(vub_inv - VUB_LEDGER) < 1.5e-4,
        f"pred={vub_inv:.12f}, ledger={VUB_LEDGER:.12f}",
    )
    ok &= check(
        "mixed direct CKM13 cell cancels inverse residual-up attenuation",
        abs(vub_inv - vub_collapsed) < 1.0e-15,
        f"Vub=theta_d^2/12={vub_collapsed:.12f}",
    )
    ok &= check(
        "CP J remains in the observed ledger range",
        abs(j_inv - J_LEDGER) < 5.0e-6,
        f"pred={j_inv:.12e}, ledger={J_LEDGER:.12e}",
    )

    print("\nClosure status:")
    print("  VIABLE TARGET, NOT A THEOREM.  The inverse primitive-cell rule")
    print("  converts the target-fed theta_u into a one-cell A4 expression and")
    print("  makes CKM13 collapse to theta_d^2/12.  The missing proof is an")
    print("  up-sector inverse Schur/resolvent determinant block with primitive")
    print("  stabilizer 12, positive CKM12 sign, and no row/second-moment")
    print("  projection.")

    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - residual-up A4 cell probe classified")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
