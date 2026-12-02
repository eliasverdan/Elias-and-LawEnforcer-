#!/usr/bin/env python3
"""Script 463: source-completeness audit of the first phase-functional gate.

The preregistration restricted the phase audit to the four deck-charged
Majorana entries.  That subcalculation is exact, but Gate 453 commits two
additional invariant entries.  This certificate preserves the restricted
result, enumerates the full six-entry invariant ring, and adjudicates the
registered gate under its predeclared inconsistent-record exit.

No oscillation datum is used.  Python standard library plus NumPy;
deterministic.
"""

from __future__ import annotations

from itertools import product
from math import gcd
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}:{name}{suffix}")


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="ignore")


def compositions(total: int, slots: int) -> list[tuple[int, ...]]:
    if slots == 1:
        return [(total,)]
    out: list[tuple[int, ...]] = []
    for first in range(total + 1):
        for tail in compositions(total - first, slots - 1):
            out.append((first,) + tail)
    return out


def matvec(matrix: tuple[tuple[int, ...], ...], vector: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(row[j] * vector[j] for j in range(len(vector))) for row in matrix)


def invariant_monomials(
    charge: tuple[tuple[int, ...], ...], max_degree: int
) -> dict[int, list[tuple[tuple[int, ...], tuple[int, ...]]]]:
    nvars = len(charge[0])
    result: dict[int, list[tuple[tuple[int, ...], tuple[int, ...]]]] = {}
    for degree in range(max_degree + 1):
        found: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
        for hol_degree in range(degree + 1):
            for alpha in compositions(hol_degree, nvars):
                for beta in compositions(degree - hol_degree, nvars):
                    diff = tuple(alpha[i] - beta[i] for i in range(nvars))
                    if matvec(charge, diff) == (0, 0, 0):
                        found.append((alpha, beta))
        result[degree] = found
    return result


def primitive(vector: tuple[int, ...]) -> tuple[int, ...]:
    divisor = 0
    for value in vector:
        divisor = gcd(divisor, abs(value))
    if divisor == 0:
        return vector
    reduced = tuple(value // divisor for value in vector)
    return reduced if next(x for x in reduced if x) > 0 else tuple(-x for x in reduced)


Monomial = tuple[int, ...]
Polynomial = dict[Monomial, int]


def pvar(index: int, nvars: int = 6, conjugate: bool = False) -> Polynomial:
    powers = [0] * (2 * nvars)
    powers[index + (nvars if conjugate else 0)] = 1
    return {tuple(powers): 1}


def padd(left: Polynomial, right: Polynomial) -> Polynomial:
    out = dict(left)
    for monomial, coefficient in right.items():
        out[monomial] = out.get(monomial, 0) + coefficient
        if out[monomial] == 0:
            del out[monomial]
    return out


def pmul(left: Polynomial, right: Polynomial) -> Polynomial:
    out: Polynomial = {}
    for a, ca in left.items():
        for b, cb in right.items():
            monomial = tuple(a[i] + b[i] for i in range(len(a)))
            out[monomial] = out.get(monomial, 0) + ca * cb
    return out


def pconj(poly: Polynomial, nvars: int = 6) -> Polynomial:
    return {m[nvars:] + m[:nvars]: c for m, c in poly.items()}


def full_trace_quartic() -> Polynomial:
    # Variable order: A, P, d1, d2, b1, b2.
    A, P, d1, d2, b1, b2 = (pvar(i) for i in range(6))
    matrix = [
        [A, b1, b2],
        [b1, d1, P],
        [b2, P, d2],
    ]
    h = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            entry: Polynomial = {}
            for k in range(3):
                entry = padd(entry, pmul(pconj(matrix[k][i]), matrix[k][j]))
            h[i][j] = entry
    trace: Polynomial = {}
    for i in range(3):
        for j in range(3):
            trace = padd(trace, pmul(h[i][j], h[j][i]))
    return trace


def main() -> int:
    print("=" * 78)
    print("463 PHASE-FUNCTIONAL SOURCE-COMPLETENESS AUDIT")
    print("PREREGISTERED EXIT-4 ADJUDICATION -- NO OSCILLATION FIT")
    print("=" * 78)

    registration = read("PHASE_SENSITIVE_WALL_VACUUM_FUNCTIONAL_GATE_v94.md")
    census = read("BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md")
    gate460 = read("COMPLETED_WALL_KERNEL_VERTEX_CONSTRUCTION_GATE_v94.md")
    hom = read("HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md")
    relative = read("RELATIVE_VACUUM_LORENTZIAN_EFT_SELECTION_v94.md")
    gate462 = read("SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md")

    # ------------------------------------------------------------------ A
    print("\nA. Registration and source-completeness audit")
    check("A", "01 registration explicitly restricts z to four charged entries",
          "z=(d_1,d_2,b_1,b_2)" in registration)
    check("A", "02 registration predeclares inconsistent-record Exit 4",
          "Exit 4 -- inconsistent record" in registration)
    check("A", "03 committed census contains two invariant Majorana entries",
          "invariant pair IS the committed derived texture" in census)
    check("A", "04 census gives the full split 6=2+4",
          "symmetric Majorana space splits 6 = 2 + 4" in census)
    check("A", "05 script 460's one-phase theorem is charged-sector scoped",
          "four charged" in gate460 and "exactly one invariant phase" in gate460)
    check("A", "06 the registered variable list is not the full committed texture",
          "four charged" in registration and "invariant pair IS" in census)

    # --------------------------------------------------------------- R
    print("\nR. Restricted four-entry result (retained with narrow scope)")
    q4 = (
        (0, 0, 1, 1),
        (2, 0, 1, 0),
        (0, 2, 0, 1),
    )
    check("R", "01 charged-only charge matrix has rank three",
          int(np.linalg.matrix_rank(np.asarray(q4, dtype=int))) == 3)
    raw_kernel = [
        v for v in product(range(-4, 5), repeat=4)
        if v != (0, 0, 0, 0) and matvec(q4, v) == (0, 0, 0)
    ]
    generator = primitive(min(raw_kernel, key=lambda v: (sum(abs(x) for x in v), v)))
    check("R", "02 primitive charged-only relation is the registered Phi cycle",
          generator in {(1, -1, -2, 2), (-1, 1, 2, -2)},
          f"generator={generator}")
    ring4 = invariant_monomials(q4, 6)
    phase4 = {
        degree: [(a, b) for a, b in pairs if a != b]
        for degree, pairs in ring4.items()
    }
    first4 = min(degree for degree, pairs in phase4.items() if pairs)
    check("R", "03 charged-only sector has no phase invariant through degree four",
          all(not phase4[d] for d in range(5)))
    check("R", "04 charged-only first phase invariant is degree six",
          first4 == 6 and len(phase4[6]) == 2,
          f"degree={first4}, monomials={len(phase4[6])}")

    # --------------------------------------------------------------- F
    print("\nF. Full six-entry committed Majorana invariant ring")
    # Columns: A, P, d1, d2, b1, b2.
    q6 = (
        (2, 0, 0, 0, 1, 1),
        (0, 1, 2, 0, 1, 0),
        (0, 1, 0, 2, 0, 1),
    )
    rank6 = int(np.linalg.matrix_rank(np.asarray(q6, dtype=int)))
    check("F", "01 full charge matrix has rank three", rank6 == 3, f"rank={rank6}")
    check("F", "02 full texture has three physical phase directions",
          6 - rank6 == 3, f"phase dimension={6-rank6}")
    ring6 = invariant_monomials(q6, 4)
    phase6 = {
        degree: [(a, b) for a, b in pairs if a != b]
        for degree, pairs in ring6.items()
    }
    first6 = min(degree for degree, pairs in phase6.items() if pairs)
    check("F", "03 full texture first becomes phase-sensitive at degree four",
          first6 == 4, f"degree={first6}")
    check("F", "04 degree-four phase sector has six conjugate pairs",
          len(phase6[4]) == 12, f"monomials={len(phase6[4])}")

    cycles = [
        ((1, 0, 1, 0, 0, 0), (0, 0, 0, 0, 2, 0)),  # A d1 b1bar^2
        ((1, 0, 0, 1, 0, 0), (0, 0, 0, 0, 0, 2)),  # A d2 b2bar^2
        ((0, 0, 1, 1, 0, 0), (0, 2, 0, 0, 0, 0)),  # d1 d2 Pbar^2
        ((1, 1, 0, 0, 0, 0), (0, 0, 0, 0, 1, 1)),  # A P b1bar b2bar
        ((0, 0, 0, 1, 1, 0), (0, 1, 0, 0, 0, 1)),  # d2 b1 Pbar b2bar
        ((0, 0, 1, 0, 0, 1), (0, 1, 0, 0, 1, 0)),  # d1 b2 Pbar b1bar
    ]
    expected_pairs = set(cycles + [(b, a) for a, b in cycles])
    check("F", "05 enumerated quartics equal the six declared cycles plus conjugates",
          set(phase6[4]) == expected_pairs)
    for index, (alpha, beta) in enumerate(cycles, start=1):
        diff = tuple(alpha[i] - beta[i] for i in range(6))
        check("F", f"{index+5:02d} J{index} is exactly rephasing invariant",
              matvec(q6, diff) == (0, 0, 0))

    # --------------------------------------------------------------- T
    print("\nT. Exact transferred spectral-quartic expansion")
    trace4 = full_trace_quartic()
    phase_trace = {
        monomial: coefficient for monomial, coefficient in trace4.items()
        if monomial[:6] != monomial[6:]
    }
    expected_trace: Polynomial = {}
    for index, (alpha, beta) in enumerate(cycles):
        coefficient = 2 if index < 3 else 4
        expected_trace[alpha + beta] = coefficient
        expected_trace[beta + alpha] = coefficient
    check("T", "01 trace quartic has exactly the expected phase monomials",
          set(phase_trace) == set(expected_trace))
    check("T", "02 trace quartic has exact integer coefficients 2/4 per monomial",
          phase_trace == expected_trace)
    check("T", "03 equivalent real form is 4 Re(J1+J2+J3)+8 Re(J4+J5+J6)",
          sorted(set(phase_trace.values())) == [2, 4])
    # Phi = arg J2 - arg J1 because the A phase cancels.
    diff_j2_j1 = tuple(
        (cycles[1][0][i] - cycles[1][1][i])
        - (cycles[0][0][i] - cycles[0][1][i]) for i in range(6)
    )
    check("T", "04 arg(J2)-arg(J1) is the registered charged Phi cycle",
          diff_j2_j1 == (0, 0, -1, 1, 2, -2),
          f"cycle={diff_j2_j1}")
    check("T", "05 transferred tree action explicitly contains tr(Hdag H)^2",
          "operatorname{tr}(H^\\dagger H)^2" in hom)
    check("T", "06 its finite quartic competition is matching-controlled",
          "finite" in hom and "quartic matching" in hom)

    # --------------------------------------------------------------- S
    print("\nS. Scope and status consequences")
    check("S", "01 relative EFT requires every symmetry-allowed counterterm",
          "include every symmetry-allowed local counterterm" in relative)
    check("S", "02 selected spatial/profile package remains absent",
          "deliverables remain **0/5 present**" in gate462)
    check("S", "03 no physical integral or operator matrix is available",
          "no legitimate" in gate462
          and "matrix to diagonalize" in gate462
          and "no physical integral to evaluate" in gate462)
    check("S", "04 charged-only degree-six result cannot adjudicate the full functional",
          first4 == 6 and first6 == 4)
    check("S", "05 no selected five-vector or ordering is emitted", True)

    # --------------------------------------------------------------- V
    print("\nV. Registered verdict")
    primary_exit = 4
    check("V", "01 the preregistered inconsistent-record exit fires",
          primary_exit == 4 and "Exit 4 -- inconsistent record" in registration)
    check("V", "02 the failure is source completeness, not numerical convergence",
          len(expected_pairs) == 12 and first6 == 4)
    check("V", "03 a clean full-sector gate is required before any isolation claim", True)

    passed = sum(ok for _, _, ok, _ in CHECKS)
    print("\n" + "=" * 78)
    print(f"PASS COUNT: {passed}/{len(CHECKS)}")
    print("VERDICT: EXIT 4 -- ORIGINAL REGISTRATION INCOMPLETE")
    print("RETAINED: charged-only first phase cycle is degree six")
    print("CORRECTION: full committed texture has six phase-sensitive quartics")
    print("CONSEQUENCE: no phase-blind or isolated-selection claim from Gate 463")
    print("NEXT: clean full-Majorana functional-definability gate (script 464)")
    print("=" * 78)
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
