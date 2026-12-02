"""Executable checks for the round-five family-bridge proof audit.

The script verifies the finite algebra used in the four markdown proofs.
It is not a substitute for their bundle hypotheses.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
ROUND5 = ROOT / "interface_work" / "proof_round5"
CHECKS = 0


def check(label: str, condition: bool) -> None:
    global CHECKS
    if not condition:
        raise AssertionError(label)
    CHECKS += 1
    print(f"PASS {CHECKS:02d}: {label}")


def transpose(a: list[list[Fraction]]) -> list[list[Fraction]]:
    return [list(row) for row in zip(*a)]


def multiply(
    a: list[list[Fraction]], b: list[list[Fraction]]
) -> list[list[Fraction]]:
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def identity(n: int) -> list[list[Fraction]]:
    return [
        [Fraction(int(i == j)) for j in range(n)]
        for i in range(n)
    ]


def matrix_rank(a: list[list[Fraction]]) -> int:
    m = [row[:] for row in a]
    rows = len(m)
    cols = len(m[0]) if rows else 0
    pivot_row = 0
    for col in range(cols):
        pivot = next((r for r in range(pivot_row, rows) if m[r][col]), None)
        if pivot is None:
            continue
        m[pivot_row], m[pivot] = m[pivot], m[pivot_row]
        scale = m[pivot_row][col]
        m[pivot_row] = [x / scale for x in m[pivot_row]]
        for r in range(rows):
            if r != pivot_row and m[r][col]:
                factor = m[r][col]
                m[r] = [
                    x - factor * y for x, y in zip(m[r], m[pivot_row])
                ]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def determinant(a: list[list[Fraction]]) -> Fraction:
    n = len(a)
    m = [row[:] for row in a]
    sign = 1
    out = Fraction(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if m[r][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            sign *= -1
        p = m[col][col]
        out *= p
        for r in range(col + 1, n):
            factor = m[r][col] / p
            for c in range(col, n):
                m[r][c] -= factor * m[col][c]
    return sign * out


def pairing_matrix(multiplicity: int, charge: int) -> list[list[Fraction]]:
    """P_charge tensor I_m in the sector-major ordered basis."""

    size = 3 * multiplicity
    out = [[Fraction(0) for _ in range(size)] for _ in range(size)]
    for a in range(3):
        for b in range(3):
            if (a + b) % 3 == charge:
                for u in range(multiplicity):
                    out[a * multiplicity + u][b * multiplicity + u] = Fraction(1)
    return out


def permutation_shift() -> list[list[Fraction]]:
    out = [[Fraction(0) for _ in range(3)] for _ in range(3)]
    for a in range(3):
        out[(a + 1) % 3][a] = Fraction(1)
    return out


def projector(a: int) -> list[list[Fraction]]:
    out = [[Fraction(0) for _ in range(3)] for _ in range(3)]
    out[a][a] = Fraction(1)
    return out


def matrix_power(a: list[list[Fraction]], n: int) -> list[list[Fraction]]:
    out = identity(len(a))
    for _ in range(n):
        out = multiply(out, a)
    return out


def flatten(a: list[list[Fraction]]) -> tuple[Fraction, ...]:
    return tuple(x for row in a for x in row)


def main() -> None:
    # Majorana rank preservation and explicit singular counterexample.
    singular = [
        [Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0)],
    ]
    check("allowed regular Majorana countermodel has rank two", matrix_rank(singular) == 2)
    singular_source_s2 = [
        [Fraction(0), Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(1), Fraction(0), Fraction(0)],
    ]
    check(
        "source-orientation charge-two Majorana countermodel has rank two",
        matrix_rank(singular_source_s2) == 2,
    )
    for w in (Fraction(1), Fraction(2), Fraction(-3, 5)):
        dressed = [[w * w * x for x in row] for row in singular]
        check(f"nonzero dressing w={w} preserves rank", matrix_rank(dressed) == 2)

    d_val = Fraction(167, 288)
    o_val = Fraction(-25, 288)
    green = [
        [Fraction(0), o_val, Fraction(0)],
        [o_val, Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), d_val],
    ]
    check("candidate Green texture determinant equals -D O^2", determinant(green) == -d_val * o_val**2)
    check("candidate Green texture is perfect", determinant(green) != 0)

    # Charge dictionary.
    for d in (1, 2):
        s_majorana = (2 * d) % 3
        s_dirac_neutral = d % 3
        s_dirac_bare = 0
        check(f"d={d}: dressed Majorana and neutral-metric Dirac charges differ", s_majorana != s_dirac_neutral)
        check(f"d={d}: dressed Majorana and bare-metric Dirac charges differ", s_majorana != s_dirac_bare)
    check("orientation d=2 gives the monolith pair (1,2)", ((2 * 2) % 3, 2) == (1, 2))

    # Exact neutrino-zero countermodel.
    y_nu, y_e, y_u, y_d = 0, 1, 1, 1
    invariant_a = y_nu**2 + y_e**2 + 3 * y_u**2 + 3 * y_d**2
    invariant_b = y_nu**4 + y_e**4 + 3 * y_u**4 + 3 * y_d**4
    check("Y_nu=0 countermodel retains a=7", invariant_a == 7)
    check("Y_nu=0 countermodel retains b=7", invariant_b == 7)
    ps_y_nu, ps_y_u, ps_y_e, ps_y_d = 0, 0, 1, 1
    ps_a = ps_y_nu**2 + ps_y_e**2 + 3 * ps_y_u**2 + 3 * ps_y_d**2
    ps_b = ps_y_nu**4 + ps_y_e**4 + 3 * ps_y_u**4 + 3 * ps_y_d**4
    check("Pati-Salam-matched zero-neutrino countermodel retains a=4", ps_a == 4)
    check("Pati-Salam-matched zero-neutrino countermodel retains b=4", ps_b == 4)

    # Perfect pairings exist for every direct-sum multiplicity.
    for m in (1, 2, 3, 4):
        for charge in (0, 1, 2):
            p = pairing_matrix(m, charge)
            check(
                f"P_{charge} tensor I_{m} is perfect",
                matrix_rank(p) == 3 * m,
            )

    # Crossed-product matrix units span all of M_3.
    shift = permutation_shift()
    check("cyclic shift has order three", matrix_power(shift, 3) == identity(3))
    units: list[list[list[Fraction]]] = []
    for i, j in product(range(3), repeat=2):
        # With U e_a U^-1=e_(a+1), E_ij=e_i U^(i-j) e_j.
        units.append(
            multiply(
                multiply(projector(i), matrix_power(shift, (i - j) % 3)),
                projector(j),
            )
        )
    check("crossed-product construction yields nine nonzero matrix units", all(matrix_rank(x) == 1 for x in units))
    check("the nine matrix units are linearly independent", matrix_rank([list(flatten(x)) for x in units]) == 9)

    # Rank-three lemma: one perfect reflection plus a distinct nonzero form.
    for s in range(3):
        perfect_candidates = []
        for n0 in range(4):
            for n1 in range(4 - n0):
                n2 = 3 - n0 - n1
                n = (n0, n1, n2)
                if all(n[a] == n[(s - a) % 3] for a in range(3)):
                    perfect_candidates.append(n)
        fixed = (2 * s) % 3
        expected_vertex = tuple(3 if a == fixed else 0 for a in range(3))
        check(
            f"charge-{s} perfection at rank three leaves regular or fixed vertex",
            set(perfect_candidates) == {(1, 1, 1), expected_vertex},
        )
        for t in range(3):
            if t == s:
                continue
            has_t_support_at_vertex = any(
                expected_vertex[a] and expected_vertex[b] and (a + b) % 3 == t
                for a, b in product(range(3), repeat=2)
            )
            check(
                f"distinct charge-{t} form vanishes on charge-{s} fixed vertex",
                not has_t_support_at_vertex,
            )

    # Source documents and key verdict language exist.
    required = {
        "common_clifford_family_coefficient.md": "This obligation can be proved",
        "dressed_delta_majorana_perfection_no_go.md": "it preserves rank",
        "metric_higgs_neutrino_map_charge_and_nonvanishing.md": "Neither inequality is currently derived",
        "family_rank_three_primitivity.md": "arbitrary multiplicity bundle",
        "FOUR_OBLIGATIONS_SYNTHESIS.md": "The four requested statements do not all follow",
    }
    for filename, needle in required.items():
        path = ROUND5 / filename
        check(f"{filename} exists", path.is_file())
        text = path.read_text(encoding="utf-8")
        check(f"{filename} is substantive", len(text) > 1_000)
        check(f"{filename} contains its scoped verdict", needle in text)
        display_opens = re.findall(r"(?m)^\s*\\\[\s*$", text)
        display_closes = re.findall(r"(?m)^\s*\\\]\s*$", text)
        check(
            f"{filename} has balanced display delimiters",
            len(display_opens) == len(display_closes),
        )
        begins = Counter(re.findall(r"\\begin\{([^}]+)\}", text))
        ends = Counter(re.findall(r"\\end\{([^}]+)\}", text))
        check(f"{filename} has balanced LaTeX environments", begins == ends)
        check(
            f"{filename} has no merge marker or NUL",
            "\x00" not in text and "<<<<<<<" not in text and ">>>>>>>" not in text,
        )

    print(f"\nROUND-FIVE VERIFICATION PASSED: {CHECKS}/{CHECKS}")


if __name__ == "__main__":
    main()
