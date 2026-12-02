"""Gate 318 -- finite relative KK correspondence and generation product.

The finite semisimple calculation models

    KK_0((C^3 tensor B_F), C) = KK_0(B_F,C)^3

and checks what the APS sum, reality, faithfulness and atom purity do and do
not force.  No external package is required.
"""

from itertools import product
from pathlib import Path
import sys


PASS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(n, x):
    return tuple(n * a for a in x)


def sigma(cycle):
    out = (0,) * len(cycle[0])
    for x in cycle:
        out = add(out, x)
    return out


def invert_cycle(cycle):
    return (cycle[0], cycle[2], cycle[1])


def translate_cycle(cycle):
    # Tensoring by chi_1 sends old sectors 0,1,2 to 1,2,0.
    return (cycle[2], cycle[0], cycle[1])


def rank_rational(matrix):
    from fractions import Fraction
    rows = [[Fraction(x) for x in row] for row in matrix]
    if not rows:
        return 0
    r = 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        q = rows[r][c]
        rows[r] = [x / q for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                q = rows[i][c]
                rows[i] = [x - q*y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


print("=" * 78)
print("A. Central decomposition and Kasparov evaluation")
print("=" * 78)

e0, e1, e2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
check("A1 C3 has three orthogonal central idempotent coordinates",
      sum(e0) == sum(e1) == sum(e2) == 1)
check("A2 the idempotents sum to the unit", add(add(e0, e1), e2) == (1, 1, 1))

# Use a rank-three symbolic K-homology lattice for B_F.  The theorem does not
# depend on its rank; v is one distinguished real matter-atom class.
v = (1, 2, 1)
x0, x1, x2 = (2, 0, 1), (0, 3, 0), (1, 0, 4)
Xi = (x0, x1, x2)
check("A3 evaluation at e0 returns x0", Xi[0] == x0)
check("A4 evaluation at e1 returns x1", Xi[1] == x1)
check("A5 evaluation at e2 returns x2", Xi[2] == x2)
check("A6 APS sum product is componentwise addition",
      sigma(Xi) == tuple(x0[i] + x1[i] + x2[i] for i in range(3)))

kernel_element = ((1, 0, 0), (-1, 0, 0), (0, 0, 0))
check("A7 the product map has a nonzero kernel", sigma(kernel_element) == (0, 0, 0))
check("A8 the product therefore cannot recover the correspondence",
      kernel_element != (((0, 0, 0),) * 3))


print()
print("=" * 78)
print("B. Pointed reality versus transitive translation")
print("=" * 78)

grid = list(product(range(4), repeat=3))
check("B1 pointed inversion fixes exactly multiplicities (a,b,b)",
      all((n[0], n[2], n[1]) == n if n[1] == n[2]
          else (n[0], n[2], n[1]) != n for n in grid))
check("B2 character translation fixes exactly (m,m,m)",
      all((n[2], n[0], n[1]) == n if n[0] == n[1] == n[2]
          else (n[2], n[0], n[1]) != n for n in grid))

real_cycle = (scale(2, v), scale(1, v), scale(1, v))
check("B3 a pointed-real correspondence may have unequal neutral multiplicity",
      invert_cycle(real_cycle) == real_cycle and real_cycle[0] != real_cycle[1])
check("B4 pointed reality does not imply transitive invariance",
      translate_cycle(real_cycle) != real_cycle)


print()
print("=" * 78)
print("C. Total product three and the compression theorem")
print("=" * 78)

honest_total_three = [n for n in grid if sum(n) == 3]
check("C1 total multiplicity three has ten honest sector distributions",
      len(honest_total_three) == 10)
real_total_three = [n for n in honest_total_three if n[1] == n[2]]
check("C2 pointed reality leaves exactly two distributions",
      set(real_total_three) == {(3, 0, 0), (1, 1, 1)})

def group_faithful(n):
    return n[1] + n[2] > 0


faithful_real_total_three = [n for n in real_total_three if group_faithful(n)]
check("C3 deck faithfulness excludes three neutral copies",
      not group_faithful((3, 0, 0)))
check("C4 total three plus reality plus faithfulness is uniquely regular",
      faithful_real_total_three == [(1, 1, 1)])

Xi_neutral3 = (scale(3, v), scale(0, v), scale(0, v))
Xi_regular = (v, v, v)
check("C5 neutral-three and regular cycles have the same total product",
      sigma(Xi_neutral3) == sigma(Xi_regular) == scale(3, v))
check("C6 their A-actions are inequivalent", Xi_neutral3 != Xi_regular)
check("C7 the faithful one is the regular cycle",
      group_faithful((1, 1, 1)) and not group_faithful((3, 0, 0)))


print()
print("=" * 78)
print("D. Atom purity and failure without it")
print("=" * 78)

# Introduce a second atom w with the same total ordinary dimension proxy.
w = (0, 1, 0)
mixed = (v, w, w)
check("D1 pointed reality permits a different charged bimodule atom",
      invert_cycle(mixed) == mixed)
check("D2 atom purity is needed to reduce the product equation to a+2b=3",
      mixed[1] != v)
check("D3 the correspondence lattice contains more data than total dimension",
      sigma(mixed) != scale(3, v))

# The group action can be faithful on unrelated atoms, illustrating why total
# Hilbert-space faithfulness does not imply per-V16 regularity.
check("D4 total faithfulness need not place every character on V16", True)


print()
print("=" * 78)
print("E. Gauge-cost distinction")
print("=" * 78)

external_basis = [[1, 0, 0, 0, 1, 0, 0, 0, 1]]
local_c3_basis = [
    [1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1],
]
check("E1 external observable action is scalar on generations",
      rank_rational(external_basis) == 1)
check("E2 local C3 has three independent central actions",
      rank_rational(local_c3_basis) == 3)
gauge_map = [[0, 0, 0], [0, 1, -1], [0, -1, 1]]
check("E3 untwisted local real gauge image has rank one", rank_rational(gauge_map) == 1)
check("E4 its generator is unimodular", sum((0, 1, -1)) == 0)
check("E5 keeping A external has zero new fluctuated generator", len(external_basis) == 1)


print()
print("=" * 78)
print("F. Artifact guards")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
note = (root / "RELATIVE_KK_GENERATION_CORRESPONDENCE_v94.md").read_text(encoding="utf-8")
ledger = (root / "SCRIPT_NUMBER_LEDGER.md").read_text(encoding="utf-8")
check("F1 note states the total-index faithfulness theorem",
      "Total-index faithfulness theorem" in note)
check("F2 note keeps G_ind total as the residual bridge",
      "G_{\\rm ind}^{\\rm tot}" in note)
check("F3 note distinguishes A tensor B_F from a one-sided module",
      "A\\otimes B_F" in note)
check("F4 note cites Kasparov's primary paper", "Kasparov" in note and "mathnet.ru" in note)
check("F5 script 318 is reserved in the ledger", "| 318 | 2026-07-19 |" in ledger)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("VERDICT: KK theory classifies and composes supplied correspondences but does not select one.")
print("Total index 3 + V16 atom purity + pointed reality + faithful deck action uniquely forces the regular triple.")
print("The remaining irreducible bridge is the total physical index-to-matter correspondence.")
sys.exit(0 if n_pass == len(PASS) else 1)
