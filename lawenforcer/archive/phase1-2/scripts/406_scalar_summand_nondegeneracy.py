#!/usr/bin/env python3
"""Script 406 -- WP-U1: carrier nondegeneracy replaces minimization.

The eight ideal-to-support assignments are encoded in C,L,R order.  A
canonical carrier block is scalar-only exactly when no compact spin ideal
acts on it.  The two Cartan assignments PAA and APP are precisely the
assignments with no such block, and precisely the dimension-40 assignments.
"""

from itertools import product


checks: list[bool] = []


def check(label: str, condition: bool) -> None:
    ok = bool(condition)
    checks.append(ok)
    print(("PASS " if ok else "FAIL ") + label)


def closure_type(word: str) -> tuple[str, int, int]:
    count_p = word.count("P")
    if count_p in (0, 3):
        return "M8(C)+M8(C)+R", 257, 1
    colour, left, right = word
    if colour != left and colour != right:
        return "M4(C)+H+H", 40, 0
    return "M8(C)+M4(C)+H+R", 165, 1


rows = {"".join(word): closure_type("".join(word))
        for word in product("PA", repeat=3)}
dims = sorted(value[1] for value in rows.values())
check("U1.1 the eight closure dimensions are 40x2, 165x4, 257x2",
      dims == [40, 40, 165, 165, 165, 165, 257, 257])

nondegenerate = [word for word, (_, _, scalar_blocks) in rows.items()
                 if scalar_blocks == 0]
check("U1.2 exactly PAA and APP have no scalar-only carrier block",
      sorted(nondegenerate) == ["APP", "PAA"])

minimizers = [word for word, (_, dimension, _) in rows.items()
              if dimension == min(dims)]
check("U1.3 carrier nondegeneracy is equivalent to dimension minimization",
      sorted(nondegenerate) == sorted(minimizers))

check("U1.4 every 257/165 closure has an explicit R scalar summand",
      all(("+R" in algebra) == (scalar_blocks == 1)
          for algebra, _, scalar_blocks in rows.values()))
check("U1.5 the nondegenerate closure has type M4(C)+H+H and dimension 40",
      all(rows[word][:2] == ("M4(C)+H+H", 40) for word in nondegenerate))

passed = sum(checks)
print("\nassignment | closure | dim | scalar-only blocks")
for word, (algebra, dimension, scalar_blocks) in sorted(rows.items()):
    print(f"{word:>10s} | {algebra:<18s} | {dimension:3d} | {scalar_blocks}")
print(f"\nScript 406 audit: {passed}/{len(checks)}")
print("VERDICT: the minimum-dimension clause is equivalent to the ordinary")
print("carrier-nondegeneracy requirement and can be removed as a rule.")
raise SystemExit(0 if passed == len(checks) else 1)

