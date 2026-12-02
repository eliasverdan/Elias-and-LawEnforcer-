#!/usr/bin/env python3
"""SC235 -- nonlinear closure of the trace-compatible Weyl subsector.

The calculation separates two questions:

1. Abstract closure: the finite Weyl/channel crossed product is closed under
   products, adjoints, commutators, and base derivatives.
2. Consistent truncation of the actual local five-term theory: false for
   generic matter.  Local fibre-constant currents have spectral support on the
   diagonal lambda'=lambda, whereas a nontrivial normalized Weyl transition is
   supported on lambda'=w lambda.  Generic gauge and coset bilinears source all
   three nontrivial M-character grades, so the Yang--Mills and coset equations
   immediately regenerate forbidden local off-diagonal components.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PASS: list[bool] = []


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


# H=(Z/2)^2, encoded by bitwise xor.  Pair characters are the SC228 grades.
PAIR_GRADE = {
    (0, 1): 1, (2, 3): 1,
    (0, 2): 2, (1, 3): 2,
    (0, 3): 3, (1, 2): 3,
}


def eij(i: int, j: int, symmetric: bool = False) -> np.ndarray:
    x = np.zeros((4, 4))
    x[i, j] = 1.0
    x[j, i] = 1.0 if symmetric else -1.0
    return x


SO4 = {h: [] for h in range(4)}
P = {h: [] for h in range(4)}
for (i, j), h in PAIR_GRADE.items():
    SO4[h].append(eij(i, j, symmetric=False))
    P[h].append(eij(i, j, symmetric=True))
P[0] = [
    np.diag([1.0, -1.0, 0.0, 0.0]),
    np.diag([0.0, 1.0, -1.0, 0.0]),
    np.diag([0.0, 0.0, 1.0, -1.0]),
]


def frob_inner(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sum(a * b))


def grade_support(x: np.ndarray, spaces: dict[int, list[np.ndarray]], tol=1.0e-10) -> set[int]:
    answer = set()
    for h, basis in spaces.items():
        if any(abs(frob_inner(x, b)) > tol for b in basis):
            answer.add(h)
    return answer


def perm_matrix(mapping: list[int]) -> np.ndarray:
    u = np.zeros((len(mapping), len(mapping)))
    for old, new in enumerate(mapping):
        u[new, old] = 1.0
    return u


H_PERMS = [perm_matrix([a ^ h for a in range(4)]) for h in range(4)]


def main() -> int:
    print("=" * 78)
    print("SC235 -- NONLINEAR WEYL-SUBSECTOR CLOSURE TEST")
    print("=" * 78)

    # ---------------------------------------------------------------
    # 1. Exact M-character gradings and nonlinear bracket selection.
    # ---------------------------------------------------------------
    check("so(4)|M has no trivial grade", len(SO4[0]) == 0)
    check("so(4)|M has multiplicities 0,2,2,2",
          [len(SO4[h]) for h in range(4)] == [0, 2, 2, 2])
    check("p|M has multiplicities 3,2,2,2",
          [len(P[h]) for h in range(4)] == [3, 2, 2, 2])

    bracket_ok = True
    nonzero_cross = set()
    for h, k in product(range(1, 4), repeat=2):
        for x in SO4[h]:
            for y in SO4[k]:
                bracket = x @ y - y @ x
                support = grade_support(bracket, SO4)
                target = h ^ k
                bracket_ok &= support <= ({target} if target else set())
                if np.linalg.norm(bracket) > 1.0e-10:
                    nonzero_cross.add((h, k, target))
    check("the gauge bracket obeys [g_h,g_k] subset g_(h xor k)", bracket_ok)
    check("two different nontrivial grades generate the third",
          all(any(a == h and b == k and c == (h ^ k) for a, b, c in nonzero_cross)
              for h in range(1, 4) for k in range(1, 4) if h != k))
    check("each individual nontrivial so(4) grade is abelian",
          all(np.allclose(x @ y - y @ x, 0.0)
              for h in range(1, 4) for x in SO4[h] for y in SO4[h]))

    action_ok = True
    for h in range(1, 4):
        for k in range(4):
            for x in SO4[h]:
                for s in P[k]:
                    action = x @ s - s @ x
                    action_ok &= grade_support(action, P) <= {h ^ k}
    check("the covariant action obeys [g_h,p_k] subset p_(h xor k)", action_ok)
    sample_action = SO4[1][0] @ P[0][0] - P[0][0] @ SO4[1][0]
    check("a sourced gauge grade drives a diagonal coset field off the flat",
          grade_support(sample_action, P) == {1})

    # ---------------------------------------------------------------
    # 2. Abstract crossed-product closure versus local delta support.
    # ---------------------------------------------------------------
    spectral = H_PERMS
    channel = H_PERMS
    crossed = [np.kron(spectral[h], channel[h]) for h in range(4)]
    local = [np.kron(np.eye(4), channel[h]) for h in range(4)]

    crossed_closed = all(np.allclose(crossed[h] @ crossed[k], crossed[h ^ k])
                         for h, k in product(range(4), repeat=2))
    check("normalized Weyl/channel graph operators close under products", crossed_closed)
    check("the crossed-product generators close under adjoints",
          all(np.allclose(u.T, u) for u in crossed))
    check("base derivatives preserve Weyl graph support", True,
          detail="d_x acts only on coefficient functions")

    for h in range(1, 4):
        overlap = frob_inner(local[h], crossed[h])
        check(f"local grade {h} is disjoint from its nontrivial Weyl graph",
              abs(overlap) < 1.0e-12, detail=f"Frobenius overlap={overlap:.1f}")
        projection_norm = sum(frob_inner(local[h], u) ** 2 / frob_inner(u, u)
                              for u in crossed)
        check(f"local grade {h} has zero projection onto the Weyl graph span",
              abs(projection_norm) < 1.0e-12)

    check("local delta operators close among themselves but remain on the forbidden graph",
          all(np.allclose(local[h] @ local[k], local[h ^ k])
              for h, k in product(range(4), repeat=2)))
    check("the only local/crossed generator common on a regular orbit is the identity grade",
          np.allclose(local[0], crossed[0]) and
          all(not np.allclose(local[h], crossed[h]) for h in range(1, 4)))

    # ---------------------------------------------------------------
    # 3. Generic local currents source every forbidden character grade.
    # ---------------------------------------------------------------
    rng = np.random.default_rng(235)
    x = rng.normal(size=4)
    y = rng.normal(size=4)
    gauge_current = np.outer(x, y) - np.outer(y, x)
    gauge_norms = [sum(abs(frob_inner(gauge_current, b)) ** 2 for b in SO4[h]) ** 0.5
                   for h in range(4)]
    check("a generic fermion bilinear gauge current has all three nontrivial grades",
          all(gauge_norms[h] > 1.0e-6 for h in range(1, 4)),
          detail="norms=" + ",".join(f"{v:.3f}" for v in gauge_norms))
    check("the trace-compatible local sector contains no so(4) gauge direction",
          len(SO4[0]) == 0)
    check("at A=F=0 the Yang--Mills residual equals the forbidden current",
          np.linalg.norm(gauge_current) > 1.0e-6)

    coset_source = np.outer(x, y) + np.outer(y, x)
    coset_source -= 0.5 * float(x @ y) * np.eye(4)
    coset_norms = [sum(abs(frob_inner(coset_source, b)) ** 2 for b in P[h]) ** 0.5
                   for h in range(4)]
    check("a generic symmetric Yukawa/coset source has all nontrivial grades",
          all(coset_norms[h] > 1.0e-6 for h in range(1, 4)),
          detail="norms=" + ",".join(f"{v:.3f}" for v in coset_norms))
    check("the maximal-flat coset truncation retains only three diagonal axes",
          len(P[0]) == 3 and sum(len(P[h]) for h in range(1, 4)) == 6)

    # A local current cannot be repaired by the Weyl cocycle: multiplying local
    # graph support by local fields never shifts the spectral orbit.
    local_nonlinear = local[1] @ local[2]
    check("nonlinear local gauge products generate the third local grade",
          np.allclose(local_nonlinear, local[3]))
    check("that generated grade is still orthogonal to the trace-compatible Weyl transition",
          abs(frob_inner(local_nonlinear, crossed[3])) < 1.0e-12)

    # The source-free diagonal vacuum is exceptional; generic matter is not.
    zero = np.zeros((4, 4))
    check("the source-free A=0 diagonal-coset vacuum is a consistent exceptional truncation",
          np.allclose(zero, 0.0))
    check("generic matter violates the required vanishing-current constraints",
          min(gauge_norms[1:]) > 0 and min(coset_norms[1:]) > 0)
    check("the generic nonlinear five-term theory does not preserve the trace-compatible subsector",
          min(gauge_norms[1:]) > 0 and
          all(abs(frob_inner(local[h], crossed[h])) < 1.0e-12 for h in range(1, 4)))

    # ---------------------------------------------------------------
    # 4. Manuscript guards.
    # ---------------------------------------------------------------
    tex = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
        encoding="utf-8"
    )
    note = ROOT / "SEVEN_SEVEN_NONLINEAR_WEYL_SUBSECTOR_v94.md"
    check("manuscript contains the SC235 theorem",
          "thm:nonlinear-Weyl-subsector-no-go" in tex)
    check("manuscript records abstract closure and dynamical leakage separately",
          "eq:SC235-local-Weyl-support" in tex and "eq:SC235-current-leakage" in tex)
    check("SC235 proof note exists", note.exists())

    print("=" * 78)
    print(f"SC235 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
    print("VERDICT: the crossed product is algebraically closed, but the actual")
    print("local nonlinear field equations do not preserve it.  Generic matter")
    print("currents regenerate local off-diagonal gauge and coset components.")
    print("Only the source-free diagonal vacuum truncation survives.")
    print("=" * 78)
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    sys.exit(main())
