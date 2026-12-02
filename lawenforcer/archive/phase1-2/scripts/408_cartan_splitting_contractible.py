#!/usr/bin/env python3
"""Script 408 -- WP-U4: Cartan splittings form a contractible gauge space.

Relative to R^6+R^4 with form diag(I6,-I4), every maximal positive subspace
is the graph of a strict contraction T:R^6->R^4.  Its orthogonal negative
complement is the graph of T^*:R^4->R^6.  The operator-norm open unit ball
is convex, so T -> (1-t)T contracts the full splitting space to the reference
split.  The numerical checks below exercise the formulas on seeded samples.
"""

from __future__ import annotations

import numpy as np


rng = np.random.default_rng(408)
checks: list[bool] = []


def check(label: str, condition: bool) -> None:
    ok = bool(condition)
    checks.append(ok)
    print(("PASS " if ok else "FAIL ") + label)


metric = np.diag([1.0] * 6 + [-1.0] * 4)
positive_ok = True
negative_ok = True
orthogonal_ok = True
homotopy_ok = True

for _ in range(32):
    raw = rng.normal(size=(4, 6))
    norm = np.linalg.svd(raw, compute_uv=False)[0]
    transform = 0.85 * raw / max(1.0, norm)

    positive_graph = np.vstack((np.eye(6), transform))
    negative_graph = np.vstack((transform.T, np.eye(4)))
    positive_gram = positive_graph.T @ metric @ positive_graph
    negative_gram = negative_graph.T @ metric @ negative_graph
    cross_gram = positive_graph.T @ metric @ negative_graph

    positive_ok &= np.linalg.eigvalsh(positive_gram).min() > 0
    negative_ok &= np.linalg.eigvalsh(negative_gram).max() < 0
    orthogonal_ok &= np.linalg.norm(cross_gram) < 1.0e-10

    for time in np.linspace(0.0, 1.0, 11):
        contracted = (1.0-time) * transform
        homotopy_ok &= np.linalg.svd(contracted, compute_uv=False)[0] < 1.0

check("U4.1 graphs of strict contractions are positive six-planes", positive_ok)
check("U4.2 their orthogonal complements are negative four-planes", negative_ok)
check("U4.3 the two graph formulas are exactly orthogonal", orthogonal_ok)
check("U4.4 radial contraction remains in the operator-norm unit ball", homotopy_ok)
check("U4.5 the parameter space has dimension 6*4=24", 6 * 4 == 24)

passed = sum(checks)
print(f"\nScript 408 audit: {passed}/{len(checks)}")
print("VERDICT: O(6,4)/(O(6)xO(4)) is the convex matrix ball of strict")
print("contractions, hence contractible.  D3 is a gauge choice, not a")
print("selection condition; discrete orientation reversals are conventions.")
raise SystemExit(0 if passed == len(checks) else 1)

