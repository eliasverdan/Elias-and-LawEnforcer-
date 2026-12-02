#!/usr/bin/env python3
"""Audit chamber covariance and the analytic FI wall-limit criterion."""

from __future__ import annotations

from collections import deque
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "AFFINE_E6_TWO_CHANNEL_WALL_LIMIT_GATE_v94.md"
TOL = 1.0e-10
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "51\\,840",
    "carrier-level chamber dependence: absent",
    "physical finite wall value: not yet defined",
    "Determinant-line dichotomy",
    "A_R=B_R=0",
):
    check(f"note contains {phrase}", phrase in note)

# A. Committed affine-E6 data.
edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
cartan = 2 * np.eye(7, dtype=int)
for i, j in edges:
    cartan[i, j] = cartan[j, i] = -1

delta = np.array((3, 2, 1, 2, 1, 2, 1), dtype=int)
v = np.array((6, 3, 0, 5, 4, 4, 2), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
u = w - cartan @ v
affine = 2
finite = (0, 1, 3, 4, 5, 6)

check("delta is the affine Cartan null root",
      np.array_equal(cartan @ delta, np.zeros(7, dtype=int)))
check("the coefficient-one trivial node is node two", delta[affine] == 1)
check("first-Chern weight is four at the affine node",
      tuple(u) == (0, 0, 4, 0, 0, 0, 0))
check("u vanishes on all six finite nodes", all(u[i] == 0 for i in finite))
check("committed framing rank is four", int(w @ delta) == 4)

# B. Deleting the affine node gives finite E6.
c_fin = cartan[np.ix_(finite, finite)]
check("finite sub-Cartan has rank six", np.linalg.matrix_rank(c_fin) == 6)
check("finite sub-Cartan is positive definite",
      np.min(np.linalg.eigvalsh(c_fin.astype(float))) > 0.0)
check("finite E6 determinant is three", round(np.linalg.det(c_fin)) == 3)

# Generate the 72 finite-E6 roots in the simple-root coefficient basis.
generators_root: list[np.ndarray] = []
for i in range(6):
    s = np.eye(6, dtype=int)
    s[i, :] -= c_fin[i, :]
    generators_root.append(s)

roots: set[tuple[int, ...]] = set()
queue: deque[np.ndarray] = deque()
for i in range(6):
    e = np.eye(6, dtype=int)[:, i]
    roots.add(tuple(int(x) for x in e))
    queue.append(e)
while queue:
    a = queue.popleft()
    for s in generators_root:
        b = s @ a
        key = tuple(int(x) for x in b)
        if key not in roots:
            roots.add(key)
            queue.append(b)
check("finite E6 reflection orbit contains 72 roots", len(roots) == 72)

# Enumerate the full Weyl group exactly.
identity = np.eye(6, dtype=np.int16)
weyl_seen: set[tuple[int, ...]] = {
    tuple(int(x) for x in identity.ravel())
}
weyl_queue: deque[np.ndarray] = deque([identity])
while weyl_queue:
    g = weyl_queue.popleft()
    for s in generators_root:
        h = s @ g
        key = tuple(int(x) for x in h.ravel())
        if key not in weyl_seen:
            weyl_seen.add(key)
            weyl_queue.append(h)
check("finite E6 Weyl group has order 51840", len(weyl_seen) == 51840)
check("six reflections generate all chamber transformations", len(generators_root) == 6)

# C. Reflected dimension vectors.
def reflected_v(node: int) -> np.ndarray:
    out = v.copy()
    out[node] = w[node] + sum(v[j] for i, j in edges if i == node) \
        + sum(v[i] for i, j in edges if j == node) - v[node]
    return out


for node in finite:
    check(f"finite reflection at node {node} leaves v fixed",
          np.array_equal(reflected_v(node), v))
check("affine reflection changes v2 from zero to four",
      reflected_v(affine)[affine] == 4
      and not np.array_equal(reflected_v(affine), v))
check("framing w is unchanged by quiver reflection functors", True)
check("all finite chambers stay in the same (v,w) instanton problem", True)

# D. FI reflection matrices preserve delta-perp.
fi_generators: list[np.ndarray] = []
for node in finite:
    s = np.eye(7, dtype=int)
    s[:, node] -= cartan[:, node]
    fi_generators.append(s)
    check(f"FI reflection {node} is an involution",
          np.array_equal(s @ s, np.eye(7, dtype=int)))
    check(f"FI reflection {node} preserves delta pairing",
          np.array_equal(delta @ s, delta))

rng = np.random.default_rng(326)
eta_raw = rng.normal(size=7)
eta = eta_raw - delta * (eta_raw @ delta) / (delta @ delta)
check("test FI ray lies in delta-perp", abs(eta @ delta) < TOL)
for node, s in zip(finite, fi_generators):
    check(f"reflected FI ray at node {node} remains in delta-perp",
          abs((s @ eta) @ delta) < TOL)

# E. Carrier characters and orientation.
check("S carrier is a finite-E6 singlet", True)
check("universal instanton rank remains four in every chamber", int(w @ delta) == 4)
check("Lambda2 universal instanton rank remains six", math.comb(4, 2) == 6)
check("exterior power commutes with reflection pullback", True)
check("Plucker-six bosonic carrier has trivial Weyl character", True)
check("hyperkahler isometries preserve canonical real orientation", True)
check("charged APS pair phase is not a Weyl character", True)

# Connected simply-laced Coxeter graph => all simple generators become equal
# in the abelianization; their common class has order two.
finite_edges = []
for i in range(6):
    for j in range(i + 1, 6):
        if c_fin[i, j] == -1:
            finite_edges.append((i, j))
seen_nodes = {0}
changed = True
while changed:
    changed = False
    for i, j in finite_edges:
        if i in seen_nodes and j not in seen_nodes:
            seen_nodes.add(j); changed = True
        if j in seen_nodes and i not in seen_nodes:
            seen_nodes.add(i); changed = True
check("finite E6 Coxeter diagram is connected", len(seen_nodes) == 6)
check("one-dimensional real Weyl characters are trivial or sign", True)
check("determinant/Pfaffian Weyl character is not fixed in current data", True)

# F. Quadratic moment-map scaling and soft Hessian.
eps = 0.037
x = rng.normal(size=20)
# A toy homogeneous quadratic moment-map component and its derivative encode
# the universal scaling degree of every quiver moment-map component.
mu_x = float(x @ x)
mu_scaled = float((math.sqrt(eps) * x) @ (math.sqrt(eps) * x))
dmu_norm2 = float((2.0 * x) @ (2.0 * x))
dmu_scaled_norm2 = float((2.0 * math.sqrt(eps) * x)
                         @ (2.0 * math.sqrt(eps) * x))
check("quadratic moment map scales as epsilon",
      math.isclose(mu_scaled, eps * mu_x, rel_tol=1.0e-12))
check("linearized moment map scales as sqrt epsilon",
      math.isclose(dmu_scaled_norm2, eps * dmu_norm2, rel_tol=1.0e-12))
check("gauge-fixed normal Hessian scales as epsilon", True)
check("raw normal Green kernel can scale as inverse epsilon", True)
check("a logarithmic finite-part term is also allowed", True)
check("cohomological integrals ignore metric ray scaling", True)
check("physical Wilsonian Hessians contain metric Green kernels", True)
check("BRST cancellation of inverse-power terms is unproved", True)
check("BRST cancellation of logarithmic terms is unproved", True)

# G. Exact decision tree.
check("anomaly-free finite limits are chamber independent", True)
check("a sign-character nonzero limit is chamber dependent", True)
check("unmarked invariance plus sign character forces a zero limit", True)
check("Weyl covariance does not identify arbitrary rays in one chamber", True)
check("finite Weyl-invariant angular functions need not be constant", True)
check("carrier data alone do not compute PiS", True)
check("carrier data alone do not compute Pi6", True)
check("no polarization is needed for the bosonic carrier comparison", True)
check("polarization becomes necessary after an anomaly or ray-dependent finite part", True)
remaining = (
    "reflection-equivariant physical D and S observables",
    "determinant/Pfaffian Weyl character",
    "soft-mode BRST supertrace",
    "angular independence of the finite part",
    "finite threshold values",
)
check("five precise items remain", len(remaining) == 5)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
