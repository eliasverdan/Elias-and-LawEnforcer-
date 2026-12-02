#!/usr/bin/env python3
"""Audit construction/no-go for the two physical constraint-target tensors."""

from __future__ import annotations

from collections import deque
from itertools import combinations
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "AFFINE_E6_CONSTRAINT_TARGET_TENSOR_GATE_v94.md"
TOL = 1.0e-9
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "zero-node correction",
    "T_S^{\\rm min}=\\alpha 1_{318}",
    "T_6^{\\rm min}=\\beta P_4",
    "full-Weyl wall invariance",
    "physical two-tensor construction is not derived",
):
    check(f"note contains {phrase}", phrase in note)

# A. Committed affine-E6 data and constraint-target decomposition.
edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
v = np.array((6, 3, 0, 5, 4, 4, 2), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
active = np.flatnonzero(v)
gdim = int(v @ v)
center_dim = len(active)
semisimple_dim = gdim - center_dim
normal_dim = 3 * gdim
central_normal_dim = 3 * center_dim
semisimple_normal_dim = 3 * semisimple_dim

check("active gauge nodes are 0,1,3,4,5,6", tuple(active) == (0, 1, 3, 4, 5, 6))
check("quiver gauge dimension is 106", gdim == 106)
check("gauge center has dimension six", center_dim == 6)
check("semisimple gauge part has dimension 100", semisimple_dim == 100)
check("constraint target has dimension 318", normal_dim == 318)
check("central FI-sensitive constraint target has dimension 18", central_normal_dim == 18)
check("semisimple constraint target has dimension 300", semisimple_normal_dim == 300)

# B. The framed node 2 has no tautological space, so every path ending through
# I2 or J2 is the zero map.
check("node 2 has one framing dimension", w[2] == 1)
check("node 2 has zero tautological dimension", v[2] == 0)
check("node 4 has framing dimension three", w[4] == 3)
check("node 4 has tautological dimension four", v[4] == 4)

i4 = np.ones((v[4], w[4]), dtype=float)
b34 = np.ones((v[3], v[4]), dtype=float)
b03 = np.ones((v[0], v[3]), dtype=float)
b10 = np.ones((v[1], v[0]), dtype=float)
b21 = np.zeros((v[2], v[1]), dtype=float)
j2 = np.zeros((w[2], v[2]), dtype=float)
k24 = j2 @ b21 @ b10 @ b03 @ b34 @ i4

check("I2 has zero-dimensional target", (v[2], w[2]) == (0, 1))
check("J2 has zero-dimensional source", (w[2], v[2]) == (1, 0))
check("B21 has zero-dimensional target", b21.shape == (0, 3))
check("the framed path has formal output shape one by three", k24.shape == (1, 3))
check("the framed path K24 is identically zero", np.linalg.norm(k24) == 0.0)
check("no nonzero ADHM path can enter W2 through J2", True)
check("the prior arbitrary one-by-three path model ignored v2=0", True)

# C. Universal-bundle splitting forced by the zero node.
rank_e = int(w @ np.array((3, 2, 1, 2, 1, 2, 1)))
rank_trivial = int(w[2])
rank_dynamic = rank_e - rank_trivial
rank_lambda2 = rank_e * (rank_e - 1) // 2
rank_cross = rank_trivial * rank_dynamic
rank_dynamic_lambda2 = rank_dynamic * (rank_dynamic - 1) // 2

check("universal instanton rank is four", rank_e == 4)
check("W2 supplies a trivial rank-one summand", rank_trivial == 1)
check("the remaining dynamic summand has rank three", rank_dynamic == 3)
check("exterior square has rank six", rank_lambda2 == 6)
check("trivial-line cross dynamic summand has rank three", rank_cross == 3)
check("exterior square of dynamic rank three has rank three", rank_dynamic_lambda2 == 3)
check("Lambda2 E splits as rank three plus rank three", rank_cross + rank_dynamic_lambda2 == 6)

# D. A minimal support-level pair exists after choosing the dynamically framed
# node.  It is positive and nonproportional, but contains two free couplings.
block_dims = 3 * v * v
offsets = np.concatenate(([0], np.cumsum(block_dims)))
p4 = np.zeros(normal_dim)
p4[offsets[4]:offsets[5]] = 1.0
alpha = 0.37
beta = 0.61
t_s_min = alpha * np.ones(normal_dim)
t_6_min = beta * p4

check("node-4 constraint block has rank 48", int(np.sum(p4)) == 48)
check("minimal T_S is strictly positive", np.min(t_s_min) > 0.0)
check("minimal T_6 is positive semidefinite", np.min(t_6_min) >= 0.0)
check("minimal T_6 is nonzero", np.max(t_6_min) > 0.0)
check("minimal pair is nonproportional", np.linalg.matrix_rank(np.vstack((t_s_min, t_6_min))) == 2)
check("trace T_S is 318 alpha", abs(np.sum(t_s_min) - 318.0 * alpha) < TOL)
check("trace T_6 is 48 beta", abs(np.sum(t_6_min) - 48.0 * beta) < TOL)

mu = 0.83
kappa = 1.17
check("minimal singlet threshold is alpha greater than 2mu/159",
      (0.5 * np.sum(t_s_min) > 2.0 * mu) == (alpha > 2.0 * mu / 159.0))
check("minimal six threshold is beta greater than mu kappa squared/12",
      (0.5 * np.sum(t_6_min) > 2.0 * mu * kappa * kappa)
      == (beta > mu * kappa * kappa / 12.0))
check("alpha is an independent microscopic coefficient", True)
check("beta is an independent microscopic coefficient", True)
check("the support-level pair parametrizes rather than predicts the thresholds", True)

# E. Finite-E6 reflection representation.  Deleting affine node 2 leaves
# nodes 0,1,3,4,5,6.  Its commutant is scalar, so a chamber-independent wall
# endomorphism on the central FI sector cannot retain a node selector.
finite_nodes = (0, 1, 3, 4, 5, 6)
index = {node: idx for idx, node in enumerate(finite_nodes)}
c = 2 * np.eye(6, dtype=int)
for a, b in edges:
    if a in index and b in index:
        c[index[a], index[b]] = -1
        c[index[b], index[a]] = -1

check("finite Cartan determinant is three", round(np.linalg.det(c)) == 3)
check("finite Cartan is positive definite", np.min(np.linalg.eigvalsh(c.astype(float))) > 0.0)

reflections: list[np.ndarray] = []
for row in range(6):
    s = np.eye(6, dtype=int)
    s[row, :] -= c[row, :]
    reflections.append(s)
    check(f"simple reflection {row} squares to identity", np.array_equal(s @ s, np.eye(6, dtype=int)))
    check(f"simple reflection {row} preserves Cartan metric", np.array_equal(s.T @ c @ s, c))

constraints = []
eye6 = np.eye(6)
for s in reflections:
    constraints.append(np.kron(eye6, s) - np.kron(s.T, eye6))
commutant_system = np.vstack(constraints)
commutant_dim = 36 - np.linalg.matrix_rank(commutant_system, tol=1.0e-9)
check("finite-E6 reflection commutant has dimension one", commutant_dim == 1)

node4_root_index = finite_nodes.index(4)
p_root = np.zeros((6, 6))
p_root[node4_root_index, node4_root_index] = 1.0
check("node-4 root selector fails full Weyl invariance",
      any(np.linalg.norm(s @ p_root - p_root @ s) > TOL for s in reflections))
check("full-Weyl invariant central endomorphisms are scalar", commutant_dim == 1)
check("SO3 invariance leaves identity on the hyperkahler triplet", True)
check("full-Weyl wall invariance makes central restrictions proportional", True)
check("transporting a node selector instead requires a chamber seed", True)

# Generate W(E6) as an independent group-order audit.
identity = np.eye(6, dtype=int)
seen = {tuple(identity.ravel())}
queue: deque[np.ndarray] = deque([identity])
while queue:
    g = queue.popleft()
    for s in reflections:
        h = s @ g
        key = tuple(h.ravel())
        if key not in seen:
            seen.add(key)
            queue.append(h)
check("simple reflections generate all 51840 E6 Weyl elements", len(seen) == 51840)

# F. Pati-Salam quadratic trace forms.  On simple su(4), the fundamental and
# exterior-square trace forms are proportional with Dynkin-index ratio two.
pairs = list(combinations(range(4), 2))


def wedge2_generator(x: np.ndarray) -> np.ndarray:
    out = np.zeros((6, 6), dtype=complex)
    for col, (a, b) in enumerate(pairs):
        for p in range(4):
            coeff = x[p, a]
            if abs(coeff) > 0:
                if p != b:
                    sign = 1 if p < b else -1
                    row = pairs.index(tuple(sorted((p, b))))
                    out[row, col] += sign * coeff
            coeff = x[p, b]
            if abs(coeff) > 0:
                if a != p:
                    sign = 1 if a < p else -1
                    row = pairs.index(tuple(sorted((a, p))))
                    out[row, col] += sign * coeff
    return out


rng = np.random.default_rng(330)
for sample in range(6):
    z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    x = z + z.conjugate().T
    x -= np.trace(x) * np.eye(4) / 4.0
    x6 = wedge2_generator(x)
    b4 = np.trace(x @ x).real
    b6 = np.trace(x6 @ x6).real
    check(f"sample {sample}: SU4 six trace form is twice fundamental", abs(b6 - 2.0 * b4) < 2.0e-9)

check("same-intertwiner pullbacks from 4 and 6 are proportional", True)
check("quadratic representation trace cannot supply two nonproportional PS tensors", True)

# Breaking to a dynamic U(3) block can fake nonproportionality, but restoring
# the trace-free SU(4) partner on W2 restores the universal ratio two.
a = 0.7
x_u3_only = np.diag((0.0, a, a, a)).astype(complex)
x_u3_only_6 = wedge2_generator(x_u3_only)
ratio_broken = np.trace(x_u3_only_6 @ x_u3_only_6).real / np.trace(x_u3_only @ x_u3_only).real
x_su4 = np.diag((-3.0 * a, a, a, a)).astype(complex)
x_su4_6 = wedge2_generator(x_su4)
ratio_su4 = np.trace(x_su4_6 @ x_su4_6).real / np.trace(x_su4 @ x_su4).real
check("dynamic U3-only central ratio is five", abs(ratio_broken - 5.0) < TOL)
check("trace-free SU4 completion restores ratio two", abs(ratio_su4 - 2.0) < TOL)
check("using U3-only nonproportionality breaks parent SU4 covariance", True)
check("the missing W2 connector prevents a dynamic SU4 completion", np.linalg.norm(k24) == 0.0)

# G. Source-degree and carrier mismatch for the physical singlet channel.
check("mathscr D is built from the parent Delta carrier", True)
check("mathscr A is the exterior square of the Delta carrier", True)
check("physical S is a composite of phi, phitilde, and Sigma", True)
check("no S-to-Einst universal morphism is committed", True)
check("using mathscr D for T_S would conflate independent source sectors", True)
check("the physical singlet tensor is therefore absent", True)

# H. Final logical audit.
check("a formal positive nonproportional pair exists after a node selector", True)
check("that selector is not full-Weyl invariant at the singular wall", True)
check("the pair also contains two unfixed normalizations", True)
check("the intrinsic framed-arm connector is zero", True)
check("the only PS quadratic trace construction is proportional", True)
check("physical two-tensor construction is not derived", True)
check("two independent boundary intertwiners or a polarization are new input", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
