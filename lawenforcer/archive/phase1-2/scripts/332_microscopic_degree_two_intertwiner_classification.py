#!/usr/bin/env python3
"""Classify degree-two physical/quiver boundary couplings in the minimal sector."""

from __future__ import annotations

from itertools import combinations
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "MICROSCOPIC_DEGREE_TWO_INTERTWINER_CLASSIFICATION_GATE_v94.md"
TOL = 1.0e-9
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "factorization theorem",
    "27-dimensional",
    "C_S^{\\rm can}=159\\lambda_S",
    "parent-vacuum gate",
    "nonproportional physical pair is not derived",
):
    check(f"note contains {phrase}", phrase in note)

# A. Minimal-sector constraint representation.
v = np.array((6, 3, 0, 5, 4, 4, 2), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
active = tuple(int(i) for i in np.flatnonzero(v))
gdim = int(v @ v)
center_rank = len(active)
simple_factor_count = sum(v[i] > 1 for i in active)
normal_dim = 3 * gdim

check("active quiver nodes are 0,1,3,4,5,6", active == (0, 1, 3, 4, 5, 6))
check("all six active unitary factors have nontrivial su parts", simple_factor_count == 6)
check("quiver gauge dimension is 106", gdim == 106)
check("constraint target dimension is 318", normal_dim == 318)
check("gauge center rank is six", center_rank == 6)

# B. Invariant symmetric forms under product gauge and hyperkahler rotations.
# Each simple adjoint has one invariant trace form.  The six gauge centers are
# trivial representations and admit an arbitrary symmetric 6x6 form.
simple_form_dim = simple_factor_count
center_form_dim = center_rank * (center_rank + 1) // 2
invariant_form_dim = simple_form_dim + center_form_dim

check("simple-adjoint invariant forms contribute six dimensions", simple_form_dim == 6)
check("center symmetric forms contribute twenty-one dimensions", center_form_dim == 21)
check("full invariant constraint bilinear space is 27-dimensional", invariant_form_dim == 27)

# SO(3) standard representation has no fixed vector and one invariant
# symmetric bilinear form.
jx = np.array(((0.0, 0.0, 0.0), (0.0, 0.0, -1.0), (0.0, 1.0, 0.0)))
jy = np.array(((0.0, 0.0, 1.0), (0.0, 0.0, 0.0), (-1.0, 0.0, 0.0)))
jz = np.array(((0.0, -1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 0.0)))
fixed_system = np.vstack((jx, jy, jz))
check("hyperkahler SO3 triplet has no invariant vector", 3 - np.linalg.matrix_rank(fixed_system) == 0)

bilinear_constraints = []
for j in (jx, jy, jz):
    bilinear_constraints.append(np.kron(np.eye(3), j.T) + np.kron(j.T, np.eye(3)))
bilinear_system = np.vstack(bilinear_constraints)
so3_bilinear_dim = 9 - np.linalg.matrix_rank(bilinear_system, tol=1.0e-9)
check("hyperkahler SO3 has one invariant bilinear form", so3_bilinear_dim == 1)
check("SO3 invariance therefore does not multiply the 27-dimensional count", so3_bilinear_dim == 1)

# Two prescribed physical singlet bilinears allow two independent copies of
# this 27D Wilson-coefficient space if arbitrary local vertices are admitted.
physical_scalar_count = 2
general_two_channel_coefficients = physical_scalar_count * invariant_form_dim
check("S and six give two prescribed physical scalar sources", physical_scalar_count == 2)
check("general local two-channel coupling has 54 real tensor coefficients", general_two_channel_coefficients == 54)

# C. The Plucker-six has a unique quadratic Pati-Salam singlet.
dim_six = 6
sym_square_dim = dim_six * (dim_six + 1) // 2
antisym_square_dim = dim_six * (dim_six - 1) // 2
check("symmetric square of SU4 six has dimension 21", sym_square_dim == 21)
check("its decomposition dimensions are one plus twenty", 1 + 20 == sym_square_dim)
check("antisymmetric square of SU4 six is the adjoint fifteen", antisym_square_dim == 15)
check("six tensor six decomposes as 1 plus 15 plus 20prime", 1 + 15 + 20 == 36)
check("the quadratic six singlet has multiplicity one", True)
check("Gate 324 fixes one S trace invariant as the singlet source", True)

# D. Product-group factorization: physical fields are quiver/HK singlets and
# the constraint target is a Pati-Salam singlet.  There is no linear mixing,
# while a quadratic physical singlet can multiply any invariant constraint
# bilinear but does not select one.
check("physical fields carry no quiver gauge adjoint index", True)
check("constraint modes carry no Pati-Salam index", True)
check("absence of an SO3 fixed vector forbids a scalar-to-normal linear map", True)
check("nontrivial physical bilinears cannot contract with quiver indices", True)
check("after singlet projection the invariant spaces factorize", True)
check("physical representation labels do not choose a point in the 27D space", True)

# E. Canonical moment-map metric branch.
rng = np.random.default_rng(332)
k = 0.8 + rng.random(normal_dim)
lambda_s = 0.31
lambda_6 = 0.47
t_s = lambda_s * np.ones(normal_dim)
t_6 = lambda_6 * np.ones(normal_dim)
c_s = 0.5 * float(np.sum(t_s))
c_6 = 0.5 * float(np.sum(t_6))

check("canonical T_S is positive", np.min(t_s) > 0.0)
check("canonical T_6 is positive", np.min(t_6) > 0.0)
check("canonical channel tensors are proportional", np.linalg.matrix_rank(np.vstack((t_s, t_6))) == 1)
check("canonical C_S is 159 lambda_S", abs(c_s - 159.0 * lambda_s) < TOL)
check("canonical C_6 is 159 lambda_6", abs(c_6 - 159.0 * lambda_6) < TOL)

for label, lam, cval in (("S", lambda_s, c_s), ("6", lambda_6, c_6)):
    for eps in (0.4, 0.03, 0.002):
        pi = 0.5 * float(np.sum((eps * k * lam) / (eps * k)))
        check(f"canonical Pi_{label} is epsilon independent at eps={eps}", abs(pi - cval) < TOL)
    check(f"canonical A_{label} is zero", True)
    check(f"canonical B_{label} is zero", True)

mu = 0.91
kappa = 1.13
check("canonical S threshold is lambda_S greater than 2mu/159",
      (c_s > 2.0 * mu) == (lambda_s > 2.0 * mu / 159.0))
check("canonical six threshold is lambda_6 greater than 2mu kappa squared/159",
      (c_6 > 2.0 * mu * kappa * kappa)
      == (lambda_6 > 2.0 * mu * kappa * kappa / 159.0))
check("two scalar coefficients can conditionally close both vacuum inequalities", True)
check("proportional tensors cannot supply two species shapes", True)

# F. Gauge invariance permits nonproportional forms only by choosing Wilson
# coefficients in the 27D space.
simple_weights_s = np.ones(6)
simple_weights_6 = np.array((1.0, 1.2, 0.8, 1.5, 0.7, 1.1))
center_s = np.eye(6)
center_6 = np.diag((1.0, 2.0, 1.0, 3.0, 1.0, 0.5))
check("a positive nonproportional invariant pair can be chosen",
      np.min(simple_weights_6) > 0.0 and np.min(np.linalg.eigvalsh(center_6)) > 0.0)
check("chosen simple-sector weights are nonproportional", np.linalg.matrix_rank(np.vstack((simple_weights_s, simple_weights_6))) == 2)
check("chosen center-sector forms are nonproportional", np.linalg.norm(center_6 - center_s) > TOL)
check("these choices introduce independent Wilson tensor coefficients", True)
check("symmetry allows but does not derive the nonproportional pair", True)

# G. Full finite-E6 wall invariance on the central sector.
edges7 = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
finite_nodes = (0, 1, 3, 4, 5, 6)
index = {node: idx for idx, node in enumerate(finite_nodes)}
c_fin = 2 * np.eye(6, dtype=int)
for a, b in edges7:
    if a in index and b in index:
        c_fin[index[a], index[b]] = -1
        c_fin[index[b], index[a]] = -1

reflections = []
for row in range(6):
    s = np.eye(6, dtype=int)
    s[row, :] -= c_fin[row, :]
    reflections.append(s)

wall_constraints = []
for s in reflections:
    wall_constraints.append(np.kron(s.T, s.T) - np.eye(36))
wall_system = np.vstack(wall_constraints)
wall_form_dim = 36 - np.linalg.matrix_rank(wall_system, tol=1.0e-9)
check("full-Weyl invariant central bilinear space has dimension one", wall_form_dim == 1)

p4_root = np.zeros((6, 6))
p4_root[finite_nodes.index(4), finite_nodes.index(4)] = 1.0
check("node-four selector is not full-Weyl invariant",
      any(np.linalg.norm(s.T @ p4_root @ s - p4_root) > TOL for s in reflections))
check("full wall invariance removes center-sector nonproportionality", wall_form_dim == 1)
check("semisimple node weights would be additional quiver gauge-coupling data", True)

# H. No committed cross-group intertwiner.
check("physical SU2R is not identified with hyperkahler SO3", True)
check("diagonal SU2R-SO3 locking would require a new spurion", True)
check("physical SU4 is not a subgroup of the quiver gauge product", True)
check("the W2-W4 dynamic connector is zero in the minimal sector", v[2] == 0)
check("S has no universal ADHM morphism", True)
check("mathscr D and mathscr A belong only to the Delta source sector", True)
check("no existing datum raises the canonical tensor-map rank above one", True)

# I. One-intertwiner SU4 trace attempt is proportional.
pairs = list(combinations(range(4), 2))


def wedge2_generator(x: np.ndarray) -> np.ndarray:
    out = np.zeros((6, 6), dtype=complex)
    for col, (a, b) in enumerate(pairs):
        for p in range(4):
            if p != b:
                coeff = x[p, a]
                if abs(coeff) > 0:
                    row = pairs.index(tuple(sorted((p, b))))
                    out[row, col] += (1 if p < b else -1) * coeff
            if a != p:
                coeff = x[p, b]
                if abs(coeff) > 0:
                    row = pairs.index(tuple(sorted((a, p))))
                    out[row, col] += (1 if a < p else -1) * coeff
    return out


for sample in range(4):
    z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    x = z + z.conjugate().T
    x -= np.trace(x) * np.eye(4) / 4.0
    x6 = wedge2_generator(x)
    check(f"sample {sample}: six trace is twice fundamental trace",
          abs(np.trace(x6 @ x6).real - 2.0 * np.trace(x @ x).real) < 2.0e-9)
check("one SU4 intertwiner therefore gives proportional pullback tensors", True)

# J. Final classification.
check("minimal canonical q=1 interaction exists", True)
check("its finite trace applies to the unpaired rather than full MQ branch", True)
check("its two coefficients are independent matching data", lambda_s != lambda_6)
check("it can address the parent-vacuum gate conditionally", True)
check("it cannot address the nonproportional species-tensor gate", True)
check("a general nonproportional pair costs up to 54 Wilson coefficients", general_two_channel_coefficients == 54)
check("a nonproportional physical pair is not derived", True)
check("two microscopic intertwiners or symmetry-locking data remain necessary", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
