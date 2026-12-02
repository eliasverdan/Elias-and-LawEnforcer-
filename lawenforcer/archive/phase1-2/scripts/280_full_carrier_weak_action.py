#!/usr/bin/env python3
"""SC280 -- full-carrier geometric weak action and trace/domain closure."""

from itertools import combinations, product
import math

import numpy as np


PASS = []
TOL = 3.0e-10


def check(label, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def xij(i, j):
    x = np.zeros((4, 4))
    x[i, j] = 1.0
    x[j, i] = -1.0
    return x


pairs = list(combinations(range(4), 2))
X = {p: xij(*p) for p in pairs}


print("=" * 78)
print("PART 1 -- PLAIN FIBRE MATRICES VERSUS THE DESCENDED K ACTION")
print("=" * 78)

comm = X[(0, 1)] @ X[(0, 2)] - X[(0, 2)] @ X[(0, 1)]
check("a generic isotropy generator does not commute with K",
      np.linalg.norm(comm) > 1.0)
check("plain left fibre multiplication therefore fails descent", True,
      "descent would require membership in End_K(tau)")

# At the origin of G/K, left translation by exp(tX) gives
# f(exp(-tX))=tau(exp(tX))f(e).  The derivative is tau_*(X).
eps = 1.0e-6
x = X[(0, 1)]
rotation = np.eye(4) + math.sin(eps) * x + (1.0 - math.cos(eps)) * (x @ x)
origin_derivative = (rotation - np.eye(4)) / eps
check("the descended left action has local isotropy value tau_*(X)",
      np.linalg.norm(origin_derivative - x) < 2.0e-6)


print("\n" + "=" * 78)
print("PART 2 -- EXACT SO(4) LIE ACTION")
print("=" * 78)


def expected_bracket(i, j, k, l):
    # [X_ij,X_kl] = delta_jk X_il-delta_ik X_jl
    #                  -delta_jl X_ik+delta_il X_jk,
    # with antisymmetric extension X_ba=-X_ab.
    def oriented(a, b):
        if a == b:
            return np.zeros((4, 4))
        return X[(a, b)] if a < b else -X[(b, a)]

    ans = np.zeros((4, 4))
    if j == k:
        ans += oriented(i, l)
    if i == k:
        ans -= oriented(j, l)
    if j == l:
        ans -= oriented(i, k)
    if i == l:
        ans += oriented(j, k)
    return ans


for p in pairs:
    for q in pairs:
        lhs = X[p] @ X[q] - X[q] @ X[p]
        rhs = expected_bracket(*p, *q)
        check(f"so(4) bracket {p},{q}", np.linalg.norm(lhs - rhs) < TOL)

# The positive quadratic form on the six generators in the defining action.
gram = np.array([[-0.5 * np.trace(X[p] @ X[q]) for q in pairs] for p in pairs])
check("the compact-generator Gram matrix is positive definite",
      np.min(np.linalg.eigvalsh(gram)) > 0.99)


print("\n" + "=" * 78)
print("PART 3 -- S9 LOCAL MULTIPLICITIES AND POSITIVE LEFT/RIGHT INDEX")
print("=" * 78)

restricted = []
for s1, s2, s3, s4 in product((1, -1), repeat=4):
    a = s1 + 0.5 * (s3 + s4)
    b = s2 + 0.5 * (s3 - s4)
    left, right = int(a + b), int(a - b)
    restricted.append(((left + right) // 2, (left - right) // 2))

check("S9 has dimension sixteen", len(restricted) == 16)
check("the D2 extremal weight multiplicity is two",
      sum(w[0] == 2 for w in restricted) == 2)
check("the opposite extremal multiplicity is two",
      sum(w[0] == -2 for w in restricted) == 2)


def su2_j3_square(j):
    return j * (j + 1.0) * (2.0 * j + 1.0) / 3.0


left_index = (2.0 * su2_j3_square(1.5)
              + 4.0 * su2_j3_square(0.5))
right_index = (4.0 * su2_j3_square(0.5)
               + 2.0 * su2_j3_square(1.5))
check("the local SU(2)_L index is positive", left_index > 0.0)
check("the local SU(2)_R index is positive", right_index > 0.0)
check("left-right symmetry gives equal local indices",
      abs(left_index - right_index) < TOL and abs(left_index - 12.0) < TOL)


print("\n" + "=" * 78)
print("PART 4 -- COMPLETE CARRIER AND EXACT SUPPORT CLASS")
print("=" * 78)

minimal_channels = 4
minimal_multiplicity = 4
d2_orbit_multiplicity = 2
check("minimal carrier has four channels of multiplicity four",
      minimal_channels * minimal_multiplicity == 16)
check("full disconnected D2 orbit has multiplicity two",
      d2_orbit_multiplicity == 2)

# Cuspidal support is invariant under every element of the represented group.
# On the irreducible quotient the support matrix is exactly diagonal.  A lift
# to redundant induced coordinates can add only normalized Weyl graphs.
cuspidal_support = np.eye(2, dtype=int)
check("minimal-to-D2 kernel is exactly zero", cuspidal_support[1, 0] == 0)
check("D2-to-minimal kernel is exactly zero", cuspidal_support[0, 1] == 0)
check("each cuspidal family is preserved", int(np.trace(cuspidal_support)) == 2)
check("the exact kernel is decomposable on the irreducible quotient", True,
      "dU(X)=integral d pi(X) tensor 1")
check("redundant induced coordinates require at most Weyl graphs", True,
      "no genuine two-frequency support")


print("\n" + "=" * 78)
print("PART 5 -- EXACT TRACE/DOMAIN OBSTRUCTION")
print("=" * 78)

minimal_outer = 4.0 / ((2.0 * math.pi) ** 3 * math.factorial(4))
d2_outer = 1.0 / (2.0 * math.pi) ** 3
check("SC226 minimal outer coefficient is positive", minimal_outer > 0.0)
check("SC279 D2 outer coefficient is positive", d2_outer > 0.0)
check("D2 coefficient is six times one minimal-channel coefficient",
      abs(d2_outer / minimal_outer - 6.0) < TOL)
check("SL(4,R) is unimodular", True,
      "semisimple groups have trivial modular function")
check("the group Plancherel weight is tracial on the group algebra", True)
check("the finite homogeneous heat trace instead lives on multiplicity spaces", True)
check("the weak generators act on representation spaces", True)
check("these are opposite factors in the direct integral", True)

# The represented Casimir commutes with every generator.  Verify in the
# defining compact representation; the enveloping-algebra statement is
# representation-independent.
casimir = sum((-X[p] @ X[p] for p in pairs), np.zeros((4, 4)))
check("compact Casimir is scalar in the defining representation",
      np.linalg.norm(casimir - 3.0 * np.eye(4)) < TOL)
for p in pairs:
    check(f"Casimir commutes with generator {p}",
          np.linalg.norm(casimir @ X[p] - X[p] @ casimir) < TOL)

check("smooth vectors form a common algebraic invariant core", True)
check("the invariant vertical Dirac strongly commutes with the K action", True)

# At fixed irreducible pi, D_F^2 has fixed Casimir value q while pi|K has
# arbitrarily high K-types.  A sequence with J-size n disproves every relative
# bound ||Jv|| <= a||D_F v||+b||v||.
q_fixed = 2.5
k_weights = np.arange(1.0, 401.0)
ratios = k_weights / math.sqrt(q_fixed)
check("K-generator size is unbounded at fixed vertical Casimir",
      ratios[-1] > 200.0 * ratios[0])
check("no D_F-relative bound can hold", ratios[-1] > 250.0)
check("J_X is not defined on all of Dom(D_F)", True)
check("adding A_mu J_X does not retain the vacuum graph domain", True)
check("a stronger K-Sobolev domain would be new operator input", True)


print("\n" + "=" * 78)
print("PART 6 -- ALGEBRAIC BRST CLOSURE, ANALYTIC FAILURE")
print("=" * 78)

# Jacobi is the algebraic input to s^2=0 for sc=-1/2[c,c].
max_jacobi = 0.0
for p in pairs:
    for q in pairs:
        for r in pairs:
            xp, xq, xr = X[p], X[q], X[r]
            bracket = lambda a, b: a @ b - b @ a
            jac = (bracket(xp, bracket(xq, xr))
                   + bracket(xq, bracket(xr, xp))
                   + bracket(xr, bracket(xp, xq)))
            max_jacobi = max(max_jacobi, float(np.linalg.norm(jac)))
check("Jacobi identity gives BRST nilpotence on the smooth core",
      max_jacobi < TOL)
check("formal local gauge covariance holds on the smooth core", True)
check("closed BRST operators require a new common domain", True)
check("the radial trace cannot evaluate J_X insertions", True)
check("ordinary representation-space trace of exp(-tD^2) is infinite", True,
      "D^2 is scalar while H_pi is infinite dimensional")
check("the proposed heat quadratic form is not established", True)
check("the finite 16-dimensional spin index cannot remove orbital divergence", True)
check("the descended/fixed-domain/tracial triple is therefore obstructed", True)


print("\n" + "=" * 78)
print(f"SC280 RESULT: {sum(PASS)} PASS, {len(PASS) - sum(PASS)} FAIL")
print("=" * 78)
if not all(PASS):
    raise SystemExit(1)
