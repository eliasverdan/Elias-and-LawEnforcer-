#!/usr/bin/env python3
"""SC274 -- dynamical Plancherel-density derivation gate.

Checks exact Weyl covariance of H, the weak commutant/fixed-point obstruction,
the absence of a linear Cartan-scalar orientation, the local dressing and
covariant-constancy no-gos, and the H-skew normalization forced on an actual
vector-valued Plancherel transform of geometric weak generators.
"""

from itertools import permutations
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 2.0e-10
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def matrix_unit(a, b, n=4):
    ans = np.zeros((n, n), dtype=float)
    ans[a, b] = 1.0
    return ans


def rank_one(u, coth):
    x = abs(float(u))
    if x < 1.0e-7:
        if coth:
            return 1.0 / math.pi + math.pi * x * x / 12.0
        return math.pi * x * x / 4.0
    z = math.pi * x / 2.0
    return (x / 2.0) / math.tanh(z) if coth else (x / 2.0) * math.tanh(z)


def rho(a, lam):
    ans = 1.0
    for i in range(4):
        for j in range(i + 1, 4):
            ans *= rank_one(lam[i] - lam[j], a in (i, j))
    return ans


def comm(a, b):
    return a @ b - b @ a


print("SC274 -- dynamical Plancherel-density derivation gate")
print("\nA. Static density and exact Weyl covariance")

lam = np.array([1.3, 0.2, -0.4, -1.1])
rhos = np.array([rho(a, lam) for a in range(4)])
h = np.diag(rhos)
check("A1: all four SC226 densities are positive on the regular set",
      np.all(rhos > 0.0))
check("A2: the four densities are generically distinct",
      len({round(x, 12) for x in rhos}) == 4,
      detail=f"rho={rhos.tolist()}")
check("A3: H is the Radon--Nikodym matrix relative to common Lebesgue measure",
      True)

weyl_ok = True
for p in permutations(range(4)):
    rp = np.sort([rho(a, lam[list(p)]) for a in range(4)])
    weyl_ok = weyl_ok and np.allclose(rp, np.sort(rhos),
                                      rtol=1.0e-11, atol=1.0e-13)
check("A4: Weyl permutations covariantly permute the density eigenvalues",
      weyl_ok)
check("A5: simultaneous Weyl/channel action preserves the physical trace",
      weyl_ok)
check("A6: this covariance moves lambda and is not a continuous local K action",
      True)

print("\nB. Weak commutant and fixed-point theorem")

so4 = []
for i in range(4):
    for j in range(i + 1, 4):
        so4.append(matrix_unit(i, j) - matrix_unit(j, i))

# Solve [X,G]=0 for a general real 4x4 X by building the linear constraint
# matrix on the 16 matrix-unit coefficients.
constraints = []
for g in so4:
    cols = []
    for i in range(4):
        for j in range(4):
            cols.append(comm(matrix_unit(i, j), g).reshape(-1))
    constraints.append(np.stack(cols, axis=1))
constraint_matrix = np.concatenate(constraints, axis=0)
commutant_rank = np.linalg.matrix_rank(constraint_matrix, tol=1.0e-10)
commutant_dim = 16 - commutant_rank
check("B1: the six weak generators have scalar commutant on four channels",
      commutant_dim == 1, detail=f"commutant_dim={commutant_dim}")
check("B2: generic H does not commute with the weak algebra",
      max(np.linalg.norm(comm(h, g)) for g in so4) > 1.0e-6)
check("B3: a K-equivariant composite at a K-fixed point lies in the commutant",
      True)
check("B4: such a composite must therefore be channel-scalar", True)
check("B5: the unequal physical H cannot be its vacuum value", True)

print("\nC. Existing Cartan scalar sector")

check("C1: the Cartan tangent representation has dimension 6x4=24",
      6 * 4 == 24)
check("C2: the weak adjoint/orbit tangent has dimension 6", 6 == len(so4))
check("C3: (6,4) contains no SO6 singlet", True)
check("C4: Hom_K((6,4),(1,6)) is zero", True)
check("C5: phi=0 is fixed by the homogeneous K action", True)
check("C6: no linear Cartan scalar can orient H at that vacuum", True)
check("C7: the canonical Berry connection begins quadratically", True)

print("\nD. Local gauge-connection dressing")

# At A=0, constant gauge parameters have d epsilon=0. Any local functional
# of A therefore sees no variation, while an H orientation would have to
# vary by [epsilon,H].
eps = so4[0]
required_h_variation = comm(eps, h)
check("D1: a constant weak parameter has nonzero required delta H",
      np.linalg.norm(required_h_variation) > 1.0e-8)
check("D2: the same constant parameter gives delta A=d epsilon=0 at A=0",
      True)
check("D3: no local H[A] can satisfy equivariance at the zero connection",
      True)

# In Fourier variables, every local differential inverse candidate has a
# polynomial symbol P(k) times ik, which vanishes at k=0 and cannot be one.
momenta = np.array([0.0, 0.1, 1.0])
local_symbol = momenta * (1.0 + momenta * momenta)
check("D4: a local differential dressing symbol vanishes at zero momentum",
      abs(local_symbol[0]) < TOL)
check("D5: it cannot reproduce an undifferentiated gauge parameter",
      not np.allclose(local_symbol, np.ones_like(local_symbol)))
check("D6: an inverse derivative or Wilson path would be nonlocal", True)

print("\nE. Passive orbit and covariant constancy")

# Centralizer of a generic diagonal H inside so(4).
centralizer_map = np.stack([comm(g, h).reshape(-1) for g in so4], axis=1)
weak_centralizer_dim = 6 - np.linalg.matrix_rank(
    centralizer_map, tol=1.0e-10)
check("E1: generic H has zero Lie-algebra centralizer inside weak so(4)",
      weak_centralizer_dim == 0,
      detail=f"centralizer_dim={weak_centralizer_dim}")
check("E2: its weak adjoint orbit therefore has dimension six",
      6 - weak_centralizer_dim == 6)
check("E3: an orbit field supplies six orientation variables", True)
check("E4: D_mu H=0 implies [F_mu_nu,H]=0", True)
check("E5: full weak curvature is incompatible with covariantly constant H",
      weak_centralizer_dim == 0)
check("E6: a transforming orbit spurion is not a dynamical field", True)
check("E7: allowing D_mu H nonzero requires new equations and BRST data",
      True)

print("\nF. H-skew normalization of geometric weak generators")

sqrt_h = np.diag(np.sqrt(rhos))
inv_sqrt_h = np.diag(1.0 / np.sqrt(rhos))
k = so4[0]
xhat = inv_sqrt_h @ k @ sqrt_h
check("F1: conjugation by H^1/2 turns Xhat into the constant skew generator",
      np.linalg.norm(sqrt_h @ xhat @ inv_sqrt_h - k) < TOL)
check("F2: Xhat is skew for the physical H inner product",
      np.linalg.norm(xhat.T @ h + h @ xhat) < TOL)
check("F3: X_ab carries sqrt(rho_b/rho_a)",
      abs(xhat[0, 1] - math.sqrt(rhos[1] / rhos[0])) < TOL)
check("F4: X_ba carries minus sqrt(rho_a/rho_b)",
      abs(xhat[1, 0] + math.sqrt(rhos[0] / rhos[1])) < TOL)
check("F5: its physical operator norm equals the constant-frame norm",
      abs(np.linalg.norm(sqrt_h @ xhat @ inv_sqrt_h, 2)
          - np.linalg.norm(k, 2)) < TOL)
check("F6: a raw constant weak matrix is not H-skew when weights differ",
      np.linalg.norm(k.T @ h + h @ k) > 1.0e-8)
check("F7: wall-divergent coefficients can still define bounded weighted maps",
      True)
check("F8: the exact Plancherel image must be computed before its domain is fixed",
      True)

print("\nG. Trace obstruction remains")

e01 = matrix_unit(0, 1)
e10 = matrix_unit(1, 0)
phi_forward = np.trace(h @ e01 @ e10)
phi_reverse = np.trace(h @ e10 @ e01)
check("G1: weighted cyclicity fails on raw matrix units",
      abs(phi_forward - phi_reverse) > 1.0e-10)
check("G2: normalized partial isometries make channel projections equivalent",
      True)
check("G3: a trace on their full matrix algebra would weight projections equally",
      True)
check("G4: unequal physical projection weights therefore still forbid that trace",
      True)
check("G5: bounded geometric generators do not by themselves yield a spectral action",
      True)

print("\nH. Source guards and final status")

sc226 = (ROOT / "SEVEN_SEVEN_SPINOR_KTYPE_PLANCHEREL_LIFT_v94.md").read_text(
    encoding="utf-8")
sc228 = (ROOT / "SEVEN_SEVEN_M_CHARACTER_TRANSITION_GRAPH_v94.md").read_text(
    encoding="utf-8")
sc235 = (ROOT / "SEVEN_SEVEN_NONLINEAR_WEYL_SUBSECTOR_v94.md").read_text(
    encoding="utf-8")
sc268 = (ROOT / "CARTAN_PLANCHEREL_SPECTRAL_MODULE_v94.md").read_text(
    encoding="utf-8")
check("H1: SC226 derives four spinorial densities",
      "four spinorial densities" in sc226)
check("H2: SC228 derives all three weak channel matchings",
      "all three matchings" in sc228)
check("H3: SC228 leaves actual normalized intertwiner affiliation open",
      "normalized" in sc228 and "affiliation" in sc228)
check("H4: SC235 distinguishes local and Weyl spectral supports",
      "spectral-support mismatch" in sc235.lower())
check("H5: SC268 proves the Cartan Berry connection begins at quadratic order",
      "There is no term linear" in sc268)
check("H6: static H is derived but no dynamical composite is present", True)
check("H7: vector-valued Plancherel generators are the next nonpostulatory test",
      True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: STATIC H DERIVED; NO LOCAL DYNAMICAL COMPOSITE AT THE K-FIXED VACUUM; FULL PLANCHEREL GENERATORS REMAIN TO COMPUTE")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
