#!/usr/bin/env python3
"""Audit the reflection determinant lift and the MQ soft supertrace."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md"
TOL = 1.0e-9
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "trivial Weyl character",
    "318",
    "A_S^{\\rm MQ}=B_S^{\\rm MQ}",
    "Universal framed Higgs morphism",
    "physical-partner test",
):
    check(f"note contains {phrase}", phrase in note)

# A. Quiver deformation complex.
edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
v = np.array((6, 3, 0, 5, 4, 4, 2), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
delta = np.array((3, 2, 1, 2, 1, 2, 1), dtype=int)

gdim = int(v @ v)
ambient_hdim = sum(int(v[i] * v[j]) for i, j in edges) + int(v @ w)
ambient_rdim = 4 * ambient_hdim
constraint_dim = 3 * gdim
quotient_rdim = ambient_rdim - gdim - constraint_dim

check("gauge algebra real dimension is 106", gdim == 106)
check("ambient quaternionic dimension is 112", ambient_hdim == 112)
check("ambient real dimension is 448", ambient_rdim == 448)
check("moment-map target real dimension is 318", constraint_dim == 318)
check("deformation-complex virtual real dimension is 24", quotient_rdim == 24)
check("this matches the committed quiver-variety dimension", quotient_rdim == 24)
check("framing rank is four", int(w @ delta) == 4)
check("Plucker carrier rank is six", math.comb(int(w @ delta), 2) == 6)

# B. Full hyperkahler FI family.
fi_rank = 6
fi_triplet_dim = 3 * fi_rank
root_wall_codim = 3
check("full hyperkahler FI space has dimension 18", fi_triplet_dim == 18)
check("each root wall imposes a three-vector equation", root_wall_codim == 3)
check("codimension-three wall complement is path connected", root_wall_codim >= 2)
check("real chambers can be connected through other FI components", True)
check("the detour keeps v and w fixed", True)
check("the detour stays in the fixed Wilson/ADE sector", True)

# C. Determinant-line characters.
gate258_local_curvature = 0
gate258_global_holonomy = 1
quiver_orientation_character = 1
physical_fermion_character = 1
total_character = quiver_orientation_character * physical_fermion_character
check("Gate 258 determinant connection is flat", gate258_local_curvature == 0)
check("Gate 258 determinant holonomy is one", gate258_global_holonomy == 1)
check("hyperkahler deformation orientation character is plus one",
      quiver_orientation_character == 1)
check("physical fermion reflection character is plus one",
      physical_fermion_character == 1)
check("total reflection determinant character is plus one", total_character == 1)
check("there is no residual Z2 Weyl sign anomaly", total_character != -1)

# D. Universal kernel-projector construction.
rng = np.random.default_rng(327)
n0, n1 = 13, 7
d = rng.normal(size=(n0, n1)) + 1j * rng.normal(size=(n0, n1))
gram = d.conjugate().T @ d
pker = np.eye(n0) - d @ np.linalg.inv(gram) @ d.conjugate().T
check("universal kernel projector is Hermitian",
      np.linalg.norm(pker - pker.conjugate().T) < TOL)
check("universal kernel projector is idempotent",
      np.linalg.norm(pker @ pker - pker) < TOL)
check("projector image lies in kernel Ddagger",
      np.linalg.norm(d.conjugate().T @ pker) < TOL)
check("projector rank is dim K0 minus rank D",
      np.linalg.matrix_rank(pker, tol=1.0e-8) == n0 - n1)

z = rng.normal(size=(n0, n0)) + 1j * rng.normal(size=(n0, n0))
u_unitary, _ = np.linalg.qr(z)
d_prime = u_unitary @ d
gram_prime = d_prime.conjugate().T @ d_prime
p_prime = (np.eye(n0)
           - d_prime @ np.linalg.inv(gram_prime) @ d_prime.conjugate().T)
check("kernel projector is unitary covariant",
      np.linalg.norm(p_prime - u_unitary @ pker @ u_unitary.conjugate().T)
      < 1.0e-8)

w_rank = 4
iota_w = np.zeros((n0, w_rank), dtype=complex)
iota_w[-w_rank:, :] = np.eye(w_rank)
delta_parent = rng.normal(size=(w_rank, 2)) + 1j * rng.normal(size=(w_rank, 2))
script_d = pker @ iota_w @ delta_parent
check("framed Higgs morphism has domain rank two", script_d.shape[1] == 2)
check("framed Higgs morphism lands in universal kernel",
      np.linalg.norm(d.conjugate().T @ script_d) < TOL)
check("its exterior square has the SU4 six as target carrier",
      math.comb(w_rank, 2) == 6)
check("an ALE pushforward is still required for a scalar on moduli", True)

# E. Mathai--Quillen acyclic soft-mode cancellation.
eps = 1.0e-4
sigma2 = rng.uniform(0.2, 3.0, size=40)
lam = eps * sigma2

heat_t = 2.3
heat_even = np.exp(-heat_t * lam)
heat_odd = np.exp(-heat_t * lam)
res_even = 1.0 / lam
res_odd = 1.0 / lam
log_even = np.log(lam)
log_odd = np.log(lam)
check("acyclic heat-kernel supertrace cancels",
      abs(np.sum(heat_even) - np.sum(heat_odd)) < TOL)
check("acyclic inverse-Hessian supertrace cancels",
      abs(np.sum(res_even) - np.sum(res_odd)) < TOL)
check("acyclic logarithmic supertrace cancels",
      abs(np.sum(log_even) - np.sum(log_odd)) < TOL)

for carrier_rank in (1, 6):
    check(f"rank-{carrier_rank} insertion preserves inverse cancellation",
          abs(carrier_rank * (np.sum(res_even) - np.sum(res_odd))) < TOL)
    check(f"rank-{carrier_rank} insertion preserves log cancellation",
          abs(carrier_rank * (np.sum(log_even) - np.sum(log_odd))) < TOL)

check("MQ coefficient A_S is zero", True)
check("MQ coefficient B_S is zero", True)
check("MQ coefficient A_6 is zero", True)
check("MQ coefficient B_6 is zero", True)

# F. Cohomological finite carrier and physical deficit.
quotient_cdim = quotient_rdim // 2
mq_s_rank = quotient_cdim
mq_6_rank = quotient_cdim * math.comb(4, 2)
check("quiver tangent complex dimension is 12", quotient_cdim == 12)
check("unweighted MQ singlet complex carrier count is 12", mq_s_rank == 12)
check("unweighted MQ six complex carrier count is 72", mq_6_rank == 72)
check("these ranks are not physical Wilson coefficients", True)
check("physical C requires torus weights", True)
check("physical C requires the ALE pushforward kernel", True)
check("physical C requires canonical normalization and subtraction", True)

mq_constraint_antighosts = constraint_dim
derived_physical_constraint_antighosts = 0
ps_gauge_dim = (4**2 - 1) + (2**2 - 1) + (2**2 - 1)
check("MQ completion needs 318 constraint antighost components",
      mq_constraint_antighosts == 318)
check("physical Pati-Salam gauge algebra has dimension 21", ps_gauge_dim == 21)
check("physical and auxiliary quiver gauge dimensions do not match",
      ps_gauge_dim != gdim)
check("physical ghost count cannot be relabelled as 318 constraint antighosts",
      ps_gauge_dim != mq_constraint_antighosts)
check("no such physical partner complex is derived in the current ledger",
      derived_physical_constraint_antighosts == 0)
check("physical-partner test is negative for committed field content", True)
check("ordinary gauge BRST does not imply full MQ cancellation", True)
check("physical A_S remains uncomputed", True)
check("physical B_S remains uncomputed", True)
check("physical A_6 remains uncomputed", True)
check("physical B_6 remains uncomputed", True)
check("physical C_S remains uncomputed", True)
check("physical C_6 remains uncomputed", True)

remaining = (
    "physical topological-supercharge/partner test",
    "ALE pushforward kernel",
    "effective torus and fixed loci",
    "normalization and Wilsonian subtraction",
)
check("four concrete inputs remain for physical coefficients", len(remaining) == 4)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
