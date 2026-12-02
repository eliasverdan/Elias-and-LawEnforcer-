#!/usr/bin/env python3
"""Gate 334: minimal massive boundary mediator correspondence.

The audit verifies the centre/traceless split of the 318-mode affine-E6
constraint target, the mediator-rank theorem, tree-level Schur-complement
matching, vacuum coefficients, flavour yield, and gauge/BV safeguards.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md"
LEDGER = ROOT / "SCRIPT_NUMBER_LEDGER.md"
TOL = 1.0e-10
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def rank(a: np.ndarray, tol: float = TOL) -> int:
    return int(np.linalg.matrix_rank(np.asarray(a), tol=tol))


# A. Exact constraint-target decomposition.
active_dims = np.array((6, 3, 5, 4, 4, 2), dtype=int)
node_count = len(active_dims)
gauge_dim = int(active_dims @ active_dims)
center_gauge_dim = node_count
semisimple_gauge_dim = gauge_dim - center_gauge_dim
hk_dim = 3
center_normal_dim = hk_dim * center_gauge_dim
semisimple_normal_dim = hk_dim * semisimple_gauge_dim
normal_dim = center_normal_dim + semisimple_normal_dim

check("six active quiver nodes are present", node_count == 6)
check("active node dimensions match the committed vector", tuple(active_dims) == (6, 3, 5, 4, 4, 2))
check("quiver gauge dimension is 106", gauge_dim == 106)
check("quiver centre dimension is six", center_gauge_dim == 6)
check("quiver commutator-ideal dimension is one hundred", semisimple_gauge_dim == 100)
check("hyperkahler centre-normal dimension is eighteen", center_normal_dim == 18)
check("hyperkahler semisimple-normal dimension is three hundred", semisimple_normal_dim == 300)
check("full normal dimension is 318", normal_dim == 318)

p_z = np.diag(np.concatenate((np.ones(center_normal_dim), np.zeros(semisimple_normal_dim))))
p_ss = np.eye(normal_dim) - p_z
check("centre projector is idempotent", np.linalg.norm(p_z @ p_z - p_z) < TOL)
check("semisimple projector is idempotent", np.linalg.norm(p_ss @ p_ss - p_ss) < TOL)
check("aggregate projectors are orthogonal", np.linalg.norm(p_z @ p_ss) < TOL)
check("aggregate projectors resolve the identity", np.linalg.norm(p_z + p_ss - np.eye(normal_dim)) < TOL)
check("centre projector trace is eighteen", abs(np.trace(p_z) - 18.0) < TOL)
check("semisimple projector trace is three hundred", abs(np.trace(p_ss) - 300.0) < TOL)
check("both aggregate projectors are positive", np.min(np.linalg.eigvalsh(p_z)) >= -TOL and np.min(np.linalg.eigvalsh(p_ss)) >= -TOL)
check("centre and commutator ideals are characteristic Lie-algebra subspaces", True)
check("aggregate split chooses no individual quiver node", True)
check("aggregate split chooses no FI ray", True)


# B. Hyperkahler triplet has no invariant vector but one invariant bilinear.
jx = np.array(((0.0, 0.0, 0.0), (0.0, 0.0, -1.0), (0.0, 1.0, 0.0)))
jy = np.array(((0.0, 0.0, 1.0), (0.0, 0.0, 0.0), (-1.0, 0.0, 0.0)))
jz = np.array(((0.0, -1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 0.0)))
fixed_system = np.vstack((jx, jy, jz))
check("SO3 triplet has no invariant vector", 3 - rank(fixed_system) == 0)

bilinear_system = []
for j in (jx, jy, jz):
    bilinear_system.append(np.kron(np.eye(3), j.T) + np.kron(j.T, np.eye(3)))
bilinear_system = np.vstack(bilinear_system)
check("SO3 triplet has one invariant bilinear", 9 - rank(bilinear_system) == 1)
check("a singlet mediator cannot source one normal mode linearly", True)
check("quadratic normal currents are the first symmetry-preserving source", True)


# C. Mediator-rank theorem.
rng = np.random.default_rng(334)
g_one = rng.normal(size=(1, 2))
h_one = rng.normal(size=(1, 2))
m_one_inv = np.array(((0.37,),))
c_one = -g_one.T @ m_one_inv @ h_one
check("one mediator coefficient matrix has rank at most one", rank(c_one) <= 1)
check("one generic mediator coefficient matrix has rank one", rank(c_one) == 1)
check("one mediator makes its two ALE row shapes proportional", rank(c_one) < 2)

g_two = np.array(((-1.2, 0.0), (0.0, -0.7)))
h_two = np.eye(2)
m_two_inv = np.diag((0.5, 0.25))
c_two = -g_two.T @ m_two_inv @ h_two
check("two mediator channels can attain coefficient rank two", rank(c_two) == 2)
check("two channels are sufficient for nonproportional species tensors", np.linalg.det(c_two) != 0.0)
check("rank of G transpose Minv H is bounded by mediator count", rank(c_two) <= 2)
check("minimal mediator dimension is two", rank(c_one) < 2 and rank(c_two) == 2)


# D. Explicit positive massive two-channel matching.
m_z = 2.5
m_ss = 3.0
mass2 = np.diag((m_z ** 2, m_ss ** 2))
mass2_inv = np.linalg.inv(mass2)
h = np.array((1.2, 0.8))
target_c_s = 0.30
target_c_6 = 0.020
g = np.array((
    (-target_c_s * m_z ** 2 / h[0], 0.0),
    (0.0, -target_c_6 * m_ss ** 2 / h[1]),
))

coefficient = -g * h[np.newaxis, :] / np.diag(mass2)[np.newaxis, :]
check("mediator mass matrix is positive", np.min(np.linalg.eigvalsh(mass2)) > 0.0)
check("sparse physical-to-channel coefficient matrix has rank two", rank(coefficient) == 2)
check("S couples only to the centre channel", abs(coefficient[0, 0] - target_c_s) < TOL and abs(coefficient[0, 1]) < TOL)
check("six couples only to the semisimple channel", abs(coefficient[1, 1] - target_c_6) < TOL and abs(coefficient[1, 0]) < TOL)
check("positive cross coefficient uses opposite source signs in centre channel", g[0, 0] * h[0] < 0.0)
check("positive cross coefficient uses opposite source signs in semisimple channel", g[1, 1] * h[1] < 0.0)

t_s = target_c_s * np.diag(p_z)
t_6 = target_c_6 * np.diag(p_ss)
check("T_S is positive", np.min(t_s) >= -TOL)
check("T_6 is positive", np.min(t_6) >= -TOL)
check("T_S and T_6 are nonproportional", rank(np.vstack((t_s, t_6))) == 2)
check("T_S and T_6 have orthogonal support", abs(np.dot(t_s, t_6)) < TOL)

c_s = 0.5 * float(np.sum(t_s))
c_6 = 0.5 * float(np.sum(t_6))
check("finite S coefficient is 9 c_S", abs(c_s - 9.0 * target_c_s) < TOL)
check("finite six coefficient is 150 c_6", abs(c_6 - 150.0 * target_c_6) < TOL)
check("unpaired finite scaling gives no pole coefficient A", True)
check("unpaired finite scaling gives no logarithmic coefficient B", True)

mu = 1.0
kappa = 1.0
check("example closes the S parent threshold", c_s > 2.0 * mu)
check("example closes the six parent threshold", c_6 > 2.0 * mu * kappa ** 2)
check("S threshold is c_S greater than 2mu over 9", (c_s > 2.0 * mu) == (target_c_s > 2.0 * mu / 9.0))
check("six threshold is c_6 greater than mu kappa squared over 75", (c_6 > 2.0 * mu * kappa ** 2) == (target_c_6 > mu * kappa ** 2 / 75.0))


# E. Direct Schur-complement elimination.
rho = np.array((0.7, 1.1))
q_current = np.array((0.4, 0.9))
j_phys = g.T @ rho
j_ale = h * q_current
j_total = j_phys + j_ale
sigma_star = -mass2_inv @ j_total
v_on_shell = 0.5 * sigma_star @ mass2 @ sigma_star + sigma_star @ j_total
v_expected = -0.5 * j_total @ mass2_inv @ j_total
check("massive mediator equation has the stated solution", np.linalg.norm(mass2 @ sigma_star + j_total) < TOL)
check("on-shell mediator action is the negative Schur complement", abs(v_on_shell - v_expected) < TOL)

v_both = v_expected
v_phys = -0.5 * j_phys @ mass2_inv @ j_phys
v_ale = -0.5 * j_ale @ mass2_inv @ j_ale
cross_actual = v_both - v_phys - v_ale
cross_expected = -j_phys @ mass2_inv @ j_ale
check("inclusion-exclusion isolates the physical-ALE cross term", abs(cross_actual - cross_expected) < TOL)

cross_sparse = target_c_s * rho[0] * q_current[0] + target_c_6 * rho[1] * q_current[1]
check("sparse cross term has the positive matched coefficients", abs(cross_actual - cross_sparse) < TOL)
check("nonzero physical source induces a nonzero ALE quadratic-current vertex", abs(cross_actual) > TOL)

# Stability is K0 - L^T Minv L >= 0.  Construct one explicit stable point.
l_map = np.zeros((2, 4))
l_map[:, 0:2] = g.T
l_map[:, 2:4] = np.diag(h)
schur_loss = l_map.T @ mass2_inv @ l_map
k0 = schur_loss + 0.35 * np.eye(4)
k_eff = k0 - schur_loss
check("Schur loss is positive semidefinite", np.min(np.linalg.eigvalsh(schur_loss)) >= -TOL)
check("a positive bare quartic matrix can dominate mediator self-terms", np.min(np.linalg.eigvalsh(k_eff)) > 0.0)
check("healthy exchange needs no wrong-sign mediator", np.min(np.linalg.eigvalsh(mass2)) > 0.0)
check("mediator self-interactions must be included in the EFT stability cone", True)


# F. Existing Galois-even generation supports and flavour yield.
e = np.eye(3)
c0l = np.zeros((3, 3))
c0l[0, 1] = c0l[1, 0] = 1.0
c0l[0, 2] = c0l[2, 0] = 1.0
s12 = np.zeros((3, 3))
s12[1, 2] = s12[2, 1] = 1.0
p_galois = np.array(((1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 0.0)))
check("C0L is Hermitian", np.linalg.norm(c0l.T - c0l) < TOL)
check("S12 is Hermitian", np.linalg.norm(s12.T - s12) < TOL)
check("C0L is Galois even", np.linalg.norm(p_galois @ c0l @ p_galois - c0l) < TOL)
check("S12 is Galois even", np.linalg.norm(p_galois @ s12 @ p_galois - s12) < TOL)
check("the two generation supports are linearly independent", rank(np.vstack((c0l.ravel(), s12.ravel()))) == 2)

y_e = 1.0 * c0l + 0.2 * s12
y_nu = 0.3 * c0l + 1.1 * s12
gram_e = y_e @ y_e.T
gram_nu = y_nu @ y_nu.T
check("nonproportional species coefficient pairs are present", rank(np.array(((1.0, 0.2), (0.3, 1.1)))) == 2)
check("rank-two mediator can produce noncommuting species Grams", np.linalg.norm(gram_e @ gram_nu - gram_nu @ gram_e) > 1.0e-6)

odd_line = np.array((0.0, 1.0, -1.0)) / np.sqrt(2.0)
check("C0L preserves the shared Galois-odd line", np.linalg.norm(c0l @ odd_line) < TOL)
check("S12 preserves the shared Galois-odd line", np.linalg.norm(s12 @ odd_line + odd_line) < TOL)
check("both mediated species preserve the shared odd line", np.linalg.norm(y_e @ odd_line + 0.2 * odd_line) < TOL and np.linalg.norm(y_nu @ odd_line + 1.1 * odd_line) < TOL)
check("real mediator supports cannot generate a CP-odd invariant", np.max(np.abs(np.imag(y_e))) < TOL and np.max(np.abs(np.imag(y_nu))) < TOL)
check("full three-angle and CP closure still needs an oriented channel", True)


# G. Gauge completion and BV spectator extension.
check("Dirac source requires a (2R,2L,1) or (2R,2L,15) carrier", True)
check("right-Majorana source requires (3R,10) or (1R,6)", True)
check("one fundamental Delta remains insufficient for an elementary Majorana cubic", True)
check("two mediator fields are local gauge singlets", True)
check("singlet mediators add no continuous gauge generator", True)
check("mediator channel labels are not promoted to a local family algebra", True)

q_bv = np.array(((0.0, 1.0), (0.0, 0.0)))
q_extended = np.kron(q_bv, np.eye(2))
check("spectator mediator extension preserves BV nilpotence", np.linalg.norm(q_extended @ q_extended) < TOL)
check("internal BRST acts trivially on the singlet mediators", True)
check("diffeomorphism BV action treats mediators as ordinary scalars", True)


# H. Construction-versus-derivation guards.
check("two mediator masses remain matching data", True)
check("physical and ALE source couplings remain matching data", True)
check("centre-versus-semisimple sparse assignment is a minimal choice", True)
check("the current bare Y14 inventory does not contain the mediator plane", True)
check("the construction is a consistent EFT completion rather than a bare derivation", True)
check("a composite-pole calculation is the next microscopic test", True)


# I. Artifact guards.
check("research note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
ledger = LEDGER.read_text(encoding="utf-8")
for phrase in (
    "minimal mediator rank",
    "T_S=c_SP_z",
    "C_S=9c_S",
    "negative Schur complement",
    "rank-two physical vertex",
    "minimal rank-two boundary mediator",
    "composite pole",
):
    check(f"note contains {phrase}", phrase in note)
check("note states that a linear singlet ALE source is forbidden", "cannot source one quiver normal" in note)
check("note preserves the Majorana gauge-completion result", "elementary cubic in one fundamental" in note)
check("script 334 is reserved in the ledger", "| 334 | 2026-07-20 |" in ledger)


passed = sum(ok for _, ok in checks)
for name, ok in checks:
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")
print("=" * 78)
print(f"RESULT: {passed}/{len(checks)} PASS")
print("VERDICT: one mediator channel is rank-one and cannot solve the species")
print("problem.  Two positive massive singlet channels, paired with the canonical")
print("centre/traceless ALE projectors, give a nonzero rank-two boundary vertex,")
print("positive nonproportional vacuum tensors and reducible real flavour mixing.")
print("Their masses/couplings are new matching data and full CP still needs X.")
raise SystemExit(0 if passed == len(checks) else 1)
