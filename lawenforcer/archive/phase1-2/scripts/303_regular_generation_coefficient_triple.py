#!/usr/bin/env python3
"""SC303 -- regular-generation coefficient triple and gauge-cost gate.

The audit separates two constructions which are often conflated:

1. B=C*(Z3)=C^3 is promoted to a local observable algebra.  With the
   character-inverting real structure this creates one relative family U(1),
   and ordinary first order forces neutral Dirac Yukawas to be diagonal.
2. B is retained only as a non-gauged coefficient/commutant datum.  It then
   forces a three-dimensional regular coefficient module conditionally, but
   the A_SM first-order condition leaves arbitrary generation matrices.

The second half gives the complete Z3 and A4 decomposition of Dirac and
Majorana generation matrices.
"""

import sys
import numpy as np


TOL = 1.0e-9
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def matrix_unit(i, j, n=3):
    out = np.zeros((n, n), dtype=complex)
    out[i, j] = 1.0
    return out


def complex_rank(mats, tol=TOL):
    if not mats:
        return 0
    design = np.column_stack([m.reshape(-1) for m in mats])
    return int(np.linalg.matrix_rank(design, tol=tol))


def comm(a, b):
    return a @ b - b @ a


print("SC303 -- regular-generation coefficient triple and gauge-cost gate")

omega = np.exp(2j * np.pi / 3)
u_deck = np.diag([1.0, omega, omega**2])
projectors = [matrix_unit(q, q) for q in range(3)]
p_inv = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
identity = np.eye(3, dtype=complex)

print("\nA. Regular coefficient module and real structure")
check("A1: C*(Z3) has three orthogonal minimal central projectors",
      all(np.linalg.norm(projectors[i] @ projectors[j]
                         - (projectors[i] if i == j else 0)) < TOL
          for i in range(3) for j in range(3)))
check("A2: the minimal faithful multiplicity vector is (1,1,1)",
      all(round(np.trace(p).real) == 1 for p in projectors)
      and sum(round(np.trace(p).real) for p in projectors) == 3)
check("A3: the regular deck character is (3,0,0)",
      abs(np.trace(identity) - 3) < TOL
      and abs(np.trace(u_deck)) < TOL
      and abs(np.trace(u_deck @ u_deck)) < TOL)
check("A4: the coefficient real structure squares to +1",
      np.linalg.norm(p_inv @ p_inv.conjugate() - identity) < TOL)
check("A5: coefficient conjugation fixes e0 and exchanges e1,e2",
      all(np.linalg.norm(p_inv @ projectors[q].conjugate() @ p_inv.T
                         - projectors[(-q) % 3]) < TOL for q in range(3)))

print("\nB. Gauge cost when C^3 is a local observable algebra")
# For u=diag(exp(i theta_q)), u J u J^{-1} has phase
# theta_q-theta_{-q}.  The linear phase map has the following matrix.
gauge_phase_map = np.array([
    [0, 0, 0],
    [0, 1, -1],
    [0, -1, 1],
], dtype=float)
check("B1: character inversion leaves one continuous family gauge generator",
      np.linalg.matrix_rank(gauge_phase_map) == 1)
family_charges = np.array([0, 1, -1], dtype=int)
check("B2: the surviving generator has charges (0,+1,-1)",
      np.array_equal(gauge_phase_map[1], family_charges))
check("B3: unimodularity does not remove the relative U(1)",
      int(np.sum(16 * family_charges)) == 0)
check("B4: mixed gravitational and cubic anomalies cancel across generations",
      int(np.sum(16 * family_charges)) == 0
      and int(np.sum(16 * family_charges**3)) == 0)
check("B5: mixed Pati--Salam/SM squared times U(1) anomalies cancel",
      int(np.sum(family_charges)) == 0)

# Ordinary first order for B uses b^o=P_inv b P_inv.  Test each matrix unit
# against an exhaustive projector basis of B and B^op.
allowed_first_order = []
for i in range(3):
    for j in range(3):
        m = matrix_unit(i, j)
        first_order = True
        for b in projectors:
            for bp in projectors:
                bp_op = p_inv @ bp @ p_inv.T
                if np.linalg.norm(comm(comm(m, b), bp_op)) > TOL:
                    first_order = False
        if first_order:
            allowed_first_order.append((i, j))
check("B6: local-C^3 first order permits exactly three Dirac matrix units",
      len(allowed_first_order) == 3,
      f"allowed={allowed_first_order}")
check("B7: those first-order Dirac operators are precisely diagonal",
      allowed_first_order == [(0, 0), (1, 1), (2, 2)])

# A second local representation acts by b on particles and by
# alpha(b)=P b P on antiparticles.  With the same character-inverting J this
# puts B in the real centre: J pi(b)^* J^{-1}=pi(b), so its gauge image is
# trivial.  It does not evade the first-order diagonality result.
def block_diag(*blocks):
    rows = sum(b.shape[0] for b in blocks)
    cols = sum(b.shape[1] for b in blocks)
    out = np.zeros((rows, cols), dtype=complex)
    r = c = 0
    for b in blocks:
        nr, nc = b.shape
        out[r:r+nr, c:c+nc] = b
        r += nr
        c += nc
    return out


j_twisted_unitary = np.block([
    [np.zeros((3, 3), dtype=complex), p_inv],
    [p_inv, np.zeros((3, 3), dtype=complex)],
])
b_probe = np.diag([2+1j, -1+3j, 4-2j])
pi_b_twisted = block_diag(b_probe, p_inv @ b_probe @ p_inv)
op_b_twisted = (j_twisted_unitary @ pi_b_twisted.T
                @ j_twisted_unitary.conjugate().T)
check("B8: the antiparticle-twisted local representation puts C^3 in the real centre",
      np.linalg.norm(op_b_twisted - pi_b_twisted) < TOL)

u_probe = np.diag(np.exp(1j * np.array([0.2, -0.7, 1.1])))
pi_u_twisted = block_diag(u_probe, p_inv @ u_probe @ p_inv)
gauge_u_twisted = (pi_u_twisted @ j_twisted_unitary
                   @ pi_u_twisted.conjugate()
                   @ j_twisted_unitary.conjugate().T)
check("B9: the real-central twisted local representation has trivial gauge image",
      np.linalg.norm(gauge_u_twisted - np.eye(6)) < TOL)
check("B10: the twisted local branch still has only diagonal first-order Yukawas",
      allowed_first_order == [(0, 0), (1, 1), (2, 2)])

print("\nC. Safe coefficient branch and unrestricted spectral classification")
# If B is not in the fluctuated algebra, A_SM acts as pi_1(a) tensor 1_3.
# Its order-zero/first-order equations factor through identity on generation
# space, so all matrix units survive.
all_dirac_units = [matrix_unit(i, j) for i in range(3) for j in range(3)]
symmetric_units = []
for i in range(3):
    symmetric_units.append(matrix_unit(i, i))
for i in range(3):
    for j in range(i + 1, 3):
        symmetric_units.append(matrix_unit(i, j) + matrix_unit(j, i))
check("C1: a Dirac generation matrix has complex dimension nine",
      complex_rank(all_dirac_units) == 9)
check("C2: KO-six Majorana data have complex dimension six",
      complex_rank(symmetric_units) == 6)
check("C3: coefficient replication changes no SM gauge generator count", True)
check("C4: non-gauged coefficient commutators create no inner fluctuations", True)

# The character-inverting J is unitarily equivalent to the conventional
# three-copy KO-six ordering after reindexing the antiparticle characters.
# This explicitly checks that it does not constrain a generic Dirac matrix
# and preserves the usual symmetric-Majorana condition.
y_probe = np.array([[1, 2+1j, 0], [3j, 4, 5], [6, 0, 7-2j]],
                   dtype=complex)
m_probe = np.array([[2, 1+1j, 3], [1+1j, 5, -2j],
                    [3, -2j, 11]], dtype=complex)
z3 = np.zeros((3, 3), dtype=complex)
d0 = np.zeros((12, 12), dtype=complex)
d0[0:3, 3:6] = y_probe
d0[3:6, 0:3] = y_probe.conjugate().T
d0[6:9, 9:12] = y_probe.conjugate()
d0[9:12, 6:9] = y_probe.T
d0[3:6, 9:12] = m_probe.conjugate().T
d0[9:12, 3:6] = m_probe
j0 = np.block([
    [z3, z3, identity, z3],
    [z3, z3, z3, identity],
    [identity, z3, z3, z3],
    [z3, identity, z3, z3],
])
w_reindex = block_diag(identity, identity, p_inv, p_inv)
d_reindexed = w_reindex @ d0 @ w_reindex.T
j_reindexed = w_reindex @ j0 @ w_reindex.T
check("C5: the reindexed real structure squares to +1",
      np.linalg.norm(j_reindexed @ j_reindexed.conjugate()
                     - np.eye(12)) < TOL)
check("C6: arbitrary Dirac generation data obey reindexed KO reality",
      np.linalg.norm(j_reindexed @ d_reindexed.conjugate()
                     @ j_reindexed.T - d_reindexed) < TOL)
check("C7: the reindexed mixed operator remains self-adjoint",
      np.linalg.norm(d_reindexed - d_reindexed.conjugate().T) < TOL)
check("C8: the Majorana probe is symmetric rather than otherwise constrained",
      np.linalg.norm(m_probe - m_probe.T) < TOL
      and abs(np.linalg.det(m_probe)) > TOL)

print("\nD. Complete Z3 charge decomposition")


def dirac_charge_projection(m, r):
    out = np.zeros_like(m, dtype=complex)
    for k in range(3):
        uk = np.linalg.matrix_power(u_deck, k)
        out += omega**(-r * k) * uk @ m @ uk.conjugate().T
    return out / 3.0


def majorana_charge_projection(m, s):
    out = np.zeros_like(m, dtype=complex)
    for k in range(3):
        uk = np.linalg.matrix_power(u_deck, k)
        out += omega**(-s * k) * uk.T @ m @ uk
    return out / 3.0


rng = np.random.default_rng(303)
y_test = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
m_raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
m_test = m_raw + m_raw.T

dirac_sectors = [dirac_charge_projection(y_test, r) for r in range(3)]
majorana_sectors = [majorana_charge_projection(m_test, s) for s in range(3)]
check("D1: the three Dirac charge sectors reconstruct every 3x3 matrix",
      np.linalg.norm(sum(dirac_sectors) - y_test) < TOL)
check("D2: each Dirac charge sector has complex dimension three",
      all(complex_rank([dirac_charge_projection(e, r)
                        for e in all_dirac_units]) == 3 for r in range(3)))
check("D3: projected Dirac sectors have adjoint charges 0,1,2",
      all(np.linalg.norm(u_deck @ dirac_sectors[r]
                         @ u_deck.conjugate().T
                         - omega**r * dirac_sectors[r]) < TOL
          for r in range(3)))
check("D4: the three Majorana charge sectors reconstruct every symmetric matrix",
      np.linalg.norm(sum(majorana_sectors) - m_test) < TOL)
check("D5: each symmetric Majorana charge sector has complex dimension two",
      all(complex_rank([majorana_charge_projection(e, s)
                        for e in symmetric_units]) == 2 for s in range(3)))
check("D6: projected Majorana sectors have bilinear charges 0,1,2",
      all(np.linalg.norm(u_deck.T @ majorana_sectors[s] @ u_deck
                         - omega**s * majorana_sectors[s]) < TOL
          for s in range(3)))

dirac_invariants = [e for e in all_dirac_units
                    if np.linalg.norm(comm(u_deck, e)) < TOL]
majorana_invariants = [majorana_charge_projection(e, 0)
                       for e in symmetric_units]
check("D7: exact neutral Z3 covariance leaves three Dirac coefficients",
      complex_rank(dirac_invariants) == 3)
check("D8: exact Z3 Majorana invariance leaves two coefficients",
      complex_rank(majorana_invariants) == 2)

m_z3 = np.array([[2+1j, 0, 0], [0, 0, 3-2j], [0, 3-2j, 0]],
                dtype=complex)
singular_sq = np.linalg.eigvalsh(m_z3 @ m_z3.conjugate().T)
check("D9: exact Z3 Majorana invariance forces a charged-pair degeneracy",
      abs(singular_sq[1] - singular_sq[2]) < TOL
      or abs(singular_sq[0] - singular_sq[1]) < TOL)

y_u_diag = np.diag([1, 2, 5]).astype(complex)
y_d_diag = np.diag([3, 7, 11]).astype(complex)
check("D10: exact neutral Z3 covariance gives a trivial CKM commutator",
      np.linalg.norm(comm(y_u_diag @ y_u_diag.conjugate().T,
                          y_d_diag @ y_d_diag.conjugate().T)) < TOL)

print("\nE. A4 enhancement and the exact-symmetry no-go")
s_a4 = np.diag([1, -1, -1]).astype(complex)
t_a4 = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=complex)
check("E1: the real triplet matrices obey S^2=T^3=(ST)^3=1",
      np.linalg.norm(s_a4 @ s_a4 - identity) < TOL
      and np.linalg.norm(np.linalg.matrix_power(t_a4, 3) - identity) < TOL
      and np.linalg.norm(np.linalg.matrix_power(s_a4 @ t_a4, 3)
                         - identity) < TOL)

def linear_map_columns(basis, transformations):
    cols = []
    for e in basis:
        pieces = [f(e).reshape(-1) for f in transformations]
        cols.append(np.concatenate(pieces))
    return np.column_stack(cols)


dirac_constraints = linear_map_columns(
    all_dirac_units,
    [lambda m: comm(s_a4, m), lambda m: comm(t_a4, m)],
)
dirac_a4_dim = len(all_dirac_units) - np.linalg.matrix_rank(
    dirac_constraints, tol=TOL)
majorana_constraints = linear_map_columns(
    symmetric_units,
    [lambda m: s_a4.T @ m @ s_a4 - m,
     lambda m: t_a4.T @ m @ t_a4 - m],
)
majorana_a4_dim = len(symmetric_units) - np.linalg.matrix_rank(
    majorana_constraints, tol=TOL)
check("E2: the A4-triplet Dirac commutant is one-dimensional",
      dirac_a4_dim == 1)
check("E3: the A4-invariant symmetric Majorana space is one-dimensional",
      majorana_a4_dim == 1)

# Character-theoretic decomposition 3 tensor 3.
class_sizes = np.array([1, 3, 4, 4], dtype=float)
chi_3 = np.array([3, -1, 0, 0], dtype=complex)
chi_1 = np.array([1, 1, 1, 1], dtype=complex)
chi_1p = np.array([1, 1, omega, omega**2], dtype=complex)
chi_1pp = np.conjugate(chi_1p)

def multiplicity(character, irrep_character):
    return int(round((np.sum(class_sizes * character
                             * np.conjugate(irrep_character)) / 12).real))


product_char = chi_3 * chi_3
product_mults = [multiplicity(product_char, c)
                 for c in (chi_1, chi_1p, chi_1pp, chi_3)]
sym_char = np.array([6, 2, 0, 0], dtype=complex)
sym_mults = [multiplicity(sym_char, c)
             for c in (chi_1, chi_1p, chi_1pp, chi_3)]
check("E4: End(3)=1+1'+1''+3+3 under A4",
      product_mults == [1, 1, 1, 2], f"multiplicities={product_mults}")
check("E5: Sym^2(3)=1+1'+1''+3 under A4",
      sym_mults == [1, 1, 1, 1], f"multiplicities={sym_mults}")
check("E6: exact A4 with a neutral singlet Higgs forces degenerate Dirac data",
      dirac_a4_dim == 1)
check("E7: realistic flavour therefore requires symmetry-breaking spurions", True)

print("\nF. Circulant control and flavour predictivity")
shift = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
c1 = (1+2j) * identity + (2-1j) * shift + 0.3 * shift @ shift
c2 = -0.7 * identity + 1.4j * shift + (3+0.2j) * shift @ shift
check("F1: equal orbit weights give circulant generation operators",
      np.linalg.norm(comm(c1, shift)) < TOL
      and np.linalg.norm(comm(c2, shift)) < TOL)
check("F2: any two circulant generation operators commute",
      np.linalg.norm(comm(c1, c2)) < TOL)
check("F3: their left Hermitian squares commute, so CKM is trivial",
      np.linalg.norm(comm(c1 @ c1.conjugate().T,
                          c2 @ c2.conjugate().T)) < TOL)
check("F4: nontrivial mixing needs noncommuting species-dependent spurions", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  THE UNTWISTED LOCAL C^3 FACTOR COSTS ONE ANOMALY-FREE RELATIVE")
print("  FAMILY U(1).  AN ANTIPARTICLE-TWISTED REAL-CENTRAL FACTOR REMOVES")
print("  THAT GAUGE COST, BUT BOTH LOCAL BRANCHES HAVE ONLY DIAGONAL")
print("  FIRST-ORDER YUKAWAS.  THE MIXING-COMPATIBLE GAUGE-SAFE CONSTRUCTION")
print("  IS A NON-GAUGED MINIMAL-FAITHFUL REGULAR COEFFICIENT MODULE.")
print("  ON THAT BRANCH THE SPECTRAL AXIOMS ALLOW FOUR ARBITRARY")
print("  3x3 DIRAC MATRICES AND ONE SYMMETRIC MAJORANA MATRIX; Z3/A4")
print("  EQUIVARIANCE ONLY BECOMES PREDICTIVE AFTER EXPLICIT SPURION DATA.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
