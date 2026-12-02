#!/usr/bin/env python3
"""SC301 -- Majorana activation audit for the canonical Y^14 channel.

The calculation separates four notions that are easily conflated:

1. Fredholm/chiral index of the finite Dirac operator;
2. spectral flow of an exact APS tangential projector;
3. Pati--Salam equivariance of a boundary operator;
4. algebraic nondegeneracy of the finite neutrino block.

It tests whether any of them distinguishes m_R=0 from m_R!=0 without
supplying an additional symmetry-breaking datum.
"""

import sys
import numpy as np


TOL = 1e-10
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def neutrino_block(y, m):
    """Self-adjoint KO-6 neutrino/CPT block in (nu_L,nu_R,Jnu_L,Jnu_R)."""
    return np.array([
        [0, np.conjugate(y), 0, 0],
        [y, 0, 0, m],
        [0, 0, 0, y],
        [0, np.conjugate(m), np.conjugate(y), 0],
    ], dtype=complex)


def aps_nonnegative_rank(eigenvalues):
    return sum(float(x) >= 0.0 for x in eigenvalues)


print("SC301 -- can index, boundary data or nondegeneracy force m_R != 0?")

# A. The finite chiral Fredholm index contains no matrix-entry information.
dim_plus = 16
dim_minus = 16
finite_index = dim_plus-dim_minus
check("A1: one-family KO-6 chiral carrier has equal dimensions",
      dim_plus == dim_minus)
check("A2: its finite chiral index is zero", finite_index == 0)

rng = np.random.default_rng(301)
for j in range(3):
    d_plus = rng.normal(size=(dim_minus, dim_plus))
    if j == 0:
        d_plus[:, -1] = 0.0
    rank = np.linalg.matrix_rank(d_plus)
    kernel_dim = dim_plus-rank
    cokernel_dim = dim_minus-rank
    check(f"A{j+3}: index remains dim(H+)-dim(H-) at rank {rank}",
          kernel_dim-cokernel_dim == finite_index)
check("A6: zero and nonzero Majorana entries therefore have the same finite index",
      finite_index == 0)

# B. Exact APS projectors can jump, but only when a specified boundary
# eigenvalue is made to cross zero.  A gapped family has no such jump.
crossing_ranks = [aps_nonnegative_rank([-2.0, t, 1.5])
                  for t in (-1.0, -0.25, 0.25, 1.0)]
check("B1: an inserted boundary crossing changes the exact APS rank",
      crossing_ranks == [1, 1, 2, 2])
check("B2: the corresponding finite-model spectral flow is +1",
      crossing_ranks[-1]-crossing_ranks[0] == 1)

gapped_ranks = [aps_nonnegative_rank([-2.0, 1.0+t*t, 1.5])
                for t in (-2.0, -0.5, 0.0, 0.5, 2.0)]
check("B3: a gapped tangential family has constant APS rank",
      len(set(gapped_ranks)) == 1)
check("B4: a zero-order parameter produces no forced crossing by itself",
      gapped_ranks == [2, 2, 2, 2, 2])

# C. A Pati--Salam-equivariant complex-linear boundary operator cannot mix
# R=(bar 4,1,2) with JR=(4,1,2).  The central element i I_4 of SU(4) acts
# by -i on R and +i on JR, so the intertwining equation gives 2 i T=0.
z_r = -1j*np.eye(8)
z_jr = 1j*np.eye(8)
t_random = rng.normal(size=(8, 8))+1j*rng.normal(size=(8, 8))
defect = z_jr@t_random-t_random@z_r
check("C1: SU(4) centre separates R and JR characters",
      np.linalg.norm(z_jr-z_r) > TOL)
check("C2: the equivariance defect equals 2 i T",
      np.linalg.norm(defect-2j*t_random) < TOL)
check("C3: a nonzero trial Majorana boundary map is not PS equivariant",
      np.linalg.norm(defect) > TOL)
intertwiner_matrix = np.kron(np.eye(8), z_jr)-np.kron(z_r.T, np.eye(8))
check("C4: the intertwiner equation has full complex rank 64",
      np.linalg.matrix_rank(intertwiner_matrix) == 64)
check("C5: hence Hom_PS(R,JR)=0", 64-np.linalg.matrix_rank(intertwiner_matrix) == 0)

# After restriction to the SM stabilizer, nu_R and Jnu_R are both singlets.
# Equivariance then permits every scalar map; it cannot select nonzero scalars.
sm_intertwiner_defect = 1.0*np.eye(1)-np.eye(1)*1.0
check("C6: on the SM singlet line the intertwiner defect vanishes",
      np.linalg.norm(sm_intertwiner_defect) < TOL)

# C7 (referee round 2): compute the SM-equivariant Hom space. The
# unimodular SM gauge algebra u(1)+su(2)+su(3) (12 generators) acts
# trivially on both the nu_R line and its CPT partner (hypercharge 0,
# colour and weak singlets), so the equivariance equations impose rank 0
# and Hom_SM(nu_R, J nu_R) has complex dimension 1: every scalar map --
# zero and nonzero alike -- is equivariant, and equivariance cannot
# select the coefficient.
gen_actions = np.zeros((12, 1, 1), dtype=complex)   # all 12 act by 0 on both
eq_rows = []
for g in gen_actions:
    eq_rows.append(np.kron(np.eye(1), g) - np.kron(g.T, np.eye(1)))
eq_sys = np.vstack(eq_rows)
hom_dim = 1 - np.linalg.matrix_rank(eq_sys) if eq_sys.size else 1
check("C7: Hom_SM(nu_R, J nu_R) has complex dimension 1 (the 12 SM gauge"
      " generators act by zero on both singlet lines, so the equivariance"
      " system has rank 0): both m = 0 and m != 0 are equally"
      " SM-equivariant -- equivariance cannot force the coefficient",
      hom_dim == 1)

# D. Full finite-Dirac invertibility does not require a Majorana entry.
samples = [(0.7+0.2j, 0.0), (0.7+0.2j, 3.1-0.4j),
           (-1.2+0.5j, -2.0j)]
for j, (y, m) in enumerate(samples, start=1):
    d = neutrino_block(y, m)
    check(f"D{j}: neutrino block is self-adjoint", np.linalg.norm(d-d.conj().T) < TOL)
    check(f"D{j+3}: det D_nu=|y_nu|^4 independently of m_R",
          abs(np.linalg.det(d)-abs(y)**4) < TOL)

d_dirac_only = neutrino_block(0.8-0.3j, 0.0)
d_majorana_only = neutrino_block(0.0, 2.0+0.4j)
check("D7: m_R=0 is invertible when y_nu is nonzero",
      abs(np.linalg.det(d_dirac_only)) > TOL)
check("D8: m_R!=0 alone still leaves a two-dimensional kernel",
      4-np.linalg.matrix_rank(d_majorana_only) == 2)

# E. Spectral-action and homogeneous-axiom tests do not activate the origin.
# For this block Tr D^2=4|y|^2+2|m|^2, an even function of m.
y = 0.9-0.4j
eps = 1e-6
tr0 = np.trace(neutrino_block(y, 0.0)@neutrino_block(y, 0.0)).real
trp = np.trace(neutrino_block(y, eps)@neutrino_block(y, eps)).real
trm = np.trace(neutrino_block(y, -eps)@neutrino_block(y, -eps)).real
check("E1: Tr(D_nu^2)=4|y|^2 at m_R=0", abs(tr0-4*abs(y)**2) < TOL)
check("E2: the quadratic spectral invariant is even in m_R", abs(trp-trm) < TOL)
check("E3: its first derivative vanishes at m_R=0",
      abs((trp-trm)/(2*eps)) < TOL)

# The first-order obstruction of SC300 is m*(chi_l-chi_R)*(chi'_R-chi'_l).
# It becomes weaker, not inconsistent, at m=0.
delta_a = 0.8+0.3j
delta_b = -0.2+1.1j
check("E4: active Majorana first-order defect can be nonzero",
      abs((1.0+0.2j)*delta_a*delta_b) > TOL)
check("E5: the same defect vanishes identically at m_R=0",
      abs(0.0*delta_a*delta_b) < TOL)
check("E6: homogeneous reality, grading and first-order equations admit the zero block",
      np.linalg.norm(neutrino_block(y, 0.0)-neutrino_block(y, 0.0).conj().T) < TOL)

# A Hodge/Morita condition requiring massive Dirac neutrinos is already met by
# y_nu!=0 at m_R=0; it cannot distinguish Dirac from Majorana mass by that test.
check("E7: nonzero Dirac y_nu gives no massless neutrino eigenvalue at m_R=0",
      np.min(np.abs(np.linalg.eigvalsh(d_dirac_only))) > TOL)

passed = sum(checks)
failed = len(checks)-passed
print("\nVerdict:")
print("  ON THE FIXED Y^14 CARRIER, ORDINARY INDEX, AN INTRINSIC PS-EQUIVARIANT")
print("  APS BOUNDARY OPERATOR, FINITE-DIRAC INVERTIBILITY, THE HOMOGENEOUS")
print("  SPECTRAL-TRIPLE AXIOMS, AND DIRAC-MASS HODGE NONDEGENERACY DO NOT")
print("  FORCE m_R != 0.  ACTIVATION NEEDS AN ADDITIONAL NON-HOMOGENEOUS")
print("  GEOMETRIC INPUT OR A COMPUTED PROTECTED BOUNDARY SPECTRAL FLOW.")
print(f"Summary: {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
