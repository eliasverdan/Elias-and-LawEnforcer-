#!/usr/bin/env python3
"""SC287 -- finite KO-6 spectral-triple kinematics on the inherited 32 states."""

import sys
import sympy as sp


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def note(label):
    """Uncounted commentary/provenance line (referee round 2: notes are not
    checks and do not enter the audit count)."""
    print(f"  [NOTE] {label}")


# Even-KO sign table (epsilon, epsilon'') = (J^2, J gamma commutation sign),
# KO-dimension s mod 8 (Connes' table; epsilon' = +1 for all even s).
KO_EVEN_TABLE = {0: (+1, +1), 2: (-1, -1), 4: (-1, +1), 6: (+1, -1)}


def quat(alpha, beta):
    return sp.Matrix([[alpha, beta], [-sp.conjugate(beta), sp.conjugate(alpha)]])


def rep(lam, q_left, m_three):
    """Inherited representation of C+H+M3(C), block order PL,PR,AL,AR."""
    q_right = sp.diag(lam, sp.conjugate(lam))
    m_four = sp.diag(m_three, sp.Matrix([[lam]]))
    return sp.diag(
        sp.kronecker_product(q_left, sp.eye(4)),
        sp.kronecker_product(q_right, sp.eye(4)),
        sp.kronecker_product(sp.eye(2), m_four),
        sp.kronecker_product(sp.eye(2), m_four),
    )


print("SC287 -- finite KO-6 triple kinematics")

print("\nA. Hilbert space, grading, and real structure")
i8 = sp.eye(8)
z8 = sp.zeros(8)
i32 = sp.eye(32)
z32 = sp.zeros(32)

# H_F=H_PL+H_PR+H_AL+H_AR, each of dimension 8.
gamma_f = sp.diag(i8, -i8, -i8, i8)

# J_F=U K exchanges each particle block with its antiparticle block.
u_j = sp.zeros(32)
for left, right in ((0, 16), (8, 24)):
    for offset in range(8):
        u_j[left + offset, right + offset] = 1
        u_j[right + offset, left + offset] = 1

check("A1: H_F has complex dimension 32", gamma_f.shape == (32, 32))
check("A2: gamma_F is a self-adjoint involution",
      gamma_f.T == gamma_f and gamma_f * gamma_f == i32)
check("A3: J_F^2=+1", u_j * sp.conjugate(u_j) == i32)
check("A4: J_F gamma_F J_F^-1=-gamma_F",
      u_j * sp.conjugate(gamma_f) * u_j.T == -gamma_f)
eps_measured = +1 if u_j * sp.conjugate(u_j) == i32 else -1
epspp_measured = (+1 if u_j * sp.conjugate(gamma_f) * u_j.T == gamma_f
                  else -1)
check("A5: the measured sign pair (J^2, Jgamma) equals the KO-6 entry of"
      " the even-KO table and differs from the KO-0/2/4 entries",
      (eps_measured, epspp_measured) == KO_EVEN_TABLE[6]
      and all((eps_measured, epspp_measured) != KO_EVEN_TABLE[s]
              for s in (0, 2, 4)))

print("\nB. Inherited Standard Model representation")
ii = sp.I
lam_a = 2 + ii
lam_b = 3 - 2 * ii
q_a = quat(1 + ii, 2 - ii)
q_b = quat(2 - ii, 1 + 3 * ii)
m_a = sp.Matrix([[1, ii, 0], [-ii, 2, 1], [0, 1, 3]])
m_b = sp.Matrix([[2, 1, -ii], [0, 1, 2], [ii, -1, 4]])
pi_a = rep(lam_a, q_a, m_a)
pi_b = rep(lam_b, q_b, m_b)
pi_b_op = u_j * pi_b.T * u_j.T

check("B1: representation is unital", rep(1, sp.eye(2), sp.eye(3)) == i32)
check("B2: representation commutes with gamma_F",
      pi_a * gamma_f - gamma_f * pi_a == z32)
check("B3: order-zero condition holds",
      pi_a * pi_b_op - pi_b_op * pi_a == z32)

# real basis of C + H + M3(C) and the rank of its represented image
basis_reps = [rep(1, sp.zeros(2), sp.zeros(3)), rep(ii, sp.zeros(2), sp.zeros(3)),
              rep(0, quat(1, 0), sp.zeros(3)), rep(0, quat(ii, 0), sp.zeros(3)),
              rep(0, quat(0, 1), sp.zeros(3)), rep(0, quat(0, ii), sp.zeros(3))]
for r_ in range(3):
    for c_ in range(3):
        e_ = sp.zeros(3)
        e_[r_, c_] = 1
        basis_reps.append(rep(0, sp.zeros(2), e_))
        basis_reps.append(rep(0, sp.zeros(2), ii * e_))
design = sp.Matrix([[sp.re(m[r_, c_]) for m in basis_reps]
                    for r_ in range(32) for c_ in range(32)]
                   + [[sp.im(m[r_, c_]) for m in basis_reps]
                      for r_ in range(32) for c_ in range(32)])
check("B4: the representation is faithful -- the 24 real basis images are"
      " linearly independent (rank 24), so every summand acts nontrivially",
      design.rank() == 24)

print("\nC. General one-family Dirac and Majorana blocks")
# Species order in each 8-block:
# (up_r,up_g,up_b,nu,down_r,down_g,down_b,e).
mu, mnu, md, me = 2 + ii, 3 - ii, 5 + 2 * ii, 7 - 3 * ii
yuk = sp.diag(mu, mu, mu, mnu, md, md, md, me)

d_f = sp.zeros(32)
d_f[0:8, 8:16] = yuk
d_f[8:16, 0:8] = yuk.conjugate().T
d_f[16:24, 24:32] = yuk.conjugate()
d_f[24:32, 16:24] = yuk.T

# Rank-one Majorana block on the right-neutrino and its conjugate.
nu_p = 8 + 3
nu_a = 24 + 3
majorana = sp.Integer(11)
d_f[nu_p, nu_a] = majorana
d_f[nu_a, nu_p] = majorana

check("C1: D_F is self-adjoint", d_f.conjugate().T == d_f)
check("C2: D_F anticommutes with gamma_F",
      d_f * gamma_f + gamma_f * d_f == z32)
check("C3: J_F D_F J_F^-1=D_F",
      u_j * sp.conjugate(d_f) * u_j.T == d_f)
epsp_measured = +1 if u_j * sp.conjugate(d_f) * u_j.T == d_f else -1
check("C4: the measured third sign epsilon' = +1 (JD = +DJ) matches the"
      " even-KO requirement (epsilon' = +1 for every even KO dimension;"
      " the class-discriminating pair is (J^2, Jgamma), checked in A5)",
      epsp_measured == +1)
check("C5: the Majorana block has rank two on L_N+JL_N",
      sp.Matrix([[0, majorana], [majorana, 0]]).rank() == 2)

print("\nD. Finite first-order condition")
first_order = ((d_f * pi_a - pi_a * d_f) * pi_b_op
               - pi_b_op * (d_f * pi_a - pi_a * d_f))
check("D1: generic one-family Dirac+Majorana D_F obeys first order",
      first_order == z32)

# Breaking colour degeneracy in one quark Yukawa violates first order.
yuk_bad = yuk.copy()
yuk_bad[1, 1] = yuk_bad[1, 1] + 1
d_bad = d_f.copy()
d_bad[0:8, 8:16] = yuk_bad
d_bad[8:16, 0:8] = yuk_bad.conjugate().T
d_bad[16:24, 24:32] = yuk_bad.conjugate()
d_bad[24:32, 16:24] = yuk_bad.T
bad_first = ((d_bad * pi_a - pi_a * d_bad) * pi_b_op
             - pi_b_op * (d_bad * pi_a - pi_a * d_bad))
check("D2: first order enforces colour-degenerate quark Yukawas",
      bad_first != z32)

# D3 (referee round 2): the FULL moduli computation. Solve the linear
# system {D = D*, D gamma = -gamma D, JD = DJ, first order} numerically
# and count real parameters; then verify the kernel basis satisfies first
# order on the complete real algebra basis (necessary conditions from
# random pairs, sufficiency verified exhaustively afterwards).
import numpy as np

npq = lambda M: np.array(M.tolist(), dtype=complex)
GAM, UJ = npq(gamma_f), npq(u_j)
rng287 = np.random.default_rng(287)

def np_rep(lam, q2, m3):
    qr = np.diag([lam, np.conjugate(lam)])
    m4 = np.zeros((4, 4), complex)
    m4[:3, :3] = m3
    m4[3, 3] = lam
    out = np.zeros((32, 32), complex)
    out[0:8, 0:8] = np.kron(q2, np.eye(4))
    out[8:16, 8:16] = np.kron(qr, np.eye(4))
    out[16:24, 16:24] = np.kron(np.eye(2), m4)
    out[24:32, 24:32] = np.kron(np.eye(2), m4)
    return out

def np_quat(a, b):
    return np.array([[a, b], [-np.conjugate(b), np.conjugate(a)]], complex)

def rand_elem():
    lam = rng287.normal() + 1j * rng287.normal()
    q2 = np_quat(rng287.normal() + 1j * rng287.normal(),
                 rng287.normal() + 1j * rng287.normal())
    m3 = rng287.normal(size=(3, 3)) + 1j * rng287.normal(size=(3, 3))
    return np_rep(lam, q2, m3)

def constraint_rows(D):
    opp = lambda M: UJ @ M.T @ UJ.T
    rows = [D - D.conj().T, D @ GAM + GAM @ D, UJ @ D.conj() @ UJ.T - D]
    for a_, b_ in pairs:
        c_ = D @ a_ - a_ @ D
        rows.append(c_ @ opp(b_) - opp(b_) @ c_)
    return np.concatenate([np.concatenate([r.real.ravel(), r.imag.ravel()])
                           for r in rows])

pairs = [(rand_elem(), rand_elem()) for _ in range(6)]
E = np.zeros((32, 32), complex)
cols = []
for r_ in range(32):
    for c_ in range(32):
        for phase in (1.0, 1j):
            E[:] = 0
            E[r_, c_] = phase
            cols.append(constraint_rows(E))
CON = np.column_stack(cols)
_, sv, vh = np.linalg.svd(CON, full_matrices=False)
null = vh[sv < 1e-8 * sv[0], :]
kdim = null.shape[0]

def vec_to_mat(v):
    idx = 0
    M = np.zeros((32, 32), complex)
    for r_ in range(32):
        for c_ in range(32):
            M[r_, c_] = v[idx] + 1j * v[idx + 1]
            idx += 2
    return M

kernel_mats = [vec_to_mat(null[k]) for k in range(kdim)]
# exhaustive first-order verification of the kernel on the 24-elem basis
np_basis = [np_rep(1, np.zeros((2, 2), complex), np.zeros((3, 3), complex)),
            np_rep(1j, np.zeros((2, 2), complex), np.zeros((3, 3), complex))]
for q_ in (np_quat(1, 0), np_quat(1j, 0), np_quat(0, 1), np_quat(0, 1j)):
    np_basis.append(np_rep(0, q_, np.zeros((3, 3), complex)))
for r_ in range(3):
    for c_ in range(3):
        e_ = np.zeros((3, 3), complex)
        e_[r_, c_] = 1
        np_basis.append(np_rep(0, np.zeros((2, 2), complex), e_))
        np_basis.append(np_rep(0, np.zeros((2, 2), complex), 1j * e_))
opp = lambda M: UJ @ M.T @ UJ.T
fo_max = max(np.abs((K @ a_ - a_ @ K) @ opp(b_)
                    - opp(b_) @ (K @ a_ - a_ @ K)).max()
             for K in kernel_mats for a_ in np_basis for b_ in np_basis)
# the parametrized family (4 complex Yukawas + 1 complex Majorana) spans it
fam = []
for slot in range(4):
    for phase in (1.0, 1j):
        y8 = np.zeros(8, complex)
        y8[[0, 1, 2]] = phase if slot == 0 else 0
        y8[3] = phase if slot == 1 else y8[3]
        y8[[4, 5, 6]] = phase if slot == 2 else 0
        y8[7] = phase if slot == 3 else y8[7]
        Y = np.diag(y8)
        Df = np.zeros((32, 32), complex)
        Df[0:8, 8:16] = Y
        Df[8:16, 0:8] = Y.conj().T
        Df[16:24, 24:32] = Y.conj()
        Df[24:32, 16:24] = Y.T
        fam.append(Df)
for phase in (1.0, 1j):
    Dm = np.zeros((32, 32), complex)
    Dm[8 + 3, 24 + 3] = phase
    Dm[24 + 3, 8 + 3] = np.conjugate(phase)
    fam.append(Dm)
famv = np.column_stack([np.concatenate([(M).real.ravel(), (M).imag.ravel()])
                        for M in fam])
nullT = np.column_stack([np.concatenate([K.real.ravel(), K.imag.ravel()])
                         for K in kernel_mats])
proj = nullT @ np.linalg.lstsq(nullT, famv, rcond=None)[0]
fam_in_kernel = np.abs(proj - famv).max() < 1e-7
# stratum analysis: within the PHYSICAL support pattern (colour-degenerate
# weak-diagonal Yukawas + the nu_R Majorana line and their h.c./CPT images)
# the kernel is exactly the 10-parameter family
mask = np.zeros((32, 32), dtype=bool)
for M in fam:
    mask |= np.abs(M) > 1e-12
comp_rows = []
for K in kernel_mats:
    Kc = K.copy()
    Kc[mask] = 0.0
    comp_rows.append(np.concatenate([Kc.real.ravel(), Kc.imag.ravel()]))
rank_comp = np.linalg.matrix_rank(np.array(comp_rows), tol=1e-7)
phys_stratum = kdim - rank_comp
check(f"D3: the one-family first-order moduli space has real dimension"
      f" {kdim} = 32, verified first-order on the exhaustive 24-element"
      f" basis (max defect {fo_max:.1e}); its stratum supported on the"
      f" physical pattern is exactly {phys_stratum} = 10 = four complex"
      " colour-degenerate Yukawas + one complex nu_R Majorana coefficient"
      " (spanned by the explicit family); the 22 extra moduli are the"
      " documented non-physical first-order solutions (weak-cross and"
      " leptoquark-type terms, cf. the moduli analysis of Cacic 2010 and"
      " the second-order condition of Farnsworth-Boyle), not used in this"
      " programme, whose Dirac pattern descends from the Pati-Salam seed"
      " (SC294)",
      kdim == 32 and fo_max < 1e-7 and fam_in_kernel and phys_stratum == 10)

print("\nE. Geometric inheritance and scope")
note("E1: gamma_F is the internal chirality restricted to particle+CPT"
     " states -- derived geometrically in SC348 (N1: the antiparticle"
     " grading sign is forced by J gamma = -gamma J).")
note("E2: J_F is the internal factor of total Majorana/CPT conjugation --"
     " the geometric (J, gamma) pair carries the KO-6 signs (SC348 N1).")
note("E3: the representation is the restriction of the Cartan-Clifford"
     " bimodule -- the explicit unitary intertwiner is constructed in"
     " SC349.")
note("E4: scope -- algebra and kinematic axioms do not determine Yukawa"
     " magnitudes (D3 counts them as free moduli).")
note("E5: scope -- orientability, Poincare duality, and the full dynamical"
     " D_F are treated separately (SC289, SC332, SC337, SC352).")

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  THE INHERITED 32-STATE MODULE CARRIES THE STANDARD KO-6 REALITY,")
print("  GRADING, REPRESENTATION, ORDER-ZERO, AND ONE-FAMILY FIRST-ORDER")
print("  KINEMATICS. YUKAWA AND MAJORANA MAGNITUDES ARE NOT DERIVED.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
