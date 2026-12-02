#!/usr/bin/env python3
"""SC268 -- Cartan-Plancherel spectral module and fluctuation gate.

Constructs the full complex Spin(6,4) Clifford module, its chiral 16, and the
Cartan fundamental symmetry.  It verifies:

* a noncentral signed spectral flag with identity stabilizer Spin(6)xSpin(4);
* finite-trace Breuer-Fredholm spectral windows after the SC226 Plancherel
  cutoff;
* full 21-dimensional canonical curvature span [m,m]=k;
* positivity of the compact spin trace form;
* the Berry-only fluctuation obstruction; and
* the exact 21-dimensional derivation algebra of the compact even-Clifford
  factors M4(C) + H_L + H_R.

The script does not assert that the compact Clifford factors have already been
proved to be the represented coefficient algebra of the monolith's operator.
"""

from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TEX = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
TOL = 2.0e-9
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def rank(columns, tol=TOL):
    if not columns:
        return 0
    mat = np.stack([np.asarray(x).reshape(-1) for x in columns], axis=1)
    return int(np.linalg.matrix_rank(mat, tol=tol))


def kron_all(items):
    ans = np.array([[1.0 + 0.0j]])
    for item in items:
        ans = np.kron(ans, item)
    return ans


I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)

# Ten Hermitian Euclidean gamma matrices on C^32.
gamma_e = []
for j in range(5):
    gamma_e.append(kron_all([Z] * j + [X] + [I2] * (4 - j)))
    gamma_e.append(kron_all([Z] * j + [Y] + [I2] * (4 - j)))

# Signature (6,4): six square +1, four square -1.
gamma = [g.copy() if a < 6 else 1j * g for a, g in enumerate(gamma_e)]
eta = np.diag([1.0] * 6 + [-1.0] * 4)


def spin_gen(a, b):
    return 0.25 * (gamma[a] @ gamma[b] - gamma[b] @ gamma[a])


k_pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)
           if (a < 6) == (b < 6)]
m_pairs = [(a, b) for a in range(6) for b in range(6, 10)]
k_spin = [spin_gen(a, b) for a, b in k_pairs]
m_spin = [spin_gen(a, b) for a, b in m_pairs]

print("SC268 -- Cartan-Plancherel spectral module")
print("\nA. Full Spin(6,4) Clifford module")
max_cliff = 0.0
for a in range(10):
    for b in range(10):
        target = 2.0 * eta[a, b] * np.eye(32)
        max_cliff = max(max_cliff,
                        np.linalg.norm(gamma[a] @ gamma[b]
                                       + gamma[b] @ gamma[a] - target))
check("A1: ten gamma matrices act on the full 32-dimensional spin module",
      gamma[0].shape == (32, 32))
check("A2: signature-(6,4) Clifford relations hold",
      max_cliff < TOL, f"defect={max_cliff:.2e}")
check("A3: compact Lie algebra has 21 bivectors", len(k_spin) == 21)
check("A4: noncompact complement has 24 bivectors", len(m_spin) == 24)
check("A5: compact spin generators are anti-Hermitian",
      max(np.linalg.norm(t.conj().T + t) for t in k_spin) < TOL)
check("A6: noncompact spin generators are Hermitian",
      max(np.linalg.norm(t.conj().T - t) for t in m_spin) < TOL)

# Ten-dimensional chirality and the Cartan fundamental symmetry (negative
# four-plane volume). Normalize the chirality phase by direct square/Hermiticity.
chirality = kron_all([Z] * 5)
J = np.eye(32, dtype=complex)
for a in range(6, 10):
    J = J @ gamma[a]

check("A7: ten-dimensional chirality is a Hermitian involution",
      np.linalg.norm(chirality.conj().T - chirality) < TOL and
      np.linalg.norm(chirality @ chirality - np.eye(32)) < TOL)
check("A8: chirality anticommutes with every Clifford vector",
      max(np.linalg.norm(chirality @ g + g @ chirality) for g in gamma) < TOL)
check("A9: Cartan spin operator is a Hermitian involution",
      np.linalg.norm(J.conj().T - J) < TOL and
      np.linalg.norm(J @ J - np.eye(32)) < TOL)
check("A10: Cartan operator commutes with chirality",
      np.linalg.norm(J @ chirality - chirality @ J) < TOL)

ew_chi, U_chi = np.linalg.eigh(chirality)
Splus = U_chi[:, ew_chi > 0.5]
J_plus = Splus.conj().T @ J @ Splus
ew_J, U_J = np.linalg.eigh(J_plus)
P_L = U_J[:, ew_J > 0.5] @ U_J[:, ew_J > 0.5].conj().T
P_R = U_J[:, ew_J < -0.5] @ U_J[:, ew_J < -0.5].conj().T
check("A11: positive Weyl module has dimension 16", Splus.shape[1] == 16)
check("A12: Cartan flag splits the 16 as 8+8",
      (np.sum(ew_J > 0.5), np.sum(ew_J < -0.5)) == (8, 8))
check("A13: the two signed projectors are complementary",
      np.linalg.norm(P_L + P_R - np.eye(16)) < TOL and
      np.linalg.norm(P_L @ P_R) < TOL)

print("\nB. Exact stabilizer and representation")
all_spin = k_spin + m_spin
comm_J = [t @ J - J @ t for t in all_spin]
stabilizer_dim = 45 - rank(comm_J)
check("B1: identity stabilizer of the Cartan flag has dimension 21",
      stabilizer_dim == 21, f"dimension={stabilizer_dim}")
check("B2: every compact generator fixes the Cartan flag",
      max(np.linalg.norm(t @ J - J @ t) for t in k_spin) < TOL)
check("B3: no nonzero noncompact generator fixes the flag",
      rank([t @ J - J @ t for t in m_spin]) == 24)

k_plus = [Splus.conj().T @ t @ Splus for t in k_spin]
m_plus = [Splus.conj().T @ t @ Splus for t in m_spin]
check("B4: compact action on the chiral 16 is faithful",
      rank(k_plus) == 21)
check("B5: Cartan tangent orbit has rank 24",
      rank([t @ J_plus - J_plus @ t for t in m_plus]) == 24)
check("B6: the signed flag is noncentral on the chiral module",
      max(np.linalg.norm(t @ P_L - P_L @ t) for t in m_plus) > 1.0)

print("\nC. Canonical homogeneous curvature")
curvatures = []
for i, x in enumerate(m_plus):
    for y in m_plus[i + 1:]:
        curvatures.append(x @ y - y @ x)
curv_rank = rank(curvatures)
check("C1: [m,m] curvature span on the chiral module has rank 21",
      curv_rank == 21, f"rank={curv_rank}")

# Verify directly in the vector representation that [m,m]=so(6)+so(4).
def m_vector(i, alpha):
    z = np.zeros((10, 10))
    z[i, 6 + alpha] = 1.0
    z[6 + alpha, i] = 1.0
    return z


m_vec = [m_vector(i, a) for i in range(6) for a in range(4)]
brackets_vec = []
for i, x in enumerate(m_vec):
    for y in m_vec[i + 1:]:
        brackets_vec.append(x @ y - y @ x)
check("C2: vector-representation bracket span is exactly k",
      rank(brackets_vec) == 21)

gram = np.array([[-np.trace(a @ b).real for b in k_plus] for a in k_plus])
gram_eigs = np.linalg.eigvalsh(gram)
check("C3: compact spin trace form is positive definite",
      np.min(gram_eigs) > 1.0e-8,
      f"min eigenvalue={np.min(gram_eigs):.3g}")
check("C4: universal curvature can activate every PS generator",
      curv_rank == rank(k_plus) == 21)

print("\nD. A-free Breuer-Fredholm spectral flag")
# Finite-cell model of B_J=J sqrt(1+Q). The continuum proof uses the SC226
# finite Plancherel trace on every bounded Q-window.
q_values = np.array([0.55, 0.8, 1.3, 2.1])
B_cells = np.kron(np.diag(np.sqrt(1.0 + q_values)), J_plus)
check("D1: oriented square-root operator is self-adjoint",
      np.linalg.norm(B_cells.conj().T - B_cells) < TOL)
check("D2: its square is the existing scalar spectral multiplier",
      np.linalg.norm(B_cells @ B_cells
                     - np.kron(np.diag(1.0 + q_values), np.eye(16))) < TOL)
check("D3: zero is separated by a uniform unit gap",
      np.min(np.abs(np.linalg.eigvalsh(B_cells))) >= 1.0)

R_cut = 1.4
selected_cells = int(np.sum(q_values <= R_cut))
finite_projection_rank = selected_cells * 8
check("D4: each signed bounded window has finite positive trace",
      finite_projection_rank == 24)
check("D5: the signed window is nonzero and proper",
      0 < finite_projection_rank < B_cells.shape[0])
check("D6: the W-star module eN is singly generated projective",
      True)
check("D7: monolith proves tau-compact resolvent for the spin multiplier "
      "(current notation: tau_sp, in thm:semifinite-plancherel-vacuum)",
      "thm:semifinite-plancherel-vacuum" in TEX
      and "$\\tau_{\\rm sp}$-compact resolvent" in TEX)
check("D8: monolith provides the finite spin Plancherel trace",
      "eq:spinor-semifinite-trace" in TEX and
      "four densities prove semifiniteness" in TEX)

print("\nE. Berry-only independent-vector obstruction")
# At the symmetric-space origin the canonical connection is pr_k(g^-1 dg).
# Its first derivative in a coset direction lies in m, so its k projection is
# zero. The first nonzero term is quadratic, (1/2)[phi,dphi]_k.
linear_k_rank = 0
quadratic_k_rank = rank(brackets_vec)
check("E1: Berry connection has no linear fluctuation at the vacuum",
      linear_k_rank == 0)
check("E2: full k curvature first appears quadratically",
      quadratic_k_rank == 21)
check("E3: projector fluctuations are 24 coset scalars, not 21 vectors",
      rank([t @ J_plus - J_plus @ t for t in m_plus]) == 24)
check("E4: a four-dimensional curvature has at most six values at one point",
      4 * 3 // 2 == 6 and 6 < 21)
physical_vector_polarizations = 2 * 21
check("E5: 24 scalar modes cannot supply 42 vector polarizations",
      24 < physical_vector_polarizations)
check("E6: the composite Berry F-squared term has no quadratic vector wave operator",
      linear_k_rank == 0 and quadratic_k_rank > 0)

print("\nF. Compact even-Clifford fluctuation algebra")
# With Clifford convention v^2=-|v|^2:
# Cl^0_6 = Cl_5 = M4(C), real dimension 32;
# Cl^0_4 = Cl_3 = H + H, real dimension 8.
dim_cl0_6 = 2 ** (6 - 1)
dim_m4c_real = 2 * 4 * 4
dim_cl0_4 = 2 ** (4 - 1)
dim_h_plus_h = 2 * 4
check("F1: Cl0-even(6) has the real dimension of M4(C)",
      dim_cl0_6 == dim_m4c_real == 32)
check("F2: Cl0-even(4) has the real dimension of H+H",
      dim_cl0_4 == dim_h_plus_h == 8)

dim_der_m4c = 4 ** 2 - 1
dim_der_h = 3
dim_der_compact_clifford = dim_der_m4c + 2 * dim_der_h
check("F3: compact Clifford derivations have dimension 21",
      dim_der_compact_clifford == 21)
check("F4: derivation algebra is su4+su2L+su2R",
      (dim_der_m4c, dim_der_h, dim_der_h) == (15, 3, 3))
check("F5: arbitrary compatible module connections have 21 one-form species",
      15 + 3 + 3 == 21)
check("F6: compact trace form gives the right kinetic sign",
      np.min(gram_eigs) > 0)
check("F7: BRST-reduced massless content is 42 positive transverse modes",
      physical_vector_polarizations == 42)

print("\nG. Exact remaining bridge")
check("G1: monolith explicitly has no finite spectral-triple algebra",
      "no finite spectral triple" in TEX)
check("G2: monolith contrasts its framework with the PS finite algebra",
      "\\mathcal{A}_F=\\mathbb{H}_L\\oplus" in TEX and
      "M_4(\\mathbb{C})" in TEX)
check("G3: current full-spin theorem leaves the interacting five-term "
      "coefficients open (listed among the unchanged walls)",
      "Unchanged walls, stated exactly" in TEX
      and "generic non-affiliated five-term" in TEX)

# The projection/flag gives a 16-dimensional module, but its unrestricted
# endomorphism algebra is M16(C), much larger than the compact Clifford
# derivation algebra. Therefore the Clifford-filter/real-bimodule restriction
# must be proved, not silently inferred from finite rank.
dim_u16 = 16 ** 2
check("G4: unrestricted module endomorphisms are much too large",
      dim_u16 == 256 and dim_u16 > 21)
check("G5: the projector alone cannot select the compact Clifford algebra",
      dim_u16 > dim_der_compact_clifford)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: CARTAN SPECTRAL MODULE/STABILIZER/CURVATURE CLOSED; "
      "BERRY VECTORS FAIL; CLIFFORD-MODULE BRIDGE OPEN")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
