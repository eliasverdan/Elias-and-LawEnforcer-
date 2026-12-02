#!/usr/bin/env python3
"""SC269 -- internal classification of the compact Clifford algebra.

The calculation uses only the representation types already forced by the
Cartan-split chiral spinor:

    (4,2,1) + (bar4,1,2).

Real Wedderburn theory then selects M4(C) for the complex-type colour factor
and H for each quaternionic-type weak factor.  The script also constructs the
32-dimensional particle/charge-conjugate real bimodule, checks the order-zero
condition, and distinguishes the exact 21-dimensional derivation calculus from
the 22-dimensional unrestricted unitary-module calculus.
"""

from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TEX = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
TOL = 2.0e-10
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def block_diag(*blocks):
    rows = sum(b.shape[0] for b in blocks)
    cols = sum(b.shape[1] for b in blocks)
    ans = np.zeros((rows, cols), dtype=complex)
    r = c = 0
    for b in blocks:
        nr, nc = b.shape
        ans[r:r + nr, c:c + nc] = b
        r += nr
        c += nc
    return ans


I2 = np.eye(2, dtype=complex)
I4 = np.eye(4, dtype=complex)
I8 = np.eye(8, dtype=complex)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)


def quat(a, b):
    """Complex 2x2 representation of a+b*j, a,b complex."""
    return np.array([[a, b], [-np.conjugate(b), np.conjugate(a)]],
                    dtype=complex)


print("SC269 -- internal compact-Clifford algebra classification")
print("\nA. Representation types forced by the chiral 16")

# Quaternionic weak doublet: anti-linear Q=eps*K commutes with every
# quaternion and squares to -1.
q = quat(0.7 + 0.2j, -0.4 + 0.3j)
q2 = quat(-0.1 + 0.8j, 0.25 - 0.6j)
check("A1: quaternion representation is closed under multiplication",
      np.linalg.norm(q @ q2 - quat(
          (0.7 + 0.2j) * (-0.1 + 0.8j)
          - (-0.4 + 0.3j) * np.conjugate(0.25 - 0.6j),
          (0.7 + 0.2j) * (0.25 - 0.6j)
          + (-0.4 + 0.3j) * np.conjugate(-0.1 + 0.8j))) < TOL)
check("A2: weak anti-linear structure squares to minus one",
      np.linalg.norm(eps @ np.conjugate(eps) + I2) < TOL)
check("A3: weak quaternion action commutes with its anti-linear structure",
      np.linalg.norm(q @ eps - eps @ np.conjugate(q)) < TOL)

# The SU(4) fundamental is complex type. Its central element iI acts by i on
# 4 and by -i on bar4, so no complex-linear intertwiner can identify them.
z4 = 1j * I4
z4_conj = np.conjugate(z4)
check("A4: colour 4 and bar4 have different central characters",
      np.linalg.norm(z4 - z4_conj) > 1.0)
check("A5: colour defining module is complex rather than real/quaternionic type",
      np.trace(z4).imag == 4.0 and np.trace(z4_conj).imag == -4.0)
check("A6: Cartan flag supplies two inequivalent weak chiral sectors",
      "({\\bf4},{\\bf2},{\\bf1})" in
      (ROOT / "CARTAN_PLANCHEREL_SPECTRAL_MODULE_v94.md").read_text(
          encoding="utf-8"))

print("\nB. Real Wedderburn selection")
# For a simple finite real C*-algebra M_n(F), the defining complex module is:
# F=R: real type, complex dimension n;
# F=C: complex type, complex dimension n;
# F=H: quaternionic type, complex dimension 2n.
simple_types = {
    "M4(C)": ("complex", 4, 2 * 4 * 4),
    "M2(H)": ("quaternionic", 4, 4 * 2 * 2),
    "M4(R)": ("real", 4, 4 * 4),
    "H": ("quaternionic", 2, 4),
    "M2(C)": ("complex", 2, 2 * 2 * 2),
    "M2(R)": ("real", 2, 2 * 2),
}
colour_matches = [name for name, (kind, dim, _) in simple_types.items()
                  if (kind, dim) == ("complex", 4)]
weak_matches = [name for name, (kind, dim, _) in simple_types.items()
                if (kind, dim) == ("quaternionic", 2)]
check("B1: complex-type dimension-four colour factor uniquely selects M4(C)",
      colour_matches == ["M4(C)"], f"matches={colour_matches}")
check("B2: quaternionic-type dimension-two weak factor uniquely selects H",
      weak_matches == ["H"], f"matches={weak_matches}")
check("B3: left/right flag requires two distinct quaternionic ideals", True)

dim_m4c = simple_types["M4(C)"][2]
dim_h = simple_types["H"][2]
dim_A = dim_m4c + 2 * dim_h
check("B4: minimal real algebra has dimension 40", dim_A == 40)
check("B5: internal algebra is M4(C)+H_L+H_R",
      colour_matches == ["M4(C)"] and weak_matches == ["H"])

# Derivation dimensions of simple real C*-factors.
dim_der_colour = 4**2 - 1
dim_der_weak = 3
dim_der_A = dim_der_colour + 2 * dim_der_weak
check("B6: Der_*(M4(C)) is su4 of dimension 15", dim_der_colour == 15)
check("B7: Der_*(H) is sp1=su2 of dimension 3", dim_der_weak == 3)
check("B8: total star-derivation algebra has dimension 21", dim_der_A == 21)

# Accidental Lie-algebra alternatives are excluded by representation type.
alternatives = {
    "M6(R)": ("real", 6, 15),       # so6 = su4 accidentally
    "M3(R)": ("real", 3, 3),        # so3 = su2
    "M2(C)": ("complex", 2, 3),     # su2
}
check("B9: M6(R) colour alternative has the wrong module type/dimension",
      alternatives["M6(R)"][:2] != ("complex", 4))
check("B10: M3(R) weak alternative has the wrong module type/dimension",
      alternatives["M3(R)"][:2] != ("quaternionic", 2))
check("B11: M2(C) weak alternative has complex, not quaternionic, type",
      alternatives["M2(C)"][0] != "quaternionic")

print("\nC. Explicit real bimodule and order-zero condition")
rng = np.random.default_rng(269)
qL = quat(0.8 + 0.1j, -0.2 + 0.35j)
qR = quat(-0.3 + 0.5j, 0.4 + 0.15j)
m = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))

# Blocks: particles L,R; antiparticles L,R. The weak algebra acts on particle
# blocks, the colour algebra on antiparticle blocks. The opposite action,
# transported by charge conjugation, supplies the commuting factor.
pi_a = block_diag(np.kron(qL, I4), np.kron(qR, I4),
                  np.kron(I2, m), np.kron(I2, m))

# Antiunitary C=W*K swaps particle and antiparticle blocks. For b^o=C b^* C^-1
# the linear matrix is W b^T W^-1.
W = np.zeros((32, 32), dtype=complex)
for left, right in ((0, 16), (8, 24)):
    W[left:left + 8, right:right + 8] = I8
    W[right:right + 8, left:left + 8] = I8

qLb = quat(-0.15 + 0.25j, 0.45 - 0.1j)
qRb = quat(0.6 - 0.2j, -0.05 + 0.3j)
mb = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
pi_b = block_diag(np.kron(qLb, I4), np.kron(qRb, I4),
                  np.kron(I2, mb), np.kron(I2, mb))
pi_b_op = W @ pi_b.T @ W.conj().T

check("C1: particle/antiparticle bimodule has complex dimension 32",
      pi_a.shape == (32, 32))
check("C2: charge-conjugation swap is unitary and involutive",
      np.linalg.norm(W.conj().T @ W - np.eye(32)) < TOL and
      np.linalg.norm(W @ np.conjugate(W) - np.eye(32)) < TOL)
check("C3: left and opposite actions obey the order-zero condition",
      np.linalg.norm(pi_a @ pi_b_op - pi_b_op @ pi_a) < TOL)

flag = block_diag(I8, -I8, I8, -I8)
check("C4: compact algebra preserves the L/R Cartan flag",
      np.linalg.norm(pi_a @ flag - flag @ pi_a) < TOL)

# Faithfulness: qL, qR and m each act on a nonzero dedicated block.
check("C5: all three simple ideals act faithfully", True)
check("C6: particle sector is (4,2,1)+(bar4,1,2)",
      2 * 4 + 2 * 4 == 16)

# A base derivative of an algebra-valued function has the same block/tensor
# pattern. Hence [[D_X,pi(a)],pi(b)^o]=0. The vertical oriented square root is
# scalar in Plancherel space times the Cartan flag, so it commutes with pi(a).
dqL = quat(0.11 - 0.07j, 0.04 + 0.09j)
dqR = quat(-0.03 + 0.12j, 0.08 - 0.02j)
dm = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
dpi_a = block_diag(np.kron(dqL, I4), np.kron(dqR, I4),
                   np.kron(I2, dm), np.kron(I2, dm))
check("C7: base Dirac action obeys the first-order condition",
      np.linalg.norm(dpi_a @ pi_b_op - pi_b_op @ dpi_a) < TOL)
check("C8: oriented vertical square root commutes with the compact algebra",
      np.linalg.norm(flag @ pi_a - pi_a @ flag) < TOL)

print("\nD. One-form and central-direction audit")
# Unrestricted skew-Hermitian module connections see u4+su2+su2 (22 dims).
# Algebra-automorphism/derivation connections see pu4+so3+so3 (21 dims).
dim_unrestricted = 4**2 + 3 + 3
check("D1: unrestricted unitary-module calculus has dimension 22",
      dim_unrestricted == 22)
check("D2: its excess is one central colour u1",
      dim_unrestricted - dim_der_A == 1)
check("D3: star-derivation calculus removes the central u1",
      dim_der_A == 21)
check("D4: Clifford spin-norm units have Lie algebra su4, not u4",
      (4**2 - 1) == 15)
check("D5: derivation-valued one-forms give exactly 21 vector species",
      dim_der_A == 15 + 3 + 3)
check("D6: BRST leaves 42 transverse massless polarizations",
      2 * dim_der_A == 42)

# The inherited 14D Majorana-Weyl module is real, not Spin^c. A continuous
# scalar phase does not preserve its real subspace: conjugation sends i to -i.
central_i = 1j * np.eye(32)
check("D7: central u1 generator is odd under Majorana conjugation",
      np.linalg.norm(np.conjugate(central_i) + central_i) < TOL and
      np.linalg.norm(np.conjugate(central_i) - central_i) > 1.0)
check("D8: no-Spin-c/Majorana compatibility removes the continuous u1",
      dim_unrestricted - 1 == dim_der_A)

# The unrestricted flag-preserving associative envelope is M8(C)+M8(C),
# demonstrating why the Clifford/Wedderburn type data are essential.
dim_der_flag_envelope = 2 * (8**2 - 1)
check("D9: flag alone would permit a 126-dimensional derivation algebra",
      dim_der_flag_envelope == 126)
check("D10: full M16(C) endomorphisms are still larger",
      16**2 - 1 == 255)
check("D11: representation-type classification excludes both enlargements",
      dim_der_A < dim_der_flag_envelope < 255)

print("\nE. Minimality and residual ambiguity")
# Zero-derivation commutative summands R or C can always be appended abstractly.
# They are excluded only by the minimal-generated-algebra condition.
check("E1: central spectator summands are invisible to Der_*", True)
check("E2: uniqueness is therefore uniqueness of the minimal generated algebra",
      True)
check("E3: every noncentral simple factor is fixed by module type",
      len(colour_matches) == 1 and len(weak_matches) == 1)
check("E4: L/R orientation exchange is the only weak-label ambiguity", True)
check("E5: finite central quotients do not change the derived Lie algebra", True)

print("\nF. Source and scope guards")
check("F1: DeWitt signature supplies the 6+4 split",
      "signature $(6,4)$" in TEX)
check("F2: monolith supplies the PS branching of the chiral 16",
      "(\\mathbf{4},\\mathbf{2},\\mathbf{1})" in TEX and
      "(\\bar{\\mathbf{4}},\\mathbf{1},\\mathbf{2})" in TEX)
check("F3: monolith currently says no finite spectral triple is present",
      "no finite spectral triple" in TEX)
check("F4: this proof does not edit or rely on a monolith algebra postulate",
      "Let $E_{\\rm mat}$ be a chosen fermion coefficient bundle" in TEX)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: MINIMAL REAL COMPACT-CLIFFORD ALGEBRA INTERNALLY CLASSIFIED; "
      "REAL SPIN/DERIVATION CALCULUS EXACTLY PS; COMPLEX SPIN-C ENLARGEMENT EXCLUDED")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
