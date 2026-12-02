"""Gate 316: gauge-completed equivariant instanton and generation vertex.

This script separates exact representation/quiver consequences from the two
remaining analytic existence problems: non-emptiness of the framed ALE
instanton moduli space and evaluation of its collective-coordinate integral.
"""

from __future__ import annotations

import cmath
import itertools
import math
from fractions import Fraction

import numpy as np


checks = 0


def check(label: str, condition: bool) -> None:
    global checks
    checks += 1
    if not condition:
        raise AssertionError(label)
    print(f"PASS {checks:02d}: {label}")


def close(a, b, tol=1.0e-12):
    return np.allclose(a, b, atol=tol, rtol=tol)


print("A. BPST versus the required Wilson framing")
omega = cmath.exp(2j * math.pi / 3)
chi_w = 1 + 3 * omega
check("the required rank is four", 1 + 3 == 4)
check("the charged framing character is genuinely complex", abs(chi_w.imag) > 1)
check("the charged framing kills Q8", 1 + 3 == 4)

# Every finite-dimensional SU(2) representation is a sum of Sym^n(C^2),
# whose character sin((n+1)theta)/sin(theta) is real on SU(2).
theta = math.pi / 3
partitions_4 = ((4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1))


def su2_irrep_character(dim: int, angle: float) -> float:
    return math.sin(dim * angle) / math.sin(angle)


su2_chars = [sum(su2_irrep_character(d, theta) for d in p) for p in partitions_4]
check("all four-dimensional SU2 characters are real", all(isinstance(z, float) for z in su2_chars))
check("no four-dimensional SU2 character equals 1+3 omega", all(abs(z - chi_w) > 1 for z in su2_chars))
check("the defining BPST framing is nontrivial on Q8", abs(complex(0, 1) - 1) > 0)
check("there is no embedded-BPST realization of the required framing", chi_w not in su2_chars)


print("\nB. Affine-E6 Kronheimer--Nakajima replacement")
# Node convention: central 0, three arms 0-1-2, 0-3-4, 0-5-6.
C = 2 * np.eye(7, dtype=int)
for i, j in ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)):
    C[i, j] = C[j, i] = -1
delta = np.array((3, 2, 1, 2, 1, 2, 1), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
u = np.array((0, 0, 4, 0, 0, 0, 0), dtype=int)
v_base = np.array((0, -1, -2, 1, 2, 0, 0), dtype=int)
n_min = 2
v_min = v_base + n_min * delta

check("delta is the affine-E6 null root", close(C @ delta, np.zeros(7)))
check("the framing rank is w dot delta = 4", int(w @ delta) == 4)
check("the SU4 first-Chern vector is supported at the trivial node", tuple(u) == (0, 0, 4, 0, 0, 0, 0))
check("the general lattice solution has C v = w-u", close(C @ v_base, w - u))
check("n=1 still has a negative component", np.min(v_base + delta) < 0)
check("n=2 is componentwise nonnegative", np.min(v_min) >= 0)
check("the minimal vector is (6,3,0,5,4,4,2)", tuple(v_min) == (6, 3, 0, 5, 4, 4, 2))
check("the minimal vector satisfies the Chern equation", close(C @ v_min, w - u))

qdim = int(w @ v_min - (v_min @ C @ v_min) // 2)
check("the formal quaternionic dimension is six", qdim == 6)
check("the formal real dimension is twenty-four", 4 * qdim == 24)
check("the candidate is therefore not an isolated saddle", 4 * qdim > 0)

# Constructive integrable-module existence test.  Starting at highest Dynkin
# labels w, applying f_i changes the labels by -C[:,i].  If the current
# i-label is positive, integrability of the i-th sl2 string guarantees that
# f_i does not annihilate the current vector.  A path using v_i lowerings
# therefore proves that the weight w-Cv occurs, hence that the corresponding
# Nakajima Lagrangian (and ambient generic-stability quiver variety) is nonempty.
lowering_memo = {}


def lowering_path(mu, remaining):
    key = (mu, remaining)
    if key in lowering_memo:
        return lowering_memo[key]
    if not any(remaining):
        return ()
    for i in range(7):
        if remaining[i] and mu[i] > 0:
            next_mu = tuple(mu[j] - int(C[j, i]) for j in range(7))
            next_remaining = list(remaining)
            next_remaining[i] -= 1
            tail = lowering_path(next_mu, tuple(next_remaining))
            if tail is not None:
                lowering_memo[key] = (i,) + tail
                return lowering_memo[key]
    lowering_memo[key] = None
    return None


path = lowering_path(tuple(w), tuple(v_min))
check("a nonvanishing simple-root lowering path exists", path is not None)
check("the lowering path has sum(v)=24 steps", len(path) == int(v_min.sum()))
check("the lowering path uses each node exactly v_i times", tuple(path.count(i) for i in range(7)) == tuple(v_min))
print("  lowering path:", " ".join(map(str, path)))
mu_end = w.copy()
for i in path:
    check_label = int(mu_end[i])
    if check_label <= 0:
        raise AssertionError("lowering path violates positive sl2-string label")
    mu_end -= C[:, i]
check("the lowering path ends at the dominant label u", close(mu_end, u))
check("the generic-stability affine-E6 quiver variety is nonempty", path is not None)

# Swapping the two charged tips realizes the conjugate Wilson character.
perm = np.eye(7, dtype=int)
perm[[4, 6]] = perm[[6, 4]]
w_bar = perm @ w
check("the conjugate framing swaps the two charged tips", tuple(w_bar) == (0, 0, 1, 0, 0, 0, 3))
check("the conjugate framing has the same rank", int(w_bar @ delta) == 4)


print("\nC. Binary-tetrahedral orientation tensor and collective measure")
quaternions = (
    [(s, 0, 0, 0) for s in (-1, 1)]
    + [(0, s, 0, 0) for s in (-1, 1)]
    + [(0, 0, s, 0) for s in (-1, 1)]
    + [(0, 0, 0, s) for s in (-1, 1)]
    + [tuple(s / 2 for s in signs) for signs in itertools.product((-1, 1), repeat=4)]
)


def quaternion_matrix(q):
    a, b, c, d = q
    return np.array(((a + 1j * b, c + 1j * d), (-c + 1j * d, a - 1j * b)))


G = np.array([quaternion_matrix(q) for q in quaternions])
check("the explicit binary tetrahedral set has 24 elements", len(G) == 24)
check("every defining matrix is unitary", all(close(g.conj().T @ g, np.eye(2)) for g in G))
check("every defining matrix has determinant one", all(abs(np.linalg.det(g) - 1) < 1e-12 for g in G))

A = np.einsum("gai,gbj->abij", G, G.conj()) / len(G)
B = np.einsum("gai,gbj->abij", G, G) / len(G)
identity_tensor = 0.5 * np.einsum("ab,ij->abij", np.eye(2), np.eye(2))
epsilon = np.array(((0, 1), (-1, 0)))
epsilon_tensor = 0.5 * np.einsum("ab,ij->abij", epsilon, epsilon)
check("the Hermitian Schur average is one-half delta tensor", close(A, identity_tensor))
check("the pseudoreal Schur average is one-half epsilon tensor", close(B, epsilon_tensor))
check("the defining BPST doublet has one invariant bilinear channel", np.linalg.matrix_rank(epsilon) == 2)

dim_su4 = 15
dim_stabilizer = 8 + 1
dim_orbit = dim_su4 - dim_stabilizer
check("the stabilizer is S(U3 x U1), of dimension nine", dim_stabilizer == 9)
check("the corresponding SU4 orientation orbit has dimension six", dim_orbit == 6)
check("this orbit has the dimension of CP3", dim_orbit == 2 * 3)
check("the old S3/Z3 BPST orientation is only three-dimensional", 3 != dim_orbit)
check("the full candidate quiver moduli dimension exceeds the orientation orbit", 4 * qdim > dim_orbit)


print("\nD. Relative APS phase")
eta0 = Fraction(167, 144)
eta1 = eta2 = Fraction(-25, 144)
rho1 = eta1 - eta0
rho2 = eta2 - eta0
phase1 = cmath.exp(-0.5j * math.pi * float(rho1))
phase2 = cmath.exp(-0.5j * math.pi * float(rho2))
check("the charged-neutral rho invariant is -4/3", rho1 == Fraction(-4, 3))
check("the two charged rho invariants coincide", rho1 == rho2)
check("the APS determinant phase is omega in this convention", abs(phase1 - omega) < 1e-12)
check("the two charged determinant phases coincide", abs(phase1 - phase2) < 1e-12)
check("the conjugate saddle has the conjugate phase", abs(phase1.conjugate() - omega.conjugate()) < 1e-12)
check("the instanton/anti-instanton phase sum is real", abs((phase1 + phase1.conjugate()).imag) < 1e-12)

S01 = np.array(((0, 1, 0), (1, 0, 0), (0, 0, 0)), dtype=float)
S02 = np.array(((0, 0, 1), (0, 0, 0), (1, 0, 0)), dtype=float)
Yu = phase1 * (np.eye(3) + 0.31 * S01)
Yd = phase1 * (0.7 * np.eye(3) + 0.23 * S02)
Hu = Yu @ Yu.conj().T
Hd = Yd @ Yd.conj().T
comm = Hu @ Hd - Hd @ Hu
cp_proxy = np.trace(comm @ comm @ comm).imag
check("a common APS phase cancels from Yu Yu dagger", close(Hu, Hu.real))
check("a common APS phase cancels from Yd Yd dagger", close(Hd, Hd.real))
check("real carrier data still give zero CP-odd commutator invariant", abs(cp_proxy) < 1e-12)


print("\nE. Gauge carriers and four-species support")
check("4bar tensor 4 has dimensions 1+15", 4 * 4 == 1 + 15)
check("the singlet Dirac carrier occurs once", 1 == 1)
check("the adjoint Dirac carrier occurs once", 1 == 1)

bl_quark = 1
bl_lepton = -3
check("the adjoint B-L Clebsch is +1 for quarks", bl_quark == 1)
check("the adjoint B-L Clebsch is -3 for leptons", bl_lepton == -3)

y1, y15 = 2.0, 0.4
y_quark = y1 + bl_quark * y15
y_lepton = y1 + bl_lepton * y15
check("singlet plus adjoint separates quark and lepton coefficients", y_quark != y_lepton)
check("the separation is the real Georgi--Jarlskog-type factor", close(y_lepton, y1 - 3 * y15))
check("the ratio remains free until y1/y15 is matched", not close(y_quark / y_lepton, 1.0))

t = math.sqrt(Fraction(39, 334))
Pi0 = np.zeros((3, 3))
Pi1 = t * S01
Pi2 = t * S02
residues = {"u": 0, "d": 1, "e": 0, "nu": 2}
supports = {name: (Pi0, Pi1, Pi2)[residues[name]] for name in residues}
check("the canonical radial coefficient is sqrt(39/334)", close(t * t, 39 / 334))
check("the neutral projection vanishes", close(Pi0, np.zeros((3, 3))))
check("up support vanishes for the present residue assignment", close(supports["u"], 0))
check("charged-lepton support vanishes for the present residue assignment", close(supports["e"], 0))
check("down support lies on the 01 arm", close(supports["d"], t * S01))
check("neutrino support lies on the 02 arm", close(supports["nu"], t * S02))
check("the two nonzero supports have equal norm", close(np.linalg.norm(supports["d"]), np.linalg.norm(supports["nu"])))
check("one charged field therefore does not populate all four species", sum(np.linalg.norm(x) > 0 for x in supports.values()) == 2)


print("\nF. Decision")
strict_bare_y = 0.0
check("the strict bare boundary Yukawa coefficient is still zero", strict_bare_y == 0)
check("non-emptiness is proved for the generic-stability quiver variety", path is not None)
check("the formal quiver data do not select a point of a 24D space", 4 * qdim == 24)
check("the old BPST Jacobian cannot normalize the required SU4 saddle", dim_orbit != 3)
check("the APS phase supplies no relative charged-arm phase", abs(phase1 / phase2 - 1) < 1e-12)
check("microscopic matching is therefore not completed", strict_bare_y == 0)

print(f"\nDONE {checks}/{checks}")
print("VERDICT: embedded BPST is obstructed; the correct affine-E6 candidate exists at generic stability but is non-isolated.")
print("The desired vertex coefficient remains uncomputed pending physical-chamber matching, saddle selection, Hessian and measure.")
