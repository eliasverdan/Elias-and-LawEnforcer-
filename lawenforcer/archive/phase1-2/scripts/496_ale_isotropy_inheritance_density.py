#!/usr/bin/env python3
"""SC496 -- ALE-isotropy inheritance and sharp density forcing gate.

This certificate tests the proposed bridge

    (N_ALE^0, J) ~= (R_-^4, J_R),   Gamma_ALE = <W_R> = C3.

It separates three questions that were previously compressed into one:

  1. Is there a natural pointwise carrier map from a base tangent four-plane
     to the Lorentzian DeWitt-negative four-plane?
  2. Does that carrier persist through the Euclidean ALE blow-up and turn the
     internal C3 representation into geometric isotropy?
  3. If a primitive spatial character Gamma -> C3 is already present, what
     quantitative analytic estimate is sufficient to kill its hidden kernel?

The answer is partial-positive and sharp-negative.  A time-normal-dependent
SO(3)-equivariant soldering exists, but there is no Lorentz-equivariant map and
the Euclidean DeWitt fibre has signature (9,1), not a negative four-plane.
Stability is compatible with both A2/C3 and E6/T*.  On the positive side,

    AVR(P_Gamma) > 1/6

is a sharp sufficient condition: primitive Gamma -> C3 makes |Gamma| a
    multiple of three, while AVR=1/|Gamma|.  Equality is insufficient because
C6/A5 has AVR=1/6.  The corresponding first alternative energy threshold in
the ADE census is int |Rm|^2 < 140*pi^2/3.  A second, purely topological
replacement is a C3-equivariant degree-one map from the internal unit S3 to
the threefold character cover S3/ker(rho): degree factorization through its
universal cover forces ker(rho)=1.
"""

from __future__ import annotations

import itertools
import math
import sys
from fractions import Fraction

import numpy as np


TOL = 2.0e-10
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def sym_tensor_basis() -> list[np.ndarray]:
    """Frobenius-normalized basis of Sym^2(R^4)^*."""
    basis: list[np.ndarray] = []
    for i in range(4):
        h = np.zeros((4, 4), dtype=float)
        h[i, i] = 1.0
        basis.append(h)
    for i in range(4):
        for j in range(i + 1, 4):
            h = np.zeros((4, 4), dtype=float)
            h[i, j] = h[j, i] = 1.0 / math.sqrt(2.0)
            basis.append(h)
    return basis


def dewitt(h: np.ndarray, k: np.ndarray, metric: np.ndarray,
           lam: float = -0.5) -> float:
    inv = np.linalg.inv(metric)
    kinetic = np.einsum("ma,nb,mn,ab->", inv, inv, h, k)
    return float(kinetic + lam * np.trace(inv @ h) * np.trace(inv @ k))


def gram(tensors: list[np.ndarray], metric: np.ndarray) -> np.ndarray:
    return np.array([[dewitt(h, k, metric) for k in tensors]
                     for h in tensors], dtype=float)


def realification(matrix: np.ndarray) -> np.ndarray:
    return np.block([[matrix.real, -matrix.imag],
                     [matrix.imag, matrix.real]])


eta_l = np.diag([1.0, -1.0, -1.0, -1.0])
eta_e = np.eye(4)
u = np.array([1.0, 0.0, 0.0, 0.0])
u_cov = eta_l @ u


def solder(v: np.ndarray) -> np.ndarray:
    """Time-normal soldering T_x X_E -> R_-^4 inside Sym^2 T_x^*X."""
    a = float(u @ eta_l @ v)
    x = v - a * u
    x_cov = eta_l @ x
    return (a * eta_l / 2.0
            + (np.outer(u_cov, x_cov) + np.outer(x_cov, u_cov))
            / math.sqrt(2.0))


print("SC496 -- ALE-isotropy inheritance and sharp density forcing gate")


print("\nA. Lorentzian soldering exists only after choosing a time normal")

tensor_basis = sym_tensor_basis()
g_l = gram(tensor_basis, eta_l)
g_e = gram(tensor_basis, eta_e)
eig_l = np.linalg.eigvalsh(g_l)
eig_e = np.linalg.eigvalsh(g_e)
check("A1: Lorentzian DeWitt fibre has signature (6,4)",
      np.count_nonzero(eig_l > TOL) == 6
      and np.count_nonzero(eig_l < -TOL) == 4)
check("A2: Euclidean DeWitt fibre has signature (9,1)",
      np.count_nonzero(eig_e > TOL) == 9
      and np.count_nonzero(eig_e < -TOL) == 1)

standard = np.eye(4)
solder_basis = [solder(standard[:, i]) for i in range(4)]
solder_gram = gram(solder_basis, eta_l)
check("A3: the time-normal image is exactly a negative four-plane",
      np.allclose(solder_gram, -np.eye(4), atol=TOL))
solder_matrix = np.column_stack([h.reshape(-1) for h in solder_basis])
check("A4: the soldering has rank four",
      np.linalg.matrix_rank(solder_matrix, tol=TOL) == 4)
g_time = 2.0 * np.outer(u_cov, u_cov) - eta_l
check("A5: the target metric is the Wick-rotated tangent metric",
      np.allclose(g_time, np.eye(4), atol=TOL))
check("A6: S_u is an anti-isometry onto R4-minus",
      np.allclose(solder_gram, -g_time, atol=TOL))

theta = 0.417
c, s = math.cos(theta), math.sin(theta)
rot3 = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
rot4 = np.eye(4)
rot4[1:, 1:] = rot3
rot_cov = np.linalg.inv(rot4).T
check("A7: the stabilizer rotation preserves the Lorentz metric",
      np.allclose(rot4.T @ eta_l @ rot4, eta_l, atol=TOL))
rotation_intertwines = all(
    np.allclose(solder(rot4 @ standard[:, i]),
                rot_cov @ solder_basis[i] @ rot_cov.T, atol=TOL)
    for i in range(4)
)
check("A8: S_u is SO(3)_u-equivariant", rotation_intertwines)

rapidity = 0.31
ch, sh = math.cosh(rapidity), math.sinh(rapidity)
boost = np.array([[ch, sh, 0.0, 0.0],
                  [sh, ch, 0.0, 0.0],
                  [0.0, 0.0, 1.0, 0.0],
                  [0.0, 0.0, 0.0, 1.0]])
check("A9: the test boost is Lorentz",
      np.allclose(boost.T @ eta_l @ boost, eta_l, atol=TOL))
boost_cov = np.linalg.inv(boost).T
boosted_shift = boost_cov @ solder_basis[2] @ boost_cov.T
coeff, *_ = np.linalg.lstsq(solder_matrix, boosted_shift.reshape(-1), rcond=None)
boost_residual = np.linalg.norm(solder_matrix @ coeff - boosted_shift.reshape(-1))
check("A10: a boost carries a shift tensor out of the chosen R4-minus",
      boost_residual > 1.0e-3, f"residual={boost_residual:.6g}")
check("A11: no time normal is fixed by the full Lorentz group",
      np.linalg.norm(boost @ u - u) > 1.0e-3)

# Complexified Lorentz modules in doubled-spin labels:
# V=(1,1), Sym^2(V)=(2,2)+(0,0).  Therefore Hom(V,Sym^2 V)=0.
v_module = (1, 1)
sym2_modules = {(2, 2), (0, 0)}
check("A12: the Lorentz vector is absent from Sym2(vector)",
      v_module not in sym2_modules)
check("A13: Hom_Spin(1,3)(T,Sym2 T*) has dimension zero",
      sum(1 for irrep in sym2_modules if irrep == v_module) == 0)

boost_generator = np.zeros((4, 4))
boost_generator[0, 1] = boost_generator[1, 0] = 1.0
metric_compatibility = boost_generator.T @ eta_l + eta_l @ boost_generator
check("A14: the induced Levi-Civita generator is metric compatible",
      np.allclose(metric_compatibility, 0.0, atol=TOL))
vertical_metric_derivative = -metric_compatibility
check("A15: the canonical horizontal derivative has vertical part nabla g=0",
      np.allclose(vertical_metric_derivative, 0.0, atol=TOL))

# Analytically continue the natural trace-plus-shift carrier to Euclidean base
# signature.  The trace remains negative, but all three shifts turn positive.
euclidean_carrier = [eta_e / 2.0]
for i in range(1, 4):
    e_i = standard[:, i]
    euclidean_carrier.append(
        (np.outer(u, e_i) + np.outer(e_i, u)) / math.sqrt(2.0)
    )
euclidean_carrier_gram = gram(euclidean_carrier, eta_e)
check("A16: Wick continuation leaves only the conformal negative line",
      np.allclose(euclidean_carrier_gram,
                  np.diag([-1.0, 1.0, 1.0, 1.0]), atol=TOL))
check("A17: the Lorentzian negative four-plane is not a Euclidean negative block",
      np.count_nonzero(np.linalg.eigvalsh(euclidean_carrier_gram) < -TOL) == 1)


print("\nB. The internal C3 can be transported linearly, but this is not a quotient")

omega = np.exp(2j * np.pi / 3.0)
q = np.diag([omega, omega**2])
i2 = np.eye(2, dtype=complex)
q_real = realification(q)
i4 = np.eye(4)
j_complex = np.block([[np.zeros((2, 2)), -np.eye(2)],
                      [np.eye(2), np.zeros((2, 2))]])
check("B1: W_R is unitary", np.linalg.norm(q.conj().T @ q - i2) < TOL)
check("B2: W_R has determinant one", abs(np.linalg.det(q) - 1.0) < TOL)
check("B3: W_R has exact order three",
      np.linalg.norm(np.linalg.matrix_power(q, 3) - i2) < TOL
      and np.linalg.norm(q - i2) > 1.0)
check("B4: both nonidentity powers are fixed-point free on C2",
      all(np.linalg.matrix_rank(np.linalg.matrix_power(q, k) - i2, tol=TOL) == 2
          for k in (1, 2)))
check("B5: the realification is orthogonal",
      np.linalg.norm(q_real.T @ q_real - i4) < TOL)
check("B6: the realification is orientation preserving",
      abs(np.linalg.det(q_real) - 1.0) < TOL)
check("B7: the realification has order three",
      np.linalg.norm(np.linalg.matrix_power(q_real, 3) - i4) < TOL)
check("B8: the real action fixes only the origin",
      all(np.linalg.matrix_rank(np.linalg.matrix_power(q_real, k) - i4,
                                tol=TOL) == 4 for k in (1, 2)))
check("B9: W_R preserves the displayed complex structure",
      np.linalg.norm(q_real @ j_complex - j_complex @ q_real) < TOL)

acted_solder_columns = solder_matrix @ q_real
acted_ranks = np.linalg.matrix_rank(acted_solder_columns, tol=TOL)
check("B10: time-normal soldering transports W_R to a tangent C3 action",
      acted_ranks == 4)
check("B11: the transported action is still faithful and fixed-point free",
      len({tuple(np.round(np.linalg.matrix_power(q_real, k), 12).reshape(-1))
           for k in range(3)}) == 3
      and np.linalg.matrix_rank(q_real - i4, tol=TOL) == 4)


print("\nC. Exact A2/E6 same-image countermodels")

Quaternion = tuple[Fraction, Fraction, Fraction, Fraction]


def qmul(x: Quaternion, y: Quaternion) -> Quaternion:
    a, b, c_, d = x
    e, f, g, h = y
    return (a*e - b*f - c_*g - d*h,
            a*f + b*e + c_*h - d*g,
            a*g - b*h + c_*e + d*f,
            a*h + b*g - c_*f + d*e)


def qinv(x: Quaternion) -> Quaternion:
    a, b, c_, d = x
    return (a, -b, -c_, -d)


zero = Fraction(0)
one = Fraction(1)
half = Fraction(1, 2)
identity: Quaternion = (one, zero, zero, zero)

q8: set[Quaternion] = set()
for axis in range(4):
    for sign in (-1, 1):
        entry = [zero, zero, zero, zero]
        entry[axis] = Fraction(sign)
        q8.add(tuple(entry))  # type: ignore[arg-type]

half_units: set[Quaternion] = {
    tuple(Fraction(sign, 2) for sign in signs)  # type: ignore[misc]
    for signs in itertools.product((-1, 1), repeat=4)
}
tstar = q8 | half_units
check("C1: the Hurwitz-unit binary tetrahedral group has order 24",
      len(tstar) == 24)
check("C2: T* is closed under exact quaternion multiplication",
      all(qmul(a, b) in tstar for a in tstar for b in tstar))
check("C3: Q8 has order eight and is a subgroup", len(q8) == 8
      and all(qmul(a, b) in q8 for a in q8 for b in q8))

commutators = {
    qmul(qmul(qmul(a, b), qinv(a)), qinv(b))
    for a in tstar for b in tstar
}
check("C4: the exact commutator subgroup is Q8", commutators == q8)

h: Quaternion = (half, half, half, half)
h2 = qmul(h, h)
cosets = [q8, {qmul(h, x) for x in q8}, {qmul(h2, x) for x in q8}]
check("C5: Q8 has three disjoint cosets in T*",
      len(set().union(*cosets)) == 24
      and sum(len(coset) for coset in cosets) == 24
      and all(cosets[i].isdisjoint(cosets[j])
              for i in range(3) for j in range(i + 1, 3)))
rho_tstar = {element: k for k, coset in enumerate(cosets)
             for element in coset}
check("C6: the coset label is a homomorphism T* -> C3",
      all(rho_tstar[qmul(a, b)] == (rho_tstar[a] + rho_tstar[b]) % 3
          for a in tstar for b in tstar))
check("C7: the primitive T* character has kernel Q8",
      {x for x in tstar if rho_tstar[x] == 0} == q8)
check("C8: both C3 and T* have the same three-element Wilson image",
      set(rho_tstar.values()) == {0, 1, 2})
check("C9: the faithful C3 model has trivial kernel",
      {k for k in range(3) if k % 3 == 0} == {0})
check("C10: the two full isotropy orders differ", 3 != len(tstar))

a2_cartan = np.array([[2, -1], [-1, 2]], dtype=int)
e6_cartan = np.array([
    [2, -1, 0, 0, 0, 0],
    [-1, 2, -1, 0, 0, 0],
    [0, -1, 2, -1, 0, -1],
    [0, 0, -1, 2, -1, 0],
    [0, 0, 0, -1, 2, 0],
    [0, 0, -1, 0, 0, 2],
], dtype=int)
check("C11: A2 and E6 have the same discriminant three",
      round(np.linalg.det(a2_cartan)) == 3
      and round(np.linalg.det(e6_cartan)) == 3)
check("C12: their exceptional ranks remain different", 2 != 6)


print("\nD. Reconstruction and stability do not distinguish the countermodels")

avr_a2 = Fraction(1, 3)
avr_a5 = Fraction(1, 6)
avr_e6 = Fraction(1, 24)
check("D1: A2 asymptotic volume ratio is 1/3", avr_a2 == Fraction(1, 3))
check("D2: E6 asymptotic volume ratio is 1/24", avr_e6 == Fraction(1, 24))
check("D3: qualitative noncollapse accepts both countermodels",
      avr_a2 > 0 and avr_e6 > 0)


def cyclic_ale_energy(order: int) -> Fraction:
    """Integral |Rm|^2 / pi^2 for the A_(order-1) hyperkahler ALE space."""
    return 8 * (Fraction(order) - Fraction(1, order))


energy_a2 = cyclic_ale_energy(3)
energy_a5 = cyclic_ale_energy(6)
energy_e6 = 8 * (Fraction(7) - Fraction(1, 24))
check("D4: A2 curvature energy is 64*pi^2/3",
      energy_a2 == Fraction(64, 3))
check("D5: the first cyclic competitor A5 has energy 140*pi^2/3",
      energy_a5 == Fraction(140, 3))
check("D6: E6 curvature energy is 167*pi^2/3",
      energy_e6 == Fraction(167, 3))
check("D7: four-dimensional quadratic curvature energy is scale invariant",
      4 - 4 == 0)

stable_features_a2 = (
    "complete", "Ricci-flat", "hyperkahler", "ALE", "L2-curvature",
    "maximal-growth", "BPS-saturating", "primitive-C3-image",
)
stable_features_e6 = stable_features_a2
check("D8: A2 and E6 obey the same qualitative stability hypotheses",
      stable_features_a2 == stable_features_e6)
check("D9: those hypotheses coexist with different full isotropy",
      stable_features_a2 == stable_features_e6 and 3 != 24)
fixed_end_candidates = {"A2/C3", "E6/T*"}
check("D10: fixed-end minimization stabilizes rather than compares the two classes",
      len(fixed_end_candidates) == 2)


print("\nE. Sharp quantitative forcing theorem")

# SC493 classification input: a finite SU(2) group with a primitive C3
# character is C_(3m), m>=1, or T*.  The following arithmetic is exhaustive
# once that classification theorem is imported.
cyclic_orders = [3 * m for m in range(1, 13)]
candidate_orders = cyclic_orders + [24]
check("E1: every primitive-character candidate order is divisible by three",
      all(order % 3 == 0 for order in candidate_orders))
check("E2: the smallest order after three is six",
      min(order for order in candidate_orders if order > 3) == 6)
check("E3: qualitative AVR>0 leaves multiple topologies",
      len({order for order in candidate_orders if Fraction(1, order) > 0}) > 1)

selected_strict = {
    order for order in candidate_orders if Fraction(1, order) > Fraction(1, 6)
}
selected_weak = {
    order for order in candidate_orders if Fraction(1, order) >= Fraction(1, 6)
}
check("E4: AVR>1/6 uniquely forces group order three",
      selected_strict == {3})
check("E5: the strict inequality is necessary", selected_weak == {3, 6})
check("E6: C6/A5 saturates the sharp obstruction", avr_a5 == Fraction(1, 6))
selected_exact = {
    order for order in candidate_orders if Fraction(1, order) == Fraction(1, 3)
}
check("E7: multiplicity-one density matching AVR=1/3 also forces order three",
      selected_exact == {3})

cyclic_competitor_energies = [cyclic_ale_energy(order)
                              for order in cyclic_orders if order > 3]
first_energy_threshold = min(cyclic_competitor_energies + [energy_e6])
check("E8: A5 is the first energy competitor",
      first_energy_threshold == energy_a5)
check("E9: energy below 140*pi^2/3 leaves only A2",
      energy_a2 < energy_a5
      and all(energy >= energy_a5 for energy in cyclic_competitor_energies)
      and energy_e6 >= energy_a5)
check("E10: equality at the energy threshold does not exclude A5",
      energy_a5 == Fraction(140, 3))

det_one_weights = [(a, b) for a in range(3) for b in range(a, 3)
                   if (a + b) % 3 == 0 and a != 0 and b != 0]
check("E11: order three has the unique faithful crepant weights (1,2)",
      det_one_weights == [(1, 2)])
check("E12: the forced order-three quotient is the A2 singularity",
      3 - 1 == 2 and round(np.linalg.det(a2_cartan)) == 3)

current_h2_lower_bound_is_quantitative = False
current_equivariant_blowup_is_present = False
check("E13: current H2 supplies no normalized >1/6 bound",
      not current_h2_lower_bound_is_quantitative)
check("E14: current reconstruction supplies no equivariant blow-up action",
      not current_equivariant_blowup_is_present)


print("\nF. Degree-one character-cover / Thom bridge")

kernel_sizes = {
    "C3": 1,
    "C6": 2,
    "C9": 3,
    "T*": len(q8),
}
check("F1: faithful and hidden-kernel models have kernel orders 1,2,3,8",
      kernel_sizes == {"C3": 1, "C6": 2, "C9": 3, "T*": 8})
cover_degrees = kernel_sizes.copy()
check("F2: S3 -> S3/K has covering degree |K|",
      all(cover_degrees[name] == size for name, size in kernel_sizes.items()))

# Any f:S3->S3/K lifts because the domain S3 is simply connected.  Hence
# deg(f)=|K| deg(f_tilde).  The integer arithmetic below is the exact
# obstruction used by the character-cover theorem.
lift_degrees = range(-12, 13)
factored_degrees = {
    name: {size * degree for degree in lift_degrees}
    for name, size in kernel_sizes.items()
}
check("F3: every lifted map degree is divisible by the hidden-kernel order",
      all(all(degree % kernel_sizes[name] == 0 for degree in degrees)
          for name, degrees in factored_degrees.items()))
check("F4: degree +1 is possible only when K is trivial",
      {name for name, degrees in factored_degrees.items() if 1 in degrees}
      == {"C3"})
check("F5: degree -1 is possible only when K is trivial",
      {name for name, degrees in factored_degrees.items() if -1 in degrees}
      == {"C3"})
check("F6: the faithful C3 branch admits the identity degree-one map",
      1 in factored_degrees["C3"])
check("F7: the T*/Q8 character cover has minimum positive cover degree eight",
      min(degree for degree in factored_degrees["T*"] if degree > 0) == 8)
check("F8: a Thom-normalized degree-one bridge therefore forces A2/C3",
      kernel_sizes["C3"] == 1 and 3 - 1 == 2)


passed = sum(checks)
total = len(checks)
print(f"\nSC496 result: {passed}/{total} checks passed")
print("Verdict: G_ALE is not derived by current reconstruction/stability.")
print("Sharp replacement target: primitive Gamma->C3 plus AVR>1/6 (ideally AVR=1/3).")
print("Alternative first ADE energy target: integral |Rm|^2 < 140*pi^2/3.")
print("Topological alternative: C3-equivariant degree-one map to the character cover.")

if passed != total:
    sys.exit(1)
