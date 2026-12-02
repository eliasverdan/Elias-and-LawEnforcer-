"""One-loop Coleman--Weinberg audit for the normalized Majorana Hom line.

The certificate separates a direct Hom-line mass H from the transferred
Pati--Salam carrier Delta, for which H is quadratic in Delta.
"""

from __future__ import annotations

from math import exp, log, pi, sqrt

import numpy as np


checks = 0


def check(condition: bool, label: str) -> None:
    global checks
    if not condition:
        raise AssertionError(label)
    checks += 1
    print(f"PASS {checks:02d}: {label}")


def majorana_masses_sq(d: float, h: float) -> np.ndarray:
    """Squared Takagi masses for [[0,d],[d,h]], with d,h real."""
    root = abs(h) * sqrt(h * h + 4.0 * d * d)
    return np.array(
        [d * d + 0.5 * h * h - 0.5 * root,
         d * d + 0.5 * h * h + 0.5 * root]
    )


def cw_from_squared_masses(m2: np.ndarray, q: float) -> float:
    """MS-bar fermion potential; every entry is one Majorana eigenstate."""
    m2 = np.asarray(m2, dtype=float)
    return float(
        -np.sum(m2 * m2 * (np.log(m2 / (q * q)) - 1.5))
        / (32.0 * pi * pi)
    )


def cw_scalar(d: float, h: float, q: float) -> float:
    return cw_from_squared_masses(majorana_masses_sq(d, h), q)


def cw_quadratic_coefficient(d: float, q: float) -> float:
    """Coefficient c_H in V_1(H)-V_1(0)=c_H |H|^2+O(|H|^4)."""
    ell = log(d * d / (q * q))
    return -(d * d) * (2.0 * ell - 1.0) / (16.0 * pi * pi)


# Exact one-family Takagi spectrum.
d = 1.37
h = 0.43
m2 = majorana_masses_sq(d, h)
mass_matrix = np.array([[0.0, d], [d, h]], dtype=complex)
numeric_m2 = np.linalg.eigvalsh(mass_matrix.conj().T @ mass_matrix)
check(np.allclose(m2, numeric_m2, atol=1e-13), "closed Takagi spectrum")
check(abs(np.prod(m2) - d**4) < 1e-12, "squared-mass product is d^4")
check(abs(np.sum(m2) - (2.0 * d * d + h * h)) < 1e-12,
      "squared-mass trace is 2d^2+h^2")

# The analytic second-order coefficient agrees with the determinant.
for q_over_d in (0.55, 1.0, 1.8):
    q = q_over_d * d
    step = 2.0e-3 * d
    finite_c = (
        cw_scalar(d, step, q) + cw_scalar(d, -step, q)
        - 2.0 * cw_scalar(d, 0.0, q)
    ) / (2.0 * step * step)
    exact_c = cw_quadratic_coefficient(d, q)
    check(abs(finite_c - exact_c) < 2.0e-6,
          f"CW quadratic coefficient at Q/d={q_over_d}")

natural_c = cw_quadratic_coefficient(d, d)
check(abs(natural_c - d * d / (16.0 * pi * pi)) < 1e-14,
      "natural matching scale gives a positive Hom-line curvature")
q_flip = d / exp(0.25)
check(abs(cw_quadratic_coefficient(d, q_flip)) < 1e-14,
      "finite MS-bar coefficient changes sign at Q=d exp(-1/4)")
check(cw_quadratic_coefficient(d, 0.5 * d) < 0.0,
      "the isolated finite coefficient is negative far below the mass scale")
check(cw_quadratic_coefficient(d, 2.0 * d) > 0.0,
      "the isolated finite coefficient is positive above the mass scale")

# Degenerate Dirac background: an arbitrary symmetric family tensor reduces
# by Takagi factorization to independent copies of the scalar formula.
rng = np.random.default_rng(402)
raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
t_random = (raw + raw.T) / 2.0
rho = 0.31
block_mass = np.block(
    [[np.zeros((3, 3), dtype=complex), d * np.eye(3)],
     [d * np.eye(3), rho * t_random]]
)
block_m2 = np.linalg.eigvalsh(block_mass.conj().T @ block_mass)
takagi_values = np.linalg.svd(rho * t_random, compute_uv=False)
reduced_m2 = np.concatenate(
    [majorana_masses_sq(d, float(value)) for value in takagi_values]
)
check(np.allclose(np.sort(block_m2), np.sort(reduced_m2), atol=1e-12),
      "degenerate family determinant is Takagi-diagonal")

# The canonical charged profile from the affine-E6/APS normalization.
c_0l = np.array([[0.0, 1.0, 1.0],
                 [1.0, 0.0, 0.0],
                 [1.0, 0.0, 0.0]])
t_0l = sqrt(39.0 / 334.0) * c_0l
profile_norm = float(np.trace(t_0l.T @ t_0l))
profile_singular = np.linalg.svd(t_0l, compute_uv=False)
check(abs(profile_norm - 78.0 / 167.0) < 1e-14,
      "canonical Hom-line profile has norm 78/167")
check(np.linalg.matrix_rank(t_0l, tol=1e-13) == 2,
      "canonical charged family tensor has rank two")
check(np.allclose(np.sort(profile_singular),
                  [0.0, sqrt(39.0 / 167.0), sqrt(39.0 / 167.0)],
                  atol=1e-13),
      "canonical profile has two equal nonzero Takagi values")

# Direct-profile curvature and its canonical normalization.
y_r = 0.73
rho_step = 1.0e-3
q = d
for sign in (-1.0, 1.0):
    h_family = sign * rho_step * y_r * t_0l
    full_mass = np.block(
        [[np.zeros((3, 3)), d * np.eye(3)],
         [d * np.eye(3), h_family]]
    )
    eigen_m2 = np.linalg.eigvalsh(full_mass.T @ full_mass)
    if sign < 0.0:
        v_minus = cw_from_squared_masses(eigen_m2, q)
    else:
        v_plus = cw_from_squared_masses(eigen_m2, q)
zero_m2 = np.full(6, d * d)
v_zero = cw_from_squared_masses(zero_m2, q)
numeric_profile_c = (v_plus + v_minus - 2.0 * v_zero) / (2.0 * rho_step**2)
exact_profile_c = natural_c * y_r * y_r * profile_norm
check(abs(numeric_profile_c - exact_profile_c) < 2.0e-7,
      "direct-profile determinant carries the exact 78/167 normalization")
profile_hessian = 2.0 * exact_profile_c
expected_hessian = d * d * y_r * y_r * profile_norm / (8.0 * pi * pi)
check(abs(profile_hessian - expected_hessian) < 1e-14,
      "natural-scale direct Hom-line Hessian is strictly positive")

# At the transferred Pati--Salam point H=y_R Delta Delta, the same determinant
# starts at fourth order in the fundamental carrier Delta.
def composite_delta_v(w: float) -> float:
    h_family = y_r * w * w * t_0l
    full_mass = np.block(
        [[np.zeros((3, 3)), d * np.eye(3)],
         [d * np.eye(3), h_family]]
    )
    return cw_from_squared_masses(np.linalg.eigvalsh(full_mass.T @ full_mass), d)


w1, w2 = 3.0e-2, 1.5e-2
dv1 = composite_delta_v(w1) - composite_delta_v(0.0)
dv2 = composite_delta_v(w2) - composite_delta_v(0.0)
check(abs(dv1 / dv2 - (w1 / w2) ** 4) < 3.0e-3,
      "composite determinant begins at Delta^4")
second_difference = (
    composite_delta_v(1.0e-3) + composite_delta_v(-1.0e-3)
    - 2.0 * composite_delta_v(0.0)
) / (1.0e-3**2)
check(abs(second_difference) < 1.0e-7,
      "one-loop Delta Hessian vanishes at the zero carrier")
leading_composite = natural_c * y_r * y_r * profile_norm
check(leading_composite > 0.0,
      "natural-scale fermion loop raises the composite Delta quartic")

# The transferred tree potential at Y=mu I also has positive Hom curvature.
mu = d * d
f0 = 1.0
tree_c = f0 * mu / (2.0 * pi * pi)
check(tree_c > 0.0, "transferred tree Hom-line curvature is positive")
check(abs(natural_c / tree_c - 1.0 / (8.0 * f0)) < 1e-14,
      "fermion/tree curvature ratio at Q=sqrt(mu) is 1/(8F0)")
check(tree_c + natural_c > 0.0,
      "tree plus fermion curvature cannot activate H at natural matching")

# A full-rank family Majorana tensor needs more support than T_0L.
e00 = np.diag([1.0, 0.0, 0.0])
b0 = np.array([[0.0, 0.0, 0.0],
               [0.0, 0.0, 1.0],
               [0.0, 1.0, 0.0]])
a, b, c = 0.4, -0.7, 0.3
family = a * e00 + b * b0 + c * c_0l
expected_det = b * (2.0 * c * c - a * b)
check(abs(np.linalg.det(family) - expected_det) < 1e-14,
      "three-support determinant is b(2c^2-ab)")
check(np.linalg.matrix_rank(family) == 3,
      "neutral plus charged supports can give full family rank")
check(abs(np.linalg.det(t_0l)) < 1e-14,
      "the selected charged profile alone cannot give full family rank")

# Wilsonian boundary comparison: the same normalized tensor has the audited
# NJL threshold, but strict bare matching sets its exchange coefficient to zero.
t_sq = 39.0 / 167.0
gamma_c = 4.0 * pi * pi / t_sq
check(abs(gamma_c - 169.048608716095) < 1e-12,
      "hard-cutoff boundary critical coupling")
check(0.0 < gamma_c, "strict bare G4 Lambda^2=0 is subcritical")
check((4.0 * pi) ** 2 < gamma_c,
      "even g=4pi at equal exchange and cutoff scales is subcritical")


def cutoff_integral(mass_sq: float, cutoff: float = 1.0) -> float:
    """Integral of log(1+m^2/p^2) for one four-dimensional Majorana mode."""
    if mass_sq == 0.0:
        return 0.0
    l2 = cutoff * cutoff
    return (
        l2 * l2 * log(1.0 + mass_sq / l2)
        + l2 * mass_sq
        - mass_sq * mass_sq * log(1.0 + l2 / mass_sq)
    ) / (32.0 * pi * pi)


def cutoff_integral_prime(mass_sq: float, cutoff: float = 1.0) -> float:
    l2 = cutoff * cutoff
    if mass_sq == 0.0:
        return l2 / (16.0 * pi * pi)
    return (l2 - mass_sq * log(1.0 + l2 / mass_sq)) / (16.0 * pi * pi)


step_s = 1.0e-6
check(abs(cutoff_integral(step_s) / step_s - 1.0 / (16.0 * pi * pi))
      < 1.0e-6,
      "hard-cutoff determinant has the expected quadratic divergence")
numeric_ip = (cutoff_integral(0.37 + 1.0e-6)
              - cutoff_integral(0.37 - 1.0e-6)) / (2.0e-6)
check(abs(numeric_ip - cutoff_integral_prime(0.37)) < 1.0e-10,
      "closed hard-cutoff determinant derivative")

# Exact NJL/Hubbard--Stratonovich potential for the two equal Takagi values.
t = sqrt(t_sq)


def cutoff_boundary_potential(rho: float, gamma: float) -> float:
    return rho * rho / (2.0 * gamma) - 2.0 * cutoff_integral(t_sq * rho * rho)


def cutoff_boundary_derivative(rho: float, gamma: float) -> float:
    return rho / gamma - 4.0 * t_sq * rho * cutoff_integral_prime(
        t_sq * rho * rho
    )


subcritical = 0.9 * gamma_c
supercritical = 2.0 * gamma_c
check(1.0 / subcritical - profile_norm / (8.0 * pi * pi) > 0.0,
      "subcritical hard-cutoff origin has positive curvature")
check(1.0 / supercritical - profile_norm / (8.0 * pi * pi) < 0.0,
      "supercritical hard-cutoff origin has negative curvature")

lo, hi = 1.0e-8, 100.0
check(cutoff_boundary_derivative(lo, supercritical) < 0.0,
      "supercritical potential initially descends")
check(cutoff_boundary_derivative(hi, supercritical) > 0.0,
      "supercritical potential eventually rises")
for _ in range(160):
    mid = 0.5 * (lo + hi)
    if cutoff_boundary_derivative(mid, supercritical) < 0.0:
        lo = mid
    else:
        hi = mid
rho_star = 0.5 * (lo + hi)
check(rho_star > 0.0, "exact hard-cutoff gap equation has a nonzero root")
check(cutoff_boundary_potential(rho_star, supercritical) < 0.0,
      "supercritical nonzero root lies below the zero profile")
curvature_star = (
    cutoff_boundary_derivative(rho_star + 1.0e-5, supercritical)
    - cutoff_boundary_derivative(rho_star - 1.0e-5, supercritical)
) / (2.0e-5)
check(curvature_star > 0.0, "supercritical nonzero root is locally stable")

# Dimensional regularization has no quadratic term in the massless boundary
# theory; the difference from the Wilsonian cutoff is a local mass matching.
small_rho = 1.0e-3
massless_ms = -2.0 * (
    (t_sq * small_rho * small_rho) ** 2
    * (log(t_sq * small_rho * small_rho) - 1.5)
) / (32.0 * pi * pi)
check(abs(massless_ms / (small_rho * small_rho)) < 1.0e-6,
      "massless MS-bar determinant has no Hom-line quadratic term")

# A finite local counterterm shifts the isolated MS-bar curvature arbitrarily;
# its value must therefore be supplied by a matching condition.
loop_c = cw_quadratic_coefficient(d, 0.5 * d)
check(loop_c < 0.0, "low-scale finite loop term chosen for counterterm test")
check(loop_c + 2.0 * abs(loop_c) > 0.0,
      "an allowed finite counterterm reverses the loop-only sign")

print(f"ALL CHECKS PASSED ({checks}/{checks})")
print(f"profile_norm={profile_norm:.15f}")
print(f"gamma_c={gamma_c:.15f}")
print(f"rho_star_at_2gamma_c={rho_star:.15f}")
print(f"natural_direct_profile_hessian={profile_hessian:.15e}")
print("gate=one-loop determinant does not derive nonzero Majorana activation")
