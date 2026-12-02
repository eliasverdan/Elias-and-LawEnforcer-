"""Exact-spectrum pilot for a conditional reconstruction of spectral dynamics.

No old scales, measured gauge couplings, or old executables are used. This
checks a declared positive Euclidean product operator, not the full physical
metric-bundle theory. Numerical S3 sums support analytic sign proofs.
"""
from pathlib import Path
from math import ceil, exp, pi, sqrt
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tmp" / "restriction_runtime_2026-09-09"))
import numpy as np
import sympy as S

checks = {}


def check(name, value):
    checks[name] = bool(value)
    assert value, name


def sphere_heat(x, padding=0):
    # +/- Dirac eigenvalues (n+3/2)/R, degeneracy (n+1)(n+2) each.
    n = np.arange(int(ceil(12*x + 5 + padding)), dtype=float)
    a = ((n + 1.5)/x)**2
    terms = 2*(n + 1)*(n + 2)*np.exp(-a)
    return float(terms.sum()), float((2*a*terms).sum())


def sphere_poisson(x):
    k = np.arange(-int(ceil(12/x + 5)), int(ceil(12/x + 5)) + 1)
    weights = (-1.)**k * np.exp(-pi*pi*k*k*x*x)
    return float(sqrt(pi)*((x**3/2-x/4)*weights.sum()
                          - pi*pi*x**5*(k*k*weights).sum()))


grid = np.geomspace(.25, 100., 81)
heat = [sphere_heat(float(x)) for x in grid]
check("exact_S3_heat_and_radius_derivative_positive_on_grid",
      all(h > 0 and dh > 0 for h, dh in heat))
check("S3_sum_converged_under_larger_truncation",
      all(abs(sphere_heat(float(x), 40)[0]/h-1) < 1e-13
          for x, (h, _) in zip(grid, heat)))
poisson_errors = [abs(sphere_poisson(float(x))/sphere_heat(float(x))[0]-1)
                  for x in np.geomspace(.5, 30., 40)]
check("independent_Poisson_and_eigenvalue_sums_agree", max(poisson_errors) < 2e-10)
derivative_errors = []
for x in np.geomspace(.4, 30., 25):
    eps = 1e-5
    fd = (sphere_heat(float(x*exp(eps)))[0]-sphere_heat(float(x*exp(-eps)))[0])/(2*eps)
    derivative_errors.append(abs(fd/sphere_heat(float(x))[1]-1))
check("radius_derivative_agrees_with_finite_difference", max(derivative_errors) < 1e-7)

x = S.symbols("x", positive=True)
asymptotic = S.sqrt(S.pi)*(x**3/S.Integer(2)-x/S.Integer(4))
x_fake = 1/sqrt(6)
h_fake, dh_fake = sphere_heat(x_fake)
check("two_term_radius_minimum_is_not_exact_stationary_point",
      S.simplify(S.diff(asymptotic, x).subs(x, 1/S.sqrt(6))) == 0
      and float(asymptotic.subs(x, x_fake)) < 0 and dh_fake > 0)

# Build the composite Majorana block independently, including arbitrary
# singular vectors, and compare its spectrum with the invariant formula.
rng = np.random.default_rng(9410)
composite_errors = []
for _ in range(20):
    delta = rng.normal(size=(2, 4)) + 1j*rng.normal(size=(2, 4))
    K = np.einsum("aJ,bI->aIbJ", delta, delta).reshape(8, 8)
    squared_singular = np.linalg.eigvalsh(delta @ delta.conj().T)
    a, b = squared_singular
    expected = np.sort([0., 0., 0., 0., a*a, b*b, a*b, a*b])
    actual = np.linalg.eigvalsh(K.conj().T @ K)
    composite_errors.append(float(np.max(np.abs(actual-expected))/max(expected[-1],1)))
check("crossed_Majorana_spectrum_from_full_complex_matrix",
      max(composite_errors) < 1e-12)

q = S.symbols("q", real=True)
orientation_difference = 4*q - 3 - q**4
check("exact_rank_two_heat_advantage_factorization",
      S.expand(orientation_difference+(1-q)**2*(q*q+2*q+3)) == 0)
orientation_samples = []
for y in [.01, .1, 1., 4., 10., 100.]:
    rank1 = 7 + exp(-y)
    rank2 = 4 + 4*exp(-y/4)
    orientation_samples.append({"dimensionless_y":y,"rank1_heat":rank1,
                                "rank2_heat":rank2,"difference":rank2-rank1})
check("rank_two_lower_bare_heat_at_fixed_norm", all(r["difference"] < 0 for r in orientation_samples))

t = S.symbols("t", positive=True)
scalar_exact = S.exp(-t*t)
scalar_truncated = 1-t*t+t**4/2
check("quartic_scalar_minimum_is_not_exact_stationary_point",
      S.diff(scalar_truncated,t).subs(t,1) == 0
      and S.diff(scalar_exact,t).subs(t,1) == -2/S.E)

# Curved external heat coefficient: V=aH, F=bH, b=a/(6 Lambda^2).
H, L, C, MP = S.symbols("H L C MP", positive=True)
V, F = C*L**4*H, C*L**2*H/6
VE = S.simplify(MP**4*V/F**2)
check("Einstein_frame_uses_field_dependent_gravitational_coefficient",
      VE == 36*MP**4/(C*H) and S.diff(VE,H) == -36*MP**4/(C*H**2))
check("truncated_constant_gravity_and_radius_equations_incompatible",
      S.simplify(4*V/F) == 24*L**2
      and S.simplify(2*S.diff(V,H)/S.diff(F,H)) == 12*L**2)

# General low-energy two-field logarithmic potential and mixed Hessian.
ell, z, mu = S.symbols("ell z mu", real=True)
A, B = S.Function("A")(z), S.Function("B")(z)
U = S.exp(-4*ell)*(A+B*ell)
raw_hessian = S.hessian(U, (ell,z))*S.exp(4*ell)
a0,a1,a2,b0,b1,b2 = S.symbols("a0 a1 a2 b0 b1 b2", real=True)
# Stationarity constrains values and first derivatives at one point, not
# the functions in a neighborhood. Freeze the jets before substitution.
raw_jets = raw_hessian.xreplace({S.diff(A,z,2):a2,S.diff(A,z):a1,A:a0,
                                 S.diff(B,z,2):b2,S.diff(B,z):b1,B:b0})
crit_hessian = raw_jets.subs({a0:b0/S.Integer(4)-b0*ell,a1:-ell*b1}, simultaneous=True)
expected_hessian = S.Matrix([[-4*b0,b1],[b1,a2+ell*b2]])
check("joint_radius_shape_Hessian_at_stationarity",
      all(S.simplify(v)==0 for v in crit_hessian-expected_hessian))
bb, bp, cc = S.symbols("bb bp cc", real=True)
det = S.det(S.Matrix([[-4*bb,bp],[bp,cc]]))
check("mixed_stability_requires_Schur_condition",
      S.simplify(det/(-4*bb)-(cc+bp**2/(4*bb)))==0)

result = {
 "scope":"Conditional Euclidean product spectral action and symbolic EFT identities; not a physical metric-bundle vacuum or complete quantum action.",
 "checks":checks,"passed":sum(checks.values()),"total":len(checks),
 "spectrum_grid":{"points":len(grid),"Lambda_R_min":float(grid[0]),"Lambda_R_max":float(grid[-1]),
                  "Poisson_max_relative_error":max(poisson_errors),
                  "finite_difference_max_relative_error":max(derivative_errors),
                  "tail_rule":"n_max=ceil(12 Lambda R+5); enlarged by 40 for convergence cross-check. Analytic positivity is modewise, not inferred from the grid."},
 "spurious_radius_minimum":{"Lambda_R":x_fake,"two_term_heat":float(asymptotic.subs(x,x_fake)),
                             "exact_heat":h_fake,"exact_dheat_dlogR":dh_fake},
 "Majorana_composite_max_eigenvalue_error":max(composite_errors),
 "bare_Jordan_rank_orientation":orientation_samples,
 "exact_scalar_derivative_at_truncated_minimum":-2/exp(1),
 "external_two_derivative_equations":{"Einstein_R4_over_Lambda2":24,"radius_R4_over_Lambda2":12,
                                      "scope":"Both curvature values lie outside the low-curvature expansion; exact Euclidean monotonicity supplies the stronger limited-model result."},
 "source_sha256":{Path(__file__).name:hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
}
Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps(result,indent=2))
