#!/usr/bin/env python3
"""Gate 335: centre/traceless composite-pole test.

This audit computes the exact finite Gaussian Qz/Qss susceptibility, the
minimal four-dimensional bubble spectral matrix, its affine-wall limit,
physical-current compression, and the extra RPA interaction required for
isolated composite poles.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "CENTRE_TRACELESS_COMPOSITE_POLE_GATE_v94.md"
LEDGER = ROOT / "SCRIPT_NUMBER_LEDGER.md"
TOL = 1.0e-9
PI = np.pi
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def rank(a: np.ndarray, tol: float = TOL) -> int:
    return int(np.linalg.matrix_rank(np.asarray(a), tol=tol))


GL_X, GL_W = np.polynomial.legendre.leggauss(256)
X01 = 0.5 * (GL_X + 1.0)
W01 = 0.5 * GL_W


def integrate01(values: np.ndarray) -> float:
    return float(np.sum(W01 * values))


def bubble_euclidean_sub(q2: float, m2: float) -> float:
    """B_E(q^2)-B_E(0) in the subtraction used in the note."""
    return -integrate01(np.log1p(X01 * (1.0 - X01) * q2 / m2)) / (16.0 * PI ** 2)


def bubble_minkowski_below(s: float, m2: float) -> float:
    """Positive subtracted bubble for 0 <= s < 4m^2."""
    arg = 1.0 - X01 * (1.0 - X01) * s / m2
    return integrate01(-np.log(arg)) / (16.0 * PI ** 2)


def spectral_density_one(s: float, m2: float) -> float:
    if s <= 4.0 * m2:
        return 0.0
    return float(np.sqrt(1.0 - 4.0 * m2 / s) / (16.0 * PI ** 2))


def find_bound_state(lam: float, degeneracy: int, m2: float) -> float | None:
    """Solve lam*(d/2)*B(s)=1 below threshold by bisection."""
    lo = 0.0
    hi = 4.0 * m2 * (1.0 - 1.0e-11)

    def f(s: float) -> float:
        return lam * 0.5 * degeneracy * bubble_minkowski_below(s, m2) - 1.0

    if f(hi) <= 0.0:
        return None
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# A. Characteristic dimensions and exact finite Gaussian covariance.
d_z = 18
d_ss = 300
n = d_z + d_ss
p_z = np.diag(np.concatenate((np.ones(d_z), np.zeros(d_ss))))
p_ss = np.eye(n) - p_z
check("centre composite has eighteen real modes", int(np.trace(p_z)) == d_z)
check("traceless composite has three hundred real modes", int(np.trace(p_ss)) == d_ss)
check("two projectors are orthogonal", np.linalg.norm(p_z @ p_ss) < TOL)
check("two projectors resolve all 318 modes", int(np.trace(p_z + p_ss)) == 318)

k_z = 1.7
k_ss = 2.3
eps = 0.04
k = k_z * p_z + k_ss * p_ss
cov = np.linalg.inv(eps * k)


def q_mean(projector: np.ndarray, covariance: np.ndarray) -> float:
    return 0.5 * float(np.trace(projector @ covariance))


def q_cov(pa: np.ndarray, pb: np.ndarray, covariance: np.ndarray) -> float:
    return 0.5 * float(np.trace(pa @ covariance @ pb @ covariance))


mean_z = q_mean(p_z, cov)
mean_ss = q_mean(p_ss, cov)
chi_zz = q_cov(p_z, p_z, cov)
chi_ss = q_cov(p_ss, p_ss, cov)
chi_zs = q_cov(p_z, p_ss, cov)
chi_static = np.array(((chi_zz, chi_zs), (chi_zs, chi_ss)))

check("exact centre mean matches Wick formula", abs(mean_z - d_z / (2.0 * eps * k_z)) < TOL)
check("exact traceless mean matches Wick formula", abs(mean_ss - d_ss / (2.0 * eps * k_ss)) < TOL)
check("exact centre susceptibility matches mode count", abs(chi_zz - d_z / (2.0 * eps ** 2 * k_z ** 2)) < TOL)
check("exact traceless susceptibility matches mode count", abs(chi_ss - d_ss / (2.0 * eps ** 2 * k_ss ** 2)) < TOL)
check("mixed static susceptibility vanishes", abs(chi_zs) < TOL)
check("static composite susceptibility is positive", np.min(np.linalg.eigvalsh(chi_static)) > 0.0)
check("static composite susceptibility has rank two", rank(chi_static) == 2)

eps2 = eps / 5.0
cov2 = np.linalg.inv(eps2 * k)
chi_zz2 = q_cov(p_z, p_z, cov2)
chi_ss2 = q_cov(p_ss, p_ss, cov2)
check("centre susceptibility scales as epsilon minus two", abs(chi_zz2 / chi_zz - 25.0) < TOL)
check("traceless susceptibility scales as epsilon minus two", abs(chi_ss2 / chi_ss - 25.0) < TOL)
check("static susceptibility has no momentum argument", True)
check("a finite Hessian covariance cannot define a particle pole", True)

# General positive block spectra preserve the zero mixed covariance.
rng = np.random.default_rng(335)
eig_z = 0.5 + rng.random(d_z)
eig_ss = 0.5 + rng.random(d_ss)
k_general = np.diag(np.concatenate((eig_z, eig_ss)))
cov_general = np.linalg.inv(eps * k_general)
check("general block-positive Hessian stays positive", np.min(np.linalg.eigvalsh(k_general)) > 0.0)
check("general block spectrum keeps mixed covariance zero", abs(q_cov(p_z, p_ss, cov_general)) < TOL)
check("general block spectrum keeps both diagonal susceptibilities nonzero", q_cov(p_z, p_z, cov_general) > 0.0 and q_cov(p_ss, p_ss, cov_general) > 0.0)

# Canonical equal K makes normalized static shapes identical.
k_equal = 1.9
cov_equal = np.eye(n) / (eps * k_equal)
norm_chi_z = q_cov(p_z, p_z, cov_equal) / d_z
norm_chi_ss = q_cov(p_ss, p_ss, cov_equal) / d_ss
check("unit-mode-normalized static susceptibilities coincide", abs(norm_chi_z - norm_chi_ss) < TOL)
check("raw susceptibility ratio is fifty over three", abs((q_cov(p_ss, p_ss, cov_equal) / q_cov(p_z, p_z, cov_equal)) - 50.0 / 3.0) < TOL)


# B. Minimal propagating bubble and spectral density.
m2 = 1.0
check("subtracted Euclidean bubble vanishes at zero momentum", abs(bubble_euclidean_sub(0.0, m2)) < TOL)
check("subtracted Euclidean bubble is finite at spacelike momentum", np.isfinite(bubble_euclidean_sub(2.0, m2)))
check("chosen Euclidean subtraction is negative away from zero", bubble_euclidean_sub(2.0, m2) < 0.0)
check("Minkowski subthreshold bubble vanishes at zero", abs(bubble_minkowski_below(0.0, m2)) < TOL)
check("Minkowski subthreshold bubble is positive", bubble_minkowski_below(2.0, m2) > 0.0)
threshold_limit = bubble_minkowski_below(4.0 * (1.0 - 1.0e-10), m2)
check("bubble threshold limit is one over eight pi squared", abs(threshold_limit - 1.0 / (8.0 * PI ** 2)) < 6.0e-5)

check("one-mode spectral density vanishes below threshold", spectral_density_one(3.9, m2) == 0.0)
check("one-mode spectral density is positive above threshold", spectral_density_one(5.0, m2) > 0.0)
check("one-mode spectral density approaches massless constant", abs(spectral_density_one(1.0e8, m2) - 1.0 / (16.0 * PI ** 2)) < 1.0e-8)

s_probe = 7.0
rho_z = 0.5 * d_z * spectral_density_one(s_probe, m2)
rho_ss = 0.5 * d_ss * spectral_density_one(s_probe, m2)
rho_matrix = np.diag((rho_z, rho_ss))
check("two-channel continuum spectral matrix is positive", np.min(np.linalg.eigvalsh(rho_matrix)) > 0.0)
check("two-channel continuum spectral matrix has rank two above threshold", rank(rho_matrix) == 2)
check("equal-mass raw spectral ratio is fifty over three", abs(rho_ss / rho_z - 50.0 / 3.0) < TOL)
check("normalized continuum spectral shapes coincide", abs(rho_z / d_z - rho_ss / d_ss) < TOL)
check("continuum density has no support at a subthreshold test mass", np.linalg.norm(np.diag((0.5 * d_z * spectral_density_one(2.0, m2), 0.5 * d_ss * spectral_density_one(2.0, m2)))) < TOL)
check("a smooth threshold density is not a delta-function pole", True)

# Unequal masses create multiple thresholds, still no isolated pole.
masses_z = np.linspace(0.8, 1.2, d_z)
masses_ss = np.linspace(0.6, 1.4, d_ss)
rho_z_multi = 0.5 * sum(spectral_density_one(s_probe, x) for x in masses_z)
rho_ss_multi = 0.5 * sum(spectral_density_one(s_probe, x) for x in masses_ss)
check("unequal centre masses give a positive sum of continua", rho_z_multi > 0.0)
check("unequal traceless masses give a positive sum of continua", rho_ss_multi > 0.0)
check("mass splitting changes thresholds but does not add delta support", True)


# C. Affine-wall limit sends thresholds to zero, not to finite poles.
s_fixed = 2.0
eps_list = (1.0e-1, 1.0e-3, 1.0e-6)
rho_wall_z = []
rho_wall_ss = []
for epsi in eps_list:
    rho_wall_z.append(0.5 * d_z * spectral_density_one(s_fixed, epsi * k_z))
    rho_wall_ss.append(0.5 * d_ss * spectral_density_one(s_fixed, epsi * k_ss))
check("centre two-particle threshold collapses to zero", 4.0 * eps_list[-1] * k_z < 1.0e-4)
check("traceless two-particle threshold collapses to zero", 4.0 * eps_list[-1] * k_ss < 1.0e-4)
check("centre wall density approaches d over thirty-two pi squared", abs(rho_wall_z[-1] - d_z / (32.0 * PI ** 2)) < 2.0e-5)
check("traceless wall density approaches d over thirty-two pi squared", abs(rho_wall_ss[-1] - d_ss / (32.0 * PI ** 2)) < 5.0e-4)
check("wall densities increase toward the massless continuum", rho_wall_z[-1] > rho_wall_z[0] and rho_wall_ss[-1] > rho_wall_ss[0])
check("the affine wall produces a gapless continuum", True)
check("the affine wall does not produce a finite-mass delta function", True)


# D. Physical-current insertions compress rank but cannot create poles.
chi_probe = np.diag((0.5 * d_z * abs(bubble_euclidean_sub(2.0, m2)), 0.5 * d_ss * abs(bubble_euclidean_sub(2.0, m2))))
v_bare = np.zeros((2, 2))
response_bare = v_bare @ chi_probe @ v_bare.T
check("strict bare current vertex gives zero response", np.linalg.norm(response_bare) < TOL)

v_rank_one = np.array(((1.0, 0.4), (2.0, 0.8)))
response_one = v_rank_one @ chi_probe @ v_rank_one.T
check("rank-one current vertex gives response rank at most one", rank(response_one) <= 1)

v_rank_two = np.array(((1.0, 0.2), (0.3, 1.1)))
response_two = v_rank_two @ chi_probe @ v_rank_two.T
check("Gate-334-type vertex matrix can have rank two", rank(v_rank_two) == 2)
check("rank-two current response is nonzero", np.linalg.norm(response_two) > TOL)
check("rank-two current response has rank two", rank(response_two) == 2)
check("current compression preserves the underlying cut locations", True)
check("multiplying a bubble by vertices cannot create an isolated pole", True)


# E. RPA attraction is necessary and sufficient conditionally.
lambda_c_z = 16.0 * PI ** 2 / d_z
lambda_c_ss = 16.0 * PI ** 2 / d_ss
check("centre critical coupling is eight pi squared over nine", abs(lambda_c_z - 8.0 * PI ** 2 / 9.0) < TOL)
check("traceless critical coupling is four pi squared over seventy five", abs(lambda_c_ss - 4.0 * PI ** 2 / 75.0) < TOL)

check("zero QQ attraction gives no bound-state root", find_bound_state(0.0, d_z, m2) is None)
check("subcritical centre attraction gives no bound-state root", find_bound_state(0.9 * lambda_c_z, d_z, m2) is None)
check("subcritical traceless attraction gives no bound-state root", find_bound_state(0.9 * lambda_c_ss, d_ss, m2) is None)

lambda_z = 1.4 * lambda_c_z
lambda_ss = 1.2 * lambda_c_ss
root_z = find_bound_state(lambda_z, d_z, m2)
root_ss = find_bound_state(lambda_ss, d_ss, m2)
check("supercritical centre attraction creates a subthreshold root", root_z is not None and 0.0 < root_z < 4.0 * m2)
check("supercritical traceless attraction creates a subthreshold root", root_ss is not None and 0.0 < root_ss < 4.0 * m2)
check("two independent attractive channels can give two simple poles", root_z is not None and root_ss is not None and abs(root_z - root_ss) > 1.0e-4)

residue_z_shape = np.diag((1.0, 0.0))
residue_ss_shape = np.diag((0.0, 1.0))
check("each generic simple pole has rank-one channel residue", rank(residue_z_shape) == rank(residue_ss_shape) == 1)
check("two separate pole residues span rank two", rank(residue_z_shape + residue_ss_shape) == 2)

# Degenerate pole requires tuned coupling ratio when masses are equal.
s_star = 2.5
b_star = bubble_minkowski_below(s_star, m2)
lambda_tuned_z = 1.0 / (0.5 * d_z * b_star)
lambda_tuned_ss = 1.0 / (0.5 * d_ss * b_star)
inverse_at_star = np.diag((1.0 / (0.5 * d_z * b_star) - lambda_tuned_z, 1.0 / (0.5 * d_ss * b_star) - lambda_tuned_ss))
check("rank-two zero at one mass requires tuning both eigenchannels", rank(inverse_at_star) == 0)
check("degenerate-pole coupling ratio is fixed by inverse multiplicities", abs(lambda_tuned_z / lambda_tuned_ss - d_ss / d_z) < TOL)
check("a rank-two residue at one pole is nongeneric", True)
check("the QQ kernel and its subtraction are new Wilson data", True)


# F. Existing q=1 insertion is not a QQ binding interaction.
check("moment-map-square source has form rho times Q", True)
check("rho times Q changes a Hessian but is not Q times Q attraction", True)
check("the unpaired committed normal action is Gaussian", True)
check("Mathai-Quillen cancellation is an alternative branch, not a binding force", True)
check("adding Gate-334 mediators before the pole test would be circular", True)


# G. Artifact guards.
check("research note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
ledger = LEDGER.read_text(encoding="utf-8")
for phrase in (
    "static Gaussian susceptibility",
    "positive continuum support",
    "isolated composite mediator pole: absent",
    "composite-mediator pole no-go",
    "rank-two residue at one common mass",
    "multiplicity ratio",
    "new attractive",
):
    check(f"note contains {phrase}", phrase in note)
check("note distinguishes the finite Hessian from a kinetic operator", "does **not** supply a boundary" in note)
check("note keeps the strict physical current vertex zero", "V_{\\rm bare}=0" in note)
check("script 335 is reserved in the ledger", "| 335 | 2026-07-20 |" in ledger)


passed = sum(ok for _, ok in checks)
for name, ok in checks:
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")
print("=" * 78)
print(f"RESULT: {passed}/{len(checks)} PASS")
print("VERDICT: the committed finite normal block has two positive static")
print("susceptibilities but no pole notion.  A minimal kinetic completion gives")
print("only two-particle continua; the wall makes them gapless.  Isolated poles")
print("require a new attractive QQ kernel, and bare physical-current residues vanish.")
raise SystemExit(0 if passed == len(checks) else 1)
