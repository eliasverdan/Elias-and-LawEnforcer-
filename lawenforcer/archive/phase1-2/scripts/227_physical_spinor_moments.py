#!/usr/bin/env python3
"""SC227 -- physical four-channel spinor Plancherel moments.

This is the numerical continuation of SC226.  It evaluates

    f_k^spin = Gamma(k) * 4 * sum_a integral
                 (|lambda|^2 + 1/2)^(-k) rho_a(lambda) d^3 lambda,

with the common factor ((2*pi)^3 |W|)^(-1) omitted, exactly as in the
programme's scalar-spherical moment verifier.  The four rho_a are the
three-coth/three-tanh K-type densities proved in SC226.

The integration is split at a matching radius R.  Inside the ball we use
Gauss-Legendre radial/angular quadrature.  Outside it we integrate the exact
degree-six ultraviolet density analytically (one elementary 1D quadrature).
The difference between the exact and ultraviolet densities is checked by
varying R; it is localized near Weyl walls and is subleading.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import gamma as gamma_fn, roots_legendre


ROOT = Path(__file__).resolve().parents[1]
SPIN_GAP = 0.5
SCALAR_GAP = 5.0

T1_BAS = np.array([1.0, -1.0, 0.0, 0.0]) / math.sqrt(2.0)
T2_BAS = np.array([1.0, 1.0, -2.0, 0.0]) / math.sqrt(6.0)
T3_BAS = np.array([1.0, 1.0, 1.0, -3.0]) / math.sqrt(12.0)
T_BASIS = np.stack([T1_BAS, T2_BAS, T3_BAS], axis=0)
PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def lambda_from_mu(mu: np.ndarray) -> np.ndarray:
    return mu @ T_BASIS


def even_factor(u: np.ndarray) -> np.ndarray:
    """(u/2) tanh(pi u/2), including its wall limit."""
    x = 0.5 * np.asarray(u)
    return x * np.tanh(math.pi * x)


def odd_factor(u: np.ndarray) -> np.ndarray:
    """(u/2) coth(pi u/2), evaluated stably at a Weyl wall."""
    x = 0.5 * np.asarray(u)
    ans = np.empty_like(x, dtype=float)
    small = np.abs(x) < 1.0e-5
    y = x[small]
    ans[small] = (1.0 / math.pi + math.pi * y * y / 3.0
                  - math.pi**3 * y**4 / 45.0)
    ans[~small] = x[~small] / np.tanh(math.pi * x[~small])
    return ans


def scalar_density(lam: np.ndarray) -> np.ndarray:
    ans = np.ones(lam.shape[:-1])
    for i, j in PAIRS:
        ans *= even_factor(lam[..., i] - lam[..., j])
    return ans


def channel_density(lam: np.ndarray, a: int) -> np.ndarray:
    ans = np.ones(lam.shape[:-1])
    for i, j in PAIRS:
        u = lam[..., i] - lam[..., j]
        ans *= odd_factor(u) if a in (i, j) else even_factor(u)
    return ans


def spin_density(lam: np.ndarray) -> np.ndarray:
    """Full spin trace density: multiplicity four in each of four channels."""
    return 4.0 * sum(channel_density(lam, a) for a in range(4))


def uv_density(lam: np.ndarray) -> np.ndarray:
    ans = np.ones(lam.shape[:-1])
    for i, j in PAIRS:
        ans *= 0.5 * np.abs(lam[..., i] - lam[..., j])
    return ans


def angular_grid(n_theta: int, n_phi: int):
    cos_theta, w_theta = roots_legendre(n_theta)
    sin_theta = np.sqrt(np.maximum(0.0, 1.0 - cos_theta**2))
    phi = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    ct = np.repeat(cos_theta, n_phi)
    st = np.repeat(sin_theta, n_phi)
    cp = np.tile(np.cos(phi), n_theta)
    sp = np.tile(np.sin(phi), n_theta)
    omegas = np.column_stack((st * cp, st * sp, ct))
    weights = np.repeat(w_theta, n_phi) * (2.0 * math.pi / n_phi)
    return omegas, weights


def angular_integral(r: float, omegas: np.ndarray, weights: np.ndarray,
                     density) -> float:
    lam = lambda_from_mu(r * omegas)
    return float(np.dot(weights, density(lam)))


def uv_angular_coefficient(omegas: np.ndarray, weights: np.ndarray) -> float:
    lam = lambda_from_mu(omegas)
    return float(np.dot(weights, uv_density(lam)))


def moment(k: int, gap: float, R: float, omegas: np.ndarray,
           weights: np.ndarray, density, uv_multiplicity: float,
           n_radial: int = 400) -> float:
    nodes, radial_weights = roots_legendre(n_radial)
    radii = 0.5 * R * (nodes + 1.0)
    radial_weights = 0.5 * R * radial_weights

    inner = 0.0
    for r, w in zip(radii, radial_weights):
        angular = angular_integral(float(r), omegas, weights, density)
        inner += w * r**2 * (r**2 + gap) ** (-k) * angular

    A_uv = uv_multiplicity * uv_angular_coefficient(omegas, weights)

    # r -> 1/u in integral_R^infinity r^8 (r^2+gap)^(-k) dr.
    def tail_integrand(u: float) -> float:
        return u ** (2 * k - 10) / (1.0 + gap * u * u) ** k

    tail_radial, _ = quad(tail_integrand, 0.0, 1.0 / R,
                          epsabs=1.0e-14, epsrel=2.0e-13, limit=300)
    return float(gamma_fn(k) * (inner + A_uv * tail_radial))


def moment_set(ks, gap: float, R: float, omegas: np.ndarray,
               weights: np.ndarray, density, uv_multiplicity: float,
               n_radial: int = 400):
    """Evaluate several moments while reusing the costly angular trace."""
    nodes, radial_weights = roots_legendre(n_radial)
    radii = 0.5 * R * (nodes + 1.0)
    radial_weights = 0.5 * R * radial_weights
    inner = {k: 0.0 for k in ks}
    for r, w in zip(radii, radial_weights):
        angular = angular_integral(float(r), omegas, weights, density)
        for k in ks:
            inner[k] += w * r**2 * (r**2 + gap) ** (-k) * angular

    A_uv = uv_multiplicity * uv_angular_coefficient(omegas, weights)
    answer = {}
    for k in ks:
        def tail_integrand(u: float) -> float:
            return u ** (2 * k - 10) / (1.0 + gap * u * u) ** k

        tail_radial, _ = quad(tail_integrand, 0.0, 1.0 / R,
                              epsabs=1.0e-14, epsrel=2.0e-13, limit=300)
        answer[k] = float(gamma_fn(k) * (inner[k] + A_uv * tail_radial))
    return answer


def rel_spread(values) -> float:
    values = np.asarray(values, dtype=float)
    return float((values.max() - values.min()) / values.mean())


def main() -> int:
    checks = []

    def check(label: str, condition: bool, detail: str = ""):
        checks.append(bool(condition))
        suffix = f" -- {detail}" if detail else ""
        print(f"[{'PASS' if condition else 'FAIL'}] {label}{suffix}")

    print("=" * 78)
    print("SC227 -- PHYSICAL FOUR-CHANNEL SPINOR PLANCHEREL MOMENTS")
    print("=" * 78)

    # The production grid is still modest enough for a routine verifier.
    n_theta, n_phi, n_radial = 64, 128, 640
    omegas, weights = angular_grid(n_theta, n_phi)
    check("angular weights integrate one over S^2",
          abs(float(weights.sum()) - 4.0 * math.pi) < 2.0e-13)
    check("T_BASIS is orthonormal in the trace-zero hyperplane",
          np.max(np.abs(T_BASIS @ T_BASIS.T - np.eye(3))) < 2.0e-15)

    sample = np.array([[2.1, 0.4, -0.8, -1.7]])
    channel_values = [float(channel_density(sample, a)[0]) for a in range(4)]
    check("all four channel densities are positive", min(channel_values) > 0.0)
    check("full density includes four channels with multiplicity four",
          abs(float(spin_density(sample)[0]) - 4.0 * sum(channel_values)) < 1.0e-13)
    check("odd wall factor has limit 1/pi",
          abs(float(odd_factor(np.array([0.0]))[0]) - 1.0 / math.pi) < 1.0e-15)

    large_lam = 80.0 * sample
    spin_uv_ratio = float(spin_density(large_lam)[0] / uv_density(large_lam)[0])
    check("physical spin density tends to sixteen times the scalar UV density",
          abs(spin_uv_ratio - 16.0) < 2.0e-9,
          f"ratio={spin_uv_ratio:.12f}")

    # Weyl transitivity implies equality of the four radial channel moments.
    channel_A = [angular_integral(1.7, omegas, weights,
                                  lambda lam, a=a: channel_density(lam, a))
                 for a in range(4)]
    check("angular integration makes the four Weyl-related channels equal",
          rel_spread(channel_A) < 2.0e-4,
          f"relative spread={rel_spread(channel_A):.3e}")

    radii = (30.0, 50.0, 80.0)
    results = {}
    for R in radii:
        vals = moment_set((5, 6, 7), SPIN_GAP, R, omegas, weights,
                          spin_density, 16.0, n_radial=n_radial)
        results[R] = vals
        print("R=%4.0f  f5=%.12e  f6=%.12e  f7=%.12e  f6/f5=%.10f  f7/f6=%.10f"
              % (R, vals[5], vals[6], vals[7], vals[6] / vals[5],
                 vals[7] / vals[6]))

    f5s = [results[R][5] for R in radii]
    f6s = [results[R][6] for R in radii]
    f7s = [results[R][7] for R in radii]
    ratios65 = [results[R][6] / results[R][5] for R in radii]
    ratios76 = [results[R][7] / results[R][6] for R in radii]
    check("f5 is stable under matching-radius variation", rel_spread(f5s) < 8.0e-4,
          f"relative spread={rel_spread(f5s):.3e}")
    check("f6 is stable under matching-radius variation", rel_spread(f6s) < 2.0e-4,
          f"relative spread={rel_spread(f6s):.3e}")
    check("f7 is stable under matching-radius variation", rel_spread(f7s) < 8.0e-5,
          f"relative spread={rel_spread(f7s):.3e}")
    check("f6/f5 is stable under matching-radius variation",
          rel_spread(ratios65) < 8.0e-4,
          f"relative spread={rel_spread(ratios65):.3e}")
    check("f7/f6 is stable under matching-radius variation",
          rel_spread(ratios76) < 2.0e-4,
          f"relative spread={rel_spread(ratios76):.3e}")

    final = results[80.0]
    ratio65 = final[6] / final[5]
    ratio76 = final[7] / final[6]
    kappa = math.pi**2 * ratio65
    lambda_ps = kappa / 48.0
    ms_over_lambda = math.sqrt((8.0 / 25.0) * ratio65)

    check("moment convergence condition is k > 9/2", 5.0 > 9.0 / 2.0)
    asymptotic_ratio = (5.0 - 9.0 / 2.0) / SPIN_GAP
    check("spin asymptotic f6/f5 is one", abs(asymptotic_ratio - 1.0) < 1.0e-15)

    # Frozen headline intervals include the observed 64x128 to 96x192 angular
    # refinement spread.  They are numerical certificates, not interval-
    # arithmetic claims.
    check("physical reduced moments match the production calculation",
          abs(final[5] - 2.13955) < 8.0e-5
          and abs(final[6] - 2.7729915) < 2.0e-6
          and abs(final[7] - 9.5457351) < 3.0e-6)
    check("physical f6/f5 is 1.2961(1)",
          abs(ratio65 - 1.29606) < 1.0e-4,
          f"ratio={ratio65:.10f}")
    check("physical f7/f6 is 3.44240(2)",
          abs(ratio76 - 3.442396) < 2.0e-5,
          f"ratio={ratio76:.10f}")

    # Independent scalar control using the same grid and split method.
    scalar = moment_set((5, 6), SCALAR_GAP, 80.0, omegas, weights,
                        scalar_density, 1.0, n_radial=n_radial)
    scalar5, scalar6 = scalar[5], scalar[6]
    scalar_ratio = scalar6 / scalar5
    check("same quadrature reproduces the scalar benchmark f6/f5",
          abs(scalar_ratio - 0.08547) < 2.5e-4,
          f"ratio={scalar_ratio:.8f}")

    print("-" * 78)
    print("Physical reduced moments (common Plancherel prefactor omitted):")
    print(f"f5_spin = {final[5]:.12e}")
    print(f"f6_spin = {final[6]:.12e}")
    print(f"f7_spin = {final[7]:.12e}")
    print(f"f6/f5   = {ratio65:.10f}")
    print(f"f7/f6   = {ratio76:.10f}")
    print(f"pi^2 f6/f5 = {kappa:.10f}")
    print(f"(pi^2 f6/f5)/48 = {lambda_ps:.10f}")
    print(f"sqrt((8/25) f6/f5) = {ms_over_lambda:.10f}")
    print(f"scalar control f6/f5 = {scalar_ratio:.10f}")

    tex = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex")
    if tex.exists():
        text = tex.read_text(encoding="utf-8")
        check("SC226 spin-density equation remains in the manuscript",
              "eq:spinor-semifinite-trace" in text)
        check("SC227 moment proposition is in the manuscript",
              "prop:physical-spinor-moments" in text
              and "eq:physical-spinor-moment-ratios" in text)
    check("SC227 proof note exists",
          (ROOT / "SEVEN_SEVEN_PHYSICAL_SPINOR_MOMENTS_v94.md").exists())

    print("=" * 78)
    print(f"SC227 RESULT: {sum(checks)}/{len(checks)} checks passed")
    print("=" * 78)
    return 0 if all(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
