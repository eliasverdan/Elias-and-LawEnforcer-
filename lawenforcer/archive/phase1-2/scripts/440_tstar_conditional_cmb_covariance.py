#!/usr/bin/env python3
"""
440_tstar_conditional_cmb_covariance.py
=======================================

Proof/consistency certificate for inserting the exact T* scalar projector
into a finite CMB covariance and Gaussian likelihood.  The topology layer is
exact.  The image-kernel covariance additionally assumes a covering-isotropic
descendant state.  The disclosed spectral weights, shell radius, response
matrices and noise below are synthetic dimensionless inputs; no observed CMB
target is fitted and no empirical claim is made.

Dependencies: numpy and sibling script 439.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np


TOL = 2.0e-9
PASSED = 0
TOTAL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    if condition:
        PASSED += 1
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")


def close(a, b, tol: float = TOL) -> bool:
    return bool(np.allclose(a, b, atol=tol, rtol=tol))


def load_kernel_module():
    path = Path(__file__).with_name("439_tstar_exact_scalar_kernel.py")
    spec = importlib.util.spec_from_file_location("tstar_scalar_kernel_439", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


K = load_kernel_module()


def shell_points(x: float) -> list[np.ndarray]:
    directions = np.array([
        [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0],
        [0, 0, 1], [0, 0, -1], [1, 1, 1], [-1, 1, -1],
    ], dtype=float)
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    return [K.quaternion_matrix(np.r_[math.cos(x), math.sin(x) * d]) for d in directions]


def mode_matrix(n: int, points: list[np.ndarray]) -> np.ndarray:
    return np.vstack([K.normalized_modes(n, u) for u in points])


def kernel_matrix(n: int, points: list[np.ndarray], quotient: bool = True) -> np.ndarray:
    fn = K.kernel_projector if quotient else K.cover_kernel_normalized
    out = np.array([[fn(n, u, v) for v in points] for u in points], dtype=complex)
    return 0.5 * (out + out.conj().T)


def signal_covariance(points: list[np.ndarray], quotient: bool, nmax: int, tau: float) -> np.ndarray:
    cov = np.zeros((len(points), len(points)), dtype=complex)
    for n in range(nmax + 1):
        weight = math.exp(-tau * n * (n + 2))
        cov += weight * kernel_matrix(n, points, quotient=quotient)
    return 0.5 * (cov + cov.conj().T)


def kl_trace(c1: np.ndarray, c0: np.ndarray) -> float:
    p = c1.shape[0]
    _, logdet1 = np.linalg.slogdet(c1)
    _, logdet0 = np.linalg.slogdet(c0)
    return 0.5 * (np.trace(np.linalg.solve(c0, c1)).real - p + logdet0 - logdet1)


def kl_eigen(c1: np.ndarray, c0: np.ndarray) -> float:
    l0 = np.linalg.cholesky(c0)
    temp = np.linalg.solve(l0, c1)
    whitened = np.linalg.solve(l0, temp.T).T
    whitened = 0.5 * (whitened + whitened.T)
    vals = np.linalg.eigvalsh(whitened)
    return 0.5 * float(np.sum(vals - 1.0 - np.log(vals)))


def minus_two_loglike(data: np.ndarray, cov: np.ndarray) -> float:
    sign, logdet = np.linalg.slogdet(cov)
    if sign <= 0:
        raise ValueError("covariance is not positive definite")
    return float(data @ np.linalg.solve(cov, data) + logdet + len(data) * math.log(2 * math.pi))


def main() -> int:
    print("=" * 78)
    print("440 CONDITIONAL T* CMB COVARIANCE CERTIFICATE")
    print("=" * 78)
    print("Exact: topology projector/kernel and covariance algebra.")
    print("State choice: covering-isotropic descendant A_n proportional to identity.")
    print("Synthetic inputs: x=0.82, tau=0.004, nmax=12, noise=0.08.\n")

    x = 0.82
    tau = 0.004
    nmax = 12
    noise = 0.08
    points = shell_points(x)

    # Kernel/mode covariance equivalence.
    levels = [0, 6, 8, 12]
    check("each finite kernel matrix equals its explicit mode Gram matrix",
          all(close(kernel_matrix(n, points), mode_matrix(n, points) @ mode_matrix(n, points).conj().T)
              for n in levels))
    missing = kernel_matrix(3, points)
    check("a missing quotient level contributes the zero covariance", close(missing, np.zeros_like(missing)))

    signal_q = signal_covariance(points, True, nmax, tau)
    signal_s3 = signal_covariance(points, False, nmax, tau)
    check("finite T* signal covariance is Hermitian", close(signal_q, signal_q.conj().T))
    eig_signal = np.linalg.eigvalsh(signal_q)
    check("nonnegative mode weights give a positive-semidefinite signal covariance",
          eig_signal.min() > -TOL, f"min eigenvalue={eig_signal.min():.3e}")
    check("the quotient covariance differs from the covering S3 covariance",
          np.linalg.norm(signal_q - signal_s3) > 1e-3)

    # Homogeneity does not, by itself, select the image-kernel state once the
    # invariant left multiplicity exceeds one.  At n=12 the multiplicity is
    # two; any positive 2x2 A_12 tensored with the right identity is allowed.
    basis12 = K.invariant_basis(12)
    modes12 = mode_matrix(12, points)
    a12 = np.diag([1.0, 2.0])
    state12 = np.kron(a12, np.eye(13))
    alternative12 = modes12 @ state12 @ modes12.conj().T
    image12 = modes12 @ modes12.conj().T
    check("the first invariant multiplicity is a_12=2",
          K.molien_multiplicity(6) == 1 and K.molien_multiplicity(8) == 1
          and basis12.shape[1] == 2)
    check("a non-scalar positive multiplicity state gives another PSD covariance",
          np.linalg.eigvalsh(0.5 * (alternative12 + alternative12.conj().T)).min() > -TOL)
    best_scalar = np.vdot(image12, alternative12) / np.vdot(image12, image12)
    check("homogeneity does not force the image-kernel covariance at n=12",
          np.linalg.norm(alternative12 - best_scalar * image12) > 1e-3)

    cq = np.real_if_close(signal_q).real + noise * np.eye(len(points))
    cs3 = np.real_if_close(signal_s3).real + noise * np.eye(len(points))
    check("positive noise makes the quotient covariance positive definite",
          np.linalg.eigvalsh(cq).min() > 0)
    check("positive noise makes Cholesky and log determinant well-defined",
          np.all(np.diag(np.linalg.cholesky(cq)) > 0) and np.linalg.slogdet(cq)[0] > 0)

    # General response interface C = sum p_n B_n Pi_n B_n^dagger.
    rng = np.random.default_rng(440)
    response_cov = np.zeros((7, 7), dtype=complex)
    response_modes = np.zeros((7, 7), dtype=complex)
    for n, weight in [(0, 0.9), (6, 0.4), (8, 0.2)]:
        p = K.invariant_projector(n)
        pi_n = np.kron(p, np.eye(n + 1))
        b = rng.normal(size=(7, (n + 1) ** 2)) + 1j * rng.normal(size=(7, (n + 1) ** 2))
        response_cov += weight * b @ pi_n @ b.conj().T
        vals, vecs = np.linalg.eigh(0.5 * (pi_n + pi_n.conj().T))
        basis = vecs[:, vals > 0.5]
        response_modes += weight * (b @ basis) @ (b @ basis).conj().T
    check("projector and invariant-mode response covariances are identical",
          close(response_cov, response_modes))
    check("the general multi-output response covariance is Hermitian PSD",
          close(response_cov, response_cov.conj().T)
          and np.linalg.eigvalsh(response_cov).min() > -TOL)

    p3 = K.invariant_projector(3)
    b3 = rng.normal(size=(4, 16)) + 1j * rng.normal(size=(4, 16))
    check("the general response also removes a missing n=3 level",
          close(b3 @ np.kron(p3, np.eye(4)) @ b3.conj().T, np.zeros((4, 4))))
    identity_projector = np.eye((6 + 1) ** 2)
    bcover = rng.normal(size=(5, 49)) + 1j * rng.normal(size=(5, 49))
    check("identity-group projector recovers the covering-space response",
          close(bcover @ identity_projector @ bcover.conj().T, bcover @ bcover.conj().T))
    low_sky_response = rng.normal(size=(4, 49))
    check("an allowed n=6 spatial level can feed lower observed channels",
          np.linalg.norm(low_sky_response @ np.kron(K.invariant_projector(6), np.eye(7))) > 1e-6)

    # Exact Gaussian expected-likelihood discrimination.
    d_same = kl_trace(cq, cq)
    d_q_s3 = kl_trace(cq, cs3)
    d_eig = kl_eigen(cq, cs3)
    check("identical covariances have zero KL divergence", abs(d_same) < 1e-10)
    check("distinct positive covariances have nonnegative KL divergence",
          d_q_s3 > 0, f"D_KL(T*||S3)={d_q_s3:.6f}")
    check("trace/logdet and whitened-eigenvalue KL formulas agree",
          abs(d_q_s3 - d_eig) < 1e-8, f"trace={d_q_s3:.8f}, eigen={d_eig:.8f}")
    _, ldq = np.linalg.slogdet(cq)
    _, lds = np.linalg.slogdet(cs3)
    expected_loglike_gain = 0.5 * (
        np.trace(np.linalg.solve(cs3, cq)).real - len(points) + lds - ldq
    )
    check("expected log-likelihood gain equals the KL expression",
          abs(expected_loglike_gain - d_q_s3) < 1e-10)

    # Exact spherical matched-circle geometry for the shortest holonomy.
    delta = math.pi / 3
    p = np.array([1.0, 0.0, 0.0, 0.0])
    q = np.array([math.cos(delta), math.sin(delta), 0.0, 0.0])
    center = math.cos(x) * (p + q) / (1.0 + math.cos(delta))
    circle_radius = math.sqrt(1.0 - math.cos(x) ** 2 / math.cos(delta / 2) ** 2)
    e2, e3 = np.array([0.0, 0.0, 1.0, 0.0]), np.array([0.0, 0.0, 0.0, 1.0])
    circle_points = [center + circle_radius * (math.cos(t) * e2 + math.sin(t) * e3)
                     for t in np.linspace(0, 2 * math.pi, 11, endpoint=False)]
    check("constructed intersection points lie on the unit S3",
          all(abs(np.dot(z, z) - 1.0) < TOL for z in circle_points))
    check("constructed circle is at geodesic radius x from both image centers",
          all(abs(math.acos(np.clip(np.dot(z, p), -1, 1)) - x) < TOL
              and abs(math.acos(np.clip(np.dot(z, q), -1, 1)) - x) < TOL
              for z in circle_points))
    observer_axis = (q - math.cos(delta) * p) / math.sin(delta)
    sky_dirs = [(z - math.cos(x) * p) / math.sin(x) for z in circle_points]
    constructed_cos_alpha = float(np.mean([np.dot(v, observer_axis) for v in sky_dirs]))
    formula_cos_alpha = math.tan(delta / 2) / math.tan(x)
    check("constructed circle obeys cos(alpha)=tan(delta/2)/tan(x)",
          abs(constructed_cos_alpha - formula_cos_alpha) < TOL)
    eps = 1.0e-5
    flat_spherical = math.tan(eps * delta / 2) / math.tan(eps * x)
    flat_limit = delta / (2 * x)
    check("matched-circle formula has the Euclidean flat limit d/(2 chi*)",
          abs(flat_spherical - flat_limit) < 1e-9)

    # Regression guard for the obsolete 184.2 Mpc diagnostic in gate 435.
    # The paired chi*=14 Gpc value lies outside the principal spherical shell
    # domain; consequently its 89.6-degree flat result is not an exact global
    # T* prediction.
    legacy_radius_mpc = 184.2
    legacy_chi_mpc = 14_000.0
    legacy_x = legacy_chi_mpc / legacy_radius_mpc
    check("legacy R=184.2 Mpc comparison is outside the principal S3 shell domain",
          legacy_x > math.pi, f"chi*/R={legacy_x:.3f}, pi R={math.pi*legacy_radius_mpc:.1f} Mpc")

    # A fixed-seed draw is only an exploratory smoke test; no preference sign
    # is asserted because a single realization need not prefer its generator.
    draw = rng.multivariate_normal(np.zeros(len(points)), cq)
    ll_q = minus_two_loglike(draw, cq)
    ll_s3 = minus_two_loglike(draw, cs3)
    check("fixed-seed synthetic likelihoods are finite (smoke test only)",
          np.isfinite(ll_q) and np.isfinite(ll_s3))

    print("\nExploratory-only synthetic output (no asserted ordering):")
    print(f"  -2 log L_T* = {ll_q:.6f}")
    print(f"  -2 log L_S3 = {ll_s3:.6f}")
    print(f"  expected discrimination D_KL(T*||S3) = {d_q_s3:.6f}")
    print("\nProduction calculation still requires R or Omega_K, chi*/R, the")
    print("multiplicity-space primordial state A_n (or a principle fixing it),")
    print("closed-universe T/E transfer functions, beam/mask/noise, and orientation")
    print("conventions.  None is inferred by this certificate.")
    print("=" * 78)
    print(f"RESULT: {'PASS' if PASSED == TOTAL else 'FAIL'} -- {PASSED}/{TOTAL} checks passed")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    raise SystemExit(main())
