#!/usr/bin/env python3
"""Gate 343: deterministic benchmark fit of the 14-parameter boundary surface.

This is deliberately a benchmark existence/stress test, not a current global fit.
It evolves full 3x3 matrices with the Gate-341 one-loop SM+3nu_D RGEs and never
projects the running matrices back onto span{I,C,S,X}.
"""

from __future__ import annotations

import itertools
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


ROOT = Path(__file__).resolve().parents[1]
M3 = 5.61e9
MU0 = 172.69
V_EW = 246.21965
SQRT2_OVER_V = math.sqrt(2.0) / V_EW
LOOP = 16.0 * math.pi**2
NSTEPS = 40

I3 = np.eye(3, dtype=complex)
C = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]], dtype=complex)
S = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
X = np.diag([0.0, 1.0, -1.0]).astype(complex)

# Declared benchmark at mu=m_t.  CKM numbers are the internally coherent PDG-2024
# comparison set already used in scripts 172/174.  PMNS central values are the
# NuFIT-5.x-style normal-order benchmark used only as a numerical target.  The
# running Yukawas are representative m_t-scale values, not a workspace global fit.
TARGET_Y = {
    "u": np.array([7.3e-6, 3.60e-3, 0.936]),
    "d": np.array([1.60e-5, 3.20e-4, 1.60e-2]),
    "nu": np.array([1.0e-3, math.sqrt(1.0e-6 + 7.42e-5),
                    math.sqrt(1.0e-6 + 2.517e-3)]) * 1.0e-9 * SQRT2_OVER_V,
    "e": np.array([2.94e-6, 6.07e-4, 1.02e-2]),
}
TARGET_MIX = {
    "CKM": np.array([0.22500, 0.04182, 0.003732, 1.196]),
    "PMNS": np.array([math.sqrt(0.304), math.sqrt(0.573), math.sqrt(0.02219),
                      math.radians(197.0)]),
}
SPECIES = ("u", "d", "nu", "e")
SCALES = np.array([TARGET_Y[name][-1] for name in SPECIES])

# Standardized benchmark residual scales.  They are declared tolerances, not
# experimental errors: 0.03 dex for each mass, 3% logarithmically for each
# mixing sine, and 0.10 rad for each Dirac phase.
SIGMA_LOG_MASS = 0.03
SIGMA_LOG_MIX = 0.03
SIGMA_PHASE = 0.10

G_LOW = np.array([0.4632, 0.6478, 1.1666])  # GUT-normalized g1, g2, g3 at mu0
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])


def gauge_at(log_mu: float) -> np.ndarray:
    """Analytic one-loop gauge solution anchored at MU0."""
    ell = log_mu - math.log(MU0)
    inverse = 1.0 / G_LOW**2 - B_GAUGE * ell / (8.0 * math.pi**2)
    return 1.0 / np.sqrt(inverse)


def beta_y(mats: tuple[np.ndarray, ...], log_mu: float) -> tuple[np.ndarray, ...]:
    yu, yd, yn, ye = mats
    g1, g2, g3 = gauge_at(log_mu)
    hu, hd, hn, he = (y @ y.conj().T for y in mats)
    trace = float(np.real(np.trace(3 * hu + 3 * hd + hn + he)))
    gu = 17 / 20 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gd = 1 / 4 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gn = 9 / 20 * g1**2 + 9 / 4 * g2**2
    ge = 9 / 4 * g1**2 + 9 / 4 * g2**2
    return (
        (1.5 * (hu - hd) @ yu + (trace - gu) * yu) / LOOP,
        (1.5 * (hd - hu) @ yd + (trace - gd) * yd) / LOOP,
        (1.5 * (hn - he) @ yn + (trace - gn) * yn) / LOOP,
        (1.5 * (he - hn) @ ye + (trace - ge) * ye) / LOOP,
    )


def add_scaled(a: tuple[np.ndarray, ...], b: tuple[np.ndarray, ...], scale: float):
    return tuple(x + scale * y for x, y in zip(a, b))


def run_down(mats: tuple[np.ndarray, ...], nsteps: int = NSTEPS) -> tuple[np.ndarray, ...]:
    """Fixed-step RK4 from M3 to MU0; the complete matrices are transported."""
    t0, t1 = math.log(M3), math.log(MU0)
    h = (t1 - t0) / nsteps
    y = tuple(np.array(v, dtype=complex, copy=True) for v in mats)
    t = t0
    for _ in range(nsteps):
        k1 = beta_y(y, t)
        k2 = beta_y(add_scaled(y, k1, h / 2), t + h / 2)
        k3 = beta_y(add_scaled(y, k2, h / 2), t + h / 2)
        k4 = beta_y(add_scaled(y, k3, h), t + h)
        y = tuple(v + h * (a + 2 * b + 2 * c + d) / 6
                  for v, a, b, c, d in zip(y, k1, k2, k3, k4))
        t += h
        if not all(np.all(np.isfinite(v)) and np.linalg.norm(v) < 20 for v in y):
            raise FloatingPointError("nonperturbative or nonfinite RGE trajectory")
    return y


def unpack(parameters: np.ndarray, q: tuple[int, ...]) -> tuple[np.ndarray, ...]:
    coefficients = parameters[:12].reshape(4, 3) * SCALES[:, None]
    xi = 10.0 ** parameters[12] * np.exp(1j * parameters[13])
    return tuple(a * I3 + b * C + c * S + charge * xi * X
                 for (a, b, c), charge in zip(coefficients, q))


def spectrum(y: np.ndarray) -> np.ndarray:
    values = np.linalg.eigvalsh(y @ y.conj().T)
    return np.sqrt(np.maximum(values, 1.0e-300))


def diagonalizer(y: np.ndarray) -> np.ndarray:
    return np.linalg.eigh(y @ y.conj().T)[1]


def wrap_angle(angle: float) -> float:
    return (angle + math.pi) % (2 * math.pi) - math.pi


def mixing_observables(left_a: np.ndarray, left_b: np.ndarray) -> np.ndarray:
    v = left_a.conj().T @ left_b
    s13 = float(np.clip(abs(v[0, 2]), 1e-15, 1 - 1e-15))
    c13 = math.sqrt(max(1 - s13**2, 1e-30))
    s12 = float(np.clip(abs(v[0, 1]) / c13, 1e-15, 1 - 1e-15))
    s23 = float(np.clip(abs(v[1, 2]) / c13, 1e-15, 1 - 1e-15))
    c12, c23 = math.sqrt(1 - s12**2), math.sqrt(1 - s23**2)
    j = float(np.imag(v[0, 0] * v[1, 1] * np.conj(v[0, 1]) * np.conj(v[1, 0])))
    pref = max(s12 * c12 * s23 * c23 * s13 * c13**2, 1e-30)
    sin_delta = float(np.clip(j / pref, -1.0, 1.0))
    numerator = abs(v[1, 0])**2 - s12**2 * c23**2 - c12**2 * s23**2 * s13**2
    denominator = max(2 * s12 * c12 * s23 * c23 * s13, 1e-30)
    cos_delta = float(np.clip(numerator / denominator, -1.0, 1.0))
    delta = math.atan2(sin_delta, cos_delta) % (2 * math.pi)
    return np.array([s12, s23, s13, delta])


def observables(parameters: np.ndarray, q: tuple[int, ...], running: bool = True,
                rge_steps: int = NSTEPS):
    mats_high = unpack(parameters, q)
    mats_low = run_down(mats_high, rge_steps) if running else mats_high
    masses = {name: spectrum(matrix) for name, matrix in zip(SPECIES, mats_low)}
    rotations = {name: diagonalizer(matrix) for name, matrix in zip(SPECIES, mats_low)}
    mix = {
        "CKM": mixing_observables(rotations["u"], rotations["d"]),
        "PMNS": mixing_observables(rotations["e"], rotations["nu"]),
    }
    return masses, mix, mats_high, mats_low


def residual(parameters: np.ndarray, q: tuple[int, ...], running: bool = True,
             rge_steps: int = NSTEPS) -> np.ndarray:
    try:
        masses, mix, _, _ = observables(parameters, q, running, rge_steps)
        result = []
        for name in SPECIES:
            result.extend(np.log10(masses[name] / TARGET_Y[name]) / SIGMA_LOG_MASS)
        for name in ("CKM", "PMNS"):
            result.extend(np.log(mix[name][:3] / TARGET_MIX[name][:3]) / SIGMA_LOG_MIX)
            result.append(wrap_angle(mix[name][3] - TARGET_MIX[name][3]) / SIGMA_PHASE)
        answer = np.asarray(result, dtype=float)
        if answer.shape != (20,) or not np.all(np.isfinite(answer)):
            raise FloatingPointError
        return answer
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(20, 1.0e5)


def pure_mass_seed() -> np.ndarray:
    """Fit each real three-support matrix to its three target singular values."""
    rng = np.random.default_rng(34301)
    blocks = []
    for name, scale in zip(SPECIES, SCALES):
        target = TARGET_Y[name]

        def fun(z):
            values = spectrum(scale * (z[0] * I3 + z[1] * C + z[2] * S))
            return np.log10(values / target)

        best = None
        for _ in range(6):
            trial = least_squares(fun, rng.normal(0, 0.7, 3), bounds=(-5, 5),
                                  max_nfev=180, xtol=1e-11, ftol=1e-11, gtol=1e-11)
            if best is None or np.linalg.norm(trial.fun) < np.linalg.norm(best.fun):
                best = trial
        blocks.extend(best.x)
    return np.asarray(blocks)


def canonical_q_assignments() -> list[tuple[int, ...]]:
    """All 81 assignments modulo the exact simultaneous q -> -q equivalence."""
    result = [(0, 0, 0, 0)]
    for q in itertools.product((-1, 0, 1), repeat=4):
        if q == (0, 0, 0, 0):
            continue
        first = next(value for value in q if value)
        if first == 1:
            result.append(q)
    return result


def optimize_pattern(q: tuple[int, ...], seed: np.ndarray, running: bool,
                     starts: int, max_nfev: int, rng: np.random.Generator,
                     rge_steps: int = NSTEPS):
    best = None
    seed_is_fit = len(seed) == 14
    preferred_logxi = (seed[12] if seed_is_fit else
                       (-13.0 if q[2] else (-5.0 if q[3] else -4.0)))
    for start in range(starts):
        if seed_is_fit and start == 0:
            # A refinement must contain its input point, hence cannot worsen it.
            x0 = np.array(seed, dtype=float, copy=True)
        else:
            base = seed[:12]
            x0 = np.r_[base + rng.normal(0, 0.05 + 0.04 * start, 12),
                       preferred_logxi + rng.normal(0, 0.35 if seed_is_fit else 1.0),
                       (seed[13] + rng.normal(0, 0.25) if seed_is_fit
                        else rng.uniform(-math.pi, math.pi))]
        x0[13] = np.clip(x0[13], -math.pi, math.pi)
        if q == (0, 0, 0, 0):
            x0[12:] = (-8.0, 0.0)
        fit = least_squares(lambda z: residual(z, q, running, rge_steps), x0,
                            bounds=(np.r_[np.full(12, -8.0), -16.0, -math.pi],
                                    np.r_[np.full(12, 8.0), 0.0, math.pi]),
                            max_nfev=max_nfev, xtol=2e-9, ftol=2e-9, gtol=2e-9,
                            x_scale="jac")
        if best is None or np.dot(fit.fun, fit.fun) < np.dot(best.fun, best.fun):
            best = fit
    return best


def fit_scan():
    rng = np.random.default_rng(343)
    seed = pure_mass_seed()
    print("checkpoint: four real mass seeds complete", flush=True)
    patterns = canonical_q_assignments()

    # Strictly bounded hierarchy: all discrete classes are ranked algebraically;
    # only a small declared subset receives the expensive full-matrix transport.
    coarse = []
    for index, q in enumerate(patterns, 1):
        fit = optimize_pattern(q, seed, running=False, starts=1, max_nfev=90, rng=rng)
        coarse.append((float(np.dot(fit.fun, fit.fun)), q, fit))
        if index % 10 == 0 or index == len(patterns):
            print(f"checkpoint: algebraic q scan {index}/{len(patterns)}", flush=True)
    coarse.sort(key=lambda row: row[0])
    selected = [q for _, q, _ in coarse[:3]]
    controls = [(1, -1, 0, 1), (1, -1, 1, 1), (0, 0, 0, 0)]
    for q in controls:
        canonical = q if next((x for x in q if x), 1) == 1 else tuple(-x for x in q)
        if canonical not in selected:
            selected.append(canonical)

    screened = []
    coarse_map = {q: fit for _, q, fit in coarse}
    for index, q in enumerate(selected, 1):
        fit0 = coarse_map[q]
        fit = optimize_pattern(q, fit0.x, running=True, starts=1,
                               max_nfev=60, rng=rng, rge_steps=6)
        screened.append((float(np.dot(fit.fun, fit.fun)), q, fit))
        print(f"checkpoint: six-step RGE screen {index}/{len(selected)} q={q}", flush=True)
    screened.sort(key=lambda row: row[0])

    # Refine only the best two at 20 steps.  The winner is then evaluated, not
    # re-fit, at 40 and 80 steps to audit integration error independently.
    refined = []
    for index, (_, q, preliminary) in enumerate(screened[:2], 1):
        starts = 3 if index == 1 else 1
        budget = 120 if index == 1 else 80
        fit = optimize_pattern(q, preliminary.x, running=True, starts=starts,
                               max_nfev=budget, rng=rng, rge_steps=20)
        refined.append((float(np.dot(fit.fun, fit.fun)), q, fit))
        print(f"checkpoint: 20-step refinement {index}/2 q={q} starts={starts}", flush=True)
    refined.sort(key=lambda row: row[0])
    return seed, coarse, screened, refined


def report_fit(q, fit):
    masses, mix, high, low = observables(fit.x, q, running=True)
    print(f"best q=(u,d,nu,e)={q}; chi2_benchmark={np.dot(fit.fun, fit.fun):.6g}; "
          f"RMS standardized={np.sqrt(np.mean(fit.fun**2)):.6g}")
    print(f"xi={10**fit.x[12]:.9e} exp(i {fit.x[13]:.9f})")
    for name in SPECIES:
        ratios = masses[name] / TARGET_Y[name]
        print(f"{name:>2} target={TARGET_Y[name]} fit={masses[name]} ratio={ratios}")
    for name in ("CKM", "PMNS"):
        print(f"{name} target={TARGET_MIX[name]} fit={mix[name]}")
    complement = []
    design = np.column_stack([m.ravel() for m in (I3, C, S, X)])
    for matrix in low:
        coeff = np.linalg.lstsq(design, matrix.ravel(), rcond=None)[0]
        complement.append(np.linalg.norm(matrix.ravel() - design @ coeff))
    print("low-scale V4-complement Frobenius norms:", np.array(complement))
    singular = np.linalg.svd(fit.jac, compute_uv=False)
    rank = int(np.linalg.matrix_rank(fit.jac, tol=singular[0] * 1e-8))
    print("Jacobian singular values:", singular)
    print(f"Jacobian rank={rank}/14; condition={singular[0]/singular[-1]:.6e}")
    return masses, mix, complement, singular, rank


def main() -> int:
    print("Gate 343 constrained boundary-value flavour benchmark")
    print(f"M3={M3:.6e} GeV, mu0={MU0:.6f} GeV, RK4 steps={NSTEPS}")
    print("Assumption: both singlet mediators and all PS-heavy fields are matched at M3;")
    print("their tree effects are already in k_fA, and unknown finite flavour thresholds are set to zero.")
    print("This is NOT a current global fit; standardized widths are declared benchmark tolerances.\n")

    seed, coarse, screened, full = fit_scan()
    print(f"discrete scan: 81 raw q assignments -> {len(coarse)} sign-inequivalent assignments")
    print("best coarse assignments (no RGE):")
    for score, q, _ in coarse[:10]:
        print(f"  q={q} chi2={score:.6g}")
    print("\nbest six-step full-RGE screened assignments:")
    for score, q, _ in screened:
        print(f"  q={q} chi2={score:.6g}")
    print("\nbest 20-step refined assignments:")
    for score, q, _ in full:
        print(f"  q={q} chi2={score:.6g}")

    score, q, fit = full[0]
    print("\nBEST FULL-RGE BENCHMARK")
    masses, mix, complement, singular, rank = report_fit(q, fit)
    r40 = residual(fit.x, q, running=True, rge_steps=40)
    r80 = residual(fit.x, q, running=True, rge_steps=80)
    rk_error = float(np.max(np.abs(r80 - r40)))
    print(f"RK convergence: max standardized |r80-r40|={rk_error:.6e}")

    checks = []
    def check(condition, label):
        checks.append(bool(condition))
        print(("PASS" if condition else "FAIL") + ": " + label)

    check(len(coarse) == 41, "all 81 residue assignments were scanned modulo exact overall sign")
    check(np.all(np.isfinite(fit.fun)), "best standardized residual vector is finite")
    check(any(value > 1e-12 for value in complement), "full RGE leaves the four-support matching space")
    check(rank >= 10, "benchmark Jacobian resolves at least ten local parameter directions")
    check(rk_error < 1.0e-4, "40-to-80-step transport changes every standardized residual by <1e-4")
    check((ROOT / "MINIMAL_BOUNDARY_EFT_ONE_LOOP_RUNNING_GATE_v94.md").exists(),
          "Gate 341 full-matrix RGE source exists")
    check((ROOT / "M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md").exists(),
          "Gate 342 common-threshold action source exists")

    print(f"\nRESULT: {sum(checks)}/{len(checks)} checks passed")
    rms = float(np.sqrt(np.mean(fit.fun**2)))
    max_mass_dex = max(abs(np.log10(masses[n] / TARGET_Y[n])).max() for n in SPECIES)
    viable = rms <= 1.0 and max_mass_dex <= SIGMA_LOG_MASS
    verdict = "PASSES" if viable else "FAILS"
    print(f"VERDICT: the declared 14-parameter common-spurion surface {verdict} this "
          "declared 20-observable Dirac benchmark (RMS standardized residual "
          f"{rms:.6g}, maximum mass miss {max_mass_dex:.6g} dex).  This is a bounded "
          "benchmark search, not a dataset-independent theorem or current global fit.")
    return 0 if all(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
