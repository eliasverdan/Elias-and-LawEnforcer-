#!/usr/bin/env python3
"""Gate 346: bounded 16-parameter one-added-oriented-tensor flavour fit."""

from __future__ import annotations

import importlib.util
import itertools
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


ROOT = Path(__file__).resolve().parents[1]
BASE_PATH = ROOT / "scripts" / "343_constrained_boundary_value_flavour_fit.py"
SPEC = importlib.util.spec_from_file_location("gate343", BASE_PATH)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("cannot load Gate 343 module")
G343 = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(G343)

I, C, S, X = G343.I3, G343.C, G343.S, G343.X
Q_FIXED = (1, -1, 0, 1)
BASELINE_CHI2 = 3538.18
BASELINE_RMS = 13.3007
TOL = 1.0e-10


def lie_h(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return 1j * (a @ b - b @ a)


def unit_frobenius(matrix: np.ndarray) -> np.ndarray:
    return matrix / np.linalg.norm(matrix)


CANDIDATES = {
    "i[X,C]": unit_frobenius(lie_h(X, C)),
    "i[X,S]": unit_frobenius(lie_h(X, S)),
    "i[C,S]": unit_frobenius(lie_h(C, S)),
}


def v4_residual(matrix: np.ndarray) -> np.ndarray:
    design = np.column_stack([basis.ravel() for basis in (I, C, S, X)])
    coefficients = np.linalg.lstsq(design, matrix.ravel(), rcond=None)[0]
    return (matrix.ravel() - design @ coefficients).reshape(3, 3)


class Audit:
    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, condition: bool, label: str) -> None:
        if condition:
            self.passed += 1
            print(f"PASS {self.passed:03d}: {label}")
        else:
            self.failed += 1
            print(f"FAIL {self.failed:03d}: {label}")


def canonical_residues() -> list[tuple[int, ...]]:
    result = [(0, 0, 0, 0)]
    for residue in itertools.product((-1, 0, 1), repeat=4):
        if residue == (0, 0, 0, 0):
            continue
        if next(value for value in residue if value) == 1:
            result.append(residue)
    return result


def unpack(parameters: np.ndarray, residue: tuple[int, ...], tensor: np.ndarray):
    coefficients = parameters[:12].reshape(4, 3) * G343.SCALES[:, None]
    xi = 10.0 ** parameters[12] * np.exp(1j * parameters[13])
    eta = 10.0 ** parameters[14] * np.exp(1j * parameters[15])
    return tuple(
        a * I + b * C + c * S + q * xi * X + r * eta * tensor
        for (a, b, c), q, r in zip(coefficients, Q_FIXED, residue)
    )


def observables(parameters: np.ndarray, residue: tuple[int, ...], tensor: np.ndarray,
                running: bool = True, rge_steps: int = G343.NSTEPS):
    high = unpack(parameters, residue, tensor)
    low = G343.run_down(high, nsteps=rge_steps) if running else high
    masses = {name: G343.spectrum(matrix) for name, matrix in zip(G343.SPECIES, low)}
    rotations = {name: G343.diagonalizer(matrix) for name, matrix in zip(G343.SPECIES, low)}
    mix = {
        "CKM": G343.mixing_observables(rotations["u"], rotations["d"]),
        "PMNS": G343.mixing_observables(rotations["e"], rotations["nu"]),
    }
    return masses, mix, high, low


def residual(parameters: np.ndarray, residue: tuple[int, ...], tensor: np.ndarray,
             running: bool = True, rge_steps: int = G343.NSTEPS) -> np.ndarray:
    try:
        masses, mix, _, _ = observables(parameters, residue, tensor, running, rge_steps)
        values = []
        for name in G343.SPECIES:
            values.extend(np.log10(masses[name] / G343.TARGET_Y[name]) / G343.SIGMA_LOG_MASS)
        for name in ("CKM", "PMNS"):
            values.extend(np.log(mix[name][:3] / G343.TARGET_MIX[name][:3]) / G343.SIGMA_LOG_MIX)
            values.append(G343.wrap_angle(mix[name][3] - G343.TARGET_MIX[name][3]) /
                          G343.SIGMA_PHASE)
        answer = np.asarray(values, dtype=float)
        if answer.shape != (20,) or not np.all(np.isfinite(answer)):
            raise FloatingPointError
        return answer
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(20, 1.0e5)


def optimize(label: str, residue: tuple[int, ...], seed: np.ndarray, running: bool,
             starts: int, max_nfev: int, rng: np.random.Generator, rge_steps: int):
    tensor = CANDIDATES[label]
    seed_is_fit = len(seed) == 16
    best = None
    for start in range(starts):
        if seed_is_fit and start == 0:
            x0 = np.array(seed, copy=True)
        else:
            base = seed[:12]
            log_xi = seed[12] if len(seed) >= 14 else -4.0
            phase_xi = seed[13] if len(seed) >= 14 else rng.uniform(-math.pi, math.pi)
            preferred_eta = -13.0 if residue[2] else -4.5
            log_eta = seed[14] if seed_is_fit else preferred_eta
            phase_eta = seed[15] if seed_is_fit else rng.uniform(-math.pi, math.pi)
            width = 0.05 + 0.04 * start
            x0 = np.r_[
                base + rng.normal(0.0, width, 12),
                log_xi + rng.normal(0.0, 0.35),
                phase_xi + rng.normal(0.0, 0.25),
                log_eta + rng.normal(0.0, 0.35 if seed_is_fit else 0.8),
                phase_eta + rng.normal(0.0, 0.25),
            ]
        x0[13] = np.clip(x0[13], -math.pi, math.pi)
        x0[15] = np.clip(x0[15], -math.pi, math.pi)
        if residue == (0, 0, 0, 0):
            x0[14:] = (-16.0, 0.0)
        fit = least_squares(
            lambda point: residual(point, residue, tensor, running, rge_steps),
            x0,
            bounds=(np.r_[np.full(12, -8.0), -16.0, -math.pi, -16.0, -math.pi],
                    np.r_[np.full(12, 8.0), 0.0, math.pi, 0.0, math.pi]),
            max_nfev=max_nfev,
            xtol=2.0e-9,
            ftol=2.0e-9,
            gtol=2.0e-9,
            x_scale="jac",
        )
        if best is None or np.dot(fit.fun, fit.fun) < np.dot(best.fun, best.fun):
            best = fit
    return best


def scan():
    rng = np.random.default_rng(346)
    mass_seed = G343.pure_mass_seed()
    print("checkpoint: Gate-343 real mass seeds complete", flush=True)
    residues = canonical_residues()
    coarse = []
    total = len(CANDIDATES) * len(residues)
    count = 0
    for label in CANDIDATES:
        for residue in residues:
            fit = optimize(label, residue, mass_seed, False, 1, 65, rng, 1)
            coarse.append((float(np.dot(fit.fun, fit.fun)), label, residue, fit))
            count += 1
            if count % 20 == 0 or count == total:
                print(f"checkpoint: algebraic tensor/residue scan {count}/{total}", flush=True)
    coarse.sort(key=lambda row: row[0])

    selected = []
    for label in CANDIDATES:
        selected.extend([row for row in coarse if row[1] == label][:2])
    screened = []
    for index, (_, label, residue, fit0) in enumerate(selected, 1):
        fit = optimize(label, residue, fit0.x, True, 1, 75, rng, 6)
        screened.append((float(np.dot(fit.fun, fit.fun)), label, residue, fit))
        print(f"checkpoint: six-step full-RGE screen {index}/{len(selected)} "
              f"{label} r={residue}", flush=True)
    screened.sort(key=lambda row: row[0])

    refine_seeds = [min((row for row in screened if row[1] == label), key=lambda row: row[0])
                    for label in CANDIDATES]
    refine_seeds.sort(key=lambda row: row[0])
    refined = []
    for index, (_, label, residue, preliminary) in enumerate(refine_seeds, 1):
        starts = 3 if index == 1 else 1
        budget = 140 if index == 1 else 90
        fit = optimize(label, residue, preliminary.x, True, starts, budget, rng, 20)
        refined.append((float(np.dot(fit.fun, fit.fun)), label, residue, fit))
        print(f"checkpoint: 20-step refinement {index}/3 {label} r={residue} "
              f"starts={starts}", flush=True)
    refined.sort(key=lambda row: row[0])
    return coarse, screened, refined


def v5_complement(matrix: np.ndarray, tensor: np.ndarray) -> float:
    design = np.column_stack([basis.ravel() for basis in (I, C, S, X, tensor)])
    coefficients = np.linalg.lstsq(design, matrix.ravel(), rcond=None)[0]
    return float(np.linalg.norm(matrix.ravel() - design @ coefficients))


def main() -> int:
    print("Gate 346 one-added-oriented-tensor falsification fit")
    print("fixed first residues q=(1,-1,0,1); two new continuous reals in common complex eta")
    print("candidates:", ", ".join(CANDIDATES))
    print("This is a bounded extension test, not a global likelihood fit.\n")

    audit = Audit()
    for label, tensor in CANDIDATES.items():
        audit.check(np.allclose(tensor, tensor.conj().T), f"{label} is Hermitian")
        audit.check(abs(np.trace(tensor)) < TOL, f"{label} is traceless")
        audit.check(np.isclose(np.linalg.norm(tensor), 1.0), f"{label} has unit Frobenius norm")
        audit.check(v4_residual(tensor).shape == tensor.shape,
                    f"{label} has a well-defined V4 residual")
        audit.check(np.linalg.norm(v4_residual(tensor)) > 0.9,
                    f"{label} is independent of V4")
    audit.check(len(canonical_residues()) == 41,
                "all 81 second-residue assignments reduce to 41 exact sign classes")

    coarse, screened, refined = scan()
    print("\nbest algebraic extensions:")
    for score, label, residue, _ in coarse[:10]:
        print(f"  {label:7s} r={residue} chi2={score:.6g}")
    print("\nbest six-step full-RGE extensions:")
    for score, label, residue, _ in screened:
        print(f"  {label:7s} r={residue} chi2={score:.6g}")
    print("\nbest twenty-step refinements:")
    for score, label, residue, _ in refined:
        print(f"  {label:7s} r={residue} chi2={score:.6g}")

    score, label, residue, fit = refined[0]
    tensor = CANDIDATES[label]
    masses, mix, high, low = observables(fit.x, residue, tensor, True, 40)
    rms = float(np.sqrt(np.mean(residual(fit.x, residue, tensor, True, 40) ** 2)))
    max_mass_dex = max(
        float(np.max(np.abs(np.log10(masses[name] / G343.TARGET_Y[name]))))
        for name in G343.SPECIES
    )
    r40 = residual(fit.x, residue, tensor, True, 40)
    r80 = residual(fit.x, residue, tensor, True, 80)
    rk_error = float(np.max(np.abs(r80 - r40)))
    singular = np.linalg.svd(fit.jac, compute_uv=False)
    rank = int(np.linalg.matrix_rank(fit.jac, tol=singular[0] * 1.0e-8))
    complements = [v5_complement(matrix, tensor) for matrix in low]

    print("\nBEST SIXTEEN-PARAMETER EXTENSION")
    print(f"candidate={label}; r=(u,d,nu,e)={residue}")
    print(f"chi2_benchmark={score:.8g}; RMS40={rms:.8g}; max_mass_dex={max_mass_dex:.8g}")
    print(f"xi={10**fit.x[12]:.9e} exp(i {fit.x[13]:.9f})")
    print(f"eta={10**fit.x[14]:.9e} exp(i {fit.x[15]:.9f})")
    for name in G343.SPECIES:
        print(f"{name:>2} ratio fit/target={masses[name] / G343.TARGET_Y[name]}")
    for name in ("CKM", "PMNS"):
        print(f"{name} target={G343.TARGET_MIX[name]} fit={mix[name]}")
    print("low-scale V5-complement norms:", np.array(complements))
    print(f"Jacobian rank={rank}/16; condition={singular[0]/singular[-1]:.6e}")
    print(f"RK max standardized |r80-r40|={rk_error:.6e}")
    print(f"chi2 improvement factor over Gate343={BASELINE_CHI2/score:.6f}")

    viable = rms <= 1.0 and max_mass_dex <= G343.SIGMA_LOG_MASS

    audit.check(len(coarse) == 123, "three tensors times 41 residue classes were scanned algebraically")
    audit.check(len(screened) == 6, "two leading residue classes per tensor received full-RGE screens")
    audit.check(len(refined) == 3, "the three leading full-RGE candidates were refined")
    audit.check(np.all(np.isfinite(fit.fun)), "the winning standardized residual is finite")
    audit.check(rank >= 14, "the extended Jacobian resolves at least fourteen local directions")
    audit.check(rk_error < 1.0e-4, "40-to-80-step transport is stable below 1e-4 standardized units")
    audit.check(score < BASELINE_CHI2, "the added tensor improves the Gate-343 benchmark chi2")
    audit.check(rms < BASELINE_RMS, "the added tensor improves the Gate-343 RMS residual")
    eta_over_xi = 10.0 ** (fit.x[14] - fit.x[12])
    audit.check(eta_over_xi < 1.0e-8,
                "the winning common second tensor is driven below 1e-8 of the first amplitude")
    improvement = BASELINE_CHI2 / score
    audit.check(np.isfinite(improvement) and improvement > 1.0,
                "the reported Gate-343 chi2 improvement factor is finite and greater than one")
    audit.check(not viable, "the one-added-tensor surface still fails the declared benchmark")
    audit.check(any(value > 1.0e-12 for value in complements),
                "full matrix running leaves the five-support matching surface")
    audit.check((ROOT / "HEAVY_YUKAWA_THRESHOLD_TENSOR_GATE_v94.md").exists(),
                "Gate 345 source for the extension test exists")

    verdict = "PASSES" if viable else "FAILS"
    print(f"\nVERDICT: the one-added-tensor sixteen-parameter surface {verdict} the declared "
          f"benchmark (RMS={rms:.6g}, maximum mass miss={max_mass_dex:.6g} dex).")
    print(f"Summary : {audit.passed} PASS, {audit.failed} FAIL")
    return 1 if audit.failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
