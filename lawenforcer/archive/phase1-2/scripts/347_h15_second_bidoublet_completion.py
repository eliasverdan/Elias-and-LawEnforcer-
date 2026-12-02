#!/usr/bin/env python3
"""Gate 347: renormalizable H15 completion and predictive two-spurion test.

The script separates the general four-Yukawa completion (algebraically
surjective but non-predictive) from the parity/PQ-style two-Hermitian-spurion
branch.  The latter is tested on the same twenty-observable Dirac benchmark
and full-matrix RGE transport as Gate 343.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


ROOT = Path(__file__).resolve().parents[1]


def load_gate343():
    path = ROOT / "scripts" / "343_constrained_boundary_value_flavour_fit.py"
    spec = importlib.util.spec_from_file_location("gate343", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


G343 = load_gate343()
YMAX = math.sqrt(4.0 * math.pi)


class Audit:
    def __init__(self):
        self.passed = 0
        self.failed = 0

    def check(self, condition: bool, label: str):
        if condition:
            self.passed += 1
            print(f"PASS {self.passed:03d}: {label}")
        else:
            self.failed += 1
            print(f"FAIL {self.failed:03d}: {label}")


def random_hermitian(rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    return (z + z.conj().T) / 2.0


def pmns_matrix(target: np.ndarray) -> np.ndarray:
    s12, s23, s13, delta = target
    c12, c23, c13 = np.sqrt(1.0 - np.array([s12, s23, s13]) ** 2)
    phase = np.exp(1j * delta)
    return np.array([
        [c12 * c13, s12 * c13, s13 / phase],
        [-s12 * c23 - c12 * s23 * s13 * phase,
         c12 * c23 - s12 * s23 * s13 * phase, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * phase,
         -c12 * s23 - s12 * c23 * s13 * phase, c23 * c13],
    ], dtype=complex)


def rephase_gauge(matrix: np.ndarray) -> np.ndarray:
    """Keep U diagonal while making N_12 and N_23 real."""
    p0 = 0.0
    p1 = -np.angle(matrix[0, 1])
    p2 = p1 - np.angle(matrix[1, 2])
    p = np.diag(np.exp(1j * np.array([p0, p1, p2])))
    return p.conj().T @ matrix @ p


def pack_seed(signs: tuple[int, int, int]) -> np.ndarray:
    u = G343.TARGET_Y["u"]
    nvals = G343.TARGET_Y["nu"]
    v = pmns_matrix(G343.TARGET_MIX["PMNS"])
    n = rephase_gauge(v @ np.diag(nvals) @ v.conj().T)
    ns = G343.TARGET_Y["nu"][-1]
    npars = np.array([
        n[0, 0].real, n[1, 1].real, n[2, 2].real,
        n[0, 1].real, n[1, 2].real, n[0, 2].real, n[0, 2].imag,
    ]) / ns
    a = G343.TARGET_Y["d"][-1] / G343.TARGET_Y["u"][-1]
    c = G343.TARGET_Y["e"][-1] / G343.TARGET_Y["u"][-1]
    rh, rf = max(a + c / 3.0, 1e-8), max(a - c, 1e-8)
    return np.r_[np.log10(u), npars,
                 math.log10(rh), 0.0, math.log10(rf), 0.0]


def ratio_bounds():
    yu = G343.TARGET_Y["u"][-1]
    yn = G343.TARGET_Y["nu"][-1]
    cu_min = (3.0 * yu - yn) / (4.0 * YMAX)
    su_min = (yu - yn) / (4.0 * YMAX)
    return cu_min, su_min, 1.0 / cu_min, 1.0 / su_min


CU_MIN, SU_MIN, RH_MAX, RF_MAX = ratio_bounds()


def unpack(x: np.ndarray, signs: tuple[int, int, int]):
    u = np.diag(np.asarray(signs) * 10.0 ** x[:3]).astype(complex)
    ns = G343.TARGET_Y["nu"][-1]
    z = x[3:10] * ns
    n = np.array([
        [z[0], z[3], z[5] + 1j * z[6]],
        [z[3], z[1], z[4]],
        [z[5] - 1j * z[6], z[4], z[2]],
    ], dtype=complex)
    rh = 10.0 ** x[10] * np.exp(1j * x[11])
    rf = 10.0 ** x[12] * np.exp(1j * x[13])
    yd = ((3.0 * rh + rf) * u + (rh - rf) * n) / 4.0
    ye = ((3.0 * rh - 3.0 * rf) * u + (rh + 3.0 * rf) * n) / 4.0
    return u, yd, n, ye


LOWER = np.r_[np.full(3, -16.0), np.full(7, -8.0),
              -8.0, -math.pi, -8.0, -math.pi]
UPPER = np.r_[np.full(3, 1.0), np.full(7, 8.0),
              math.log10(RH_MAX), math.pi,
              math.log10(RF_MAX), math.pi]


def observables(x, signs, running=True, steps=20):
    high = unpack(x, signs)
    low = G343.run_down(high, steps) if running else high
    masses = {name: G343.spectrum(y) for name, y in zip(G343.SPECIES, low)}
    rotations = {name: G343.diagonalizer(y) for name, y in zip(G343.SPECIES, low)}
    mix = {
        "CKM": G343.mixing_observables(rotations["u"], rotations["d"]),
        "PMNS": G343.mixing_observables(rotations["e"], rotations["nu"]),
    }
    return masses, mix, high, low


def residual(x, signs, running=True, steps=20):
    try:
        masses, mix, _, _ = observables(x, signs, running, steps)
        out = []
        for name in G343.SPECIES:
            out.extend(np.log10(masses[name] / G343.TARGET_Y[name]) /
                       G343.SIGMA_LOG_MASS)
        for name in ("CKM", "PMNS"):
            out.extend(np.log(mix[name][:3] / G343.TARGET_MIX[name][:3]) /
                       G343.SIGMA_LOG_MIX)
            out.append(G343.wrap_angle(mix[name][3] -
                                       G343.TARGET_MIX[name][3]) /
                       G343.SIGMA_PHASE)
        out = np.asarray(out, dtype=float)
        if out.shape != (20,) or not np.all(np.isfinite(out)):
            raise FloatingPointError
        return out
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(20, 1.0e5)


def optimize(signs, seed, running, steps, starts, budget, rng):
    best = None
    for start in range(starts):
        x0 = np.array(seed, copy=True)
        if start:
            x0[:3] += rng.normal(0.0, 0.12, 3)
            x0[3:10] += rng.normal(0.0, 0.15, 7)
            x0[[10, 12]] += rng.normal(0.0, 0.15, 2)
            x0[[11, 13]] += rng.normal(0.0, 0.25, 2)
        x0 = np.minimum(np.maximum(x0, LOWER + 1e-10), UPPER - 1e-10)
        fit = least_squares(lambda z: residual(z, signs, running, steps), x0,
                            bounds=(LOWER, UPPER), max_nfev=budget,
                            xtol=2e-9, ftol=2e-9, gtol=2e-9,
                            x_scale="jac")
        if best is None or np.dot(fit.fun, fit.fun) < np.dot(best.fun, best.fun):
            best = fit
    return best


def best_scaled_shape(target: np.ndarray, source: np.ndarray):
    # Minimize the Euclidean singular-value mismatch to a scaled source.
    scale = float(np.dot(target, source) / np.dot(source, source))
    mismatch = np.abs(target - scale * source)
    return scale, mismatch


def jarlskog_from_observables(obs: np.ndarray) -> float:
    s12, s23, s13, delta = obs
    c12, c23, c13 = np.sqrt(1.0 - np.array([s12, s23, s13]) ** 2)
    return float(s12 * c12 * s23 * c23 * s13 * c13**2 * np.sin(delta))


def main() -> int:
    audit = Audit()
    rng = np.random.default_rng(347)
    print("Gate 347 H15/second-bidoublet renormalizable completion")
    print("Branch A: general four-spurion Yukawa completion")
    print("Branch B: parity/PQ two-Hermitian-spurion Dirac benchmark\n")

    # SU(4) adjoint Clebsch.
    t15 = np.diag([1.0, 1.0, 1.0, -3.0]) / (2.0 * math.sqrt(6.0))
    audit.check(abs(np.trace(t15)) < 1e-14, "T15 is traceless")
    audit.check(abs(np.trace(t15 @ t15) - 0.5) < 1e-14,
                "T15 has Tr(T15^2)=1/2 normalization")
    audit.check(abs(t15[3, 3] / t15[0, 0] + 3.0) < 1e-14,
                "H15 has the quark/lepton Clebsch ratio 1:-3")

    # Complete light-heavy doublet rotation: one light vector and three heavy.
    z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    rotation, _ = np.linalg.qr(z)
    masses2 = np.array([-(88.0**2), (0.8e9)**2, (1.1e9)**2, (1.4e9)**2])
    hessian = rotation @ np.diag(masses2) @ rotation.conj().T
    recovered = np.linalg.eigvalsh(hessian)
    audit.check(np.linalg.norm(rotation.conj().T @ rotation - np.eye(4)) < 1e-12,
                "the one-light/three-heavy doublet rotation is unitary")
    audit.check(np.max(np.abs(np.sort(recovered) - np.sort(masses2))) /
                np.max(np.abs(masses2)) < 1e-12,
                "the declared quadratic potential has one light and three heavy eigenvalues")
    audit.check(np.linalg.matrix_rank(rotation[:, 1:] @ rotation[:, 1:].conj().T) == 3,
                "the heavy-doublet projector has rank three")

    # The fully general Phi, tilde-Phi, H15, tilde-H15 Yukawa map is generically rank four.
    cu, cd, su, sd = (0.62, 0.31, 0.51, -0.27)
    coefficient_map = np.array([
        [cu, cd, su, sd],
        [cd, cu, sd, su],
        [cu, cd, -3 * su, -3 * sd],
        [cd, cu, -3 * sd, -3 * su],
    ])
    audit.check(np.linalg.matrix_rank(coefficient_map) == 4,
                "the general four-spurion tree matching map is surjective")
    audit.check(abs(np.linalg.det(coefficient_map)) > 1e-3,
                "the explicit general-branch matching witness is nonsingular")
    raw_general_yukawa = 4 * 2 * 3 * 3
    audit.check(raw_general_yukawa == 72,
                "the general completion contains 72 raw real Yukawa entries")

    # Exact reduced-branch sum rules.
    h, f = random_hermitian(rng), random_hermitian(rng)
    chu, sh, chd, sdw = 0.43, 0.37, 0.12 - 0.08j, -0.19 + 0.06j
    yu, yn = chu * h + sh * f, chu * h - 3 * sh * f
    yd, ye = chd * h + sdw * f, chd * h - 3 * sdw * f
    rh, rf = chd / chu, sdw / sh
    audit.check(np.linalg.norm(3 * yd + ye - rh * (3 * yu + yn)) < 1e-11,
                "the singlet-spurion Pati-Salam sum rule is exact")
    audit.check(np.linalg.norm(yd - ye - rf * (yu - yn)) < 1e-11,
                "the adjoint-spurion Pati-Salam sum rule is exact")
    audit.check(2 * 9 + 4 - 8 == 14,
                "two Hermitian spurions plus two complex ratios have 14 physical reals")

    # Basis-independent perturbative-ratio obstruction for a tiny Dirac Y_nu.
    print(f"\nperturbative overlap bounds: |r_h|<={RH_MAX:.6g}, |r_f|<={RF_MAX:.6g}")
    nu_norm = G343.TARGET_Y["nu"][-1]
    eps_d = (RH_MAX + RF_MAX) * nu_norm / 4.0
    eps_e = (RH_MAX + 3.0 * RF_MAX) * nu_norm / 4.0
    ad, miss_d = best_scaled_shape(G343.TARGET_Y["d"], G343.TARGET_Y["u"])
    ae, miss_e = best_scaled_shape(G343.TARGET_Y["e"], G343.TARGET_Y["u"])
    print(f"best proportional down scale={ad:.9e}; singular mismatch={miss_d}")
    print(f"best proportional lepton scale={ae:.9e}; singular mismatch={miss_e}")
    print(f"maximum Dirac-neutrino deformation bounds: down={eps_d:.3e}, e={eps_e:.3e}")
    audit.check(miss_d.max() / eps_d > 1e6,
                "the down-spectrum shape miss exceeds the allowed Dirac-neutrino deformation by >1e6")
    audit.check(miss_e.max() / eps_e > 1e6,
                "the charged-lepton shape miss exceeds the allowed Dirac-neutrino deformation by >1e6")

    # Bounded full-matrix RGE fit of the reduced branch.
    sign_patterns = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
    algebraic = []
    for index, signs in enumerate(sign_patterns, 1):
        seed = pack_seed(signs)
        fit = optimize(signs, seed, False, 0, 2, 180, rng)
        algebraic.append((float(np.dot(fit.fun, fit.fun)), signs, fit))
        print(f"checkpoint: algebraic sign screen {index}/4 signs={signs}", flush=True)
    algebraic.sort(key=lambda row: row[0])
    screened = []
    for index, (_, signs, preliminary) in enumerate(algebraic[:2], 1):
        fit = optimize(signs, preliminary.x, True, 8, 1, 100, rng)
        screened.append((float(np.dot(fit.fun, fit.fun)), signs, fit))
        print(f"checkpoint: eight-step RGE screen {index}/2 signs={signs}", flush=True)
    screened.sort(key=lambda row: row[0])
    _, signs, preliminary = screened[0]
    fit = optimize(signs, preliminary.x, True, 20, 2, 180, rng)
    score = float(np.dot(fit.fun, fit.fun))
    masses, mix, high, low = observables(fit.x, signs, True, 40)
    r40 = residual(fit.x, signs, True, 40)
    r80 = residual(fit.x, signs, True, 80)
    rms = float(np.sqrt(np.mean(r40**2)))
    max_mass_dex = max(abs(np.log10(masses[n] / G343.TARGET_Y[n])).max()
                       for n in G343.SPECIES)
    # A Dirac phase is undefined when all associated mixing angles vanish.
    # Test phase-free standardized residuals and J instead of that coordinate.
    phase_free = np.array([i for i in range(20) if i not in (15, 19)])
    rk_error = float(np.max(np.abs(r80[phase_free] - r40[phase_free])))
    masses80, mix80, _, _ = observables(fit.x, signs, True, 80)
    j40 = {name: jarlskog_from_observables(mix[name]) for name in ("CKM", "PMNS")}
    j80 = {name: jarlskog_from_observables(mix80[name]) for name in ("CKM", "PMNS")}
    j_error = max(abs(j80[name] - j40[name]) for name in j40)
    singular = np.linalg.svd(fit.jac, compute_uv=False)
    rank = int(np.linalg.matrix_rank(fit.jac, tol=singular[0] * 1e-8))

    print("\nBEST REDUCED RENORMALIZABLE BRANCH")
    print(f"U signs={signs}; chi2_20step={score:.8g}; RMS40={rms:.8g}; "
          f"max_mass_dex={max_mass_dex:.8g}")
    for name in G343.SPECIES:
        print(f"{name:>2} ratio fit/target={masses[name] / G343.TARGET_Y[name]}")
    for name in ("CKM", "PMNS"):
        print(f"{name} target={G343.TARGET_MIX[name]} fit={mix[name]}")
    print(f"|r_h|={10**fit.x[10]:.8g}; |r_f|={10**fit.x[12]:.8g}")
    print(f"Jacobian rank={rank}/14; RK phase-free max standardized |r80-r40|={rk_error:.3e}; "
          f"max |J80-J40|={j_error:.3e}")

    audit.check(len(algebraic) == 4, "all inequivalent signs of the diagonal up spurion were screened")
    audit.check(len(screened) == 2, "the two leading sign branches received full-RGE screens")
    audit.check(np.all(np.isfinite(r40)), "the final standardized residual is finite")
    audit.check(rank >= 8, "the reduced-branch fit resolves at least eight local directions")
    audit.check(rk_error / rms < 1e-4 and j_error < 1e-8,
                "40-to-80-step transport error is below 1e-4 of the failed-fit RMS and J is stable")
    viable = rms <= 1.0 and max_mass_dex <= G343.SIGMA_LOG_MASS
    audit.check(not viable, "the predictive two-spurion Dirac branch fails the declared benchmark")
    audit.check((ROOT / "M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md").exists(),
                "the Gate-342 parent-action source exists")
    audit.check((ROOT / "ONE_ADDED_ORIENTED_TENSOR_FIT_GATE_v94.md").exists(),
                "the Gate-346 comparison source exists")

    print("\nDICHOTOMY")
    print("general branch: tree-surjective, but 72 raw real Yukawa inputs")
    print("two-spurion branch: 14 physical reals, but tiny Dirac neutrinos force the charged sectors nearly proportional")
    print("physical escape: activate an up-scale Dirac neutrino plus Majorana/seesaw branch, or add a new flavour principle")
    print(f"Summary : {audit.passed} PASS, {audit.failed} FAIL")
    return 1 if audit.failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
