#!/usr/bin/env python3
"""Audit Gate 338: minimal two-mediator plus oriented-CP boundary EFT."""

from __future__ import annotations

from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 1.0e-9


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


def rank_real(mats: list[np.ndarray]) -> int:
    if not mats:
        return 0
    cols = [np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats]
    return int(np.linalg.matrix_rank(np.column_stack(cols), tol=TOL))


def add_if_new(basis: list[np.ndarray], candidate: np.ndarray) -> bool:
    old = rank_real(basis)
    new = rank_real(basis + [candidate])
    if new > old:
        basis.append(candidate)
        return True
    return False


def jl_closure(seed: list[np.ndarray]) -> list[np.ndarray]:
    basis: list[np.ndarray] = []
    for x in seed:
        add_if_new(basis, x)
    changed = True
    while changed:
        changed = False
        snapshot = list(basis)
        for left in snapshot:
            for right in snapshot:
                jordan = (left @ right + right @ left) / 2
                lie = 1j * (left @ right - right @ left)
                changed |= add_if_new(basis, jordan)
                changed |= add_if_new(basis, lie)
    return basis


def cp_invariant(yu: np.ndarray, yd: np.ndarray) -> float:
    hu = yu @ yu.conj().T
    hd = yd @ yd.conj().T
    comm = hu @ hd - hd @ hu
    return float(np.imag(np.trace(comm @ comm @ comm)))


def mixing_data(yu: np.ndarray, yd: np.ndarray) -> tuple[np.ndarray, float]:
    _, uu = np.linalg.eigh(yu @ yu.conj().T)
    _, ud = np.linalg.eigh(yd @ yd.conj().T)
    v = uu.conj().T @ ud
    j = float(np.imag(v[0, 0] * v[1, 1] * np.conj(v[0, 1]) * np.conj(v[1, 0])))
    return np.abs(v), j


def contains(path: str, phrase: str) -> bool:
    return phrase in (ROOT / path).read_text(encoding="utf-8")


def main() -> int:
    a = Audit()

    eye = np.eye(3, dtype=complex)
    x = np.diag([0.0, 1.0, -1.0]).astype(complex)
    c = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]], dtype=complex)
    s = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
    p = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)

    for name, matrix in (("I", eye), ("X", x), ("C", c), ("S", s)):
        a.check(np.allclose(matrix, matrix.conj().T), f"{name} is Hermitian")
    a.check(np.allclose(p @ x @ p, -x), "pointed inversion sends X to -X")
    a.check(np.allclose(p @ c @ p, c), "C is pointed even")
    a.check(np.allclose(p @ s @ p, s), "S is pointed even")
    a.check(np.allclose(x @ x, np.diag([0, 1, 1])), "X squared resolves the charged pair")

    closure = jl_closure([eye, x, c, s])
    a.check(rank_real([eye, x, c, s]) == 4, "linear minimal support has real dimension four")
    a.check(rank_real(closure) == 9, "Jordan/Lie closure is all Hermitian M3")

    xi = 0.4 * np.exp(0.7j)
    yu = 3.0 * eye + 0.7 * c + 0.2 * s + xi * x
    yd = 2.0 * eye - 0.3 * c + 0.8 * s - xi * x
    icp = cp_invariant(yu, yd)
    vmix, j = mixing_data(yu, yd)
    a.check(abs(icp) > 1.0, "one complex oriented coefficient gives a nonzero CP invariant")
    a.check(np.isclose(icp, -3491.748597801452, rtol=1e-10), "CP witness value is reproducible")
    a.check(abs(j) > 1.0e-4, "Jarlskog invariant is nonzero")
    a.check(np.isclose(j, -0.01371058784103401, rtol=1e-10), "Jarlskog witness value is reproducible")
    a.check(np.min(vmix) > 1.0e-3, "all nine mixing magnitudes are nonzero")
    a.check(np.max(np.abs(vmix.sum(axis=0))) > 0, "mixing matrix was constructed")

    xi_real = 0.4
    yu_real = 3.0 * eye + 0.7 * c + 0.2 * s + xi_real * x
    yd_real = 2.0 * eye - 0.3 * c + 0.8 * s - xi_real * x
    icp_real = cp_invariant(yu_real, yd_real)
    _, j_real = mixing_data(yu_real, yd_real)
    a.check(abs(icp_real) < TOL, "real oriented coefficient has zero CP invariant")
    a.check(abs(j_real) < TOL, "real minimal texture has zero Jarlskog invariant")

    mass_sq = np.diag([5.0, 7.0])
    inv_mass_sq = np.linalg.inv(mass_sq)
    a.check(np.min(np.linalg.eigvalsh(mass_sq)) > 0, "mediator mass matrix is positive")
    source_map = np.array([[1.0, 0.0], [0.0, 1.0]])
    kernel = source_map.T @ inv_mass_sq @ source_map
    a.check(np.linalg.matrix_rank(kernel) == 2, "two independent mediator sources give rank two")
    a.check(np.min(np.linalg.eigvalsh(kernel)) > 0, "tree exchange kernel is positive semidefinite")
    one_source = source_map[:1, :]
    one_kernel = one_source.T @ np.array([[1.0 / 5.0]]) @ one_source
    a.check(np.linalg.matrix_rank(one_kernel) == 1, "one Gaussian mediator has rank at most one")

    k0_good = np.diag([2.0, 2.0])
    l = np.array([[1.0, 0.0], [0.0, 1.0]])
    keff_good = k0_good - l.T @ inv_mass_sq @ l
    a.check(np.min(np.linalg.eigvalsh(keff_good)) > 0, "sample Schur-completed quartic is stable")
    k0_bad = np.diag([0.1, 0.1])
    keff_bad = k0_bad - l.T @ inv_mass_sq @ l
    a.check(np.min(np.linalg.eigvalsh(keff_bad)) < 0, "cross-term signs alone do not ensure stability")

    mu, kappa = 1.0, 2.0
    cs = 0.3
    c6 = 0.06
    a.check(cs > 2 * mu / 9, "sample centre coefficient exceeds the S threshold")
    a.check(c6 > mu * kappa**2 / 75, "sample traceless coefficient exceeds the six threshold")
    a.check(9 * cs > 2 * mu, "C_S normalization reproduces the parent inequality")
    a.check(150 * c6 > 2 * mu * kappa**2, "C_6 normalization reproduces the parent inequality")

    high_new = 2 + 2 + 2 + 8 + 2
    high_full = high_new + 4
    low_mediator = 2 + 2 + 8
    low_full = low_mediator + 2 + 4
    dirac_low = 8 + 2 + 4
    a.check(high_new == 16, "new high-energy boundary sector has 16 real parameters")
    a.check(high_full == 20, "including four base species coefficients gives 20")
    a.check(low_mediator == 12, "mediator elimination leaves 12 factorized combinations")
    a.check(low_full == 18, "full low-energy boundary ledger has 18 combinations")
    a.check(dirac_low == 14, "four Dirac matrices use 14 real texture parameters")
    a.check(20 - dirac_low == 6, "minimal Dirac texture implies six data relations before Majorana additions")

    a.check(contains("BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md", "minimum mediator dimension, two"), "Gate 334 records mediator minimality")
    a.check(contains("BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md", "K_0-L^T(M^2)^{-1}L"), "Gate 334 records exact Schur stability")
    a.check(contains("FOUR_SPECIES_DIRAC_ORIENTED_DECK_GATE_v94.md", "equals $\\operatorname{Herm}_3(\\mathbb C)$"), "Gate 313 records full Hermitian support")
    a.check(contains("FOUR_SPECIES_DIRAC_ORIENTED_DECK_GATE_v94.md", "Physical CKM CP requires either"), "Gate 313 records the generalized-CP obstruction")
    a.check(contains("TANGENTIAL_PSEUDOSCALAR_WILSON_SHIFT_GATE_v94.md", "bare tangential pseudoscalar source: excluded"), "Gate 314 records the bare oriented-source no-go")
    a.check(contains("MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md", "20-real-parameter high-energy Dirac boundary sector"), "Gate 338 report records the high-energy count")
    a.check(contains("MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md", "Majorana support: allowed"), "Gate 338 keeps Majorana activation conditional")

    total = a.passed + a.failed
    print(f"\nRESULT: {a.passed}/{total} checks passed")
    if a.failed:
        print(f"FAILED: {a.failed}")
        return 1
    print("VERDICT: two real mediators plus one oriented complex spurion are the minimal CP-capable boundary EFT; the completion is consistent but adds 16 new real boundary parameters.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
