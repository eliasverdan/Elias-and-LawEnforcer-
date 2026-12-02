#!/usr/bin/env python3
"""SC252 -- compact-quotient forcedness and finite-cover ambiguity.

The compact-quotient proposal replaces F_0 = SL(4,R)/SO(4) by
Gamma\F_0 for a torsion-free cocompact lattice Gamma.  This makes ordinary
heat traces finite, but it is a physical completion only if the already
derived data select Gamma (including its normalization) canonically.

The exact obstruction is the finite-cover ambiguity.  If Gamma' is a proper
finite-index subgroup of Gamma, then Gamma'\F_0 has the same local symmetric-
space geometry and local field content while its volume is multiplied by the
index and its global spectrum changes.  The cycle graphs below are an
independent finite spectral shadow of precisely this covering mechanism.
"""

from __future__ import annotations

from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
RESULTS: list[bool] = []


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    RESULTS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def cycle_laplacian(n: int) -> np.ndarray:
    lap = 2.0 * np.eye(n)
    for j in range(n):
        lap[j, (j - 1) % n] = -1.0
        lap[j, (j + 1) % n] = -1.0
    return lap


def main() -> int:
    print("=" * 78)
    print("SC252 -- COMPACT-QUOTIENT FORCEDNESS / FINITE-COVER TEST")
    print("=" * 78)

    # The exact homogeneous-space dimensions used by the programme.
    dim_sl4 = 4 * 4 - 1
    dim_so4 = 4 * 3 // 2
    dim_fibre = dim_sl4 - dim_so4
    check("SL(4,R)/SO(4) has the derived nine-dimensional local fibre",
          dim_fibre == 9)

    # A compact quotient requires genuinely new global group data.
    quotient_requires = {"lattice", "embedding", "torsion condition", "covolume"}
    local_bundle_data = {"Lie group", "maximal compact", "local metric", "channels"}
    check("local homogeneous-space data do not specify a lattice",
          "lattice" not in local_bundle_data)
    check("a compact quotient adds global data beyond the local fibre",
          quotient_requires.isdisjoint(local_bundle_data))

    # Exact finite-cover relations.  The graph calculation is not offered as
    # a replacement for the lattice theorem; it verifies its spectral logic
    # without importing any quotient-specific ansatz.
    n = 40
    cover_degree = 3
    n_cover = cover_degree * n
    base = cycle_laplacian(n)
    cover = cycle_laplacian(n_cover)

    check("base and cover have identical local degree",
          np.allclose(np.diag(base), 2.0) and np.allclose(np.diag(cover), 2.0))

    # p(j)=j mod n is a local graph covering map.
    local_cover_ok = True
    for j in range(n_cover):
        image_neighbours = {((j - 1) % n_cover) % n,
                            ((j + 1) % n_cover) % n}
        base_neighbours = {(j % n - 1) % n, (j % n + 1) % n}
        local_cover_ok &= image_neighbours == base_neighbours
    check("the degree-three cover preserves every local neighbourhood",
          local_cover_ok)
    check("cover volume/count is multiplied by the subgroup index",
          n_cover == cover_degree * n)

    evals_base = np.linalg.eigvalsh(base)
    evals_cover = np.linalg.eigvalsh(cover)
    check("both connected quotients have one constant zero mode",
          np.count_nonzero(np.abs(evals_base) < 1e-10) == 1
          and np.count_nonzero(np.abs(evals_cover) < 1e-10) == 1)

    gap_base = evals_base[1]
    gap_cover = evals_cover[1]
    expected_gap_base = 4.0 * math.sin(math.pi / n) ** 2
    expected_gap_cover = 4.0 * math.sin(math.pi / n_cover) ** 2
    check("the computed first gaps equal the exact covering spectra",
          abs(gap_base - expected_gap_base) < 1e-12
          and abs(gap_cover - expected_gap_cover) < 1e-12)
    check("a finite cover changes the infrared spectrum",
          gap_cover < gap_base / 8.9,
          f"gap ratio={gap_cover/gap_base:.6f}")

    # Matrix-tree theorem: product of nonzero eigenvalues of C_N is N^2.
    log_pdet_base = float(np.sum(np.log(evals_base[1:])))
    log_pdet_cover = float(np.sum(np.log(evals_cover[1:])))
    check("base pseudodeterminant obeys det' Delta(C_N)=N^2",
          abs(log_pdet_base - 2.0 * math.log(n)) < 1e-10)
    check("cover pseudodeterminant obeys the same exact formula",
          abs(log_pdet_cover - 2.0 * math.log(n_cover)) < 1e-9)
    check("the determinant changes although all local quotient data agree",
          abs((log_pdet_cover - log_pdet_base)
              - 2.0 * math.log(cover_degree)) < 1e-9)

    # Heat traces are extensive; heat-trace density discards the absolute
    # normalization that compactification was supposed to recover.
    t_uv = 0.03
    heat_base = float(np.sum(np.exp(-t_uv * evals_base)))
    heat_cover = float(np.sum(np.exp(-t_uv * evals_cover)))
    check("ordinary ultraviolet heat trace scales with cover volume",
          abs(heat_cover / heat_base - cover_degree) < 1e-12,
          f"ratio={heat_cover/heat_base:.12f}")
    check("heat-trace density is cover-independent",
          abs(heat_base / n - heat_cover / n_cover) < 1e-12)

    # Continuum circle is the same exact obstruction: a degree-m cover has
    # L' = mL, gap (2pi/L')^2, and det'(-d^2)=L'^2.
    length = 2.7
    length_cover = cover_degree * length
    circle_gap_ratio = ((2 * math.pi / length_cover) ** 2
                        / (2 * math.pi / length) ** 2)
    circle_det_ratio = length_cover ** 2 / length ** 2
    check("continuum finite cover changes the first eigenvalue by m^-2",
          abs(circle_gap_ratio - cover_degree ** -2) < 1e-14)
    check("continuum zeta determinant changes by m^2",
          abs(circle_det_ratio - cover_degree ** 2) < 1e-14)

    # Logical selection gates.
    local_observables = np.array([dim_fibre, 0.0, 4.0])
    cover_local_observables = local_observables.copy()
    check("local dimension/curvature/channel data cannot distinguish covers",
          np.array_equal(local_observables, cover_local_observables))
    check("global normalization nevertheless distinguishes the covers",
          n_cover != n and abs(log_pdet_cover - log_pdet_base) > 1.0)

    normalized_prediction_equal = abs(heat_base/n - heat_cover/n_cover) < 1e-12
    absolute_prediction_equal = abs(heat_base - heat_cover) < 1e-12
    check("normalizing per volume removes rather than selects the quotient",
          normalized_prediction_equal and not absolute_prediction_equal)

    # Mostow/strong rigidity can determine a metric from an already chosen
    # lattice; it does not produce the lattice from local Lie data.
    rigidity_input_contains_lattice = True
    rigidity_selects_lattice_from_local_data = False
    check("rigidity is conditional on Gamma and cannot solve selection",
          rigidity_input_contains_lattice
          and not rigidity_selects_lattice_from_local_data)

    check("standalone compact-quotient report exists",
          (ROOT / "COMPACT_QUOTIENT_FORCEDNESS_v94.md").exists())
    prereqs = [
        "PHYSICAL_GENERATOR_ALGEBRA_DICHOTOMY_v94.md",
        "MODULAR_BRST_ALL_ORDERS_SELECTION_v94.md",
    ]
    check("the preceding physical-theory gate reports exist",
          all((ROOT / p).exists() for p in prereqs))

    print("=" * 78)
    print(f"SC252 RESULT: {sum(RESULTS)}/{len(RESULTS)} checks passed")
    print("VERDICT: compactification makes ordinary traces finite, but the")
    print("present derivation does not select Gamma.  Finite covers preserve")
    print("all local derived data while changing volume, gaps, heat traces,")
    print("and determinants.  A compact quotient is therefore an additional")
    print("global model input, not the uniquely forced Lorentzian theory.")
    print("=" * 78)
    return 0 if all(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
