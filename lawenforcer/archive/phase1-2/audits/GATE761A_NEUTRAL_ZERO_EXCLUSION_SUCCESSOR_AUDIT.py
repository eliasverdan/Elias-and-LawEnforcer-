#!/usr/bin/env python3
"""Noncanonical successor audit for corrected-sign neutral zero exclusion.

This file never changes a Card-A coefficient, registered grid criterion, or
threshold.  It tests the strongest readily available analytic factorization,
records the precise obstruction to promoting it to a theorem, and checks the
large-q dominance mechanism.  Its finite probes are diagnostics, not an
interval enclosure or a global no-zero theorem.
"""

from __future__ import annotations

import importlib.util
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def corrected_local_ledger(neutral: Any) -> None:
    original = neutral.local_ledger

    def corrected(q_value: float, configuration: dict[str, Any]):
        _, kinetic, mass = original(q_value, configuration)
        epsilon = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
        kinetic_spin = np.kron(np.eye(neutral.SPIN_DIMENSION), kinetic)
        pairing = np.kron(epsilon, mass)
        pairing_conjugate = -np.kron(epsilon.conj(), mass.conj())
        action = np.block(
            [[pairing, -kinetic_spin.T], [kinetic_spin, pairing_conjugate]]
        )
        return action, kinetic, mass

    neutral.local_ledger = corrected


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    neutral = load_module(
        "gate761a_neutral_zero_exclusion",
        audit_dir / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py",
    )
    parent = load_module(
        "gate761a_neutral_zero_exclusion_parent",
        audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py",
    )
    with (audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json").open(
        "r", encoding="utf-8"
    ) as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    corrected_local_ledger(neutral)

    probes = []
    for q_value, theta in (
        (0.03, 0.0),
        (0.03, math.pi),
        (1.0, 0.7),
        (8.0, math.pi),
        (12.0, 1.17),
    ):
        reduced = neutral.nambu_parts(
            q_value, theta, configuration, parent
        )["A_reduced"]
        pairing = reduced[:24, :24]
        kinetic = reduced[24:, :24]
        conjugate_pairing = reduced[24:, 24:]
        hermitian_part = 0.5 * (kinetic + kinetic.conj().T)
        singular_values = np.linalg.svd(reduced, compute_uv=False)
        first = list(range(0, 12)) + list(range(36, 48))
        second = list(range(12, 24)) + list(range(24, 36))
        bipartite = reduced[np.ix_(first + second, first + second)]
        determinant_block = bipartite[:24, 24:]
        bipartite_residual = max(
            np.linalg.norm(bipartite[:24, :24]),
            np.linalg.norm(bipartite[24:, 24:]),
            np.linalg.norm(bipartite[24:, :24] + determinant_block.T),
        ) / max(np.linalg.norm(reduced), 1.0)
        _, logdet_reduced = np.linalg.slogdet(reduced)
        _, logdet_block = np.linalg.slogdet(determinant_block)
        chart_free = neutral.nambu_parts(
            q_value, theta, configuration, parent
        )["A_chart_free"]
        cf_pairing = chart_free[:24, :24]
        cf_kinetic = chart_free[24:, :24]
        cf_conjugate_pairing = chart_free[24:, 24:]
        probes.append(
            {
                "q": q_value,
                "theta": theta,
                "lower_pairing_plus_upper_conjugate_relative": float(
                    np.linalg.norm(conjugate_pairing + pairing.conj())
                    / max(np.linalg.norm(reduced), 1.0)
                ),
                "kinetic_antihermitian_relative": float(
                    np.linalg.norm(kinetic - kinetic.conj().T)
                    / max(np.linalg.norm(kinetic), 1.0)
                ),
                "kinetic_hermitian_eigenvalue_extrema": [
                    float(np.linalg.eigvalsh(hermitian_part)[0]),
                    float(np.linalg.eigvalsh(hermitian_part)[-1]),
                ],
                "pairing_spin_diagonal_norms": [
                    float(np.linalg.norm(pairing[:12, :12])),
                    float(np.linalg.norm(pairing[12:, 12:])),
                ],
                "pairing_spin_offdiagonal_symmetric_defect": float(
                    np.linalg.norm(
                        pairing[:12, 12:] - pairing[:12, 12:].T
                    )
                ),
                "relative_singular_margin": float(
                    singular_values[-1] / singular_values[0]
                ),
                "bipartite_reduction_residual": float(bipartite_residual),
                "logdet_minus_twice_block_logdet": float(
                    logdet_reduced - 2.0 * logdet_block
                ),
                "chart_free_lower_pairing_plus_upper_conjugate_relative": float(
                    np.linalg.norm(cf_conjugate_pairing + cf_pairing.conj())
                    / max(np.linalg.norm(chart_free), 1.0)
                ),
                "chart_free_kinetic_antihermitian_relative": float(
                    np.linalg.norm(cf_kinetic - cf_kinetic.conj().T)
                    / max(np.linalg.norm(cf_kinetic), 1.0)
                ),
            }
        )

    z_junction = np.zeros((12, 12), dtype=complex)
    z_junction[0:3, 0:3] = configuration["Z_junction_high_ell"]
    z_junction[6:9, 6:9] = configuration["Z_junction_long_ell"].T
    singlets = np.array([3, 4, 5, 9, 10, 11], dtype=int)
    z_junction[np.ix_(singlets, singlets)] = configuration["Z_neutral6"]
    z_eigenvalues = np.linalg.eigvalsh(z_junction)

    asymptotic_samples = []
    for q_value in (8.0, 12.0, 20.0, 40.0):
        worst_ratio = 0.0
        worst_theta = math.nan
        for theta in (0.0, 0.7, 1.17, math.pi):
            parts = neutral.nambu_parts(q_value, theta, configuration, parent)
            reduced = parts["A_reduced"]
            _, kinetic, _ = neutral.local_ledger(q_value, configuration)
            zero = np.zeros((24, 24), dtype=complex)
            kinetic_spin = np.kron(np.eye(2), kinetic)
            kinetic_action = np.block(
                [[zero, -kinetic_spin.T], [kinetic_spin, zero]]
            )
            leading_gap = float(np.linalg.svd(kinetic_action, compute_uv=False)[-1])
            remainder_norm = float(np.linalg.norm(reduced - kinetic_action, ord=2))
            ratio = remainder_norm / leading_gap
            if ratio > worst_ratio:
                worst_ratio = ratio
                worst_theta = theta
        asymptotic_samples.append(
            {
                "q": q_value,
                "maximum_remainder_over_leading_gap_on_four_angles": worst_ratio,
                "worst_theta": worst_theta,
            }
        )

    dependencies = {
        name: sha256(audit_dir / name)
        for name in (
            "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py",
            "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py",
            "GATE761A_NEUTRAL_NATIVE_SIGN_OLD_ZERO_RECHECK.py",
            "GATE761A_SYNTHETIC_VALIDATION_CARD.json",
            "GATE761A_NEUTRAL_NATIVE_SIGN_NOFIT_RERUN_REPORT.md",
        )
    }
    dependencies[Path(__file__).name] = sha256(Path(__file__).resolve())

    print(
        json.dumps(
            {
                "status": "NOT-PROVED / STRUCTURAL-OBSTRUCTION-PLUS-FINITE-EVIDENCE",
                "freeze": {
                    "card_coefficient_changes": 0,
                    "registered_grid_changes": 0,
                    "registered_threshold_changes": 0,
                    "only_in_memory_override": (
                        "derived lower conjugate Majorana pairing sign"
                    ),
                },
                "hashes": dependencies,
                "structural_probes": probes,
                "asymptotic_dominance_diagnostic": {
                    "junction_Z_eigenvalue_extrema": [
                        float(z_eigenvalues[0]),
                        float(z_eigenvalues[-1]),
                    ],
                    "samples": asymptotic_samples,
                    "scope": "four-angle finite diagnostic, not a uniform bound",
                },
                "limitations": {
                    "analytic_global_sum_of_squares": False,
                    "outward_rounded_interval_enclosure": False,
                    "compact_domain_zero_exclusion_theorem": False,
                    "uniform_explicit_q_greater_equal_8_bound": False,
                    "finite_diagnostics_only": True,
                },
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
