#!/usr/bin/env python3
"""Diagnose, without retuning, the off-grid neutral Card-A contour zero.

The script treats every coefficient removal as an ablation diagnostic only.
It does not turn an ablated configuration into a candidate card or a pass.
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path
from typing import Any, Callable

import numpy as np


EXPECTED_ENGINE_HASH = (
    "c72769098c2fb79df2f0f80863675145b3e726af036c640910cd5eef649b05ab"
)
EXPECTED_CARD_HASH = (
    "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
)
THETA = math.pi
Q_MIN = 0.03
Q_MAX = 8.0
ROOT_BRACKET = (7.956618, 7.956619)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_module(name: str, path: Path) -> Any:
    specification = importlib.util.spec_from_file_location(name, path)
    if specification is None or specification.loader is None:
        raise RuntimeError(f"could not import {path}")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def reduced_pfaffian(
    q_value: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
    theta: float = THETA,
) -> complex:
    matrix = neutral.nambu_parts(q_value, theta, configuration, parent)[
        "A_reduced"
    ]
    return neutral.pfaffian_pivoted(matrix)


def bisect_sign_change(
    lower: float,
    upper: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
    theta: float = THETA,
) -> float:
    lower_value = reduced_pfaffian(
        lower, configuration, neutral, parent, theta
    ).real
    upper_value = reduced_pfaffian(
        upper, configuration, neutral, parent, theta
    ).real
    if lower_value * upper_value >= 0.0:
        raise ValueError("interval does not bracket a real Pfaffian sign change")
    for _ in range(52):
        midpoint = 0.5 * (lower + upper)
        midpoint_value = reduced_pfaffian(
            midpoint, configuration, neutral, parent, theta
        ).real
        if math.copysign(1.0, midpoint_value) == math.copysign(
            1.0, lower_value
        ):
            lower = midpoint
            lower_value = midpoint_value
        else:
            upper = midpoint
            upper_value = midpoint_value
    return 0.5 * (lower + upper)


def roots_on_symmetry_boundary(
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
    samples: int = 257,
    theta: float = THETA,
) -> list[float]:
    q_grid = np.linspace(Q_MIN, Q_MAX, samples)
    values = [
        reduced_pfaffian(
            float(q), configuration, neutral, parent, theta
        ).real
        for q in q_grid
    ]
    roots: list[float] = []
    for left, right, f_left, f_right in zip(
        q_grid[:-1], q_grid[1:], values[:-1], values[1:]
    ):
        if f_left == 0.0:
            roots.append(float(left))
        elif f_left * f_right < 0.0:
            roots.append(
                bisect_sign_change(
                    float(left),
                    float(right),
                    configuration,
                    neutral,
                    parent,
                    theta,
                )
            )
    return roots


def ablations() -> dict[str, Callable[[dict[str, Any]], None]]:
    def zero_lambda(configuration: dict[str, Any]) -> None:
        configuration["lambda_ell"][:] = 0.0

    def zero_zhl(configuration: dict[str, Any]) -> None:
        configuration["Z_neutral6"][0:3, 3:6] = 0.0
        configuration["Z_neutral6"][3:6, 0:3] = 0.0

    def zero_mhh(configuration: dict[str, Any]) -> None:
        configuration["M_neutral6"][0:3, 0:3] = 0.0

    def zero_mhl(configuration: dict[str, Any]) -> None:
        configuration["M_neutral6"][0:3, 3:6] = 0.0
        configuration["M_neutral6"][3:6, 0:3] = 0.0

    def zero_mll(configuration: dict[str, Any]) -> None:
        configuration["M_neutral6"][3:6, 3:6] = 0.0

    def zero_m6(configuration: dict[str, Any]) -> None:
        configuration["M_neutral6"][:] = 0.0

    def zero_all_mass(configuration: dict[str, Any]) -> None:
        configuration["lambda_ell"][:] = 0.0
        configuration["M_neutral6"][:] = 0.0

    def zero_all_junction_kinetic(configuration: dict[str, Any]) -> None:
        configuration["Z_junction_high_ell"][:] = 0.0
        configuration["Z_junction_long_ell"][:] = 0.0
        configuration["Z_neutral6"][:] = 0.0

    return {
        "none_frozen_card": lambda configuration: None,
        "remove_lambda_ell": zero_lambda,
        "remove_Z_hl": zero_zhl,
        "remove_M_hh": zero_mhh,
        "remove_M_hl": zero_mhl,
        "remove_M_ll": zero_mll,
        "remove_full_M6": zero_m6,
        "remove_all_local_mass": zero_all_mass,
        "remove_all_junction_kinetic": zero_all_junction_kinetic,
    }


def coordinate_weights(null_vectors: np.ndarray) -> dict[str, Any]:
    diagonal = np.sum(np.abs(null_vectors) ** 2, axis=1)
    diagonal /= float(null_vectors.shape[1])

    source_groups = {
        "nu_hL": range(0, 3),
        "N_h_conjugate": range(3, 6),
        "L_lR_conjugate": range(6, 9),
        "N_lL": range(9, 12),
    }
    source_weights: dict[str, float] = {}
    family_slot_weights = {"slot_1": 0.0, "slot_2": 0.0, "slot_3": 0.0}
    nambu_weights = {"upper": 0.0, "lower": 0.0}
    spin_weights = {"spin_1": 0.0, "spin_2": 0.0}

    for group_name, flavour_indices in source_groups.items():
        indices = []
        for nambu in range(2):
            for spin in range(2):
                base = nambu * 24 + spin * 12
                indices.extend(base + index for index in flavour_indices)
        source_weights[group_name] = float(np.sum(diagonal[indices]))

    for coordinate, weight in enumerate(diagonal):
        within_nambu = coordinate % 24
        flavour = within_nambu % 12
        nambu_weights["upper" if coordinate < 24 else "lower"] += float(weight)
        spin_weights["spin_1" if within_nambu < 12 else "spin_2"] += float(weight)
        family_slot_weights[f"slot_{flavour % 3 + 1}"] += float(weight)

    return {
        "source_groups": source_weights,
        "family_slots": family_slot_weights,
        "nambu": nambu_weights,
        "spin": spin_weights,
        "normalization": float(np.sum(diagonal)),
    }


def local_contributions(
    q_root: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
    null_vectors: np.ndarray,
) -> dict[str, float]:
    zero_local = copy.deepcopy(configuration)
    zero_local["Z_junction_high_ell"][:] = 0.0
    zero_local["Z_junction_long_ell"][:] = 0.0
    zero_local["Z_neutral6"][:] = 0.0
    zero_local["lambda_ell"][:] = 0.0
    zero_local["M_neutral6"][:] = 0.0

    kinetic_only = copy.deepcopy(configuration)
    kinetic_only["lambda_ell"][:] = 0.0
    kinetic_only["M_neutral6"][:] = 0.0

    mass_only = copy.deepcopy(configuration)
    mass_only["Z_junction_high_ell"][:] = 0.0
    mass_only["Z_junction_long_ell"][:] = 0.0
    mass_only["Z_neutral6"][:] = 0.0

    full = neutral.nambu_parts(q_root, THETA, configuration, parent)["A_reduced"]
    bulk = neutral.nambu_parts(q_root, THETA, zero_local, parent)["A_reduced"]
    bulk_plus_kinetic = neutral.nambu_parts(
        q_root, THETA, kinetic_only, parent
    )["A_reduced"]
    bulk_plus_mass = neutral.nambu_parts(q_root, THETA, mass_only, parent)[
        "A_reduced"
    ]
    kinetic = bulk_plus_kinetic - bulk
    mass = bulk_plus_mass - bulk

    def action_norm(matrix: np.ndarray) -> float:
        return float(np.linalg.norm(matrix @ null_vectors, ord="fro"))

    return {
        "full_on_null_subspace": action_norm(full),
        "bulk_on_null_subspace": action_norm(bulk),
        "junction_kinetic_on_null_subspace": action_norm(kinetic),
        "junction_mass_on_null_subspace": action_norm(mass),
        "bulk_plus_kinetic_plus_mass_reconstruction_error": float(
            np.linalg.norm(full - bulk - kinetic - mass)
            / max(1.0, float(np.linalg.norm(full)))
        ),
    }


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    engine_path = audit_dir / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    hashes = {"engine": sha256(engine_path), "card": sha256(card_path)}
    if hashes["engine"] != EXPECTED_ENGINE_HASH:
        raise AssertionError("neutral engine changed before zero diagnosis")
    if hashes["card"] != EXPECTED_CARD_HASH:
        raise AssertionError("synthetic Card A changed before zero diagnosis")

    neutral = load_module("gate761a_neutral_zero_diagnosis", engine_path)
    parent = load_module("gate761a_parent_zero_diagnosis", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)

    q_root = bisect_sign_change(
        ROOT_BRACKET[0],
        ROOT_BRACKET[1],
        configuration,
        neutral,
        parent,
        THETA,
    )
    reduced = neutral.nambu_parts(q_root, THETA, configuration, parent)[
        "A_reduced"
    ]
    _, singular_values, vh = np.linalg.svd(reduced)
    null_vectors = vh.conj().T[:, -2:]

    kinetic_eigenvalues = {
        "Z_junction_high_ell": np.linalg.eigvalsh(
            configuration["Z_junction_high_ell"]
        ).tolist(),
        "Z_junction_long_ell": np.linalg.eigvalsh(
            configuration["Z_junction_long_ell"]
        ).tolist(),
        "Z_neutral6": np.linalg.eigvalsh(configuration["Z_neutral6"]).tolist(),
    }

    ablation_results: dict[str, Any] = {}
    for name, mutate in ablations().items():
        candidate = copy.deepcopy(configuration)
        mutate(candidate)
        roots = roots_on_symmetry_boundary(candidate, neutral, parent)
        at_original = neutral.nambu_parts(
            q_root, THETA, candidate, parent
        )["A_reduced"]
        values = np.linalg.svd(at_original, compute_uv=False)
        ablation_results[name] = {
            "roots_found_on_257_point_adaptive_sign_scan": roots,
            "minimum_relative_singular_margin_at_frozen_root": float(
                values[-1] / values[0]
            ),
        }

    payload = {
        "result": "FROZEN-CARD-OFF-GRID-EUCLIDEAN-ZERO-CONFIRMED",
        "scope": {
            "retuning_performed": False,
            "ablations_are_candidate_cards": False,
            "observed_data_used": False,
            "eta_phase_evaluated": False,
            "ghost_residue_determined": False,
            "Gate_761_reentry_licensed": False,
        },
        "frozen_hashes": hashes,
        "zero": {
            "q": q_root,
            "theta": THETA,
            "smallest_singular_values": singular_values[-8:].tolist(),
            "relative_margin": float(singular_values[-1] / singular_values[0]),
            "null_subspace_weights": coordinate_weights(null_vectors),
            "operator_balance": local_contributions(
                q_root,
                configuration,
                neutral,
                parent,
                null_vectors,
            ),
        },
        "junction_kinetic_eigenvalues": kinetic_eigenvalues,
        "frozen_card_theta_slices": {
            str(theta): roots_on_symmetry_boundary(
                configuration,
                neutral,
                parent,
                samples=257,
                theta=theta,
            )
            for theta in (0.0, 0.7, THETA)
        },
        "diagnostic_ablations": ablation_results,
        "interpretation": {
            "all_serialized_junction_kinetic_blocks_positive": bool(
                all(
                    min(values) > 0.0
                    for values in kinetic_eigenvalues.values()
                )
            ),
            "positive_local_kinetics_sufficient_for_full_coercivity": False,
            "positive_real_euclidean_q_zero_is_instability_signal": True,
            "tachyon_or_reflection_positivity_label_requires_minkowski_continuation": True,
            "validator_gap": (
                "structural positivity of local coefficient blocks does not "
                "certify the coupled bulk-plus-boundary Euclidean kernel"
            ),
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
