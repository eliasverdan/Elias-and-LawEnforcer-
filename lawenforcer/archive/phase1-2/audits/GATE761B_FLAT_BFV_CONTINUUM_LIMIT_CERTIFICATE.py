#!/usr/bin/env python3
"""Continuum-limit certificate for the free flat Gate-761B BFV lattice.

This certificate deliberately stays in the current K=0 synthetic Card.  It
checks exact finite-dimensional dualities and numerical consequences of the
analytic form-convergence theorem recorded in the companion audit.  It does
not test a non-Abelian background, a rank-changing residual BV pushforward,
or the t -> 0 Wilson-potential integral.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np


TOL = 2.0e-8
RANK_TOL = 2.0e-9


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def positive(values: np.ndarray) -> np.ndarray:
    return np.sort(np.asarray(values)[np.asarray(values) > RANK_TOL])


def dual_coexact_spectrum(op: dict[str, object]) -> np.ndarray:
    """Positive spectrum after moving the boundary mass to the scalar side."""
    dphys = np.asarray(op["dphys"])
    m0 = np.asarray(op["m0"])
    m1 = np.asarray(op["m1"])
    m1c = np.asarray(op["m1_c"])
    m0is = op["base"].inverse_sqrt(m0)
    dual = m0is @ dphys.T @ m1 @ np.linalg.solve(m1c, m1 @ dphys) @ m0is
    values = np.linalg.eigvalsh(0.5 * (dual + dual.T))
    values[np.abs(values) < RANK_TOL] = 0.0
    return np.maximum(values, 0.0)


def enriched_operators(base, card, package, transverse, ns: int, nl: int, theta: float):
    """Reassemble and expose matrices hidden by the earlier public helper."""
    data = base.representation_data(card, package, transverse)
    j, z, rotation = base.transported_junction(data, theta, transverse)
    kraw, mraw, incidence, m1, locations = base.raw_fem(ns, nl, data)
    e0 = base.ghost_parameter_map(ns, nl, data, j, locations)
    m0 = e0.T @ mraw @ e0
    dphys = incidence @ e0

    gram = j.T @ j
    pu = j @ np.linalg.solve(gram, j.T)
    pw = np.eye(40) - pu
    c = pw @ z @ pw
    trace1 = np.zeros((40, int(locations["total_links"])), dtype=float)
    trace1[:21, locations["short_first_link"]] = np.eye(21)
    trace1[21:, locations["long_first_link"]] = np.eye(19)
    m1c = m1 + trace1.T @ c @ trace1

    public = base.assembled_operators(card, package, transverse, ns, nl, theta)
    public.update(
        {
            "base": base,
            "data": data,
            "j": j,
            "z": z,
            "rotation": rotation,
            "kraw": kraw,
            "mraw": mraw,
            "incidence": incidence,
            "m1": m1,
            "m1_c": m1c,
            "m0": m0,
            "dphys": dphys,
            "locations": locations,
            "c_boundary": c,
        }
    )
    return public


def coexact_limit_parameter_map(
    base,
    ns: int,
    nl: int,
    data: dict[str, object],
    j: np.ndarray,
    c: np.ndarray,
    locations: dict[str, object],
) -> tuple[np.ndarray, np.ndarray, dict[str, int | float]]:
    """Conforming P1 realization of the boundary-layer limit.

    If G is the incident-edge density and C=R diag(c) R^T, the limiting
    interior trace is j eta + G^{-1} R y and its boundary energy is
    y^T diag(c)^{-1} y.  Kernel(C) remains a hard trace constraint.
    """
    values, vectors = np.linalg.eigh(0.5 * (c + c.T))
    threshold = 1.0e-10 * max(1.0, float(np.max(np.abs(values))))
    keep = values > threshold
    cvals = values[keep]
    crange = vectors[:, keep]
    density = np.concatenate(
        [np.asarray(data["density_s"], dtype=float), np.asarray(data["density_l"], dtype=float)]
    )
    released = crange / density[:, None]

    blocks: list[tuple[str, int]] = [
        ("junction_eta", 12),
        ("junction_released", len(cvals)),
    ]
    blocks += [(f"short_internal_{i}", 21) for i in range(1, ns)]
    blocks += [("short_far", 21)]
    blocks += [(f"long_internal_{i}", 19) for i in range(1, nl)]
    blocks += [("long_far", 15)]
    starts: dict[str, slice] = {}
    cursor = 0
    for name, size in blocks:
        starts[name] = slice(cursor, cursor + size)
        cursor += size

    embed = np.zeros((int(locations["total_nodes"]), cursor), dtype=float)
    penalty = np.zeros((cursor, cursor), dtype=float)
    eta = np.arange(starts["junction_eta"].start, starts["junction_eta"].stop)
    rel = np.arange(starts["junction_released"].start, starts["junction_released"].stop)
    short0 = locations["short_node"](0)
    long0 = locations["long_node"](0)
    embed[np.ix_(short0, eta)] = j[:21]
    embed[np.ix_(long0, eta)] = j[21:]
    embed[np.ix_(short0, rel)] = released[:21]
    embed[np.ix_(long0, rel)] = released[21:]
    penalty[np.ix_(rel, rel)] = np.diag(1.0 / cvals)

    for i in range(1, ns):
        rr = locations["short_node"](i)
        cc = np.arange(starts[f"short_internal_{i}"].start, starts[f"short_internal_{i}"].stop)
        embed[np.ix_(rr, cc)] = np.eye(21)
    rr = locations["short_node"](ns)
    cc = np.arange(starts["short_far"].start, starts["short_far"].stop)
    embed[np.ix_(rr, cc)] = np.eye(21)
    for i in range(1, nl):
        rr = locations["long_node"](i)
        cc = np.arange(starts[f"long_internal_{i}"].start, starts[f"long_internal_{i}"].stop)
        embed[np.ix_(rr, cc)] = np.eye(19)
    rr = locations["long_node"](nl)
    cc = np.arange(starts["long_far"].start, starts["long_far"].stop)
    embed[np.ix_(rr, cc)] = np.asarray(data["j_long_far"])
    return embed, penalty, {
        "C_rank": int(len(cvals)),
        "released_trace_rank": int(np.linalg.matrix_rank(released, tol=RANK_TOL)),
        "minimum_positive_C_eigenvalue": float(np.min(cvals)),
    }


def limit_coexact_spectrum(base, op: dict[str, object]) -> tuple[np.ndarray, dict[str, int | float]]:
    embed, penalty, meta = coexact_limit_parameter_map(
        base,
        int(op["ns"]),
        int(op["nl"]),
        op["data"],
        np.asarray(op["j"]),
        np.asarray(op["c_boundary"]),
        op["locations"],
    )
    stiffness = embed.T @ np.asarray(op["kraw"]) @ embed + penalty
    mass = embed.T @ np.asarray(op["mraw"]) @ embed
    values, finite_meta = base.finite_generalized_spectrum(stiffness, mass)
    meta.update({f"limit_{key}": value for key, value in finite_meta.items()})
    return values, meta


def heat(values: np.ndarray, t: float, q: float = 0.0) -> float:
    return float(math.exp(-t * q * q) * np.sum(np.exp(-t * np.asarray(values))))


def positive_heat(values: np.ndarray, t: float, q: float = 0.0) -> float:
    return heat(positive(values), t, q)


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    base_path = audit_dir / "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py"
    assembly_path = audit_dir / "GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py"
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package_path = audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    base = load_module(base_path, "gate761b_flat_bfv_base")
    transverse = load_module(assembly_path, "gate761b_flat_bfv_transverse")
    card = json.loads(card_path.read_text(encoding="utf-8"))
    package = json.loads(package_path.read_text(encoding="utf-8"))

    meshes = (2, 4, 8, 16)
    angles = (0.0, 0.71, 1.37, math.pi)
    rows: list[dict[str, object]] = []
    max_duality_error = 0.0
    max_q_factor_error = 0.0
    max_periodicity_error = 0.0
    convergence: dict[str, object] = {}

    stored: dict[tuple[float, int], dict[str, object]] = {}
    for theta in angles:
        for n in meshes:
            op = enriched_operators(base, card, package, transverse, n, n, theta)
            op["ns"] = n
            op["nl"] = n
            dual = dual_coexact_spectrum(op)
            coexact = np.asarray(op["spec1_c"])
            pdual = positive(dual)
            pcoexact = positive(coexact)
            if len(pdual) != len(pcoexact):
                raise AssertionError("positive coexact/dual dimensions disagree")
            duality_error = float(np.max(np.abs(pdual - pcoexact))) if len(pdual) else 0.0
            max_duality_error = max(max_duality_error, duality_error)

            limit_values, limit_meta = limit_coexact_spectrum(base, op)
            coexact_zero_modes = int(np.count_nonzero(coexact <= RANK_TOL))
            limit_zero_modes = int(np.count_nonzero(limit_values <= RANK_TOL))
            enhanced = abs(math.sin(theta)) < 1.0e-12
            expected_h1 = 4 if enhanced else 1
            expected_h0 = 12 if enhanced else 9
            if (coexact_zero_modes, limit_zero_modes) != (expected_h1, expected_h0):
                raise AssertionError(
                    f"wrong residual pair {(coexact_zero_modes, limit_zero_modes)} at theta={theta}"
                )
            periodic = enriched_operators(base, card, package, transverse, n, n, theta + 2.0 * math.pi)
            for t in (0.05, 0.2, 1.0):
                for q in (0.0, 0.7, 3.0, 12.0):
                    direct = base.heat_trace(coexact, t, q)
                    factorized = math.exp(-t * q * q) * base.heat_trace(coexact, t, 0.0)
                    max_q_factor_error = max(max_q_factor_error, abs(direct - factorized))
                max_periodicity_error = max(
                    max_periodicity_error,
                    abs(
                        base.heat_trace(coexact, t, 0.7)
                        - base.heat_trace(np.asarray(periodic["spec1_c"]), t, 0.7)
                    ),
                )
            stored[(theta, n)] = {
                "transverse": np.asarray(op["spect"]),
                "coexact": coexact,
                "limit": limit_values,
            }
            rows.append(
                {
                    "theta": theta,
                    "segments_per_edge": n,
                    "coexact_dual_spectral_error": duality_error,
                    "coexact_h1_zero_modes": coexact_zero_modes,
                    "limit_dual_h0_zero_modes": limit_zero_modes,
                    "coexact_heat_t_0p2": heat(coexact, 0.2),
                    "coexact_positive_heat_t_0p2": positive_heat(coexact, 0.2),
                    "limit_form_heat_t_0p2": heat(limit_values, 0.2),
                    "limit_form_positive_heat_t_0p2": positive_heat(limit_values, 0.2),
                    "coexact_vs_limit_positive_heat_difference_t_0p2": abs(
                        positive_heat(coexact, 0.2) - positive_heat(limit_values, 0.2)
                    ),
                    "transverse_heat_t_0p2": heat(np.asarray(op["spect"]), 0.2),
                    "limit_meta": limit_meta,
                }
            )

    for theta in angles:
        fine = stored[(theta, meshes[-1])]
        theta_rows = []
        for n in meshes[:-1]:
            row = {"segments_per_edge": n}
            for sector in ("transverse", "coexact", "limit"):
                coarse_values = np.asarray(stored[(theta, n)][sector])
                fine_values = np.asarray(fine[sector])
                row[f"{sector}_heat_error_t_0p2"] = abs(
                    heat(coarse_values, 0.2) - heat(fine_values, 0.2)
                )
                pc = positive(coarse_values)
                pf = positive(fine_values)
                count = min(12, len(pc), len(pf))
                row[f"{sector}_first12_spectral_error"] = float(
                    np.max(np.abs(pc[:count] - pf[:count]))
                )
            row["coexact_vs_limit_positive_heat_difference_t_0p2"] = abs(
                positive_heat(np.asarray(stored[(theta, n)]["coexact"]), 0.2)
                - positive_heat(np.asarray(stored[(theta, n)]["limit"]), 0.2)
            )
            theta_rows.append(row)
        convergence[str(theta)] = theta_rows

    max_transverse_ritz_violation = 0.0
    max_limit_ritz_violation = 0.0
    finest_coexact_limit_heat_difference = 0.0
    for theta in angles:
        for coarse_n, fine_n in zip(meshes[:-1], meshes[1:]):
            for sector, accumulator in (
                ("transverse", "transverse"),
                ("limit", "limit"),
            ):
                coarse = positive(np.asarray(stored[(theta, coarse_n)][sector]))
                fine = positive(np.asarray(stored[(theta, fine_n)][sector]))
                count = min(24, len(coarse), len(fine))
                violation = float(np.max(fine[:count] - coarse[:count]))
                if accumulator == "transverse":
                    max_transverse_ritz_violation = max(max_transverse_ritz_violation, violation)
                else:
                    max_limit_ritz_violation = max(max_limit_ritz_violation, violation)
        finest_coexact_limit_heat_difference = max(
            finest_coexact_limit_heat_difference,
            abs(
                positive_heat(np.asarray(stored[(theta, meshes[-1])]["coexact"]), 0.2)
                - positive_heat(np.asarray(stored[(theta, meshes[-1])]["limit"]), 0.2)
            ),
        )

    assert max_duality_error < TOL
    assert max_q_factor_error < TOL
    assert max_periodicity_error < 2.0e-7
    assert max_transverse_ritz_violation < 2.0e-7
    assert max_limit_ritz_violation < 2.0e-7
    assert finest_coexact_limit_heat_difference < 3.0e-2

    result = {
        "certificate": "GATE761B_FLAT_BFV_CONTINUUM_LIMIT",
        "status": "PASS EXACT DUALITY AND FIXED-COMPACTUM CONVERGENCE REGRESSION; ANALYTIC THEOREM IN COMPANION AUDIT",
        "scope": {
            "card": "current synthetic Card",
            "boundary_kinetic_K": 0,
            "background": "free and flat",
            "rank_strata": "two sampled regular and two sampled enhancement angles",
            "new_physical_coefficients": 0,
        },
        "checks": {
            "maximum_exact_coexact_dual_spectral_error": max_duality_error,
            "maximum_exact_q_shift_factorization_error": max_q_factor_error,
            "maximum_2pi_coexact_heat_periodicity_error": max_periodicity_error,
            "maximum_transverse_nested_Ritz_monotonicity_violation": max_transverse_ritz_violation,
            "maximum_limit_form_nested_Ritz_monotonicity_violation": max_limit_ritz_violation,
            "maximum_finest_mesh_coexact_vs_limit_positive_heat_difference_t_0p2": finest_coexact_limit_heat_difference,
            "mesh_rows": rows,
            "convergence_against_finest_mesh": convergence,
        },
        "proved_in_companion_audit": [
            "transverse conforming-form norm-resolvent convergence",
            "coexact boundary-layer Mosco and reduced norm-resolvent convergence",
            "eigenvalue convergence with multiplicity",
            "heat-trace convergence uniformly for t in compact subsets of (0,infinity)",
            "uniform q >= 0 control from the exact exp(-t q^2) factor",
        ],
        "hard_limits": {
            "uniform_as_t_tends_to_zero": "NOT CLAIMED",
            "integrated_four_momentum_Wilson_potential": "NOT LICENSED",
            "nonabelian_background": "NOT CLAIMED",
            "rank_changing_residual_BV": "NOT CLAIMED",
            "absolute_determinant_normalization": "NOT CLAIMED",
        },
        "dependency_sha256": {
            base_path.name: sha256(base_path),
            assembly_path.name: sha256(assembly_path),
            card_path.name: sha256(card_path),
            package_path.name: sha256(package_path),
        },
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
