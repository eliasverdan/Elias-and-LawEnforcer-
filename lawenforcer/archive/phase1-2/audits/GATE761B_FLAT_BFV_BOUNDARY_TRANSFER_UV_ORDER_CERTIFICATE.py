#!/usr/bin/env python3
"""Boundary-transfer and ultraviolet-order certificate for Gate 761B.

The scope is the current free, flat, K=0 synthetic Card.  The certificate
does four things without changing any Card coefficient:

1. checks the exact finite Schur/Forman endpoint determinant identity for
   the ghost scalar pencil, including the generalized-eigenvalue mass
   normalization;
2. builds the analytic flat-interval continuum endpoint determinant for the
   transverse, reduced-coexact-dual and ghost sectors;
3. checks pointwise lattice-to-continuum relative-determinant convergence
   for the displayed generic-stratum pair;
4. evaluates the first spectral moments which control the large-q expansion
   of the *finite-mesh* four-dimensional determinant; and
5. checks the local-conjugacy cancellation, positivity and metric
   commutation used by the continuum large-q proof.

The companion audit contains the proofs and the stopping line.  Numerical
checks here are regression witnesses, not substitutes for those proofs.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np


TOL = 2.0e-7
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


def logdet_positive(matrix: np.ndarray) -> float:
    matrix = 0.5 * (matrix + matrix.T)
    sign, value = np.linalg.slogdet(matrix)
    if sign <= 0:
        lowest = float(np.min(np.linalg.eigvalsh(matrix)))
        raise AssertionError(f"expected positive determinant, lambda_min={lowest}")
    return float(value)


def schur(matrix: np.ndarray, boundary: np.ndarray) -> tuple[np.ndarray, float]:
    all_indices = np.arange(matrix.shape[0])
    mask = np.ones(matrix.shape[0], dtype=bool)
    mask[boundary] = False
    interior = all_indices[mask]
    bb = matrix[np.ix_(boundary, boundary)]
    if not len(interior):
        return bb, 0.0
    bi = matrix[np.ix_(boundary, interior)]
    ii = matrix[np.ix_(interior, interior)]
    return bb - bi @ np.linalg.solve(ii, bi.T), logdet_positive(ii)


def ghost_boundary_indices(ns: int, nl: int) -> np.ndarray:
    junction = np.arange(0, 12)
    short_far_start = 12 + (ns - 1) * 21
    short_far = np.arange(short_far_start, short_far_start + 21)
    long_far_start = short_far_start + 21 + (nl - 1) * 19
    long_far = np.arange(long_far_start, long_far_start + 15)
    return np.concatenate((junction, short_far, long_far))


def ghost_pencil(base, data, theta: float, transverse, ns: int, nl: int):
    j, _, _ = base.transported_junction(data, theta, transverse)
    kraw, mraw, _, _, locations = base.raw_fem(ns, nl, data)
    embed = base.ghost_parameter_map(ns, nl, data, j, locations)
    return embed.T @ kraw @ embed, embed.T @ mraw @ embed


def scalar_p1_dtn_by_schur(
    elements: int, length: float, density: float, q: float
) -> np.ndarray:
    h = length / elements
    local = density * (
        np.asarray([[1.0, -1.0], [-1.0, 1.0]]) / h
        + q * q * h * np.asarray([[2.0, 1.0], [1.0, 2.0]]) / 6.0
    )
    pencil = np.zeros((elements + 1, elements + 1), dtype=float)
    for cell in range(elements):
        indices = np.asarray([cell, cell + 1])
        pencil[np.ix_(indices, indices)] += local
    boundary = np.asarray([0, elements])
    return schur(pencil, boundary)[0]


def scalar_p1_dtn_by_transfer(
    elements: int, length: float, density: float, q: float
) -> np.ndarray:
    """Exact element-recurrence transfer for the consistent P1 pencil."""
    h = length / elements
    x = q * h
    a = density * (1.0 + x * x / 3.0) / h
    b = density * (-1.0 + x * x / 6.0) / h
    if elements == 1:
        return np.asarray([[a, b], [b, a]], dtype=float)
    # Interior equation: b*u_(i-1)+2*a*u_i+b*u_(i+1)=0.
    transfer = np.asarray([[-2.0 * a / b, -1.0], [1.0, 0.0]])
    power = np.linalg.matrix_power(transfer, elements - 1)
    if abs(power[0, 0]) < 1.0e-14:
        raise AssertionError("singular discrete transfer chart")

    # Columns are the solutions with endpoint data (u_0,u_N)=(1,0),(0,1).
    solutions = []
    for u0, un in ((1.0, 0.0), (0.0, 1.0)):
        u1 = (un - power[0, 1] * u0) / power[0, 0]
        unm1 = power[1, 0] * u1 + power[1, 1] * u0
        e0 = a * u0 + b * u1
        en = a * un + b * unm1
        solutions.append((e0, en))
    return np.asarray(solutions, dtype=float).T


def generalized_log_ratio(values_theta: np.ndarray, values_phi: np.ndarray, q: float) -> float:
    q2 = q * q
    return float(
        np.sum(np.log(np.asarray(values_theta) + q2))
        - np.sum(np.log(np.asarray(values_phi) + q2))
    )


def stable_large_q_log_ratio(
    values_theta: np.ndarray, values_phi: np.ndarray, q: float
) -> float:
    q2 = q * q
    return float(
        np.sum(np.log1p(np.asarray(values_theta) / q2))
        - np.sum(np.log1p(np.asarray(values_phi) / q2))
    )


def edge_dtn(length: float, density: np.ndarray, q: float) -> np.ndarray:
    """Outward-conormal DtN matrix for -f''+q^2 f=0 on one flat edge."""
    x = q * length
    if x <= 0.0:
        raise ValueError("the determinant certificate uses q>0")
    em2x = math.exp(-2.0 * x)
    coth = 1.0 + 2.0 * em2x / (1.0 - em2x)
    csch = 2.0 * math.exp(-x) / (1.0 - em2x)
    g = np.diag(np.asarray(density, dtype=float))
    return q * np.block([[coth * g, -csch * g], [-csch * g, coth * g]])


def full_endpoint_dtn(data: dict[str, object], q: float) -> np.ndarray:
    # Endpoint order: short J, short far, long J, long far.
    return np.block(
        [
            [
                edge_dtn(float(data["ell_s"]), np.asarray(data["density_s"]), q),
                np.zeros((42, 38)),
            ],
            [
                np.zeros((38, 42)),
                edge_dtn(float(data["ell_l"]), np.asarray(data["density_l"]), q),
            ],
        ]
    )


def endpoint_parameter_form(
    base,
    data: dict[str, object],
    theta: float,
    transverse,
    sector: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Return endpoint embedding and fixed boundary penalty for one sector."""
    j, z, _ = base.transported_junction(data, theta, transverse)
    jlf = np.asarray(data["j_long_far"], dtype=float)

    if sector == "ghost":
        sizes = (12, 21, 15)
        eta, short_far, long_far = 0, 12, 33
        embed = np.zeros((80, sum(sizes)), dtype=float)
        embed[0:21, eta : eta + 12] = j[:21]
        embed[42:61, eta : eta + 12] = j[21:]
        embed[21:42, short_far : short_far + 21] = np.eye(21)
        embed[61:80, long_far : long_far + 15] = jlf
        return embed, np.zeros((sum(sizes), sum(sizes)), dtype=float)

    if sector == "transverse":
        values, vectors = np.linalg.eigh(0.5 * (z + z.T))
        keep = values > 1.0e-10 * max(1.0, float(np.max(np.abs(values))))
        zvals = values[keep]
        zrange = vectors[:, keep]
        sizes = (12, len(zvals), 21, 15)
        eta = 0
        released = 12
        short_far = released + len(zvals)
        long_far = short_far + 21
        embed = np.zeros((80, sum(sizes)), dtype=float)
        embed[0:21, eta : eta + 12] = j[:21]
        embed[42:61, eta : eta + 12] = j[21:]
        embed[0:21, released:short_far] = -zrange[:21]
        embed[42:61, released:short_far] = -zrange[21:]
        embed[21:42, short_far : short_far + 21] = np.eye(21)
        embed[61:80, long_far : long_far + 15] = jlf
        penalty = np.zeros((sum(sizes), sum(sizes)), dtype=float)
        penalty[released:short_far, released:short_far] = np.diag(1.0 / zvals)
        return embed, penalty

    if sector == "coexact":
        gram = j.T @ j
        pu = j @ np.linalg.solve(gram, j.T)
        pw = np.eye(40) - pu
        c = pw @ z @ pw
        values, vectors = np.linalg.eigh(0.5 * (c + c.T))
        keep = values > 1.0e-10 * max(1.0, float(np.max(np.abs(values))))
        cvals = values[keep]
        crange = vectors[:, keep]
        density = np.concatenate(
            (np.asarray(data["density_s"]), np.asarray(data["density_l"]))
        )
        released_vectors = crange / density[:, None]
        sizes = (12, len(cvals), 21, 15)
        eta = 0
        released = 12
        short_far = released + len(cvals)
        long_far = short_far + 21
        embed = np.zeros((80, sum(sizes)), dtype=float)
        embed[0:21, eta : eta + 12] = j[:21]
        embed[42:61, eta : eta + 12] = j[21:]
        embed[0:21, released:short_far] = released_vectors[:21]
        embed[42:61, released:short_far] = released_vectors[21:]
        embed[21:42, short_far : short_far + 21] = np.eye(21)
        embed[61:80, long_far : long_far + 15] = jlf
        penalty = np.zeros((sum(sizes), sum(sizes)), dtype=float)
        penalty[released:short_far, released:short_far] = np.diag(1.0 / cvals)
        return embed, penalty

    raise ValueError(sector)


def continuum_log_ratio(
    base,
    data: dict[str, object],
    theta: float,
    phi: float,
    transverse,
    sector: str,
    q: float,
) -> float:
    dtn = full_endpoint_dtn(data, q)
    et, pt = endpoint_parameter_form(base, data, theta, transverse, sector)
    ep, pp = endpoint_parameter_form(base, data, phi, transverse, sector)
    bt = et.T @ dtn @ et + pt
    bp = ep.T @ dtn @ ep + pp
    return logdet_positive(bt) - logdet_positive(bp)


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    base_path = audit_dir / "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py"
    limit_path = audit_dir / "GATE761B_FLAT_BFV_CONTINUUM_LIMIT_CERTIFICATE.py"
    assembly_path = audit_dir / "GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py"
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package_path = audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    base = load_module(base_path, "gate761b_uv_base")
    limit = load_module(limit_path, "gate761b_uv_limit")
    transverse = load_module(assembly_path, "gate761b_uv_transverse")
    card = json.loads(card_path.read_text(encoding="utf-8"))
    package = json.loads(package_path.read_text(encoding="utf-8"))
    data = base.representation_data(card, package, transverse)

    # Both angles lie in the same generic residual stratum.
    phi = 0.71
    theta = 1.37
    sectors = ("spect", "spec1_c", "spec0")
    weights = {"spect": 1.5, "spec1_c": 0.5, "spec0": -0.5}
    continuum_names = {"spect": "transverse", "spec1_c": "coexact", "spec0": "ghost"}

    # Structural premises of the continuum exponential-tail proof.  With
    # the interval off-diagonal transfers removed, the endpoint metric is
    # local.  Coherent Wilson transport must leave its determinant unchanged,
    # and the local blocks must stay positive so their inverses cannot acquire
    # an exponential growth that would cancel the propagation suppression.
    incident_metric = np.diag(
        np.concatenate((np.asarray(data["density_s"]), np.asarray(data["density_l"])))
    )
    maximum_long_metric_commutator = 0.0
    for angle in (phi, theta):
        _, _, rotation = base.transported_junction(data, angle, transverse)
        maximum_long_metric_commutator = max(
            maximum_long_metric_commutator,
            float(
                np.linalg.norm(
                    rotation.T @ incident_metric @ rotation - incident_metric,
                    ord=2,
                )
            ),
        )

    local_endpoint_rows = []
    maximum_local_decoupled_logdet_difference = 0.0
    minimum_local_decoupled_eigenvalue_q_ge_1 = math.inf
    for sector in ("ghost", "transverse", "coexact"):
        et, pt = endpoint_parameter_form(base, data, theta, transverse, sector)
        ep, pp = endpoint_parameter_form(base, data, phi, transverse, sector)
        if et.shape != ep.shape:
            raise AssertionError("endpoint rank changed inside the displayed stratum")
        for q in (1.0, 3.0, 10.0):
            short_local = q / math.tanh(q * float(data["ell_s"]))
            long_local = q / math.tanh(q * float(data["ell_l"]))
            decoupled_metric = np.diag(
                np.concatenate(
                    (
                        short_local * np.asarray(data["density_s"]),
                        short_local * np.asarray(data["density_s"]),
                        long_local * np.asarray(data["density_l"]),
                        long_local * np.asarray(data["density_l"]),
                    )
                )
            )
            bt = et.T @ decoupled_metric @ et + pt
            bp = ep.T @ decoupled_metric @ ep + pp
            lowest = min(
                float(np.min(np.linalg.eigvalsh(0.5 * (bt + bt.T)))),
                float(np.min(np.linalg.eigvalsh(0.5 * (bp + bp.T)))),
            )
            difference = abs(logdet_positive(bt) - logdet_positive(bp))
            minimum_local_decoupled_eigenvalue_q_ge_1 = min(
                minimum_local_decoupled_eigenvalue_q_ge_1, lowest
            )
            maximum_local_decoupled_logdet_difference = max(
                maximum_local_decoupled_logdet_difference, difference
            )
            local_endpoint_rows.append(
                {
                    "sector": sector,
                    "q": q,
                    "endpoint_parameter_dimension": int(et.shape[1]),
                    "minimum_local_endpoint_eigenvalue": lowest,
                    "local_logdet_difference": difference,
                }
            )

    # Exact algebraic Schur/Forman identity for the finite ghost pencil.
    schur_rows = []
    max_schur_error = 0.0
    max_interior_pivot_error = 0.0
    max_element_transfer_error = 0.0
    element_transfer_rows = []
    for elements in (1, 2, 4, 8, 16):
        for q in (0.37, 1.0, 3.0):
            direct = scalar_p1_dtn_by_schur(elements, 1.0, 1.7, q)
            transferred = scalar_p1_dtn_by_transfer(elements, 1.0, 1.7, q)
            error = float(np.max(np.abs(direct - transferred)))
            max_element_transfer_error = max(max_element_transfer_error, error)
            element_transfer_rows.append(
                {
                    "elements": elements,
                    "q": q,
                    "maximum_DtN_entry_error": error,
                }
            )
    for n in (1, 2, 4, 8):
        kt, mt = ghost_pencil(base, data, theta, transverse, n, n)
        kp, mp = ghost_pencil(base, data, phi, transverse, n, n)
        boundary = ghost_boundary_indices(n, n)
        for q in (0.37, 1.0, 3.0):
            st, iit = schur(kt + q * q * mt, boundary)
            sp, iip = schur(kp + q * q * mp, boundary)
            smt, imt = schur(mt, boundary)
            smp, imp = schur(mp, boundary)
            boundary_ratio = (
                logdet_positive(st)
                - logdet_positive(sp)
                - logdet_positive(smt)
                + logdet_positive(smp)
            )
            full_ratio = (
                logdet_positive(kt + q * q * mt)
                - logdet_positive(kp + q * q * mp)
                - logdet_positive(mt)
                + logdet_positive(mp)
            )
            error = abs(boundary_ratio - full_ratio)
            pivot_error = max(abs(iit - iip), abs(imt - imp))
            max_schur_error = max(max_schur_error, error)
            max_interior_pivot_error = max(max_interior_pivot_error, pivot_error)
            schur_rows.append(
                {
                    "segments_per_edge": n,
                    "q": q,
                    "full_generalized_log_ratio": full_ratio,
                    "boundary_transfer_log_ratio": boundary_ratio,
                    "identity_error": error,
                    "theta_independent_interior_pivot_error": pivot_error,
                }
            )

    # Relative determinant convergence at fixed q.  Coexact is compared via
    # its exact positive-spectrum scalar dual and the continuum boundary form.
    # Stop at n=8 for the raw power-sum diagnostic: at still finer meshes the
    # Wilson-dependent first moment is exponentially small compared with the
    # O(h^-2) absolute traces and a binary64 subtraction loses significance.
    meshes = (1, 2, 4, 8)
    moment_rows = []
    convergence_rows = []
    maximum_dual_error = 0.0
    stored: dict[tuple[float, int], dict[str, object]] = {}
    for angle in (phi, theta):
        for n in meshes:
            op = limit.enriched_operators(base, card, package, transverse, n, n, angle)
            op["ns"] = n
            op["nl"] = n
            dual = limit.dual_coexact_spectrum(op)
            pdual = np.sort(dual[dual > RANK_TOL])
            pcoexact = np.sort(np.asarray(op["spec1_c"])[np.asarray(op["spec1_c"]) > RANK_TOL])
            maximum_dual_error = max(
                maximum_dual_error,
                float(np.max(np.abs(pdual - pcoexact))) if len(pdual) else 0.0,
            )
            stored[(angle, n)] = op

    for n in meshes:
        op_phi = stored[(phi, n)]
        op_theta = stored[(theta, n)]
        sector_moments: dict[str, list[float]] = {}
        combined_moments = []
        for key in sectors:
            vt = np.asarray(op_theta[key])
            vp = np.asarray(op_phi[key])
            sector_moments[key] = [
                float(np.sum(vt**order) - np.sum(vp**order)) for order in (1, 2, 3)
            ]
        for order_index in range(3):
            combined_moments.append(
                float(sum(weights[key] * sector_moments[key][order_index] for key in sectors))
            )
        moment_rows.append(
            {
                "segments_per_edge": n,
                "sector_power_sum_differences_orders_1_2_3": sector_moments,
                "full_BFV_weighted_power_sum_differences_orders_1_2_3": combined_moments,
            }
        )

        for q in (0.37, 1.0, 3.0):
            finite = {}
            continuum = {}
            for key in sectors:
                finite[key] = generalized_log_ratio(
                    np.asarray(op_theta[key]), np.asarray(op_phi[key]), q
                )
                continuum[key] = continuum_log_ratio(
                    base,
                    data,
                    theta,
                    phi,
                    transverse,
                    continuum_names[key],
                    q,
                )
            convergence_rows.append(
                {
                    "segments_per_edge": n,
                    "q": q,
                    "finite_sector_log_ratios": finite,
                    "continuum_boundary_log_ratios": continuum,
                    "sector_absolute_errors": {
                        key: abs(finite[key] - continuum[key]) for key in sectors
                    },
                    "finite_full_BFV_log_ratio": float(
                        sum(weights[key] * finite[key] for key in sectors)
                    ),
                    "continuum_full_BFV_log_ratio": float(
                        sum(weights[key] * continuum[key] for key in sectors)
                    ),
                }
            )

    # The large-q coefficient at finite mesh is exactly the weighted first
    # power-sum difference.  Check the asymptotic numerically in a stable form.
    asymptotic_rows = []
    max_scaled_asymptotic_error = 0.0
    for n in meshes:
        op_phi = stored[(phi, n)]
        op_theta = stored[(theta, n)]
        a1 = moment_rows[meshes.index(n)][
            "full_BFV_weighted_power_sum_differences_orders_1_2_3"
        ][0]
        q = 1.0e6
        log_ratio = sum(
            weights[key]
            * stable_large_q_log_ratio(
                np.asarray(op_theta[key]), np.asarray(op_phi[key]), q
            )
            for key in sectors
        )
        scaled = q * q * log_ratio
        error = abs(scaled - a1)
        max_scaled_asymptotic_error = max(max_scaled_asymptotic_error, error)
        asymptotic_rows.append(
            {
                "segments_per_edge": n,
                "weighted_first_moment_a1": a1,
                "q": q,
                "q_squared_times_log_ratio": scaled,
                "absolute_asymptotic_error": error,
                "four_momentum_tail": "q^3 log R_h(q) ~ a1*q; nonintegrable because a1 != 0",
            }
        )

    # Continuum endpoint transfer: Wilson dependence is nonlocal and is
    # exponentially small.  Values below are a robust regression witness for
    # the analytic e^{-2 q L_long} bound proved in the audit.
    continuum_tail_rows = []
    for q in (2.0, 3.0, 4.0, 5.0, 6.0):
        values = {
            key: continuum_log_ratio(
                base,
                data,
                theta,
                phi,
                transverse,
                continuum_names[key],
                q,
            )
            for key in sectors
        }
        total = float(sum(weights[key] * values[key] for key in sectors))
        continuum_tail_rows.append(
            {
                "q": q,
                "sector_log_ratios": values,
                "full_BFV_log_ratio": total,
                "abs_ratio_times_exp_2qLlong": abs(total)
                * math.exp(2.0 * q * float(data["ell_l"])),
            }
        )

    finest_errors = [
        row["sector_absolute_errors"]
        for row in convergence_rows
        if row["segments_per_edge"] == meshes[-1]
    ]
    max_finest_error = max(max(errors.values()) for errors in finest_errors)
    a1_values = [
        row["full_BFV_weighted_power_sum_differences_orders_1_2_3"][0]
        for row in moment_rows
    ]

    assert max_schur_error < 3.0e-8
    assert max_interior_pivot_error < 3.0e-8
    assert max_element_transfer_error < 3.0e-8
    assert maximum_dual_error < TOL
    assert max_finest_error < 3.0e-2
    assert min(abs(value) for value in a1_values) > 1.0e-8
    assert max_scaled_asymptotic_error < 2.0e-2
    assert maximum_long_metric_commutator < 2.0e-12
    assert minimum_local_decoupled_eigenvalue_q_ge_1 > 1.0e-8
    assert maximum_local_decoupled_logdet_difference < 2.0e-10

    result = {
        "certificate": "GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_UV_ORDER",
        "status": "PASS POINTWISE BOUNDARY-TRANSFER LIMIT; CERTIFIED-MESH 4D UV ORDER OBSTRUCTION",
        "scope": {
            "card": "current synthetic Card",
            "background": "free and flat",
            "boundary_kinetic_K": 0,
            "comparison_angles": [phi, theta],
            "residual_stratum": "generic for both angles",
            "certified_meshes": list(meshes),
            "new_physical_coefficients": 0,
            "observed_data_used": [],
        },
        "theorem_checks": {
            "maximum_finite_ghost_Schur_Forman_identity_error": max_schur_error,
            "maximum_theta_dependent_interior_pivot_error": max_interior_pivot_error,
            "maximum_explicit_element_transfer_DtN_error": max_element_transfer_error,
            "maximum_exact_coexact_scalar_dual_positive_spectrum_error": maximum_dual_error,
            "maximum_finest_mesh_pointwise_continuum_error": max_finest_error,
            "minimum_absolute_certified_mesh_full_BFV_first_moment": min(
                abs(value) for value in a1_values
            ),
            "maximum_q2_logR_minus_first_moment_error_at_q_1e6": max_scaled_asymptotic_error,
            "maximum_Wilson_rotation_metric_commutator": maximum_long_metric_commutator,
            "minimum_local_decoupled_endpoint_eigenvalue_q_ge_1": minimum_local_decoupled_eigenvalue_q_ge_1,
            "maximum_local_decoupled_logdet_difference": maximum_local_decoupled_logdet_difference,
        },
        "finite_boundary_identity_rows": schur_rows,
        "explicit_element_transfer_rows": element_transfer_rows,
        "pointwise_continuum_rows": convergence_rows,
        "finite_mesh_uv_moment_rows": moment_rows,
        "finite_mesh_large_q_rows": asymptotic_rows,
        "continuum_large_q_rows": continuum_tail_rows,
        "local_endpoint_rows": local_endpoint_rows,
        "verdict": {
            "fixed_q_lattice_relative_determinant_limit": "PASS for the displayed generic-stratum pair; the transfer proof applies pairwise while endpoint ranks and residual treatment remain fixed",
            "continuum_large_q_integrability": "PASS for the displayed pair by explicit flat transfer, positive endpoint blocks and local-conjugacy cancellation",
            "integrate_finite_mesh_then_remove_mesh": "FAILS on every certified mesh N=1,2,4,8 without a separate 4D subtraction/regulator; an all-N theorem is not claimed",
            "reason": "on each certified mesh the full BFV log ratio has a nonzero a1/q^2 term, so q^3 log R_h grows linearly",
            "permitted_iterated_order": "UV-tail candidate only: remove the fifth-dimensional mesh at fixed q, then integrate the continuum boundary determinant above a fixed q0",
            "full_Wilson_potential": "still not licensed because low-q/residual BV, non-Abelian background, and a complete regulator prescription remain open",
        },
        "dependency_sha256": {
            path.name: sha256(path)
            for path in (base_path, limit_path, assembly_path, card_path, package_path)
        },
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
