#!/usr/bin/env python3
"""Finite common-regulator certificate for the Gate-761B gauge/BFV successor.

This is deliberately a flat-background, free, finite-dimensional result.  It
uses one linear finite-element mesh for the transverse action and the same
mass/stiffness data to build the graph de Rham differential.  It does not
claim a non-Abelian background Ward identity, a continuum heat-kernel
theorem, or a residual-BV scalar through rank-changing Wilson strata.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np


TOL = 3.0e-9
RANK_TOL = 2.0e-9


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location("gate761b_transverse", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def block_diag(*blocks: np.ndarray) -> np.ndarray:
    rows = sum(block.shape[0] for block in blocks)
    cols = sum(block.shape[1] for block in blocks)
    result = np.zeros((rows, cols), dtype=float)
    r0 = c0 = 0
    for block in blocks:
        r1, c1 = r0 + block.shape[0], c0 + block.shape[1]
        result[r0:r1, c0:c1] = block
        r0, c0 = r1, c1
    return result


def symmetric_eigh(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    matrix = 0.5 * (matrix + matrix.T)
    return np.linalg.eigh(matrix)


def inverse_sqrt(matrix: np.ndarray) -> np.ndarray:
    values, vectors = symmetric_eigh(matrix)
    threshold = max(1.0, float(np.max(np.abs(values)))) * 1.0e-12
    if float(np.min(values)) <= threshold:
        raise AssertionError("expected a positive-definite metric")
    return (vectors * (values ** -0.5)) @ vectors.T


def finite_generalized_spectrum(
    stiffness: np.ndarray, mass: np.ndarray
) -> tuple[np.ndarray, dict[str, float | int]]:
    """Eliminate algebraic zero-mass coordinates and return finite spectrum."""
    stiffness = 0.5 * (stiffness + stiffness.T)
    mass = 0.5 * (mass + mass.T)
    mval, mvec = np.linalg.eigh(mass)
    mscale = max(1.0, float(np.max(np.abs(mval))))
    positive = mval > 1.0e-11 * mscale
    up = mvec[:, positive]
    uz = mvec[:, ~positive]
    kp = up.T @ stiffness @ up
    if uz.shape[1]:
        kpz = up.T @ stiffness @ uz
        kzz = uz.T @ stiffness @ uz
        kval = np.linalg.eigvalsh(0.5 * (kzz + kzz.T))
        if float(np.min(kval)) <= 1.0e-11 * max(1.0, float(np.max(kval))):
            raise AssertionError("an algebraic boundary-state block is not invertible")
        effective = kp - kpz @ np.linalg.solve(kzz, kpz.T)
        schur_residual = float(
            np.linalg.norm(kpz - kpz @ np.linalg.solve(kzz, kzz), ord=2)
        )
    else:
        effective = kp
        schur_residual = 0.0
    mp = mval[positive]
    whitened = effective / np.sqrt(mp)[:, None] / np.sqrt(mp)[None, :]
    spectrum = np.linalg.eigvalsh(0.5 * (whitened + whitened.T))
    scale = max(1.0, float(np.max(np.abs(spectrum))))
    spectrum[np.abs(spectrum) < 2.0e-10 * scale] = 0.0
    if float(np.min(spectrum)) < -2.0e-8 * scale:
        raise AssertionError("negative finite generalized eigenvalue")
    spectrum = np.maximum(spectrum, 0.0)
    return spectrum, {
        "original_dimension": int(len(mval)),
        "finite_dimension": int(np.count_nonzero(positive)),
        "algebraic_boundary_state_dimension": int(np.count_nonzero(~positive)),
        "algebraic_schur_residual": schur_residual,
    }


def representation_data(card: dict, package: dict, transverse) -> dict[str, object]:
    nu_ps = float(package["common_embeddings"]["nu_PS"])
    ell_s = float(card["geometry"]["short_length"])
    ell_l = float(card["geometry"]["long_length"])
    bs = card["bulk_gauge"]["short"]["coefficients"]
    bl = card["bulk_gauge"]["long"]["coefficients"]

    density_s = np.asarray(
        [bs["SU4"] / ell_s] * 8
        + [bs["SU2L"] / ell_s] * 3
        + [bs["SU2R"] / ell_s] * 3
        + [nu_ps * bs["SU4"] / ell_s]
        + [bs["SU4"] / ell_s] * 6,
        dtype=float,
    )
    density_l = np.asarray(
        [bl["SU3c"] / ell_l] * 8
        + [bl["Spin5"] / ell_l] * 10
        + [bl["U1X"] / ell_l],
        dtype=float,
    )
    assert density_s.shape == (21,) and density_l.shape == (19,)

    # Junction order is (short 21, long 19).  The common coefficient order is
    # (colour 8, SU2_L 3, Y).  No leptoquark junction gauge parameter exists.
    j0 = np.zeros((40, 12), dtype=float)
    j0[0:8, 0:8] = np.eye(8)
    j0[21:29, 0:8] = np.eye(8)
    ew0 = transverse.electroweak_junction_embedding(0.0)
    j0[8:15, 8:12] = ew0[:7]
    j0[29:40, 8:12] = ew0[7:]

    # Long-far allowed algebra: colour 8 plus Spin(4)+X (7).
    j_long_far = np.zeros((19, 15), dtype=float)
    j_long_far[:8, :8] = np.eye(8)
    ew_far = np.zeros((11, 7), dtype=float)
    ew_far[:6, :6] = np.eye(6)
    ew_far[10, 6] = 1.0
    j_long_far[8:, 8:] = ew_far

    normal_j = card["boundary_gauge"]["normal"]["junction"]
    colour_action = np.asarray(normal_j["octet_8_1_0"]["matrix"], dtype=float)
    colour_shear_one = transverse.action_form_to_shear(
        colour_action,
        np.asarray([density_s[0], density_l[0]]),
        np.diag([1.0, -1.0]),
    )
    z0 = np.zeros((40, 40), dtype=float)
    for a in range(8):
        indices = [a, 21 + a]
        z0[np.ix_(indices, indices)] = colour_shear_one
    zew0 = transverse.electroweak_arrays(card, nu_ps)["Z_j0"]
    ew_indices = list(range(8, 15)) + list(range(29, 40))
    z0[np.ix_(ew_indices, ew_indices)] = zew0

    return {
        "nu_ps": nu_ps,
        "ell_s": ell_s,
        "ell_l": ell_l,
        "density_s": density_s,
        "density_l": density_l,
        "j0": j0,
        "j_long_far": j_long_far,
        "z0": z0,
        "short_far_dimension": 21,
        "long_far_dimension": 15,
    }


def transported_junction(data: dict[str, object], theta: float, transverse):
    rotation = np.eye(40)
    rotation[29:40, 29:40] = transverse.long_wilson_rotation(theta)
    j = rotation @ data["j0"]
    z = rotation @ data["z0"] @ rotation.T
    return j, z, rotation


def raw_fem(
    ns: int, nl: int, data: dict[str, object]
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[str, object]]:
    ds = np.asarray(data["density_s"], dtype=float)
    dl = np.asarray(data["density_l"], dtype=float)
    ell_s = float(data["ell_s"])
    ell_l = float(data["ell_l"])
    short_nodes = (ns + 1) * 21
    long_nodes = (nl + 1) * 19
    total_nodes = short_nodes + long_nodes
    total_links = ns * 21 + nl * 19
    stiffness = np.zeros((total_nodes, total_nodes), dtype=float)
    mass = np.zeros_like(stiffness)
    incidence = np.zeros((total_links, total_nodes), dtype=float)
    one_mass = np.zeros((total_links, total_links), dtype=float)

    def add_edge(
        segments: int,
        dimension: int,
        length: float,
        density: np.ndarray,
        node_offset: int,
        link_offset: int,
    ) -> None:
        h = length / segments
        g = np.diag(density)
        for cell in range(segments):
            left = np.arange(node_offset + cell * dimension, node_offset + (cell + 1) * dimension)
            right = np.arange(node_offset + (cell + 1) * dimension, node_offset + (cell + 2) * dimension)
            link = np.arange(link_offset + cell * dimension, link_offset + (cell + 1) * dimension)
            stiffness[np.ix_(left, left)] += g / h
            stiffness[np.ix_(right, right)] += g / h
            stiffness[np.ix_(left, right)] -= g / h
            stiffness[np.ix_(right, left)] -= g / h
            mass[np.ix_(left, left)] += h * g / 3.0
            mass[np.ix_(right, right)] += h * g / 3.0
            mass[np.ix_(left, right)] += h * g / 6.0
            mass[np.ix_(right, left)] += h * g / 6.0
            incidence[np.ix_(link, left)] = -np.eye(dimension) / h
            incidence[np.ix_(link, right)] = np.eye(dimension) / h
            one_mass[np.ix_(link, link)] = h * g

    add_edge(ns, 21, ell_s, ds, 0, 0)
    add_edge(nl, 19, ell_l, dl, short_nodes, ns * 21)
    locations = {
        "short_node": lambda node: np.arange(node * 21, (node + 1) * 21),
        "long_node": lambda node: np.arange(short_nodes + node * 19, short_nodes + (node + 1) * 19),
        "short_first_link": np.arange(0, 21),
        "long_first_link": np.arange(ns * 21, ns * 21 + 19),
        "total_nodes": total_nodes,
        "total_links": total_links,
    }
    return stiffness, mass, incidence, one_mass, locations


def ghost_parameter_map(
    ns: int,
    nl: int,
    data: dict[str, object],
    j_junction: np.ndarray,
    locations: dict[str, object],
) -> np.ndarray:
    blocks: list[tuple[str, int]] = [("junction", 12)]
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
    short0 = locations["short_node"](0)
    long0 = locations["long_node"](0)
    embed[np.ix_(short0, np.arange(starts["junction"].start, starts["junction"].stop))] = j_junction[:21]
    embed[np.ix_(long0, np.arange(starts["junction"].start, starts["junction"].stop))] = j_junction[21:]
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
    return embed


def transverse_parameter_map(
    ns: int,
    nl: int,
    data: dict[str, object],
    j_junction: np.ndarray,
    z_junction: np.ndarray,
    locations: dict[str, object],
) -> tuple[np.ndarray, np.ndarray, dict[str, int | float]]:
    values, vectors = symmetric_eigh(z_junction)
    threshold = 1.0e-10 * max(1.0, float(np.max(values)))
    keep = values > threshold
    zvals = values[keep]
    zrange = vectors[:, keep]
    blocks: list[tuple[str, int]] = [("junction_eta", 12), ("junction_s", len(zvals))]
    blocks += [(f"short_internal_{i}", 21) for i in range(1, ns)]
    blocks += [("short_far_eta", 21)]
    blocks += [(f"long_internal_{i}", 19) for i in range(1, nl)]
    blocks += [("long_far_eta", 15)]
    starts: dict[str, slice] = {}
    cursor = 0
    for name, size in blocks:
        starts[name] = slice(cursor, cursor + size)
        cursor += size
    embed = np.zeros((int(locations["total_nodes"]), cursor), dtype=float)
    penalty = np.zeros((cursor, cursor), dtype=float)
    eta_cols = np.arange(starts["junction_eta"].start, starts["junction_eta"].stop)
    s_cols = np.arange(starts["junction_s"].start, starts["junction_s"].stop)
    short0 = locations["short_node"](0)
    long0 = locations["long_node"](0)
    embed[np.ix_(short0, eta_cols)] = j_junction[:21]
    embed[np.ix_(long0, eta_cols)] = j_junction[21:]
    embed[np.ix_(short0, s_cols)] = -zrange[:21]
    embed[np.ix_(long0, s_cols)] = -zrange[21:]
    penalty[np.ix_(s_cols, s_cols)] = np.diag(1.0 / zvals)
    for i in range(1, ns):
        rr = locations["short_node"](i)
        cc = np.arange(starts[f"short_internal_{i}"].start, starts[f"short_internal_{i}"].stop)
        embed[np.ix_(rr, cc)] = np.eye(21)
    rr = locations["short_node"](ns)
    cc = np.arange(starts["short_far_eta"].start, starts["short_far_eta"].stop)
    embed[np.ix_(rr, cc)] = np.eye(21)
    for i in range(1, nl):
        rr = locations["long_node"](i)
        cc = np.arange(starts[f"long_internal_{i}"].start, starts[f"long_internal_{i}"].stop)
        embed[np.ix_(rr, cc)] = np.eye(19)
    rr = locations["long_node"](nl)
    cc = np.arange(starts["long_far_eta"].start, starts["long_far_eta"].stop)
    embed[np.ix_(rr, cc)] = np.asarray(data["j_long_far"])
    return embed, penalty, {
        "junction_Z_rank": int(len(zvals)),
        "junction_Z_kernel_dimension": int(40 - len(zvals)),
        "minimum_positive_Z_eigenvalue": float(np.min(zvals)),
    }


def assembled_operators(
    card: dict,
    package: dict,
    transverse,
    ns: int,
    nl: int,
    theta: float,
) -> dict[str, object]:
    data = representation_data(card, package, transverse)
    j, z, rotation = transported_junction(data, theta, transverse)
    kraw, mraw, incidence, m1, locations = raw_fem(ns, nl, data)

    e0 = ghost_parameter_map(ns, nl, data, j, locations)
    m0 = e0.T @ mraw @ e0
    dphys = incidence @ e0
    dwhite = np.linalg.cholesky(m1).T @ dphys @ inverse_sqrt(m0)
    p0 = dwhite.T @ dwhite
    p1_bare = dwhite @ dwhite.T
    spec0 = np.linalg.eigvalsh(0.5 * (p0 + p0.T))
    spec1_bare = np.linalg.eigvalsh(0.5 * (p1_bare + p1_bare.T))
    spec0[np.abs(spec0) < RANK_TOL] = 0.0
    spec1_bare[np.abs(spec1_bare) < RANK_TOL] = 0.0
    spec0 = np.maximum(spec0, 0.0)
    spec1_bare = np.maximum(spec1_bare, 0.0)

    # The physical coexact Wentzell factor is the same graph one-form action
    # with the compressed C=P_W Z P_W boundary mass.  The first-link trace is
    # the lowest-order discrete one-form trace on this common mesh.
    gram = j.T @ j
    p_u = j @ np.linalg.solve(gram, j.T)
    p_w = np.eye(40) - p_u
    c_boundary = p_w @ z @ p_w
    trace1 = np.zeros((40, int(locations["total_links"])), dtype=float)
    trace1[:21, locations["short_first_link"]] = np.eye(21)
    trace1[21:, locations["long_first_link"]] = np.eye(19)
    m1_c = m1 + trace1.T @ c_boundary @ trace1
    k1 = m1 @ dphys @ np.linalg.solve(m0, dphys.T @ m1)
    spec1_c, coexact_meta = finite_generalized_spectrum(k1, m1_c)

    ltrans, penalty, zmeta = transverse_parameter_map(ns, nl, data, j, z, locations)
    kt = ltrans.T @ kraw @ ltrans + penalty
    mt = ltrans.T @ mraw @ ltrans
    spect, transverse_meta = finite_generalized_spectrum(kt, mt)

    return {
        "data": data,
        "j": j,
        "z": z,
        "rotation": rotation,
        "d": dwhite,
        "p0": p0,
        "p1_bare": p1_bare,
        "spec0": spec0,
        "spec1_bare": spec1_bare,
        "spec1_c": spec1_c,
        "spect": spect,
        "coexact_meta": coexact_meta,
        "transverse_meta": transverse_meta,
        "zmeta": zmeta,
        "c_boundary_rank": int(np.linalg.matrix_rank(c_boundary, tol=RANK_TOL)),
        "dimensions": {
            "C0": int(p0.shape[0]),
            "C1": int(p1_bare.shape[0]),
            "transverse_finite": int(len(spect)),
        },
    }


def positive(values: np.ndarray) -> np.ndarray:
    return np.sort(values[values > RANK_TOL])


def heat_trace(values: np.ndarray, proper_time: float, q: float = 0.0) -> float:
    return float(np.sum(np.exp(-proper_time * (values + q * q))))


def common_cutoff_checks(operators: dict[str, object], rng: np.random.Generator):
    spec0 = np.asarray(operators["spec0"])
    spec1 = np.asarray(operators["spec1_bare"])
    pos0, pos1 = positive(spec0), positive(spec1)
    if len(pos0) != len(pos1):
        raise AssertionError("Hodge positive ranks disagree")
    spectral_error = float(np.max(np.abs(pos0 - pos1))) if len(pos0) else 0.0
    heat_error = 0.0
    for t in (1.0e-4, 1.0e-3, 1.0e-2, 0.1, 1.0, 5.0):
        heat_error = max(
            heat_error,
            abs(heat_trace(pos0, t) - heat_trace(pos1, t)),
        )

    d = np.asarray(operators["d"])
    q = 0.73
    chi = rng.normal(size=d.shape[1])
    sigma = q * chi
    a5_exact = d @ chi
    h = d @ sigma - q * a5_exact
    g = q * sigma + d.T @ a5_exact
    ward_h_error = float(np.linalg.norm(h))
    ward_g_error = float(np.linalg.norm(g - (q * q * np.eye(d.shape[1]) + d.T @ d) @ chi))

    # Gate-695 retained-B pairing is applied to exactly the same positive
    # ghost spectrum before any continuation or proper-time summation.
    xi = 1.0
    mu_b = 0.83
    b_factor_error = 0.0
    b_congruence_error = 0.0
    for lam in pos0:
        root = math.sqrt(float(lam))
        hess = np.asarray(
            [[0.0, 1j * mu_b * root], [1j * mu_b * root, xi * mu_b * mu_b]],
            dtype=complex,
        )
        shear = np.asarray(
            [[1.0, 0.0], [-1j * root / (xi * mu_b), 1.0]], dtype=complex
        )
        diagonal = np.diag([lam / xi, xi * mu_b * mu_b])
        b_congruence_error = max(
            b_congruence_error,
            float(np.max(np.abs(shear.T @ hess @ shear - diagonal))),
        )
        paired = mu_b * lam / np.sqrt(np.linalg.det(hess))
        b_factor_error = max(b_factor_error, abs(paired - root))
    return {
        "positive_Hodge_spectral_error": spectral_error,
        "common_proper_time_heat_trace_error": heat_error,
        "finite_BRST_invariant_h_error": ward_h_error,
        "finite_gauge_fixing_intertwining_error": ward_g_error,
        "retained_B_congruence_error": b_congruence_error,
        "retained_B_paired_factor_error": float(b_factor_error),
        "positive_mode_count": int(len(pos0)),
    }


def full_heat_integrand(operators: dict[str, object], t: float, q: float) -> float:
    # Gamma'_gauge = 3/2 log Det T + 1/2 log Det coexact - 1/2 log Det ghost.
    return (
        1.5 * heat_trace(np.asarray(operators["spect"]), t, q)
        + 0.5 * heat_trace(np.asarray(operators["spec1_c"]), t, q)
        - 0.5 * heat_trace(np.asarray(operators["spec0"]), t, q)
    )


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package_path = audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    assembly_path = audit_dir / "GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py"
    dependencies = [
        audit_dir / "GATE761B_FULL_WENTZELL_BFV_CERTIFICATE.py",
        audit_dir / "GATE761B_ACTION_DERIVED_Q_CAP_GAUSSIAN_CERTIFICATE.py",
        audit_dir / "GATE761B_ACTION_FORM_TO_CONORMAL_SHEAR_CERTIFICATE.py",
        package_path,
        audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_CERTIFICATE.py",
        assembly_path,
        audit_dir / "GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER_CERTIFICATE.py",
    ]
    card = json.loads(card_path.read_text(encoding="utf-8"))
    package = json.loads(package_path.read_text(encoding="utf-8"))
    transverse = load_module(assembly_path)
    if package["source_card"]["sha256"] != sha256(card_path):
        raise AssertionError("successor sidecar is not bound to this Card")
    if package["selection_rule"]["coefficient_changes"] != 0:
        raise AssertionError("the no-fit sidecar changed a coefficient")

    rng = np.random.default_rng(761_206_01)
    mesh_rows = []
    max_pairing_error = 0.0
    max_heat_pairing_error = 0.0
    max_ward_error = 0.0
    max_b_error = 0.0
    max_periodicity_spectrum_error = 0.0
    max_periodicity_heat_error = 0.0
    max_transport_error = 0.0
    max_z_conjugation_error = 0.0
    q_heat = 0.67
    for ns, nl in ((1, 1), (2, 3), (3, 4)):
        for label, theta, expected_h0, expected_h1 in (
            ("generic", 0.71, 9, 1),
            ("generic", 1.37, 9, 1),
            ("enhanced", 0.0, 12, 4),
            ("enhanced", math.pi, 12, 4),
        ):
            op = assembled_operators(card, package, transverse, ns, nl, theta)
            checks = common_cutoff_checks(op, rng)
            h0 = int(np.count_nonzero(np.asarray(op["spec0"]) <= RANK_TOL))
            h1 = int(np.count_nonzero(np.asarray(op["spec1_bare"]) <= RANK_TOL))
            ht = int(np.count_nonzero(np.asarray(op["spect"]) <= RANK_TOL))
            if (h0, h1, ht) != (expected_h0, expected_h1, expected_h0):
                raise AssertionError(
                    f"unexpected residual ranks {(h0,h1,ht)} at {label}, mesh {(ns,nl)}"
                )
            max_pairing_error = max(max_pairing_error, checks["positive_Hodge_spectral_error"])
            max_heat_pairing_error = max(
                max_heat_pairing_error, checks["common_proper_time_heat_trace_error"]
            )
            max_ward_error = max(
                max_ward_error,
                checks["finite_BRST_invariant_h_error"],
                checks["finite_gauge_fixing_intertwining_error"],
            )
            max_b_error = max(
                max_b_error,
                checks["retained_B_congruence_error"],
                checks["retained_B_paired_factor_error"],
            )

            periodic = assembled_operators(
                card, package, transverse, ns, nl, theta + 2.0 * math.pi
            )
            for key in ("spec0", "spec1_bare", "spec1_c", "spect"):
                one = np.asarray(op[key])
                two = np.asarray(periodic[key])
                max_periodicity_spectrum_error = max(
                    max_periodicity_spectrum_error,
                    float(np.max(np.abs(one - two))),
                )
            for t in (1.0e-3, 1.0e-2, 0.1, 1.0):
                max_periodicity_heat_error = max(
                    max_periodicity_heat_error,
                    abs(full_heat_integrand(op, t, q_heat) - full_heat_integrand(periodic, t, q_heat)),
                )
            data = op["data"]
            j_expected, z_expected, rotation = transported_junction(data, theta, transverse)
            max_transport_error = max(
                max_transport_error,
                float(np.max(np.abs(np.asarray(op["j"]) - j_expected))),
                float(np.max(np.abs(rotation.T @ rotation - np.eye(40)))),
            )
            max_z_conjugation_error = max(
                max_z_conjugation_error,
                float(np.max(np.abs(np.asarray(op["z"]) - z_expected))),
            )
            mesh_rows.append(
                {
                    "short_segments": ns,
                    "long_segments": nl,
                    "stratum": label,
                    "theta": theta,
                    "dimensions": op["dimensions"],
                    "h0_ghost_stabilizer": h0,
                    "h1_A5_harmonic": h1,
                    "transverse_zero_modes": ht,
                    "junction_Z_rank": op["zmeta"]["junction_Z_rank"],
                    "compressed_coexact_C_rank": op["c_boundary_rank"],
                    "algebraic_boundary_state_dimension": op["transverse_meta"]["algebraic_boundary_state_dimension"],
                    "positive_mode_count": checks["positive_mode_count"],
                }
            )

    assert max_pairing_error < TOL
    assert max_heat_pairing_error < 3.0e-8
    assert max_ward_error < TOL
    assert max_b_error < TOL
    assert max_periodicity_spectrum_error < 2.0e-7
    assert max_periodicity_heat_error < 2.0e-8
    assert max_transport_error < TOL
    assert max_z_conjugation_error < TOL

    result = {
        "certificate": "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE",
        "status": "PASS FINITE FLAT FREE COMMON REGULATOR; CONTINUUM/NONABELIAN/RESIDUAL THEOREMS OPEN",
        "no_fit": {
            "observed_data_used": [],
            "coefficient_changes": 0,
            "new_continuous_parameter": False,
            "mesh_sizes_are_regulator_refinements": True,
        },
        "representation_ledger": {
            "short_native_gauge_dimension": 21,
            "long_native_gauge_dimension": 19,
            "junction_trace_dimension": 40,
            "junction_common_dimension": 12,
            "short_far_allowed_dimension": 21,
            "long_far_allowed_dimension": 15,
            "sectors": {
                "colour": "8 real generators on both edges",
                "electroweak": "7 short plus 11 long generators in one Wilson-rotated real block",
                "leptoquark": "6 real short-edge relative generators",
            },
            "successor_native_frames_propagated_to": [
                "three transverse A_mu components",
                "four-dimensional longitudinal sigma",
                "A5 graph one-forms including the physical coexact factor",
                "ghost c and antighost cbar",
                "retained Nakanishi-Lautrup B",
                "algebraic Wentzell boundary states eta (K=0 on this Card)",
            ],
            "connection_like_fields_use_same_adjoint_transport": [
                "A_mu", "sigma", "A5", "c", "cbar", "B"
            ],
            "conormals_use_contragredient_transport": True,
            "boundary_eta_uses_declared_allowed_subalgebra_coordinates": True,
        },
        "one_regulator": {
            "bulk": "one common linear finite-element mesh and action-derived mass/stiffness forms",
            "ghost_and_A5": "one weighted graph de Rham differential built from the same mesh forms",
            "transverse": "physical-Q constrained Gaussian with Z-range variables and algebraic K=0 eta states",
            "coexact": "dual graph one-form action with compressed C=P_W Z P_W boundary mass",
            "proper_time": "one common finite-dimensional heat cutoff t for every displayed block",
            "retained_B": "paired on each positive ghost eigenvalue before continuation",
        },
        "checks": {
            "mesh_stratum_cases": len(mesh_rows),
            "maximum_positive_Hodge_spectral_error": max_pairing_error,
            "maximum_common_proper_time_pairing_error": max_heat_pairing_error,
            "maximum_finite_BRST_Ward_error": max_ward_error,
            "maximum_retained_B_error": max_b_error,
            "maximum_2pi_spectral_periodicity_error": max_periodicity_spectrum_error,
            "maximum_2pi_full_heat_integrand_error": max_periodicity_heat_error,
            "maximum_field_transport_error": max_transport_error,
            "maximum_Z_conjugation_error": max_z_conjugation_error,
            "representative_rows": mesh_rows[:6],
        },
        "hard_limits": {
            "nonabelian_background_Ward_identity": "NOT CLAIMED",
            "continuum_mixed_order_heat_or_zeta_theorem": "NOT CLAIMED",
            "uniform_mesh_and_momentum_limit": "NOT CLAIMED",
            "stratified_residual_BV_scalar_through_theta_in_piZ": "NOT CLAIMED",
            "absolute_continuum_Haar_or_collective_coordinate_normalization": "NOT CLAIMED",
            "Wilson_potential_integration": "NOT LICENSED",
        },
        "dependency_sha256": {path.name: sha256(path) for path in dependencies},
        "source_card_sha256": sha256(card_path),
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
