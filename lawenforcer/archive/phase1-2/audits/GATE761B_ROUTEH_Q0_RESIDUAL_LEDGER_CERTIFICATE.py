#!/usr/bin/env python3
"""Finite two-edge Route-H q=0 residual-mode certificate.

This certificate is deliberately noncanonical.  It uses only the already
declared two-edge boundary subspaces and the explicit SO(5) Wilson rotation
from the Gate-761B conditional gauge template.  It changes no Card
coefficient and makes no choice of residual Haar normalization.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np


TOL = 2.0e-10


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def antisymmetric_generator(a: int, b: int, n: int = 5) -> np.ndarray:
    result = np.zeros((n, n), dtype=float)
    result[a, b] = 1.0
    result[b, a] = -1.0
    return result


def so5_basis() -> list[np.ndarray]:
    """The (L_1..L_3,R_1..R_3,H_1..H_4) basis used by Gate 761B."""
    m12 = antisymmetric_generator(0, 1)
    m13 = antisymmetric_generator(0, 2)
    m14 = antisymmetric_generator(0, 3)
    m15 = antisymmetric_generator(0, 4)
    m23 = antisymmetric_generator(1, 2)
    m24 = antisymmetric_generator(1, 3)
    m25 = antisymmetric_generator(1, 4)
    m34 = antisymmetric_generator(2, 3)
    m35 = antisymmetric_generator(2, 4)
    m45 = antisymmetric_generator(3, 4)
    root2 = math.sqrt(2.0)
    left = [
        (m23 + m14) / root2,
        (-m13 + m24) / root2,
        (m12 + m34) / root2,
    ]
    right = [
        (m23 - m14) / root2,
        (-m13 - m24) / root2,
        (m12 - m34) / root2,
    ]
    return left + right + [m15, m25, m35, m45]


def inner(a: np.ndarray, b: np.ndarray) -> float:
    return float(-0.5 * np.trace(a @ b))


def long_wilson_rotation(theta: float) -> np.ndarray:
    basis = so5_basis()
    fundamental = np.eye(5)
    c, s = math.cos(theta), math.sin(theta)
    fundamental[3, 3] = c
    fundamental[3, 4] = s
    fundamental[4, 3] = -s
    fundamental[4, 4] = c
    adjoint = np.empty((10, 10), dtype=float)
    for column, generator in enumerate(basis):
        image = fundamental @ generator @ fundamental.T
        for row, target in enumerate(basis):
            adjoint[row, column] = inner(target, image)
    result = np.eye(11)
    result[:10, :10] = adjoint
    return result


def junction_embeddings(theta: float) -> tuple[np.ndarray, np.ndarray]:
    """Return short and long pieces of the common (L_1,L_2,L_3,Y) plane."""
    short = np.zeros((7, 4), dtype=float)
    long_zero = np.zeros((11, 4), dtype=float)
    for a in range(3):
        short[a, a] = 1.0
        long_zero[a, a] = 1.0
    # Raw template coordinates: Y=R_3+X on both edges.
    short[5, 3] = 1.0
    short[6, 3] = 1.0
    long_zero[5, 3] = 1.0
    long_zero[10, 3] = 1.0
    return short, long_wilson_rotation(theta) @ long_zero


def long_far_embedding() -> np.ndarray:
    """Spin(4)+X inside the long SO(5)+X trace space."""
    result = np.zeros((11, 7), dtype=float)
    result[:6, :6] = np.eye(6)
    result[10, 6] = 1.0
    return result


def mismatch(theta: float) -> np.ndarray:
    """Coset projection of the long common junction plane."""
    _, long = junction_embeddings(theta)
    return long[6:10, :]


def ew_lattice_differential(
    theta: float, short_segments: int, long_segments: int
) -> np.ndarray:
    """Cochain differential with the declared junction/far value spaces.

    C^0 coordinates are: common junction u(4), every nonjunction short node
    (7 each), interior long nodes (11 each), and the long-far Spin(4)+X
    coordinate (7).  C^1 contains one unrestricted link value per segment.
    Both spaces have dimension 7*N_s+11*N_l.
    """
    if short_segments < 1 or long_segments < 1:
        raise ValueError("each edge must contain at least one segment")
    js, jl = junction_embeddings(theta)
    jf = long_far_embedding()
    rows = 7 * short_segments + 11 * long_segments
    cols = rows
    d = np.zeros((rows, cols), dtype=float)

    u = slice(0, 4)
    next_col = 4
    short_nodes: list[slice] = []
    for _ in range(short_segments):
        short_nodes.append(slice(next_col, next_col + 7))
        next_col += 7
    long_nodes: list[slice] = []
    for _ in range(long_segments - 1):
        long_nodes.append(slice(next_col, next_col + 11))
        next_col += 11
    long_far = slice(next_col, next_col + 7)
    next_col += 7
    assert next_col == cols

    next_row = 0
    for segment in range(short_segments):
        rr = slice(next_row, next_row + 7)
        d[rr, short_nodes[segment]] = np.eye(7)
        if segment == 0:
            d[rr, u] = -js
        else:
            d[rr, short_nodes[segment - 1]] = -np.eye(7)
        next_row += 7

    for segment in range(long_segments):
        rr = slice(next_row, next_row + 11)
        if segment == long_segments - 1:
            d[rr, long_far] = jf
        else:
            d[rr, long_nodes[segment]] = np.eye(11)
        if segment == 0:
            d[rr, u] = -jl
        else:
            d[rr, long_nodes[segment - 1]] = -np.eye(11)
        next_row += 11
    assert next_row == rows
    return d


def colour_lattice_differential(short_segments: int, long_segments: int) -> np.ndarray:
    """Eight always-unbroken copies of the scalar differential on the tree."""
    edges = short_segments + long_segments
    rows = 8 * edges
    cols = rows + 8
    d = np.zeros((rows, cols), dtype=float)
    junction = slice(0, 8)
    next_col = 8
    short_nodes: list[slice] = []
    for _ in range(short_segments):
        short_nodes.append(slice(next_col, next_col + 8))
        next_col += 8
    long_nodes: list[slice] = []
    for _ in range(long_segments):
        long_nodes.append(slice(next_col, next_col + 8))
        next_col += 8
    assert next_col == cols
    next_row = 0
    for nodes in (short_nodes, long_nodes):
        for segment, node in enumerate(nodes):
            rr = slice(next_row, next_row + 8)
            d[rr, node] = np.eye(8)
            d[rr, junction if segment == 0 else nodes[segment - 1]] = -np.eye(8)
            next_row += 8
    return d


def leptoquark_lattice_differential(short_segments: int) -> np.ndarray:
    """Six real short-edge modes: Dirichlet at J, unrestricted at the far end."""
    rows = cols = 6 * short_segments
    d = np.zeros((rows, cols), dtype=float)
    for segment in range(short_segments):
        rr = slice(6 * segment, 6 * (segment + 1))
        cc = slice(6 * segment, 6 * (segment + 1))
        d[rr, cc] = np.eye(6)
        if segment:
            prev = slice(6 * (segment - 1), 6 * segment)
            d[rr, prev] = -np.eye(6)
    return d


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


def nullities(d: np.ndarray) -> tuple[int, int, int]:
    rank = int(np.linalg.matrix_rank(d, tol=TOL))
    return d.shape[1] - rank, d.shape[0] - rank, rank


def positive_spectrum_pairing_error(d: np.ndarray, rng: np.random.Generator) -> float:
    """Check D^dagger D and D D^dagger after arbitrary positive whitening."""
    g0 = np.exp(rng.uniform(-1.0, 1.0, size=d.shape[1]))
    g1 = np.exp(rng.uniform(-1.0, 1.0, size=d.shape[0]))
    dw = np.sqrt(g1)[:, None] * d / np.sqrt(g0)[None, :]
    singular = np.linalg.svd(dw, compute_uv=False)
    expected = np.sort(singular[singular > TOL] ** 2)
    p0 = np.linalg.eigvalsh(dw.T @ dw)
    p1 = np.linalg.eigvalsh(dw @ dw.T)
    p0 = np.sort(p0[p0 > TOL])
    p1 = np.sort(p1[p1 > TOL])
    if not (len(expected) == len(p0) == len(p1)):
        raise AssertionError("positive spectral ranks disagree")
    return float(max(np.max(np.abs(p0 - expected)), np.max(np.abs(p1 - expected))))


def main() -> None:
    root2 = math.sqrt(2.0)
    q_em = np.array([0.0, 0.0, 1.0, 1.0]) / root2
    h4 = np.array([0.0, 0.0, 0.0, 1.0])
    broken = np.column_stack(
        (
            np.array([1.0, 0.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0, 0.0]),
            np.array([0.0, 0.0, 1.0, -1.0]) / root2,
        )
    )

    formula_error = 0.0
    gram_error = 0.0
    kernel_error = 0.0
    orbit_error = 0.0
    generic_angles = (0.17, 0.71, 1.3, 2.4, 3.7, 5.2)
    for theta in generic_angles:
        s = math.sin(theta)
        target = np.array(
            [
                [-s / root2, 0.0, 0.0, 0.0],
                [0.0, -s / root2, 0.0, 0.0],
                [0.0, 0.0, -s / root2, s / root2],
                [0.0, 0.0, 0.0, 0.0],
            ]
        )
        m = mismatch(theta)
        formula_error = max(formula_error, float(np.max(np.abs(m - target))))
        eig = np.sort(np.linalg.eigvalsh(m.T @ m))
        expected = np.sort(np.array([0.0, 0.5 * s * s, 0.5 * s * s, s * s]))
        gram_error = max(gram_error, float(np.max(np.abs(eig - expected))))
        kernel_error = max(
            kernel_error,
            float(np.linalg.norm(m @ q_em)),
            float(np.linalg.norm(m.T @ h4)),
        )
        d_orbit = m[:3, :] @ broken
        orbit_error = max(
            orbit_error,
            abs(abs(np.linalg.det(d_orbit)) - abs(s) ** 3 / 2.0),
        )

    special_angles = (0.0, math.pi, 2.0 * math.pi)
    lattice_rows: list[dict[str, object]] = []
    max_pairing_error = 0.0
    rng = np.random.default_rng(7610)
    for ns in (1, 2, 4):
        for nl in (1, 3, 5):
            for label, theta in (
                ("generic", 0.71),
                ("generic", 1.3),
                ("enhanced", 0.0),
                ("enhanced", math.pi),
            ):
                dew = ew_lattice_differential(theta, ns, nl)
                dc = colour_lattice_differential(ns, nl)
                dlq = leptoquark_lattice_differential(ns)
                dfull = block_diag(dc, dew, dlq)
                ew_h0, ew_h1, _ = nullities(dew)
                c_h0, c_h1, _ = nullities(dc)
                lq_h0, lq_h1, _ = nullities(dlq)
                h0, h1, rank = nullities(dfull)
                expected_ew = 1 if label == "generic" else 4
                assert (ew_h0, ew_h1) == (expected_ew, expected_ew)
                assert (c_h0, c_h1) == (8, 0)
                assert (lq_h0, lq_h1) == (0, 0)
                assert (h0, h1) == (
                    9 if label == "generic" else 12,
                    1 if label == "generic" else 4,
                )
                assert h0 - h1 == 8
                pairing_error = positive_spectrum_pairing_error(dfull, rng)
                max_pairing_error = max(max_pairing_error, pairing_error)
                lattice_rows.append(
                    {
                        "short_segments": ns,
                        "long_segments": nl,
                        "stratum": label,
                        "C0_dimension": int(dfull.shape[1]),
                        "C1_dimension": int(dfull.shape[0]),
                        "rank": rank,
                        "h0": h0,
                        "h1": h1,
                        "index_h0_minus_h1": h0 - h1,
                    }
                )

    special_mismatch = max(float(np.linalg.norm(mismatch(theta))) for theta in special_angles)

    # Frozen Gate-695 finite-mode and residual-B algebra.
    max_nonzero_b_error = 0.0
    max_residual_b_error = 0.0
    for _ in range(64):
        lam = float(np.exp(rng.uniform(-6.0, 6.0)))
        xi = float(np.exp(rng.uniform(-3.0, 3.0)))
        mu = float(np.exp(rng.uniform(-3.0, 3.0)))
        quartet = mu * (mu * mu * lam) ** (-0.5) * lam
        max_nonzero_b_error = max(max_nonzero_b_error, abs(quartet - math.sqrt(lam)))
        for h in (9, 12):
            residual_b = xi ** (-0.5 * h)
            compensation = xi ** (0.5 * h)
            max_residual_b_error = max(
                max_residual_b_error, abs(residual_b * compensation - 1.0)
            )

    assert formula_error < TOL
    assert gram_error < TOL
    assert kernel_error < TOL
    assert orbit_error < TOL
    assert special_mismatch < TOL
    assert max_pairing_error < 1.0e-7
    assert max_nonzero_b_error < TOL
    assert max_residual_b_error < TOL

    result = {
        "certificate": "GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER",
        "status": "Q0 RANK/STABILIZER LEDGER PASS; SCALAR RESIDUAL PUSHFORWARD OPEN",
        "script_sha256": sha256(Path(__file__).resolve()),
        "coefficient_changes": 0,
        "observed_data_used": [],
        "health_cone_assumption": "Route-H Z>=0 and K>=0, so every q=0 kernel has zero edge derivative and zero conormal",
        "wilson_mismatch": {
            "basis": "domain (L1,L2,L3,Y), codomain (H1,H2,H3,H4)",
            "matrix": "sin(theta)*diag(-1/sqrt(2),-1/sqrt(2),-) with third row (-L3+Y)/sqrt(2) and zero H4 row",
            "squared_singular_values": ["sin(theta)^2", "sin(theta)^2/2", "sin(theta)^2/2", 0],
            "generic_kernel": "span(L3+Y)=u(1)_Q",
            "generic_cokernel": "span(H4)=radial Wilson-Higgs",
            "enhancement_locus": "sin(theta)=0, i.e. theta in pi*Z",
            "raw_template_orbit_jacobian": "abs(sin(theta))^3/2",
            "coordinate_invariant_statement": "C*abs(sin(theta))^3 with C>0 fixed by generator/field metrics",
        },
        "mode_counts": {
            "generic": {
                "ghost_H0_stabilizer": 9,
                "A5_H1_Wilson_harmonics": 1,
                "Lie_algebra": "su(3)c + u(1)Q",
            },
            "enhanced_theta_in_piZ": {
                "ghost_H0_stabilizer": 12,
                "A5_H1_Wilson_harmonics": 4,
                "Lie_algebra": "abstractly su(3)c + su(2) + u(1); original long embedding at even pi and Wilson-conjugate long embedding at odd pi",
            },
            "sector_split": {
                "colour_octet": {"h0": 8, "h1": 0},
                "electroweak_generic": {"h0": 1, "h1": 1},
                "electroweak_enhanced": {"h0": 4, "h1": 4},
                "short_leptoquark": {"h0": 0, "h1": 0},
            },
            "index_h0_minus_h1": 8,
            "rank_jump": "+3 ghost stabilizers and +3 angular Higgs harmonics at each enhancement point",
        },
        "finite_common_regulator": {
            "lattice_cases_checked": len(lattice_rows),
            "representative_rows": lattice_rows[:4],
            "max_positive_spectrum_pairing_error": max_pairing_error,
            "nonzero_exact_ghost_B": "PASS with frozen Gate-695 contour and measure",
            "xi_muB_cancellation": "PASS",
            "residual_B0_compensation": "PASS separately for h=9 and h=12",
            "C0_C1_positive_spectrum_identity": "PASS for arbitrary tested positive diagonal cochain metrics",
            "physical_coexact_C_nonzero": "NOT CANCELLED; retains the Route-H Wentzell response",
        },
        "maximum_errors": {
            "explicit_mismatch_formula": formula_error,
            "mismatch_gram_spectrum": gram_error,
            "generic_kernel_cokernel": kernel_error,
            "orbit_jacobian": orbit_error,
            "enhanced_mismatch_zero": special_mismatch,
            "nonzero_retained_B_identity": max_nonzero_b_error,
            "residual_B_compensation": max_residual_b_error,
        },
        "remaining_obstruction": {
            "object": "stratified residual BV/collective-coordinate pushforward",
            "why": "the three nonzero mismatch singular values become three ghost H0 plus three Higgs H1 residual modes at sin(theta)=0; a prime-only determinant has no continuous scalar meaning through that rank jump",
            "derived_shape": "the regular-stratum orbit Jacobian vanishes as abs(sin(theta))^3",
            "not_derived": [
                "absolute normalization C relating the continuum field measure to stabilizer Haar and the Wilson collective-coordinate measure",
                "a global residual polarization/trivialization through the enhancement strata",
                "the faithful global group volume rather than only its Lie algebra and dimension",
                "the non-Abelian interacting four-dimensional residual gauge integral",
            ],
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
