#!/usr/bin/env python3
"""Rigorous small-angle neutral Schur-factor certificate at q=0.

Let S(theta) be the 6 by 6 light Schur complement of the corrected native
24 by 24 chart-free block, with the complementary 18 by 18 heavy block used
as pivot.  Reflection symmetry makes S even and the origin audit proves
S(0)=0.  Hence

    S(theta)/theta^2 = integral_0^1 (1-t) S''(t theta) dt.

This script propagates value, first derivative, and second derivative through
the exact q=0 construction with outward complex-disk interval arithmetic.
An enclosure of one half of S'' on a complete theta interval therefore
encloses the factored light block for every nonzero theta in that interval.
Rump's criterion then proves the factor nonsingular without sampling or a
small-angle cutoff fit.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


origin = load_module(
    "gate761b_neutral_ir_origin_dependency",
    AUDIT_DIR / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py",
)
interval = origin.interval
Ball = interval.Ball
iv = interval.iv

# Exact Wilson-reflection signs in the native X24 ordering.  Direct
# substitution in the frozen real-map formula gives X(-theta)=E X(theta) E.
# All six LIGHT signs are +1, so the induced Schur block obeys S(-theta)=S(theta).
REFLECTION_SIGNS = np.array(
    [1, 1, 1, -1, 1, 1, 1, 1, 1, -1, -1, -1,
     1, 1, 1, -1, 1, 1, 1, 1, 1, -1, -1, -1],
    dtype=float,
)


@dataclass(frozen=True)
class Jet2:
    v: Ball
    d1: Ball
    d2: Ball


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def constant(value: Ball) -> Jet2:
    return Jet2(value, interval.zeros(*value.c.shape), interval.zeros(*value.c.shape))


def add(left: Jet2, right: Jet2) -> Jet2:
    return Jet2(
        interval.add(left.v, right.v),
        interval.add(left.d1, right.d1),
        interval.add(left.d2, right.d2),
    )


def negate(value: Jet2) -> Jet2:
    return Jet2(
        interval.negate(value.v),
        interval.negate(value.d1),
        interval.negate(value.d2),
    )


def subtract(left: Jet2, right: Jet2) -> Jet2:
    return add(left, negate(right))


def transpose(value: Jet2) -> Jet2:
    return Jet2(
        interval.transpose(value.v),
        interval.transpose(value.d1),
        interval.transpose(value.d2),
    )


def conjugate(value: Jet2) -> Jet2:
    return Jet2(
        interval.conjugate(value.v),
        interval.conjugate(value.d1),
        interval.conjugate(value.d2),
    )


def scale(value: Jet2, scalar: float) -> Jet2:
    scalar_ball = interval.point(np.array([[complex(scalar)]], dtype=complex))
    return Jet2(
        interval.scalar_multiply(scalar_ball, value.v),
        interval.scalar_multiply(scalar_ball, value.d1),
        interval.scalar_multiply(scalar_ball, value.d2),
    )


def matmul(left: Jet2, right: Jet2) -> Jet2:
    first = interval.add(
        interval.matmul(left.d1, right.v),
        interval.matmul(left.v, right.d1),
    )
    mixed = interval.matmul(left.d1, right.d1)
    second = interval.add(
        interval.add(
            interval.matmul(left.d2, right.v),
            interval.scalar_multiply(
                interval.point(np.array([[2.0]], dtype=complex)), mixed
            ),
        ),
        interval.matmul(left.v, right.d2),
    )
    return Jet2(interval.matmul(left.v, right.v), first, second)


def block(rows: list[list[Jet2]]) -> Jet2:
    return Jet2(
        interval.block([[entry.v for entry in row] for row in rows]),
        interval.block([[entry.d1 for entry in row] for row in rows]),
        interval.block([[entry.d2 for entry in row] for row in rows]),
    )


def block_diagonal(*values: Jet2) -> Jet2:
    return Jet2(
        interval.block_diagonal(*(value.v for value in values)),
        interval.block_diagonal(*(value.d1 for value in values)),
        interval.block_diagonal(*(value.d2 for value in values)),
    )


def sliced(value: Jet2, rows: slice | list[int], columns: slice | list[int]) -> Jet2:
    if isinstance(rows, list) and isinstance(columns, list):
        index = np.ix_(rows, columns)
        return Jet2(
            Ball(value.v.c[index], value.v.r[index]),
            Ball(value.d1.c[index], value.d1.r[index]),
            Ball(value.d2.c[index], value.d2.r[index]),
        )
    return Jet2(
        Ball(value.v.c[rows, columns], value.v.r[rows, columns]),
        Ball(value.d1.c[rows, columns], value.d1.r[rows, columns]),
        Ball(value.d2.c[rows, columns], value.d2.r[rows, columns]),
    )


def scalar_times_identity(value: Jet2, dimension: int) -> Jet2:
    identity = interval.identity(dimension)
    return Jet2(
        interval.scalar_multiply(value.v, identity),
        interval.scalar_multiply(value.d1, identity),
        interval.scalar_multiply(value.d2, identity),
    )


def theta_sine_cosine(theta0: float, theta1: float) -> tuple[Jet2, Jet2]:
    theta = interval.interval_argument(theta0, theta1)
    two = interval.interval_constant(2.0)
    four = interval.interval_constant(4.0)
    half = theta / two
    sine = iv.sin(half)
    cosine = iv.cos(half)
    cosine_jet = Jet2(
        interval.real_interval_ball(cosine),
        interval.real_interval_ball(-sine / two),
        interval.real_interval_ball(-cosine / four),
    )
    sine_jet = Jet2(
        interval.real_interval_ball(sine),
        interval.real_interval_ball(cosine / two),
        interval.real_interval_ball(-sine / four),
    )
    return sine_jet, cosine_jet


def polarized_nd(value: Jet2) -> tuple[Jet2, Jet2]:
    dimension = value.v.c.shape[0] // 2
    # At q=0 the far kinetic term q Z vanishes identically, so N=T21,D=T22.
    return (
        sliced(value, slice(dimension, None), slice(0, dimension)),
        sliced(value, slice(dimension, None), slice(dimension, None)),
    )


def q_zero_edge_nd_jet(
    theta0: float,
    theta1: float,
    configuration: dict[str, Any],
) -> tuple[Jet2, Jet2]:
    high_n: list[Jet2] = []
    high_d: list[Jet2] = []
    for species, chirality in (("Psi_L", "L"), ("Psi_R", "R")):
        raw = constant(
            origin.origin_transfer_ball(
                0.0,
                0.0,
                configuration[f"M_{species}"],
                configuration["short_length"],
            )
        )
        if chirality == "L":
            p_junction = constant(interval.left_polarization(-1))
            p_far = constant(interval.left_polarization(+1))
        else:
            p_junction = constant(interval.right_polarization(-1))
            p_far = constant(interval.right_polarization(+1))
        polarized = matmul(matmul(p_far, raw), conjugate(transpose(p_junction)))
        n_piece, d_piece = polarized_nd(polarized)
        high_n.append(n_piece)
        high_d.append(d_piece)

    raw_one = constant(
        origin.origin_transfer_ball(
            0.0,
            0.0,
            configuration["M_Lm"],
            configuration["long_length"],
        )
    )
    a = sliced(raw_one, slice(0, 3), slice(0, 3))
    b = sliced(raw_one, slice(0, 3), slice(3, None))
    c = sliced(raw_one, slice(3, None), slice(0, 3))
    d = sliced(raw_one, slice(3, None), slice(3, None))
    zero3 = constant(interval.zeros(3, 3))
    raw_long = block(
        [
            [a, zero3, b, zero3],
            [zero3, a, zero3, b],
            [c, zero3, d, zero3],
            [zero3, c, zero3, d],
        ]
    )
    sine, cosine = theta_sine_cosine(theta0, theta1)
    c_eye = scalar_times_identity(cosine, 3)
    s_eye = scalar_times_identity(sine, 3)
    zero = constant(interval.zeros(3, 3))
    u_kron = block([[c_eye, s_eye], [negate(s_eye), c_eye]])
    wilson = block_diagonal(u_kron, u_kron)

    eye_np = np.eye(3, dtype=complex)
    zero_np = np.zeros_like(eye_np)
    p_junction = constant(
        interval.point(
            np.block(
                [
                    [zero_np, zero_np, eye_np, zero_np],
                    [zero_np, eye_np, zero_np, zero_np],
                    [eye_np, zero_np, zero_np, zero_np],
                    [zero_np, zero_np, zero_np, -eye_np],
                ]
            )
        )
    )
    p_far_bare = constant(
        interval.point(
            np.block(
                [
                    [eye_np, zero_np, zero_np, zero_np],
                    [zero_np, zero_np, zero_np, eye_np],
                    [zero_np, zero_np, eye_np, zero_np],
                    [zero_np, -eye_np, zero_np, zero_np],
                ]
            )
        )
    )
    p_far = matmul(p_far_bare, wilson)
    long_polarized = matmul(
        matmul(p_far, raw_long), conjugate(transpose(p_junction))
    )
    long_n, long_d = polarized_nd(long_polarized)
    return (
        block_diagonal(*high_n, long_n),
        block_diagonal(*high_d, long_d),
    )


def q_zero_x24_jet(
    theta0: float,
    theta1: float,
    configuration: dict[str, Any],
) -> Jet2:
    n_matrix, d_matrix = q_zero_edge_nd_jet(theta0, theta1, configuration)
    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = constant(interval.point(p_np))
    q = constant(interval.point(q_np))
    dt = transpose(d_matrix)
    r11 = add(q, matmul(matmul(p, dt), p))
    r12 = matmul(matmul(p, dt), q)
    r21 = matmul(matmul(q, dt), p)
    r22 = add(p, matmul(matmul(q, dt), q))
    r_first = block([[r11, r12], [r21, r22]])
    r_second = block([[r11, negate(r12)], [negate(r21), r22]])
    s_first = block([[q, p], [p, q]])
    s_second = block([[q, negate(p)], [negate(p), q]])
    zero12 = constant(interval.zeros(12, 12))
    bulk_raw = block(
        [[zero12, transpose(n_matrix)], [negate(n_matrix), zero12]]
    )
    bulk = matmul(matmul(transpose(s_first), bulk_raw), s_second)
    mass = interval.point(interval.local_mass(configuration))
    zero_kinetic = interval.zeros(12, 12)
    junction = constant(
        interval.block(
            [[mass, zero_kinetic], [zero_kinetic, interval.conjugate(mass)]]
        )
    )
    local_cap = matmul(matmul(transpose(r_first), junction), r_second)
    return add(bulk, local_cap)


def positive_solve(denominator: Ball, numerator: Ball) -> tuple[Ball | None, float]:
    return interval.solve_left_ball(denominator, interval.negate(numerator))


def solve_jet(denominator: Jet2, numerator: Jet2) -> tuple[Jet2 | None, float]:
    value, rho0 = positive_solve(denominator.v, numerator.v)
    if value is None:
        return None, rho0
    first_rhs = interval.subtract(
        numerator.d1, interval.matmul(denominator.d1, value)
    )
    first, rho1 = positive_solve(denominator.v, first_rhs)
    if first is None:
        return None, max(rho0, rho1)
    two = interval.point(np.array([[2.0]], dtype=complex))
    second_rhs = interval.subtract(
        interval.subtract(
            numerator.d2, interval.matmul(denominator.d2, value)
        ),
        interval.scalar_multiply(
            two, interval.matmul(denominator.d1, first)
        ),
    )
    second, rho2 = positive_solve(denominator.v, second_rhs)
    if second is None:
        return None, max(rho0, rho1, rho2)
    return Jet2(value, first, second), max(rho0, rho1, rho2)


def light_schur_jet(value: Jet2) -> tuple[Jet2 | None, float]:
    hh = sliced(value, origin.HEAVY, origin.HEAVY)
    hl = sliced(value, origin.HEAVY, origin.LIGHT)
    lh = sliced(value, origin.LIGHT, origin.HEAVY)
    ll = sliced(value, origin.LIGHT, origin.LIGHT)
    solved, rho = solve_jet(hh, hl)
    if solved is None:
        return None, rho
    return subtract(ll, matmul(lh, solved)), rho


def half_ball(value: Ball) -> Ball:
    scalar = interval.point(np.array([[0.5]], dtype=complex))
    return interval.scalar_multiply(scalar, value)


def main() -> None:
    iv.dps = 50
    neutral_path = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    origin_path = AUDIT_DIR / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py"
    neutral = load_module("gate761b_neutral_factored", neutral_path)
    parent = load_module("gate761b_neutral_factored_parent", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)

    theta_max = 0.01
    full_jet = q_zero_x24_jet(0.0, theta_max, configuration)
    schur, heavy_rho = light_schur_jet(full_jet)
    if schur is None:
        raise RuntimeError(f"heavy Schur pivot failed with rho={heavy_rho}")
    factored = half_ball(schur.d2)
    factor_rho, factor_condition, factor_margin = interval.rump_bound(factored)

    origin_jet = q_zero_x24_jet(0.0, 0.0, configuration)
    origin_schur, origin_heavy_rho = light_schur_jet(origin_jet)
    if origin_schur is None:
        raise RuntimeError("origin Schur pivot failed")
    zero_value_contained = bool(
        np.all(np.abs(origin_schur.v.c) <= origin_schur.v.r)
    )
    zero_first_contained = bool(
        np.all(np.abs(origin_schur.d1.c) <= origin_schur.d1.r)
    )

    probes: list[dict[str, Any]] = []
    all_contained = True
    for theta in (1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3, 0.003, 0.007, 0.01):
        point_matrix = origin.point_x24(
            0.0, theta, configuration, neutral, parent
        )
        point_factor = origin.schur_light(point_matrix) / (theta * theta)
        slack = factored.r - np.abs(point_factor - factored.c)
        contained = bool(np.all(slack >= 0.0))
        all_contained = all_contained and contained
        probes.append(
            {
                "theta": theta,
                "contained": contained,
                "minimum_slack": float(np.min(slack)),
                "minimum_singular_value": float(
                    np.linalg.svd(point_factor, compute_uv=False)[-1]
                ),
            }
        )

    reflection = np.diag(REFLECTION_SIGNS.astype(complex))
    reflection_residuals: list[dict[str, float]] = []
    for theta in (0.001, 0.01, 0.1, 0.7, math.pi):
        positive = origin.point_x24(0.0, theta, configuration, neutral, parent)
        negative = origin.point_x24(0.0, -theta, configuration, neutral, parent)
        residual = float(
            np.linalg.norm(negative - reflection @ positive @ reflection, ord=np.inf)
        )
        reflection_residuals.append({"theta": theta, "residual_infinity": residual})
    reflection_validation = bool(
        all(entry["residual_infinity"] == 0.0 for entry in reflection_residuals)
        and np.all(REFLECTION_SIGNS[origin.LIGHT] == 1.0)
    )

    complete = bool(
        heavy_rho < 0.90
        and factor_rho < interval.RUMP_CEILING
        and zero_value_contained
        and zero_first_contained
        and all_contained
        and reflection_validation
    )
    payload = {
        "result": (
            "CERTIFIED-Q0-SMALL-ANGLE-THETA2-FACTORED-SCHUR-NONSINGULAR"
            if complete
            else "Q0-SMALL-ANGLE-FACTORIZATION-UNRESOLVED"
        ),
        "freeze": {
            "card_changes": 0,
            "threshold_changes": 0,
            "canonical_edits": 0,
        },
        "theorem": {
            "domain": {"q": 0.0, "theta": [0.0, theta_max]},
            "identity": "S(theta)/theta^2 = integral_0^1 (1-t) S''(t theta) dt",
            "origin_S_zero_contained": zero_value_contained,
            "origin_S_first_derivative_zero_contained": zero_first_contained,
            "exact_reflection_identity": "X(-theta)=E X(theta) E",
            "reflection_signs_X24": REFLECTION_SIGNS.astype(int).tolist(),
            "all_light_reflection_signs_positive": bool(
                np.all(REFLECTION_SIGNS[origin.LIGHT] == 1.0)
            ),
            "reflection_forces_light_schur_even": reflection_validation,
            "reflection_validation_probes": reflection_residuals,
            "maximum_heavy_pivot_rho": heavy_rho,
            "factored_light_schur_rump_rho": factor_rho,
            "factored_light_schur_condition_infinity": factor_condition,
            "factored_light_schur_midpoint_relative_margin": factor_margin,
            "complete": complete,
            "conclusion": (
                "S(theta) is nonsingular for every 0<theta<=0.01"
                if complete
                else "no theorem"
            ),
        },
        "validation_probes": probes,
        "scope": {
            "q_zero_origin_factor_neighbourhood_complete": complete,
            "two_variable_q_theta_factor_neighbourhood_complete": False,
            "punctured_domain_zero_exclusion_complete": False,
            "eta_or_pfaffian_orientation": False,
            "minkowski_residues": False,
            "gate_761_reentry_licensed": False,
        },
        "hashes": {
            card_path.name: sha256(card_path),
            neutral_path.name: sha256(neutral_path),
            parent_path.name: sha256(parent_path),
            origin_path.name: sha256(origin_path),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
    }
    output_path = AUDIT_DIR / "GATE761B_NEUTRAL_IR_FACTORED_SCHUR_RESULT.json"
    output_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
    if not complete:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
