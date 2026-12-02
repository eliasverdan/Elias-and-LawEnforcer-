#!/usr/bin/env python3
"""Uniform ultraviolet zero-exclusion certificate for the neutral Card.

The half-line ``q >= Q`` is compactified by ``s=1/q``.  After dividing the
exact reduced 24 by 24 block by q, the junction kinetic term is constant and
the mass and boundary response carry one factor of s.  The rescaled transfer
functions extend continuously to s=0:

    g_i = sqrt(1 + m_i^2 s^2),
    m_i/kappa_i = m_i s/g_i,
    q/kappa_i = 1/g_i,
    exp(a_j-a_i) = exp(ell*(m_j^2-m_i^2)*s/(g_j+g_i)).

The common ``exp(a_i)`` factor has already been removed exactly.  The small
remainder ``r_i=exp(-2 ell kappa_i)`` is enclosed by
``0 <= r_i <= exp(-2 ell sqrt(s_max^-2+m_i^2))`` on every s box, including
the endpoint s=0.  Thus no infinite interval or numerical extrapolation is
used.

This is a noncanonical no-fit audit.  It changes no Card coordinate or
threshold and uses only the derived native lower-Majorana minus sign.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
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


base = load_module(
    "gate761a_neutral_uv_interval_base",
    AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py",
)
Ball = base.Ball
iv = base.iv


@dataclass(frozen=True)
class UVBox:
    s0: float
    s1: float
    t0: float
    t1: float
    depth: int

    @property
    def s_width(self) -> float:
        return self.s1 - self.s0

    @property
    def t_width(self) -> float:
        return self.t1 - self.t0

    def area_fraction(self, s_max: float, t_max: float) -> float:
        return (self.s_width / s_max) * (self.t_width / t_max)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def scalar(value: Any) -> Ball:
    return base.real_interval_ball(value)


def uv_transfer_ball(
    box_value: UVBox,
    masses: np.ndarray,
    length: float,
) -> tuple[Ball, list[tuple[Any, Any]]]:
    s = base.interval_argument(box_value.s0, box_value.s1)
    length_iv = base.interval_constant(float(length))
    one = base.interval_constant(1.0)
    two = base.interval_constant(2.0)
    c_values: list[Ball] = []
    ms_values: list[Ball] = []
    ps_values: list[Ball] = []
    g_data: list[tuple[Any, Any]] = []
    for raw_mass in np.diag(masses).real:
        mass = base.interval_constant(float(raw_mass))
        g = iv.sqrt(one + mass * mass * s * s)
        # r increases with s.  The lower bound is zero exactly at s=0;
        # otherwise both endpoint bounds are evaluated outwardly.
        s_upper = base.interval_constant(float(box_value.s1))
        if box_value.s1 == 0.0:
            r_lower = 0.0
            r_upper = 0.0
        else:
            kappa_lower = iv.sqrt(one / (s_upper * s_upper) + mass * mass)
            r_at_upper = iv.exp(-two * length_iv * kappa_lower)
            r_upper = float(np.nextafter(float(r_at_upper.b), math.inf))
            if box_value.s0 == 0.0:
                r_lower = 0.0
            else:
                s_lower = base.interval_constant(float(box_value.s0))
                kappa_upper = iv.sqrt(one / (s_lower * s_lower) + mass * mass)
                r_at_lower = iv.exp(-two * length_iv * kappa_upper)
                r_lower = float(np.nextafter(float(r_at_lower.a), -math.inf))
        remainder = base.interval_argument(r_lower, r_upper)
        c_hat = (one + remainder) / two
        common = (one - remainder) / two
        c_values.append(scalar(c_hat))
        ms_values.append(scalar((mass * s / g) * common))
        ps_values.append(scalar(common / g))
        g_data.append((g, mass))
    c_matrix = base.diagonal_from_scalars(c_values)
    ms_matrix = base.diagonal_from_scalars(ms_values)
    ps_matrix = base.diagonal_from_scalars(ps_values)
    transfer = base.block(
        [
            [base.add(c_matrix, ms_matrix), ps_matrix],
            [ps_matrix, base.subtract(c_matrix, ms_matrix)],
        ]
    )
    return transfer, g_data


def uv_nd(
    polarized: Ball,
    box_value: UVBox,
    far_kinetic: np.ndarray,
) -> tuple[Ball, Ball]:
    dimension = polarized.c.shape[0] // 2
    t11 = Ball(polarized.c[:dimension, :dimension], polarized.r[:dimension, :dimension])
    t12 = Ball(polarized.c[:dimension, dimension:], polarized.r[:dimension, dimension:])
    t21 = Ball(polarized.c[dimension:, :dimension], polarized.r[dimension:, :dimension])
    t22 = Ball(polarized.c[dimension:, dimension:], polarized.r[dimension:, dimension:])
    z = base.point(far_kinetic)
    s_ball = base.real_box_ball(box_value.s0, box_value.s1)
    return (
        base.add(base.matmul(z, t11), base.scalar_multiply(s_ball, t21)),
        base.add(base.matmul(z, t12), base.scalar_multiply(s_ball, t22)),
    )


def ratio_ball(
    box_value: UVBox,
    g_data: list[tuple[Any, Any]],
    length: float,
) -> Ball:
    s = base.interval_argument(box_value.s0, box_value.s1)
    length_iv = base.interval_constant(float(length))
    dimension = len(g_data)
    center = np.zeros((dimension, dimension), dtype=complex)
    radius = np.zeros((dimension, dimension), dtype=float)
    for row in range(dimension):
        g_i, mass_i = g_data[row]
        for column in range(dimension):
            g_j, mass_j = g_data[column]
            difference = (
                length_iv
                * (mass_j * mass_j - mass_i * mass_i)
                * s
                / (g_j + g_i)
            )
            value = scalar(iv.exp(difference))
            center[row, column] = value.c[0, 0]
            radius[row, column] = value.r[0, 0]
    return Ball(center, base._inflate(radius))


def hadamard(a: Ball, b: Ball) -> Ball:
    center = a.c * b.c
    gamma_argument = 8.0 * base.UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    radius = (
        np.abs(a.c) * b.r
        + np.abs(b.c) * a.r
        + a.r * b.r
        + gamma * np.abs(a.c) * np.abs(b.c)
        + base.TINY_GUARD
    )
    return Ball(center, base._inflate(radius))


def response_piece(
    n_hat: Ball,
    d_hat: Ball,
    ratio: Ball,
) -> tuple[Ball | None, float]:
    response_hat, d_rho = base.solve_left_ball(d_hat, n_hat)
    if response_hat is None:
        return None, d_rho
    return hadamard(response_hat, ratio), d_rho


def uv_edge_response(
    box_value: UVBox,
    configuration: dict[str, Any],
) -> tuple[Ball | None, float]:
    responses: list[Ball] = []
    maximum_d_rho = 0.0
    for species, chirality, far_key in (
        ("Psi_L", "L", "Z_short_PsiL"),
        ("Psi_R", "R", "Z_short_PsiR"),
    ):
        raw, g_data = uv_transfer_ball(
            box_value,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if chirality == "L":
            p_junction = base.left_polarization(-1)
            p_far = base.left_polarization(+1)
        else:
            p_junction = base.right_polarization(-1)
            p_far = base.right_polarization(+1)
        polarized = base.matmul(
            base.matmul(p_far, raw), base.conjugate(base.transpose(p_junction))
        )
        n_hat, d_hat = uv_nd(polarized, box_value, configuration[far_key])
        response, d_rho = response_piece(
            n_hat,
            d_hat,
            ratio_ball(box_value, g_data, configuration["short_length"]),
        )
        maximum_d_rho = max(maximum_d_rho, d_rho)
        if response is None:
            return None, maximum_d_rho
        responses.append(response)

    raw_one, g_data = uv_transfer_ball(
        box_value, configuration["M_Lm"], configuration["long_length"]
    )
    a = Ball(raw_one.c[:3, :3], raw_one.r[:3, :3])
    b = Ball(raw_one.c[:3, 3:], raw_one.r[:3, 3:])
    c = Ball(raw_one.c[3:, :3], raw_one.r[3:, :3])
    d = Ball(raw_one.c[3:, 3:], raw_one.r[3:, 3:])
    zero = base.zeros(3, 3)
    raw = base.block(
        [[a, zero, b, zero], [zero, a, zero, b], [c, zero, d, zero], [zero, c, zero, d]]
    )
    p_junction, p_far = base.long_polarizations_ball(box_value.t0, box_value.t1)
    polarized = base.matmul(
        base.matmul(p_far, raw), base.conjugate(base.transpose(p_junction))
    )
    far = base.block_diagonal(
        base.point(configuration["Z_long_Lm_2_1"]),
        base.point(configuration["Z_long_Lm_1_2"]),
    )
    n_hat, d_hat = uv_nd(polarized, box_value, far.c)
    repeated_g = g_data + g_data
    response, d_rho = response_piece(
        n_hat,
        d_hat,
        ratio_ball(box_value, repeated_g, configuration["long_length"]),
    )
    maximum_d_rho = max(maximum_d_rho, d_rho)
    if response is None:
        return None, maximum_d_rho
    responses.append(response)
    return base.block_diagonal(*responses), maximum_d_rho


def uv_normalized_x(
    box_value: UVBox,
    configuration: dict[str, Any],
) -> tuple[Ball | None, float]:
    response, d_rho = uv_edge_response(box_value, configuration)
    if response is None:
        return None, d_rho
    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = base.point(p_np)
    q = base.point(q_np)
    s_first = base.block([[q, p], [p, q]])
    s_second = base.block([[q, base.negate(p)], [base.negate(p), q]])
    bulk_raw = base.block(
        [[base.zeros(12, 12), base.negate(base.transpose(response))], [response, base.zeros(12, 12)]]
    )
    bulk = base.matmul(base.matmul(base.transpose(s_first), bulk_raw), s_second)
    s_ball = base.real_box_ball(box_value.s0, box_value.s1)
    kinetic = base.point(base.local_kinetic_base(configuration))
    mass = base.scalar_multiply(s_ball, base.point(base.local_mass(configuration)))
    junction = base.block(
        [[mass, base.negate(base.transpose(kinetic))], [kinetic, base.conjugate(mass)]]
    )
    return base.add(base.scalar_multiply(s_ball, bulk), junction), d_rho


def validate_formula(
    neutral: Any,
    parent: Any,
    configuration: dict[str, Any],
) -> dict[str, Any]:
    probes = ((8.0, 0.0), (8.0, math.pi), (11.0, 0.7), (20.0, 1.17), (100.0, math.pi))
    entries: list[dict[str, Any]] = []
    passed = True
    for q_value, theta in probes:
        enclosure, d_rho = uv_normalized_x(
            UVBox(1.0 / q_value, 1.0 / q_value, theta, theta, 0),
            configuration,
        )
        parts = neutral.nambu_parts(q_value, theta, configuration, parent)
        reduced = parts["A_reduced"]
        permuted = reduced[np.ix_(base.FIRST + base.SECOND, base.FIRST + base.SECOND)]
        reference = permuted[:24, 24:] / q_value
        if enclosure is None:
            contained = False
            maximum_error = math.inf
            minimum_slack = -math.inf
        else:
            error = np.abs(reference - enclosure.c)
            slack = enclosure.r - error
            contained = bool(np.all(slack >= 0.0))
            maximum_error = float(np.max(error))
            minimum_slack = float(np.min(slack))
        passed = passed and contained
        entries.append({
            "q": q_value,
            "theta": theta,
            "contained": contained,
            "maximum_absolute_formula_error": maximum_error,
            "minimum_enclosure_slack": minimum_slack,
            "D_rump_rho": d_rho,
        })

    # The compactification endpoint must reduce exactly to the fixed
    # junction kinetic block, independently of theta.
    endpoint, endpoint_d_rho = uv_normalized_x(UVBox(0.0, 0.0, 0.0, 0.0, 0), configuration)
    kinetic = base.local_kinetic_base(configuration)
    expected = np.block(
        [[np.zeros_like(kinetic), -kinetic.T], [kinetic, np.zeros_like(kinetic)]]
    )
    if endpoint is None:
        endpoint_contained = False
        endpoint_error = math.inf
        endpoint_slack = -math.inf
    else:
        difference = np.abs(expected - endpoint.c)
        slack = endpoint.r - difference
        endpoint_contained = bool(np.all(slack >= 0.0))
        endpoint_error = float(np.max(difference))
        endpoint_slack = float(np.min(slack))
    passed = passed and endpoint_contained
    return {
        "pass": passed,
        "finite_q_probes": entries,
        "s_zero_endpoint": {
            "contained": endpoint_contained,
            "maximum_absolute_formula_error": endpoint_error,
            "minimum_enclosure_slack": endpoint_slack,
            "D_rump_rho": endpoint_d_rho,
            "kinetic_minimum_singular_value": float(np.linalg.svd(kinetic, compute_uv=False)[-1]),
        },
    }


def split_box(box_value: UVBox, s_max: float, t_max: float) -> tuple[UVBox, UVBox]:
    if box_value.s_width / s_max >= box_value.t_width / t_max:
        midpoint = 0.5 * box_value.s0 + 0.5 * box_value.s1
        return (
            UVBox(box_value.s0, midpoint, box_value.t0, box_value.t1, box_value.depth + 1),
            UVBox(midpoint, box_value.s1, box_value.t0, box_value.t1, box_value.depth + 1),
        )
    midpoint = 0.5 * box_value.t0 + 0.5 * box_value.t1
    return (
        UVBox(box_value.s0, box_value.s1, box_value.t0, midpoint, box_value.depth + 1),
        UVBox(box_value.s0, box_value.s1, midpoint, box_value.t1, box_value.depth + 1),
    )


def certify(
    configuration: dict[str, Any],
    *,
    q_uv: float,
    s_parts: int,
    theta_parts: int,
    max_depth: int,
    max_boxes: int,
    progress_every: int,
) -> dict[str, Any]:
    s_max = 1.0 / q_uv
    t_max = float(np.nextafter(math.pi, math.inf))
    s_edges = np.linspace(0.0, s_max, s_parts + 1)
    t_edges = np.linspace(0.0, t_max, theta_parts + 1)
    queue: list[tuple[float, int, UVBox]] = []
    serial = 0
    for i in range(s_parts):
        for j in range(theta_parts):
            candidate = UVBox(
                float(s_edges[i]), float(s_edges[i + 1]),
                float(t_edges[j]), float(t_edges[j + 1]), 0,
            )
            heapq.heappush(queue, (-candidate.area_fraction(s_max, t_max), serial, candidate))
            serial += 1
    certified_area = 0.0
    certified_count = 0
    unresolved: list[dict[str, Any]] = []
    maximum_rho = 0.0
    maximum_d_rho = 0.0
    minimum_margin = math.inf
    evaluated = 0
    started = time.perf_counter()
    while queue:
        _, _, candidate = heapq.heappop(queue)
        enclosure, d_rho = uv_normalized_x(candidate, configuration)
        if enclosure is None:
            rho, condition, margin = math.inf, math.inf, 0.0
        else:
            rho, condition, margin = base.rump_bound(enclosure)
        evaluated += 1
        area = candidate.area_fraction(s_max, t_max)
        if rho < base.RUMP_CEILING:
            certified_area += area
            certified_count += 1
            maximum_rho = max(maximum_rho, rho)
            maximum_d_rho = max(maximum_d_rho, d_rho)
            minimum_margin = min(minimum_margin, margin)
        elif candidate.depth >= max_depth:
            unresolved.append({
                "s0": candidate.s0, "s1": candidate.s1,
                "theta0": candidate.t0, "theta1": candidate.t1,
                "depth": candidate.depth, "area_fraction": area,
                "rump_rho": rho, "D_rump_rho": d_rho,
                "condition_infinity": condition, "relative_margin": margin,
                "stop_reason": "max_depth",
            })
        else:
            left, right = split_box(candidate, s_max, t_max)
            heapq.heappush(queue, (-left.area_fraction(s_max, t_max), serial, left)); serial += 1
            heapq.heappush(queue, (-right.area_fraction(s_max, t_max), serial, right)); serial += 1
        if progress_every and evaluated % progress_every == 0:
            print(f"progress evaluated={evaluated} queue={len(queue)} certified_area={certified_area:.12f} unresolved={len(unresolved)} elapsed_s={time.perf_counter()-started:.1f}", flush=True)
        if evaluated >= max_boxes and queue:
            while queue:
                _, _, pending = heapq.heappop(queue)
                unresolved.append({
                    "s0": pending.s0, "s1": pending.s1,
                    "theta0": pending.t0, "theta1": pending.t1,
                    "depth": pending.depth,
                    "area_fraction": pending.area_fraction(s_max, t_max),
                    "rump_rho": None, "D_rump_rho": None,
                    "condition_infinity": None, "relative_margin": None,
                    "stop_reason": "hard_evaluation_budget",
                })
            break
    unresolved_area = sum(float(entry["area_fraction"]) for entry in unresolved)
    complete = not unresolved and certified_area >= 1.0 - 1.0e-12
    return {
        "status": "CERTIFIED-UNIFORM-UV-ZERO-FREE" if complete else "PARTIAL-UV-CERTIFICATE",
        "complete": complete,
        "domain": {"q": [q_uv, "infinity"], "s": [0.0, s_max], "theta": [0.0, math.pi]},
        "method": "s=1/q compactification of exact rescaled reduced 24x24 block",
        "partition": {
            "s_parts": s_parts, "theta_parts": theta_parts,
            "max_depth": max_depth, "max_boxes": max_boxes,
            "evaluated_boxes": evaluated,
            "certified_leaf_boxes": certified_count,
            "certified_area_fraction": certified_area,
            "unresolved_leaf_boxes": len(unresolved),
            "unresolved_area_fraction": unresolved_area,
            "maximum_certified_rump_rho": maximum_rho,
            "maximum_D_chart_rump_rho": maximum_d_rho,
            "minimum_midpoint_relative_margin": minimum_margin if certified_count else None,
            "area_balance_residual": abs(certified_area + unresolved_area - 1.0),
            "elapsed_seconds": time.perf_counter() - started,
        },
        "unresolved_boxes": unresolved,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--q-uv", type=float, default=8.0)
    parser.add_argument("--s-parts", type=int, default=16)
    parser.add_argument("--theta-parts", type=int, default=64)
    parser.add_argument("--max-depth", type=int, default=16)
    parser.add_argument("--max-boxes", type=int, default=100000)
    parser.add_argument("--progress-every", type=int, default=1000)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--summary-only", action="store_true")
    arguments = parser.parse_args()
    if arguments.q_uv <= 0.0:
        raise ValueError("q_uv must be positive")

    iv.dps = 40
    neutral_path = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    neutral = load_module("gate761a_neutral_uv", neutral_path)
    parent = load_module("gate761a_neutral_uv_parent", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    base.corrected_local_ledger(neutral)
    validation = validate_formula(neutral, parent, configuration)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))
    result = certify(
        configuration,
        q_uv=arguments.q_uv,
        s_parts=arguments.s_parts,
        theta_parts=arguments.theta_parts,
        max_depth=arguments.max_depth,
        max_boxes=arguments.max_boxes,
        progress_every=arguments.progress_every,
    )
    payload = {
        "result": result["status"],
        "freeze": {"card_changes": 0, "threshold_changes": 0, "canonical_edits": 0},
        "formula_validation": validation,
        "certificate": result,
        "hashes": {
            card_path.name: sha256(card_path),
            neutral_path.name: sha256(neutral_path),
            parent_path.name: sha256(parent_path),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
        "scope": {"eta_or_pfaffian_orientation": False, "minkowski_residues": False, "gate_761_reentry_licensed": False},
    }
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)
    if arguments.output:
        arguments.output.write_text(rendered + "\n", encoding="utf-8")
    if arguments.summary_only:
        print(json.dumps({"result": payload["result"], "partition": result["partition"], "hashes": payload["hashes"]}, indent=2, sort_keys=True))
    else:
        print(rendered)
    if not result["complete"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
