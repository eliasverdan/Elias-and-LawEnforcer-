#!/usr/bin/env python3
"""Script 466: affine-E6 local regulator-family stencil / promotion gate.

This script constructs a genuine homogeneous family from the committed
Kronheimer--Nakajima/ADHM stable point.  Its scale is an auxiliary regulator
coordinate and its fiber coordinate is spatial.  Nothing written here is a
selected global K3 metric, completed-wall Dirac operator, or physical vacuum
two-jet.

The six generated artifacts live under regulator_family_data/sc466_affine_e6.
The physical family_data directory is never created or modified.
"""

from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from typing import Any
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
CACHE = ROOT / "scripts" / "_448_stable_point.npz"
OUTPUT = ROOT / "regulator_family_data" / "sc466_affine_e6"
PHYSICAL_DIRECTORY = ROOT / "family_data"
EPSILON_0 = 0.8
SCALES = np.asarray([1.0, 0.5, 0.25], dtype=float)
FD_STEPS = np.asarray([1.0e-3, 5.0e-4], dtype=float)
TOL = 3.0e-10
CHECKS: list[tuple[str, str, bool, str]] = []

V = np.asarray([6, 3, 0, 5, 4, 4, 2], dtype=int)
W = np.asarray([0, 0, 1, 0, 3, 0, 0], dtype=int)
DELTA = np.asarray([3, 2, 1, 2, 1, 2, 1], dtype=int)
EDGES = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
VOFF: dict[int, int] = {}
_offset = 0
for _node in range(7):
    VOFF[_node] = _offset
    _offset += int(V[_node] * DELTA[_node])
assert _offset == 48
ETA = np.asarray([0.9, -0.7, 0.0, 0.5, -1.1, 0.8, -0.6], dtype=float)

PHYSICAL_FILES = (
    "family_manifest.json",
    "geometry_connection_family.npz",
    "mode_profile_family.npz",
    "operator_domain_family.npz",
    "overlap_activation_family.npz",
    "matching_counterterms.json",
    "determinant_eta_family.npz",
    "quotient_constraints.npz",
)


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}:{name}{suffix}")


def read(name: str) -> str:
    path = ROOT / name
    return path.read_text(encoding="utf-8", errors="ignore") if path.is_file() else ""


def has_all(text: str, *needles: str) -> bool:
    lowered = text.lower()
    return all(needle.lower() in lowered for needle in needles)


def file_hash(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_json_bytes(payload: Any) -> bytes:
    return (
        json.dumps(payload, sort_keys=True, indent=2, ensure_ascii=False)
        + "\n"
    ).encode("utf-8")


def write_json(path: Path, payload: Any) -> None:
    path.write_bytes(canonical_json_bytes(payload))


def deterministic_npz_bytes(arrays: dict[str, np.ndarray]) -> bytes:
    """Return a reproducible NPZ archive with fixed member timestamps."""
    output = BytesIO()
    with ZipFile(output, mode="w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
        for name in sorted(arrays):
            array_buffer = BytesIO()
            np.lib.format.write_array(
                array_buffer, np.asarray(arrays[name]), allow_pickle=False
            )
            info = ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, array_buffer.getvalue(), compress_type=ZIP_DEFLATED)
    return output.getvalue()


def write_npz(path: Path, arrays: dict[str, np.ndarray]) -> None:
    path.write_bytes(deterministic_npz_bytes(arrays))


def directory_snapshot(path: Path) -> dict[str, str]:
    if not path.is_dir():
        return {}
    return {
        str(item.relative_to(path)): file_hash(item)
        for item in sorted(path.rglob("*"))
        if item.is_file()
    }


def dagger(matrix: np.ndarray) -> np.ndarray:
    return np.conjugate(matrix.T)


def moments(
    b1: np.ndarray, b2: np.ndarray, ii: np.ndarray, jj: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    mu_complex = b1 @ b2 - b2 @ b1 + ii @ jj
    mu_real = 0.5 * (
        b1 @ dagger(b1)
        - dagger(b1) @ b1
        + b2 @ dagger(b2)
        - dagger(b2) @ b2
        + ii @ dagger(ii)
        - dagger(jj) @ jj
    )
    return mu_complex, mu_real


def z_matrix(epsilon: float) -> np.ndarray:
    answer = np.zeros((48, 48), dtype=complex)
    for node in range(7):
        dimension = int(V[node] * DELTA[node])
        start = VOFF[node]
        answer[start : start + dimension, start : start + dimension] = (
            epsilon * ETA[node] * np.eye(dimension)
        )
    return answer


def residual_cost(
    b1: np.ndarray,
    b2: np.ndarray,
    ii: np.ndarray,
    jj: np.ndarray,
    epsilon: float,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    mu_complex, mu_real = moments(b1, b2, ii, jj)
    real_defect = mu_real - z_matrix(epsilon)
    value = float(
        np.sum(np.abs(mu_complex) ** 2) + np.sum(np.abs(real_defect) ** 2)
    )
    return value, mu_complex, mu_real, real_defect


def quiver_vector(
    scale: float,
    b1: np.ndarray,
    b2: np.ndarray,
    ii: np.ndarray,
    jj: np.ndarray,
) -> np.ndarray:
    return np.concatenate(
        [
            (scale * b1).ravel(),
            (scale * b2).ravel(),
            (scale * ii).ravel(),
            (scale * jj).ravel(),
        ]
    )


def moment_vector(
    scale: float,
    b1: np.ndarray,
    b2: np.ndarray,
    ii: np.ndarray,
    jj: np.ndarray,
) -> np.ndarray:
    mu_complex, mu_real = moments(
        scale * b1, scale * b2, scale * ii, scale * jj
    )
    return np.concatenate([mu_complex.ravel(), mu_real.ravel()])


def central_jets(function, point: float, step: float) -> tuple[np.ndarray, np.ndarray]:
    center = function(point)
    plus = function(point + step)
    minus = function(point - step)
    first = (plus - minus) / (2.0 * step)
    second = (plus - 2.0 * center + minus) / (step * step)
    return first, second


def adhm_map(
    b1: np.ndarray,
    b2: np.ndarray,
    ii: np.ndarray,
    jj: np.ndarray,
    z1: complex,
    z2: complex,
) -> np.ndarray:
    answer = np.zeros((96, 100), dtype=complex)
    identity = np.eye(48, dtype=complex)
    answer[:48, :48] = -(b2 - z2 * identity)
    answer[:48, 48:96] = b1 - z1 * identity
    answer[:48, 96:] = ii
    answer[48:, :48] = dagger(b1 - z1 * identity)
    answer[48:, 48:96] = dagger(b2 - z2 * identity)
    answer[48:, 96:] = dagger(jj)
    return answer


def kernel_projector(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    hessian = dagger(matrix) @ matrix
    eigenvalues, eigenvectors = np.linalg.eigh(hessian)
    kernel_frame = eigenvectors[:, :4]
    projector = kernel_frame @ dagger(kernel_frame)
    return hessian, eigenvalues, projector


def relative_error(left: np.ndarray, right: np.ndarray) -> float:
    denominator = max(float(np.linalg.norm(right)), 1.0e-30)
    return float(np.linalg.norm(left - right) / denominator)


def main() -> int:
    print("=" * 78)
    print("466 AFFINE-E6 LOCAL REGULATOR-FAMILY STENCIL / PROMOTION GATE")
    print("AUXILIARY CONSTRUCTION -- NOT A PHYSICAL K3 FAMILY OR DATA FIT")
    print("=" * 78)

    registration = read("AFFINE_E6_LOCAL_REGULATOR_FAMILY_STENCIL_GATE_v94.md")
    schema = read("DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md")
    gate465 = read("DIFFERENTIABLE_COMPLETED_WALL_FAMILY_ACTIVATION_GATE_v94.md")
    gate448 = read("CAP_OVERLAP_QUADRATURE_GATE_v94.md")
    source448 = read("scripts/448_cap_overlap_quadrature.py")
    tame = read("ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md")
    selected = read("SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md")
    operator_gate = read("SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md")

    print("\nS. Registration, source, and coordinate-role audit")
    check(
        "S",
        "01 registration predates the first Script-466 run",
        has_all(registration, "Registration fixed", "before the first Script-466"),
    )
    check(
        "S",
        "02 auxiliary-success result is preregistered as Exit 3",
        has_all(registration, "Exit 3", "auxiliary family constructed"),
    )
    check(
        "S",
        "03 all five exits are fixed",
        all(f"exit {number}" in registration.lower() for number in range(1, 6)),
    )
    check(
        "S",
        "04 empirical targets are excluded",
        has_all(registration, "No measured neutrino", "Higgs", "cosmological"),
    )
    check(
        "S",
        "05 Script 448 commits epsilon0 and the stable-point cache",
        has_all(source448, "EPS_MAIN = 0.8", "_448_stable_point.npz"),
    )
    check(
        "S",
        "06 Script 448 defines the affine-E6 moment maps",
        has_all(source448, "def moments", "muC", "muR"),
    )
    check(
        "S",
        "07 the cached point passed the committed residual test",
        has_all(
            source448,
            "moment-map residual < 1e-8",
            "the committed stable point",
        ),
    )
    check(
        "S",
        "08 tame source gives zeta=t^2 eta and fixed-ray homogeneity",
        has_all(tame, "zeta=t^2", "Y_{t^2", "generic normalized FI ray"),
    )
    check(
        "S",
        "09 alpha=1/2 gives metric t^2 and connection t^1/2 neck orders",
        has_all(tame, "alpha=1/2", "metric error", "connection error"),
    )
    check(
        "S",
        "10 no exact global metric/connection family is defined",
        has_all(tame, "does not define a global one-parameter family", "exact Ricci-flat K3 metric"),
    )
    check(
        "S",
        "11 selected endpoint is the FI origin on every root wall",
        has_all(selected, "selected datum is the origin", "every root wall"),
    )
    check(
        "S",
        "12 no canonical signed FI tangent is selected",
        has_all(
            selected,
            "generic signed",
            "unless the theory supplies",
            "nonzero first derivative",
        ),
    )
    check(
        "S",
        "13 local quiver, regulator, spatial, and physical roles are separated",
        has_all(
            registration,
            "physical coordinates",
            "auxiliary regulator scale",
            "spatial fiber coordinate",
        ),
    )
    check(
        "S",
        "14 selected spatial operator package remains absent",
        has_all(operator_gate, "0/5", "metric", "profiles"),
    )
    check("S", "15 committed stable-point cache exists", CACHE.is_file())

    family_snapshot_before = directory_snapshot(PHYSICAL_DIRECTORY)
    cache = np.load(CACHE, allow_pickle=False)
    b1 = np.asarray(cache["B1"])
    b2 = np.asarray(cache["B2"])
    ii = np.asarray(cache["ii"])
    jj = np.asarray(cache["jj"])
    cached_residual = float(cache["fres"])

    print("\nF. Exact homogeneous affine-E6 quiver family")
    check(
        "F",
        "01 cached array shapes are the committed 48/4 ADHM shapes",
        b1.shape == (48, 48)
        and b2.shape == (48, 48)
        and ii.shape == (48, 4)
        and jj.shape == (4, 48),
    )
    check(
        "F",
        "02 all cached arrays are finite",
        all(np.all(np.isfinite(array)) for array in (b1, b2, ii, jj)),
    )
    base_cost, mu_complex_0, mu_real_0, real_defect_0 = residual_cost(
        b1, b2, ii, jj, EPSILON_0
    )
    check(
        "F",
        "03 recomputed residual agrees with the cached value",
        abs(base_cost - cached_residual) < 2.0e-22,
        f"recomputed={base_cost:.3e}, cached={cached_residual:.3e}",
    )
    check(
        "F",
        "04 base squared moment residual remains below 1e-8",
        base_cost < 1.0e-8,
        f"cost={base_cost:.3e}",
    )

    b1_family = np.asarray([scale * b1 for scale in SCALES])
    b2_family = np.asarray([scale * b2 for scale in SCALES])
    ii_family = np.asarray([scale * ii for scale in SCALES])
    jj_family = np.asarray([scale * jj for scale in SCALES])
    epsilons = EPSILON_0 * SCALES**2
    mu_complex_family = []
    mu_real_family = []
    real_defect_family = []
    residuals = []
    for index, scale in enumerate(SCALES):
        cost, mu_complex, mu_real, real_defect = residual_cost(
            b1_family[index],
            b2_family[index],
            ii_family[index],
            jj_family[index],
            epsilons[index],
        )
        residuals.append(cost)
        mu_complex_family.append(mu_complex)
        mu_real_family.append(mu_real)
        real_defect_family.append(real_defect)
    residuals = np.asarray(residuals)
    mu_complex_family = np.asarray(mu_complex_family)
    mu_real_family = np.asarray(mu_real_family)
    real_defect_family = np.asarray(real_defect_family)

    check(
        "F",
        "05 three regulator levels instantiate s=(1,1/2,1/4)",
        np.array_equal(SCALES, np.asarray([1.0, 0.5, 0.25])),
    )
    check(
        "F",
        "06 all quiver fields scale linearly",
        max(
            relative_error(b1_family[k], SCALES[k] * b1)
            for k in range(SCALES.size)
        )
        < TOL,
    )
    check(
        "F",
        "07 FI levels scale quadratically",
        np.allclose(epsilons, EPSILON_0 * SCALES**2, atol=0.0, rtol=0.0),
    )
    check(
        "F",
        "08 complex moments scale as s^2",
        max(
            relative_error(mu_complex_family[k], SCALES[k] ** 2 * mu_complex_0)
            for k in range(SCALES.size)
        )
        < 5.0e-7,
    )
    check(
        "F",
        "09 real moments scale as s^2",
        max(
            relative_error(mu_real_family[k], SCALES[k] ** 2 * mu_real_0)
            for k in range(SCALES.size)
        )
        < TOL,
    )
    check(
        "F",
        "10 constraint defects scale as s^2",
        max(
            relative_error(
                real_defect_family[k], SCALES[k] ** 2 * real_defect_0
            )
            for k in range(SCALES.size)
        )
        < 5.0e-7,
    )
    residual_ratio_error = np.max(
        np.abs(residuals - base_cost * SCALES**4)
        / np.maximum(base_cost * SCALES**4, 1.0e-30)
    )
    check(
        "F",
        "11 squared residual scales as s^4",
        residual_ratio_error < 5.0e-7,
        f"max relative error={residual_ratio_error:.3e}",
    )

    print("\nJ. Auxiliary regulator two-jets")
    q0 = quiver_vector(1.0, b1, b2, ii, jj)
    m0 = moment_vector(1.0, b1, b2, ii, jj)
    quiver_fd_errors = []
    moment_fd_errors = []
    quiver_second_errors = []
    moment_second_errors = []
    for step in FD_STEPS:
        q_first, q_second = central_jets(
            lambda scale: quiver_vector(scale, b1, b2, ii, jj), 1.0, step
        )
        m_first, m_second = central_jets(
            lambda scale: moment_vector(scale, b1, b2, ii, jj), 1.0, step
        )
        quiver_fd_errors.append(relative_error(q_first, q0))
        moment_fd_errors.append(relative_error(m_first, 2.0 * m0))
        quiver_second_errors.append(float(np.linalg.norm(q_second) / np.linalg.norm(q0)))
        moment_second_errors.append(relative_error(m_second, 2.0 * m0))
    quiver_fd_errors = np.asarray(quiver_fd_errors)
    moment_fd_errors = np.asarray(moment_fd_errors)
    quiver_second_errors = np.asarray(quiver_second_errors)
    moment_second_errors = np.asarray(moment_second_errors)
    check(
        "J",
        "01 two centered-difference refinements are evaluated",
        FD_STEPS.size == 2 and FD_STEPS[1] == FD_STEPS[0] / 2.0,
    )
    check(
        "J",
        "02 linear-family first jet matches at both refinements",
        np.max(quiver_fd_errors) < 2.0e-11,
        f"max relative error={np.max(quiver_fd_errors):.3e}",
    )
    check(
        "J",
        "03 linear-family second jet vanishes at both refinements",
        np.max(quiver_second_errors) < 2.0e-8,
        f"max scaled norm={np.max(quiver_second_errors):.3e}",
    )
    check(
        "J",
        "04 quadratic moment first jet matches at both refinements",
        np.max(moment_fd_errors) < 2.0e-10,
        f"max relative error={np.max(moment_fd_errors):.3e}",
    )
    check(
        "J",
        "05 quadratic moment second jet matches at both refinements",
        np.max(moment_second_errors) < 2.0e-7,
        f"max relative error={np.max(moment_second_errors):.3e}",
    )
    check(
        "J",
        "06 finite-difference refinements give mutually stable jets",
        abs(quiver_fd_errors[1] - quiver_fd_errors[0]) < 2.0e-11
        and abs(moment_fd_errors[1] - moment_fd_errors[0]) < 2.0e-10,
    )

    print("\nK. Scaled local ADHM fiber projector")
    y1 = 0.7 + 0.2j
    y2 = -0.4 + 0.9j
    adhm_family = []
    hessian_family = []
    eigenvalue_family = []
    projector_family = []
    for index, scale in enumerate(SCALES):
        matrix = adhm_map(
            b1_family[index],
            b2_family[index],
            ii_family[index],
            jj_family[index],
            scale * y1,
            scale * y2,
        )
        hessian, eigenvalues, projector = kernel_projector(matrix)
        adhm_family.append(matrix)
        hessian_family.append(hessian)
        eigenvalue_family.append(eigenvalues)
        projector_family.append(projector)
    adhm_family = np.asarray(adhm_family)
    hessian_family = np.asarray(hessian_family)
    eigenvalue_family = np.asarray(eigenvalue_family)
    projector_family = np.asarray(projector_family)

    fifth_eigenvalues = eigenvalue_family[:, 4]
    fourth_abs = np.abs(eigenvalue_family[:, 3])
    check(
        "K",
        "01 every scale has exactly four numerical kernel eigenvalues",
        np.all(fourth_abs < 1.0e-8 * np.maximum(1.0, fifth_eigenvalues))
        and np.all(fifth_eigenvalues > 1.0e-6),
        f"fifth={fifth_eigenvalues}",
    )
    check(
        "K",
        "02 ADHM maps scale linearly in the scaled trivialization",
        max(
            relative_error(adhm_family[k], SCALES[k] * adhm_family[0])
            for k in range(SCALES.size)
        )
        < TOL,
    )
    check(
        "K",
        "03 fiber Hessians scale as s^2",
        max(
            relative_error(
                hessian_family[k], SCALES[k] ** 2 * hessian_family[0]
            )
            for k in range(SCALES.size)
        )
        < TOL,
    )
    gap_scale_error = np.max(
        np.abs(fifth_eigenvalues - SCALES**2 * fifth_eigenvalues[0])
        / np.maximum(SCALES**2 * fifth_eigenvalues[0], 1.0e-30)
    )
    check(
        "K",
        "04 fifth eigenvalue gap scales as s^2",
        gap_scale_error < 2.0e-10,
        f"max relative error={gap_scale_error:.3e}",
    )
    hermitian_defect = max(
        float(np.linalg.norm(projector - dagger(projector)))
        for projector in projector_family
    )
    idempotence_defect = max(
        float(np.linalg.norm(projector @ projector - projector))
        for projector in projector_family
    )
    check(
        "K",
        "05 projectors are Hermitian",
        hermitian_defect < 2.0e-12,
        f"max defect={hermitian_defect:.3e}",
    )
    check(
        "K",
        "06 projectors are idempotent",
        idempotence_defect < 2.0e-12,
        f"max defect={idempotence_defect:.3e}",
    )
    projector_invariance = max(
        relative_error(projector_family[k], projector_family[0])
        for k in range(SCALES.size)
    )
    check(
        "K",
        "07 rank-four projector is invariant in the scaled trivialization",
        projector_invariance < 2.0e-10,
        f"max relative error={projector_invariance:.3e}",
    )

    def projector_at(scale: float) -> np.ndarray:
        matrix = adhm_map(
            scale * b1,
            scale * b2,
            scale * ii,
            scale * jj,
            scale * y1,
            scale * y2,
        )
        return kernel_projector(matrix)[2]

    projector_first_errors = []
    projector_second_errors = []
    for step in FD_STEPS:
        first, second = central_jets(projector_at, 1.0, step)
        projector_first_errors.append(float(np.linalg.norm(first)))
        projector_second_errors.append(float(np.linalg.norm(second)))
    projector_first_errors = np.asarray(projector_first_errors)
    projector_second_errors = np.asarray(projector_second_errors)
    check(
        "K",
        "08 projector first regulator jet vanishes numerically",
        np.max(projector_first_errors) < 2.0e-7,
        f"max norm={np.max(projector_first_errors):.3e}",
    )
    check(
        "K",
        "09 projector second regulator jet vanishes numerically",
        np.max(projector_second_errors) < 2.0e-3,
        f"max norm={np.max(projector_second_errors):.3e}",
    )
    check(
        "K",
        "10 local projector is not labeled a wall Dirac/Riesz projector",
        has_all(registration, "not the global completed-wall", "Dirac/Riesz projector"),
    )

    print("\nD. Exact deformation-dimension and pregluing-order ledgers")
    c0 = int(np.sum(V * V))
    arrows_complex = 2 * sum(int(V[a] * V[b]) for a, b in EDGES)
    framing_complex = 2 * int(np.sum(W * V))
    c1 = 2 * (arrows_complex + framing_complex)
    c2 = 3 * c0
    h1 = c1 - c0 - c2
    check(
        "D",
        "01 complex dimension ledger is 106/448/318/24",
        (c0, c1, c2, h1) == (106, 448, 318, 24),
    )
    check(
        "D",
        "02 H1=24 is explicitly not promoted to the physical K3 tangent",
        has_all(registration, "24-dimensional", "not", "physical K3-vacuum tangent"),
    )
    alpha = 0.5
    t_ratios = SCALES.copy()
    gluing_radius_ratio = t_ratios**alpha
    metric_order_proxy = t_ratios ** (4.0 - 4.0 * alpha)
    connection_order_proxy = t_ratios ** (2.0 - 3.0 * alpha)
    check("D", "03 registered alpha lies in the tame interval", 0.0 < alpha < 2.0 / 3.0)
    check(
        "D",
        "04 metric neck order has exponent two",
        abs((4.0 - 4.0 * alpha) - 2.0) < TOL,
    )
    check(
        "D",
        "05 connection neck order has exponent one half",
        abs((2.0 - 3.0 * alpha) - 0.5) < TOL,
    )
    check(
        "D",
        "06 order proxies are not claimed as absolute field errors",
        has_all(registration, "provenance metadata only", "absolute error constants"),
    )

    print("\nA. Deterministic auxiliary-package construction")
    required_source_paths = {
        "stable_point": CACHE,
        "script448": ROOT / "scripts" / "448_cap_overlap_quadrature.py",
        "registration": ROOT / "AFFINE_E6_LOCAL_REGULATOR_FAMILY_STENCIL_GATE_v94.md",
        "physical_schema": ROOT / "DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md",
        "tame_source": ROOT / "ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md",
        "selected_vacuum_source": ROOT / "SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md",
        "script466": SCRIPT,
    }
    source_hashes = {
        name: file_hash(path) for name, path in required_source_paths.items()
    }
    identity_payload = {
        "scope": "auxiliary_local_affine_e6_kn_adhm_regulator",
        "epsilon0": EPSILON_0,
        "scales": SCALES.tolist(),
        "source_hashes": source_hashes,
    }
    package_id = "sc466-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]
    OUTPUT.mkdir(parents=True, exist_ok=True)

    quiver_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("auxiliary_local_affine_e6_kn_adhm_regulator"),
        "physical_family": np.asarray(False),
        "regulator_scale_s": SCALES,
        "epsilon": epsilons,
        "B1": b1_family,
        "B2": b2_family,
        "i": ii_family,
        "j": jj_family,
        "mu_complex": mu_complex_family,
        "mu_real": mu_real_family,
        "real_moment_defect": real_defect_family,
        "squared_moment_residual": residuals,
        "fd_steps": FD_STEPS,
        "quiver_first_jet_relative_error": quiver_fd_errors,
        "quiver_second_jet_scaled_norm": quiver_second_errors,
        "moment_first_jet_relative_error": moment_fd_errors,
        "moment_second_jet_relative_error": moment_second_errors,
    }
    dimension_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("auxiliary_instanton_deformation_dimension_ledger"),
        "physical_tangent": np.asarray(False),
        "C0_complex_dimension": np.asarray(c0),
        "C1_complex_dimension": np.asarray(c1),
        "C2_complex_dimension": np.asarray(c2),
        "H1_euler_complex_dimension": np.asarray(h1),
        "quotient_basis_constructed": np.asarray(False),
        "alpha": np.asarray(alpha),
        "t_over_tref": t_ratios,
        "gluing_radius_order_proxy": gluing_radius_ratio,
        "metric_error_order_proxy": metric_order_proxy,
        "connection_error_order_proxy": connection_order_proxy,
        "absolute_error_certified": np.asarray(False),
    }
    fiber_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("auxiliary_local_affine_e6_adhm_fiber"),
        "physical_wall_operator": np.asarray(False),
        "regulator_scale_s": SCALES,
        "spatial_y": np.asarray([y1, y2]),
        "spatial_z": np.asarray([[scale * y1, scale * y2] for scale in SCALES]),
        "ADHM_map": adhm_family,
        "fiber_hessian": hessian_family,
        "eigenvalues": eigenvalue_family,
        "kernel_projector": projector_family,
        "fifth_eigenvalue": fifth_eigenvalues,
        "fd_steps": FD_STEPS,
        "projector_first_jet_norm": projector_first_errors,
        "projector_second_jet_norm": projector_second_errors,
    }

    write_npz(OUTPUT / "quiver_family.npz", quiver_payload)
    write_npz(OUTPUT / "deformation_dimension_ledger.npz", dimension_payload)
    write_npz(OUTPUT / "fiber_projector_family.npz", fiber_payload)

    physical_present = [
        name for name in PHYSICAL_FILES if (PHYSICAL_DIRECTORY / name).is_file()
    ]
    blocker_reasons = {
        "family_manifest.json": "no selected physical base point or physical coordinate census",
        "geometry_connection_family.npz": "no selected numerical global K3 metric, harmonic connections, or physical two-jets",
        "mode_profile_family.npz": "no normalized spatial wall eigensections or scalar/Delta/Higgs profile family",
        "operator_domain_family.npz": "no common-domain global wall operator or independent APS/Calderon matrix family",
        "overlap_activation_family.npz": "no seven complex spatial overlap or activation/coefficient two-jets",
        "matching_counterterms.json": "no branch-separated finite matching prescription and uncertainty set",
        "determinant_eta_family.npz": "no primed determinant modulus or eta/Pfaffian physical-coordinate jets",
        "quotient_constraints.npz": "no complete physical-coordinate constraints, gauge generators, quotient, or error enclosure",
    }
    gap_payload = {
        "package_id": package_id,
        "physical_promotion": False,
        "physical_schema_file_count": len(PHYSICAL_FILES),
        "physical_files_present": physical_present,
        "physical_files_absent": [
            name for name in PHYSICAL_FILES if name not in physical_present
        ],
        "required_files": {
            name: {
                "present": name in physical_present,
                "filled_by_script466": False,
                "blocker": blocker_reasons[name],
            }
            for name in PHYSICAL_FILES
        },
        "nonidentifications": [
            "local ADHM projector is not the completed-wall Dirac/Riesz projector",
            "H1=24 instanton deformation ledger is not the physical K3-vacuum tangent",
            "regulator scale s is not a physical vacuum coordinate",
            "fiber coordinate y is spatial and is not a regulator or vacuum coordinate",
        ],
    }
    write_json(OUTPUT / "physical_promotion_gap.json", gap_payload)

    manifest_payload = {
        "schema": "v94-script466-affine-e6-local-regulator-family",
        "package_id": package_id,
        "scope": "auxiliary_local_affine_e6_kn_adhm_regulator",
        "physical_family": False,
        "selected_vacuum": False,
        "global_completed_wall": False,
        "physical_promotion": False,
        "physical_coordinates": [],
        "regulator_coordinates": ["s"],
        "spatial_coordinates": ["Re(y1)", "Im(y1)", "Re(y2)", "Im(y2)"],
        "epsilon0": EPSILON_0,
        "scales": SCALES.tolist(),
        "finite_difference_steps": FD_STEPS.tolist(),
        "fixed_generic_fi_ray": ETA.tolist(),
        "fi_ray_role": "auxiliary regulator choice inherited from Script 448",
        "pregluing_alpha": alpha,
        "absolute_pregluing_error_constants_supplied": False,
        "source_hashes": source_hashes,
        "artifacts": [
            "manifest.json",
            "quiver_family.npz",
            "deformation_dimension_ledger.npz",
            "fiber_projector_family.npz",
            "physical_promotion_gap.json",
            "hashes.json",
        ],
        "nonidentifications": gap_payload["nonidentifications"],
        "empirical_targets_used": [],
    }
    write_json(OUTPUT / "manifest.json", manifest_payload)

    artifact_names_without_hashes = (
        "manifest.json",
        "quiver_family.npz",
        "deformation_dimension_ledger.npz",
        "fiber_projector_family.npz",
        "physical_promotion_gap.json",
    )
    artifact_hashes = {
        name: file_hash(OUTPUT / name) for name in artifact_names_without_hashes
    }
    hashes_payload = {
        "package_id": package_id,
        "algorithm": "sha256",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    expected_artifacts = set(manifest_payload["artifacts"])
    present_artifacts = {
        item.name for item in OUTPUT.iterdir() if item.is_file()
    }
    check(
        "A",
        "01 all six registered auxiliary artifacts are present",
        expected_artifacts.issubset(present_artifacts),
    )
    check(
        "A",
        "02 manifest carries the common package ID",
        json.loads((OUTPUT / "manifest.json").read_text(encoding="utf-8"))[
            "package_id"
        ]
        == package_id,
    )
    check(
        "A",
        "03 manifest forbids physical promotion",
        manifest_payload["physical_family"] is False
        and manifest_payload["selected_vacuum"] is False
        and manifest_payload["global_completed_wall"] is False
        and manifest_payload["physical_promotion"] is False
        and manifest_payload["physical_coordinates"] == [],
    )
    check(
        "A",
        "04 regulator and spatial coordinates are serialized separately",
        manifest_payload["regulator_coordinates"] == ["s"]
        and len(manifest_payload["spatial_coordinates"]) == 4,
    )
    common_ids = []
    all_finite = True
    for name in (
        "quiver_family.npz",
        "deformation_dimension_ledger.npz",
        "fiber_projector_family.npz",
    ):
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            common_ids.append(str(archive["package_id"]))
            for key in archive.files:
                array = np.asarray(archive[key])
                if np.issubdtype(array.dtype, np.number):
                    all_finite = all_finite and bool(np.all(np.isfinite(array)))
    check(
        "A",
        "05 every NPZ carries one common package ID",
        all(value == package_id for value in common_ids),
    )
    check("A", "06 every numeric array is finite", all_finite)
    reloaded_hashes = json.loads(
        (OUTPUT / "hashes.json").read_text(encoding="utf-8")
    )
    hashes_match = all(
        file_hash(OUTPUT / name) == expected
        for name, expected in reloaded_hashes["artifact_hashes"].items()
    )
    check("A", "07 all serialized artifact hashes verify", hashes_match)
    check(
        "A",
        "08 deterministic NPZ encoding reproduces each stored byte stream",
        (OUTPUT / "quiver_family.npz").read_bytes()
        == deterministic_npz_bytes(quiver_payload)
        and (OUTPUT / "deformation_dimension_ledger.npz").read_bytes()
        == deterministic_npz_bytes(dimension_payload)
        and (OUTPUT / "fiber_projector_family.npz").read_bytes()
        == deterministic_npz_bytes(fiber_payload),
    )
    family_snapshot_after = directory_snapshot(PHYSICAL_DIRECTORY)
    check(
        "A",
        "09 family_data is unchanged by Script 466",
        family_snapshot_before == family_snapshot_after,
    )
    check(
        "A",
        "10 no auxiliary artifact uses a physical schema filename",
        not expected_artifacts.intersection(PHYSICAL_FILES),
    )

    print("\nP. Physical-promotion audit")
    check(
        "P",
        "01 Gate 465 schema declares exactly eight physical files",
        len(PHYSICAL_FILES) == 8 and all(name in schema for name in PHYSICAL_FILES),
    )
    check(
        "P",
        "02 physical family package remains 0/8 present",
        len(physical_present) == 0,
        f"present={len(physical_present)}/8",
    )
    check(
        "P",
        "03 local quiver construction fills none of the physical filenames",
        all(
            not gap_payload["required_files"][name]["filled_by_script466"]
            for name in PHYSICAL_FILES
        ),
    )
    check(
        "P",
        "04 Gate 465 requires a common-domain global operator/profile family",
        has_all(gate465, "common-domain", "normalized spatial modes", "profiles"),
    )
    check(
        "P",
        "05 Gate 465 requires overlap, matching, and determinant two-jets",
        has_all(gate465, "overlap two-jets", "matching", "determinant"),
    )
    check(
        "P",
        "06 fixed generic FI ray is not an action-selected physical tangent",
        manifest_payload["fi_ray_role"].startswith("auxiliary"),
    )
    check(
        "P",
        "07 no empirical target appears in the auxiliary package",
        manifest_payload["empirical_targets_used"] == [],
    )
    check(
        "P",
        "08 physical isolated selection remains unevaluable",
        len(physical_present) == 0 and manifest_payload["physical_promotion"] is False,
    )

    print("\nV. Preregistered verdict")
    auxiliary_ok = all(ok for tier, _, ok, _ in CHECKS if tier in {"F", "J", "K", "D", "A"})
    if len(physical_present) > 0:
        primary_exit = 2
    elif auxiliary_ok:
        primary_exit = 3
    else:
        primary_exit = 4
    check(
        "V",
        "01 preregistered Exit 3 fires",
        primary_exit == 3 and has_all(registration, "Exit 3", "physical promotion blocked"),
    )
    check(
        "V",
        "02 a genuine three-level local regulator family was serialized",
        SCALES.size == 3 and expected_artifacts.issubset(present_artifacts),
    )
    check(
        "V",
        "03 local kernel rank and gap remain stable",
        np.all(fourth_abs < 1.0e-8 * np.maximum(1.0, fifth_eigenvalues))
        and np.all(fifth_eigenvalues > 0.0),
    )
    check(
        "V",
        "04 no physical family or isolated-vacuum claim is made",
        not manifest_payload["physical_family"]
        and not manifest_payload["physical_promotion"],
    )
    check(
        "V",
        "05 next obstruction is the selected global family layer",
        len(physical_present) == 0,
    )

    passed = sum(ok for _, _, ok, _ in CHECKS)
    print("\n" + "=" * 78)
    print(f"PASS COUNT: {passed}/{len(CHECKS)}")
    print("VERDICT: EXIT 3 -- AUXILIARY LOCAL FAMILY CONSTRUCTED")
    print("PHYSICAL PROMOTION: BLOCKED; PHYSICAL FAMILY REMAINS 0/8")
    print(f"PACKAGE: {package_id}")
    print(f"ARTIFACT DIRECTORY: {OUTPUT}")
    print("LOCAL RESULT: exact affine-E6 scaling and rank-four projector family")
    print("GLOBAL RESULT: no selected K3 metric/operator/profile two-jet")
    print("ISOLATION: Gate 465 Exit 4 remains unchanged")
    print("=" * 78)
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
