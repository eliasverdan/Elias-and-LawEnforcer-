#!/usr/bin/env python3
"""Low-q neutral punctured zero exclusion under the lepton boundary sign convention v2.

The frozen two-variable factorization certificate
``GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py`` proves, for
the v1 polarizations, that the only zero of the neutral characteristic on
``0 <= q <= 0.03``, ``0 <= theta <= pi`` is the origin, through the light
Schur factorization ``S(q,theta) = q A(q) + theta^2 B(q,theta)`` (two scaled
cones) and an outward block-Schur atlas at the remaining angles.  This
wrapper reruns exactly that proof under v2 without editing the frozen file:

* the v2 convention is installed on the interval core the frozen certificate
  imports (``right_polarization``), and
* the frozen ``edge_nd_jet`` is replaced by a copy whose long-edge junction
  and far polarization constants carry the v2 signs (the ``y`` rows of the
  right-handed ``d`` slot at the junction and ``s`` slot at the far end), and
* the v1-engine point reference used for chart selection and the regression
  check is replaced by the v2 point value of the frozen core's chart-free
  block (an independent Ball implementation of the same formula), with the
  removable ``q = 0`` transfer limit of the frozen infrared certificate.

Everything else (jets, heavy solve, cones, Schur atlas, Rump tests and
ceilings) is the frozen code.  Point information selects charts only.
"""

from __future__ import annotations

import argparse
import hashlib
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

import mpmath  # noqa: E402

TV_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py"
ORIGIN_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py"
CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
    "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py": "F507FDEEF5677283E775E549504E37EB60E7ED912B1C39C5FB495F4623C443D8",
    "GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py": "C12F0B7288DE53704D501E0EF68155ACC4E658C54C888BE656A061B737BC0CAF",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def install_v2(tv: Any, convention: Any) -> None:
    """Install the v2 convention on the frozen two-variable module without editing it."""

    interval = tv.interval
    convention.install_neutral(interval)

    def edge_nd_jet_v2(q0: float, q1: float, theta0: float, theta1: float, configuration: dict[str, Any]):
        q_value = tv.q_jet(q0, q1)
        high_n, high_d = [], []
        for species, chirality, far_key in (("Psi_L", "L", "Z_short_PsiL"), ("Psi_R", "R", "Z_short_PsiR")):
            raw = tv.transfer_jet(q0, q1, configuration[f"M_{species}"], configuration["short_length"])
            if chirality == "L":
                p_junction, p_far = tv.constant(interval.left_polarization(-1)), tv.constant(interval.left_polarization(+1))
            else:
                p_junction, p_far = tv.constant(interval.right_polarization(-1)), tv.constant(interval.right_polarization(+1))
            polarized = tv.matmul(tv.matmul(p_far, raw), tv.conjugate(tv.transpose(p_junction)))
            n_piece, d_piece = tv.polarized_nd(polarized, q_value, configuration[far_key])
            high_n.append(n_piece)
            high_d.append(d_piece)
        raw_one = tv.transfer_jet(q0, q1, configuration["M_Lm"], configuration["long_length"])
        a = tv.sliced(raw_one, slice(0, 3), slice(0, 3))
        b = tv.sliced(raw_one, slice(0, 3), slice(3, None))
        c = tv.sliced(raw_one, slice(3, None), slice(0, 3))
        d = tv.sliced(raw_one, slice(3, None), slice(3, None))
        zero3 = tv.constant(interval.zeros(3, 3))
        raw_long = tv.block([[a, zero3, b, zero3], [zero3, a, zero3, b], [c, zero3, d, zero3], [zero3, c, zero3, d]])
        sine, cosine = tv.theta_sine_cosine(theta0, theta1)
        c_eye = tv.scalar_times_identity(cosine, 3)
        s_eye = tv.scalar_times_identity(sine, 3)
        u_kron = tv.block([[c_eye, s_eye], [tv.negate(s_eye), c_eye]])
        wilson = tv.block_diagonal(u_kron, u_kron)
        e = np.eye(3, dtype=complex)
        z = np.zeros_like(e)
        # v2: y_J,d = -L_d (right-handed d slot at J), y_F,s = +L_s (right-handed s slot at F)
        p_junction = tv.constant(interval.point(np.block([[z, z, e, z], [z, e, z, z], [-e, z, z, z], [z, z, z, -e]])))
        p_far_bare = tv.constant(interval.point(np.block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, e, z, z]])))
        p_far = tv.matmul(p_far_bare, wilson)
        long_polarized = tv.matmul(tv.matmul(p_far, raw_long), tv.conjugate(tv.transpose(p_junction)))
        long_far = tv.block_diagonal(tv.constant(interval.point(configuration["Z_long_Lm_2_1"])), tv.constant(interval.point(configuration["Z_long_Lm_1_2"])))
        long_n, long_d = tv.polarized_nd(long_polarized, q_value, long_far.v.c)
        return tv.block_diagonal(*high_n, long_n), tv.block_diagonal(*high_d, long_d)

    tv.edge_nd_jet = edge_nd_jet_v2

    origin = tv.origin

    def point_x24_v2(q_value: float, theta: float, configuration: dict[str, Any], neutral: Any = None, parent: Any = None) -> np.ndarray:
        """v2 point value of the frozen chart-free block (Ball implementation), with the removable q=0 limit."""

        original = interval.transfer_ball
        if q_value == 0.0:
            interval.transfer_ball = origin.origin_transfer_ball
        try:
            return interval.chart_free_x_ball(interval.Box(q_value, q_value, theta, theta, 0), configuration).c
        finally:
            interval.transfer_ball = original

    origin.point_x24 = point_x24_v2


def run(tv: Any, configuration: dict[str, Any], neutral: Any, parent: Any) -> dict[str, Any]:
    """The frozen main() logic, verbatim in structure, on the v2-installed module."""

    interval = tv.interval
    origin = tv.origin
    q_max, theta_max = 0.03, 0.4
    q_axis_full = tv.x24_jet(0.0, q_max, 0.0, 0.0, configuration)
    q_axis_schur, q_axis_heavy_rho = tv.light_schur_jet(q_axis_full)
    if q_axis_schur is None:
        raise RuntimeError(f"q-axis heavy pivot failed: rho={q_axis_heavy_rho}")
    a_factor = q_axis_schur.dq
    a_rho, a_condition, a_margin = interval.rump_bound(a_factor)
    rectangle_full = tv.x24_jet(0.0, q_max, 0.0, theta_max, configuration)
    rectangle_schur, rectangle_heavy_rho = tv.light_schur_jet(rectangle_full)
    if rectangle_schur is None:
        raise RuntimeError(f"two-variable heavy pivot failed: rho={rectangle_heavy_rho}")
    half = interval.point(np.array([[0.5]], dtype=complex))
    b_factor = interval.scalar_multiply(half, rectangle_schur.dtt)
    b_rho, b_condition, b_margin = interval.rump_bound(b_factor)
    cone_boundary = 5.0
    q_dominant, q_dominant_complete = tv.certify_ratio_bins(a_factor, b_factor, tv.geometric_edges(0.0, cone_boundary, 1.35))
    theta_dominant, theta_dominant_complete = tv.certify_ratio_bins(b_factor, a_factor, tv.geometric_edges(0.0, 1.0 / cone_boundary, 1.35))
    middle_angle_atlas = tv.certify_middle_angle_schur_atlas(configuration, neutral, parent, theta_min=theta_max, theta_max=float(np.nextafter(math.pi, math.inf)))
    origin_full = tv.x24_jet(0.0, 0.0, 0.0, 0.0, configuration)
    origin_schur, origin_heavy_rho = tv.light_schur_jet(origin_full)
    if origin_schur is None:
        raise RuntimeError("origin heavy pivot failed")
    origin_zero = bool(np.all(np.abs(origin_schur.v.c) <= origin_schur.v.r))
    origin_theta_first_zero = bool(np.all(np.abs(origin_schur.dt.c) <= origin_schur.dt.r))

    formula_validation, all_contained = [], True
    for q_value, theta in ((0.0, 0.0), (1.0e-6, 1.0e-3), (0.007, 0.2), (0.03, 0.4), (0.017, 1.3), (0.03, math.pi)):
        enclosure = tv.x24_jet(q_value, q_value, theta, theta, configuration).v
        reference = origin.point_x24(q_value, theta, configuration, neutral, parent)
        slack = enclosure.r - np.abs(reference - enclosure.c)
        contained = bool(np.all(slack >= 0.0))
        all_contained = all_contained and contained
        formula_validation.append({"q": q_value, "theta": theta, "contained": contained, "minimum_slack": float(np.min(slack)),
                                   "maximum_center_difference": float(np.max(np.abs(reference - enclosure.c)))})
    reflection = np.diag(tv.REFLECTION_SIGNS.astype(complex))
    reflection_validation = []
    for q_value, theta in ((0.0, 0.1), (1.0e-6, 0.4), (0.01, 0.7), (0.03, 1.9), (0.03, math.pi)):
        positive = origin.point_x24(q_value, theta, configuration, neutral, parent)
        negative = origin.point_x24(q_value, -theta, configuration, neutral, parent)
        reflection_validation.append({"q": q_value, "theta": theta, "residual_infinity": float(np.linalg.norm(negative - reflection @ positive @ reflection, ord=np.inf))})
    reflection_validated = bool(np.all(tv.REFLECTION_SIGNS[origin.LIGHT] == 1.0) and max(e["residual_infinity"] for e in reflection_validation) < 1.0e-12)
    complete = bool(origin_zero and origin_theta_first_zero and all_contained and reflection_validated and q_axis_heavy_rho < 0.90 and rectangle_heavy_rho < 0.90
                    and a_rho < interval.RUMP_CEILING and b_rho < interval.RUMP_CEILING and q_dominant_complete and theta_dominant_complete and middle_angle_atlas["complete"])
    return {
        "complete": complete,
        "identity": {"formula": "S(q,theta)=q*A(q)+theta^2*B(q,theta)", "origin_S_zero_contained": origin_zero, "origin_dtheta_S_zero_contained": origin_theta_first_zero,
                     "exact_reflection_identity": "X(q,-theta)=E X(q,theta) E", "reflection_signs_X24": tv.REFLECTION_SIGNS.astype(int).tolist(),
                     "reflection_validation_probes": reflection_validation, "reflection_validated": reflection_validated},
        "domain": {"full_low_q_strip": {"q": [0.0, q_max], "theta": [0.0, math.pi], "origin_excluded": True},
                   "factored_origin_rectangle": {"q": [0.0, q_max], "theta": [0.0, theta_max], "origin_excluded": True}},
        "heavy_pivot": {"q_axis_maximum_rho": q_axis_heavy_rho, "rectangle_maximum_rho": rectangle_heavy_rho, "origin_rho": origin_heavy_rho},
        "factors": {"A_rump_rho": a_rho, "A_condition_infinity": a_condition, "A_midpoint_relative_margin": a_margin,
                    "B_rump_rho": b_rho, "B_condition_infinity": b_condition, "B_midpoint_relative_margin": b_margin},
        "cones": {"boundary_theta2_over_q": cone_boundary,
                  "q_dominant": {"complete": q_dominant_complete, "bins": q_dominant, "worst_rump_rho": max(r["rump_rho"] for r in q_dominant)},
                  "theta_dominant": {"complete": theta_dominant_complete, "bins": theta_dominant, "worst_rump_rho": max(r["rump_rho"] for r in theta_dominant)}},
        "middle_angle_schur_atlas": middle_angle_atlas,
        "formula_validation": {"all_v2_point_matrices_contained": all_contained, "probes": formula_validation,
                               "reference": "v2 point value of the frozen core chart-free block (Ball arithmetic), removable q=0 transfer limit",
                               "role": "regression check only; interval inequalities carry the proof"},
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    mismatched = [name for name, expected in EXPECTED_HASHES.items() if expected is not None and actual[name] != expected]
    if mismatched:
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    tv = load_module("gate761b_v2_two_variable_frozen", TV_PATH)
    convention = load_module("gate761b_v2_two_variable_convention", CONVENTION_PATH)
    tv.iv.dps = 60
    neutral = load_module("gate761b_v2_two_variable_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_v2_two_variable_parent", PARENT_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    install_v2(tv, convention)
    installed = np.allclose(tv.interval.right_polarization(-1).c, np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]]))
    if not installed:
        raise AssertionError("v2 convention not installed")

    started = time.perf_counter()
    body = run(tv, configuration, neutral, parent)
    elapsed = time.perf_counter() - started
    payload = {
        "result": ("CERTIFIED-NEUTRAL-V2-FULL-LOW-Q-PUNCTURED-ZERO-EXCLUSION" if body["complete"] else "NEUTRAL-V2-TWO-VARIABLE-FACTORED-IR-UNRESOLVED"),
        "convention": convention.CONVENTION_ID,
        "method": "frozen two-variable factorization proof (jets, heavy solve, two scaled cones, block-Schur middle-angle atlas) with v2 polarizations; frozen files unchanged",
        **body,
        "theorems": {"q_axis_det_X24_exact_order_q6": bool(body["factors"]["A_rump_rho"] < tv.interval.RUMP_CEILING and body["heavy_pivot"]["q_axis_maximum_rho"] < 0.90),
                     "full_0_lt_q_lt_0p03_all_theta_zero_free_under_v2": body["complete"], "proof_uses_sampling": False},
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**actual, Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__, "elapsed_seconds": elapsed},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    summary = {"result": payload["result"], "heavy_pivot": body["heavy_pivot"], "factors": body["factors"],
               "cones_complete": [body["cones"]["q_dominant"]["complete"], body["cones"]["theta_dominant"]["complete"]],
               "middle_atlas": {k: v for k, v in body["middle_angle_schur_atlas"].items() if k != "unresolved_boxes"},
               "formula_validation": body["formula_validation"]["all_v2_point_matrices_contained"], "reflection": body["identity"]["reflection_validated"], "elapsed_s": elapsed}
    print(json.dumps(summary, indent=2, default=str))
    if not body["complete"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
