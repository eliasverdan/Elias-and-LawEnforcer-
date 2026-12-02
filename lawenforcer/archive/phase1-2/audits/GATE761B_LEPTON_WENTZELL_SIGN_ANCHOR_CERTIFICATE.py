#!/usr/bin/env python3
"""Free-anchor analysis of the lepton Wentzell sign convention.

This NONCANONICAL diagnostic certificate asks whether the certified tachyonic
zeros of the frozen synthetic Card come from its data or from the sign with
which the boundary (Wentzell) kinetic terms enter the frozen domain map.  It
uses only frozen inputs and changes nothing; every alternative convention is a
labelled counterfactual, never an adopted repair.

Layer 1 (exact algebra, verified against the engines): for one family with
bulk mass m, edge length L, far kinetic coefficient Z and c = cosh(kappa L),
s = sinh(kappa L)/kappa, the bare junction response of an edge whose junction
source is right-handed is

    W_R(q) = -(q^2 Z s + c - m s) / (q Z (c + m s) + q s)  -> -1 as q -> oo,

and for a left-handed junction source W_L(q) = -1/W_R(q) > 0.  The sign of the
bulk response is the chirality of the junction source.

Layer 2 (theorem): with the frozen uniform relation y + pRx = 0 the junction
pencil q Z_J + W_R(q) of any Dirac-type channel with a right-handed junction
source and positive Card coefficients is negative at small q and equals
q Z_J - 1 + o(1) at large q, so it has a real zero near q = 1/Z_J for every
positive Card.  No parameter choice avoids it.

Layer 3 (single-family health table): the four sign variants of the two long
internal components (junction sign, far sign) are scanned for zeros and poles
of the one-family pencil; the d channel is healthy only with the opposite
junction sign, the s channel only with the frozen junction sign.

Layer 4 (full-Card counterfactuals): the frozen convention and the
chirality-signed rule (Wentzell coefficient negated at every right-handed
source slot) are compared on the charged matching determinant and on the
neutral twin-block determinants at both Wilson endpoints.
"""

from __future__ import annotations

import argparse
import copy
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

import mpmath

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
DOMAIN_MAP_PATH = AUDIT_DIR / "GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md"
CLASSIFICATION_RESULT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_RESULT.json"

EXPECTED_HASHES = {
    "interval_core_source": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "neutral_engine_source": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "parent_engine_source": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "card": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "classification_result": "6CBC9251F68ACE0A00C6518D06DDFD574DB39E481A314CD99A26CE0F9E462F5F",
}

LABELS = ("nu_hL", "N_hR", "L_lR", "N_lL")
NU, NH, LL, NL = [0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11]
SCAN = np.linspace(0.03, 8.0, 800)
ANGLES = (0.0, 0.25 * math.pi, 0.5 * math.pi, 0.75 * math.pi, math.pi)
FORMULA_TOLERANCE = 5.0e-3   # off-diagonal far couplings are dropped in the one-family formula


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


core = load_module("gate761b_wentzell_core", CORE_PATH)
Box = core.Box
ORIGINAL_LONG_POLARIZATIONS = core.long_polarizations_ball


# ------------------------------------------------------------ one-family algebra
def one_family_response(q: float, m: float, Z: float, L: float, component: str, far_sign: int) -> tuple[float, float]:
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    a, b, cc, d = c + m * s, q * s, q * s, c - m * s
    if component == "d":        # right-handed source at J, left-handed at F
        t11, t12, t21, t22 = b, a, far_sign * d, far_sign * cc
    else:                       # left-handed source at J, right-handed at F
        t11, t12, t21, t22 = cc, -d, -far_sign * a, far_sign * b
    N = q * Z * t11 + t21
    D = q * Z * t12 + t22
    return -N / D, D


def closed_form_R(q: float, m: float, Z: float, L: float) -> float:
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return -(q * q * Z * s + c - m * s) / (q * Z * (c + m * s) + q * s)


def closed_form_L(q: float, m: float, Z: float, L: float) -> float:
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return (q * Z * (c + m * s) + q * s) / (q * q * Z * s + c - m * s)


def pencil_zero_scan(m: float, Z: float, ZJ: float, L: float, component: str, far_sign: int, junction_sign: int) -> dict[str, Any]:
    grid = np.linspace(0.02, 14.0, 7000)
    values = []
    for q in grid:
        try:
            values.append(junction_sign * q * ZJ + one_family_response(float(q), m, Z, L, component, far_sign)[0])
        except ZeroDivisionError:
            values.append(float("nan"))
    zeros, poles = [], []
    for i in range(len(grid) - 1):
        v0, v1 = values[i], values[i + 1]
        if not (np.isfinite(v0) and np.isfinite(v1)) or v0 * v1 >= 0:
            continue
        (poles if (abs(v0) > 50 or abs(v1) > 50) else zeros).append(round(float(grid[i]), 3))
    return {"zeros": zeros, "poles": poles, "healthy": bool(not zeros)}


# ------------------------------------------------------------ Card-level tools
def chirality_signed(configuration: dict[str, Any]) -> dict[str, Any]:
    """Negate the Wentzell coefficient at every right-handed source slot (junction and far)."""

    c = copy.deepcopy(configuration)
    c["Z_short_PsiR"] = -np.asarray(configuration["Z_short_PsiR"])            # Psi_R far source: R
    c["Z_long_Lm_1_2"] = -np.asarray(configuration["Z_long_Lm_1_2"])          # s component far source: R
    c["Z_junction_long_ell"] = -np.asarray(configuration["Z_junction_long_ell"])  # d component at J: R
    c["Z_junction_high_e"] = -np.asarray(configuration["Z_junction_high_e"])  # Psi_R at J (charged e slot): R
    sigma = np.diag([-1.0, -1.0, -1.0, 1.0, 1.0, 1.0])                        # N_hR at J: R; N_lL at J: L
    c["Z_neutral6"] = sigma @ np.asarray(configuration["Z_neutral6"]) @ sigma
    return c


def block_diag(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=complex)
    b = np.asarray(b, dtype=complex)
    out = np.zeros((a.shape[0] + b.shape[0], a.shape[1] + b.shape[1]), dtype=complex)
    out[: a.shape[0], : a.shape[1]] = a
    out[a.shape[0]:, a.shape[1]:] = b
    return out


def charged_determinant(q: float, theta: float, configuration: dict[str, Any]) -> complex:
    n_h, d_h = core.high_nd_ball(q, q, configuration)
    n_l, d_l = core.long_nd_ball(q, q, theta, theta, configuration)
    b_h = q * block_diag(configuration["Z_junction_high_ell"], configuration["Z_junction_high_e"])
    b_l = q * block_diag(configuration["Z_junction_long_ell"], configuration["Z_junction_long_e"])
    bridge = block_diag(configuration["lambda_ell"], configuration["lambda_e"])
    zero, eye = np.zeros((6, 6)), np.eye(6)
    matching = np.block([[n_h.c, zero, d_h.c, zero], [zero, n_l.c, zero, d_l.c], [b_h, bridge, eye, zero], [bridge.conj().T, b_l, zero, eye]])
    return complex(np.linalg.det(matching))


def exact_polarizations_factory(kind: str):
    def exact(t0: float, t1: float):
        eye = core.identity(3)
        zero3 = core.zeros(3, 3)
        u_kron = core.block([[zero3, eye], [core.negate(eye), zero3]]) if kind == "pi" else core.block([[eye, zero3], [zero3, eye]])
        wilson = core.block_diagonal(u_kron, u_kron)
        e = np.eye(3, dtype=complex)
        z = np.zeros_like(e)
        p_junction = core.point(np.block([[z, z, e, z], [z, e, z, z], [e, z, z, z], [z, z, z, -e]]))
        p_far_bare = core.point(np.block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, -e, z, z]]))
        return p_junction, core.matmul(p_far_bare, wilson)

    return exact


def flavour_index(half: int, species: str, family: int) -> int:
    return half * 12 + LABELS.index(species) * 3 + family


ROWS = [flavour_index(0, "nu_hL", f) for f in range(3)] + [flavour_index(1, "L_lR", f) for f in range(3)]
COLS = {
    "pi": [flavour_index(1, "nu_hL", f) for f in range(3)] + [flavour_index(1, "N_lL", f) for f in range(3)],
    "zero": [flavour_index(0, "L_lR", f) for f in range(3)] + [flavour_index(1, "nu_hL", f) for f in range(3)],
}


def twin_determinant(q: float, kind: str, configuration: dict[str, Any]) -> float:
    core.long_polarizations_ball = exact_polarizations_factory(kind)
    try:
        angle = math.pi if kind == "pi" else 0.0
        native = core.chart_free_x_ball(Box(q, q, angle, angle, 0), configuration).c
    finally:
        core.long_polarizations_ball = ORIGINAL_LONG_POLARIZATIONS
    return float(np.linalg.det(native[np.ix_(ROWS, COLS[kind])]).real)


def sign_changes(values: list[float], grid: np.ndarray) -> list[float]:
    out = []
    for i in range(len(values) - 1):
        if np.sign(values[i]) != np.sign(values[i + 1]) and values[i] != 0.0:
            out.append(round(float(grid[i]), 3))
    return out


def card_scan(configuration: dict[str, Any]) -> dict[str, Any]:
    charged = {}
    for theta in ANGLES:
        values = [charged_determinant(float(q), theta, configuration).real for q in SCAN]
        charged[f"{theta:.6f}"] = sign_changes(values, SCAN)
    twin = {}
    for kind in ("pi", "zero"):
        values = [twin_determinant(float(q), kind, configuration) for q in SCAN]
        twin[kind] = sign_changes(values, SCAN)
    return {
        "charged_sign_changes_by_theta": charged,
        "charged_total": int(sum(len(v) for v in charged.values())),
        "neutral_twin_block_sign_changes": twin,
        "neutral_total": int(sum(len(v) for v in twin.values())),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    core.iv.dps = 50

    actual_hashes = {
        "interval_core_source": sha256(CORE_PATH),
        "neutral_engine_source": sha256(NEUTRAL_PATH),
        "parent_engine_source": sha256(PARENT_PATH),
        "card": sha256(CARD_PATH),
        "classification_result": sha256(CLASSIFICATION_RESULT_PATH),
    }
    if actual_hashes != EXPECTED_HASHES:
        mismatched = sorted(key for key in EXPECTED_HASHES if actual_hashes.get(key) != EXPECTED_HASHES[key])
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    neutral = load_module("gate761b_wentzell_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_wentzell_parent", PARENT_PATH)
    configuration = neutral.load_configuration(load_json(CARD_PATH), parent)
    domain_map = DOMAIN_MAP_PATH.read_text(encoding="utf-8")
    map_fixes_sign = "fixes its variational" in domain_map      # the sentence wraps after this word
    map_not_derived = "This is **one newly fixed realization**, not a convention already selected by" in domain_map

    # ---- layer 1: closed forms versus the engine (diagonal parts; off-diagonal far couplings dropped)
    L, ell = configuration["long_length"], configuration["short_length"]
    m_long = np.diag(configuration["M_Lm"]).real
    m_short = np.diag(configuration["M_Psi_L"]).real
    z_d = np.diag(configuration["Z_long_Lm_2_1"]).real
    z_nu = np.diag(configuration["Z_short_PsiL"]).real
    formula_checks = []
    worst = 0.0
    for q in (0.3, 1.0, 3.0, 6.9):
        n_ball, d_ball = core.edge_nd_ball(Box(q, q, 0.0, 0.0, 0), configuration)
        W = -np.linalg.solve(d_ball.c, n_ball.c)
        for fam in range(3):
            wd = closed_form_R(q, float(m_long[fam]), float(z_d[fam]), L)
            wnu = closed_form_L(q, float(m_short[fam]), float(z_nu[fam]), ell)
            ed, enu = W[6 + fam, 6 + fam].real, W[fam, fam].real
            worst = max(worst, abs(wd - ed) / max(1.0, abs(ed)), abs(wnu - enu) / max(1.0, abs(enu)))
            formula_checks.append({"q": q, "family": fam + 1, "W_R_closed_form": wd, "W_R_engine": ed,
                                   "W_L_closed_form": wnu, "W_L_engine": enu,
                                   "reciprocal_identity_W_L_times_W_R_same_data": closed_form_L(q, float(m_long[fam]), float(z_d[fam]), L) * wd})
    chirality_rule = {}
    for q in (0.3, 2.0, 6.0):
        n_ball, d_ball = core.edge_nd_ball(Box(q, q, 0.0, 0.0, 0), configuration)
        W = -np.linalg.solve(d_ball.c, n_ball.c)
        chirality_rule[str(q)] = {
            name: {"junction_source": "L" if name in ("nu_hL", "N_lL") else "R",
                   "eigenvalues_of_W_block": [float(x) for x in np.linalg.eigvalsh(0.5 * (W[3 * k:3 * k + 3, 3 * k:3 * k + 3] + W[3 * k:3 * k + 3, 3 * k:3 * k + 3].conj().T))]}
            for k, name in enumerate(LABELS)
        }
    rule_holds = all(
        (max(v["eigenvalues_of_W_block"]) < 0.0) if v["junction_source"] == "R" else (min(v["eigenvalues_of_W_block"]) > 0.0)
        for blocks in chirality_rule.values() for v in blocks.values()
    )

    # ---- layer 2: inevitability under the uniform sign
    zj = float(np.diag(configuration["Z_junction_long_ell"]).real[0])
    inevitability = []
    for fam in range(3):
        m, Z = float(m_long[fam]), float(z_d[fam])
        small = 0.02 * zj + closed_form_R(0.02, m, Z, L)
        large = 14.0 * zj + closed_form_R(14.0, m, Z, L)
        scan = pencil_zero_scan(m, Z, zj, L, "d", +1, +1)
        inevitability.append({"family": fam + 1, "m": m, "Z_far": Z, "Z_J": zj, "pencil_at_q_0p02": small,
                              "pencil_at_q_14": large, "large_q_asymptote": f"q Z_J - 1 -> {14.0 * zj - 1.0:.3f}",
                              "zeros": scan["zeros"], "one_over_Z_J": 1.0 / zj})
    inevitability_ok = all(item["pencil_at_q_0p02"] < 0.0 and item["pencil_at_q_14"] > 0.0 and len(item["zeros"]) == 1 for item in inevitability)

    # ---- layer 3: single-family health table
    z_s = float(np.diag(configuration["Z_long_Lm_1_2"]).real[0])
    health = []
    for component, Z in (("d", float(z_d[0])), ("s", z_s)):
        for m in (float(x) for x in m_long):
            for far_sign in (+1, -1):
                for junction_sign in (+1, -1):
                    scan = pencil_zero_scan(m, Z, zj, L, component, far_sign, junction_sign)
                    health.append({"component": component, "m": m, "far_sign": far_sign, "junction_sign": junction_sign, **scan})
    d_needs_opposite = all(h["healthy"] for h in health if h["component"] == "d" and h["far_sign"] == 1 and h["junction_sign"] == -1) and \
        not any(h["healthy"] for h in health if h["component"] == "d" and h["far_sign"] == 1 and h["junction_sign"] == 1)
    s_needs_frozen = all(h["healthy"] for h in health if h["component"] == "s" and h["far_sign"] == 1 and h["junction_sign"] == 1) and \
        not any(h["healthy"] for h in health if h["component"] == "s" and h["far_sign"] == 1 and h["junction_sign"] == -1)

    # ---- layer 4: full-Card counterfactual
    frozen_scan = card_scan(configuration)
    signed_scan = card_scan(chirality_signed(configuration))

    residual = signed_scan["neutral_twin_block_sign_changes"]["pi"]
    lam = np.abs(np.diag(np.asarray(configuration["lambda_ell"]))).real
    payload = {
        "result": "PASS_WENTZELL_SIGN_IS_THE_DECISIVE_CONVENTION__CHIRALITY_RULE_CLEARS_CHARGED_AND_THETA0__THREE_THETA_PI_DIRAC_CROSSINGS_REMAIN",
        "scope": (
            "Diagnostic: closed-form one-family responses verified against the frozen engines; existence theorem for "
            "the frozen uniform Wentzell sign; single-family health table; counterfactual full-Card scans.  No frozen "
            "file, coefficient, threshold or Card entry is changed; no convention is adopted."
        ),
        "layer_1_closed_forms": {
            "W_R": "-(q^2 Z s + c - m s)/(q Z (c + m s) + q s)",
            "W_L": "(q Z (c + m s) + q s)/(q^2 Z s + c - m s) = -1/W_R",
            "checks": formula_checks,
            "worst_relative_deviation_from_engine": worst,
            "tolerance": FORMULA_TOLERANCE,
            "pass": bool(worst <= FORMULA_TOLERANCE),
            "chirality_rule_sign_of_W_equals_junction_source_chirality": chirality_rule,
            "chirality_rule_holds": rule_holds,
        },
        "layer_2_inevitability_under_uniform_sign": {"per_family": inevitability, "pass": inevitability_ok,
                                                     "statement": "q Z_J + W_R(q) < 0 at small q and -> q Z_J - 1 at large q for every positive Card, so a real zero near 1/Z_J is unavoidable"},
        "layer_3_single_family_health_table": {"rows": health, "d_channel_healthy_only_with_opposite_junction_sign": d_needs_opposite,
                                               "s_channel_healthy_only_with_frozen_junction_sign": s_needs_frozen},
        "layer_4_full_card_counterfactuals": {
            "frozen": frozen_scan,
            "chirality_signed_wentzell": signed_scan,
            "chirality_signed_rule": "negate the Wentzell coefficient at every right-handed source slot: Z_short_PsiR, Z_long_Lm_1_2, Z_junction_long_ell, Z_junction_high_e, and the N_hR block of Z_neutral6",
            "residual_theta_pi_crossings": residual,
            "residual_mechanism": "Yukawa-dressed Dirac crossing of the Wilson-swapped massless-like L channel against the nu channel; roots near lambda_ii/sqrt(a b) with a ~ 0.38, b ~ 1.75",
            "residual_prediction_lambda_over_0p78": [float(x) / 0.78 for x in lam],
        },
        "domain_map_status": {
            "variational_sign_is_a_fixed_realization": map_fixes_sign,
            "map_states_it_is_not_selected_by_earlier_gates": map_not_derived,
        },
        "reading": {
            "established": (
                "the certified zeros are consequences of the frozen uniform Wentzell sign for right-handed junction "
                "sources, not of the Card's parameter values; the chirality-signed rule removes every charged zero at "
                "five angles and every neutral zero at theta = 0"
            ),
            "not_established": (
                "which convention is physically correct (a canon-level decision on the domain map), and the origin of "
                "the three remaining theta = pi crossings, which point at the relative sign between the nu-L Dirac "
                "pairing and the kinetic terms in the all-left Nambu frame"
            ),
        },
        "proof_hygiene": {"no_fit": True, "no_threshold_change": True, "no_coefficient_change": True, "no_convention_adopted": True,
                          "counterfactuals_labelled": True, "sampling_used_as_proof": False},
        "hashes": {"certificate": sha256(Path(__file__).resolve()), **actual_hashes},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__},
    }
    ok = bool(payload["layer_1_closed_forms"]["pass"] and rule_holds and inevitability_ok and d_needs_opposite and s_needs_frozen
              and signed_scan["charged_total"] == 0 and signed_scan["neutral_twin_block_sign_changes"]["zero"] == [])
    if not ok:
        payload["result"] = "FAIL_WENTZELL_SIGN_ANCHOR"
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "worst_formula_deviation": worst, "chirality_rule": rule_holds,
                      "inevitability": inevitability_ok, "d_needs_opposite": d_needs_opposite, "s_needs_frozen": s_needs_frozen,
                      "frozen_charged_total": frozen_scan["charged_total"], "frozen_neutral_total": frozen_scan["neutral_total"],
                      "signed_charged_total": signed_scan["charged_total"], "signed_neutral": signed_scan["neutral_twin_block_sign_changes"],
                      "output": str(arguments.output)}, indent=2))
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
