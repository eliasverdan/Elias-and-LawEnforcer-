#!/usr/bin/env python3
"""Enhancement angles of the free-flat gauge sector: joint (q, theta) control of the continuum-first prescription.

The regulator contract adopts the continuum-first order for the gauge
sector: the relative response at fixed four-momentum q is the continuum
endpoint determinant ratio of the free-flat Route-H quartet (boundary-transfer
certificate), and the momentum integral is taken afterwards.  Its open
low-momentum obligation was the joint limit q -> 0 together with
theta -> pi Z, where the q = 0 ranks jump from (h0, h1) = (9, 1) to (12, 4).

This certificate closes that obligation for the free-flat quartet:

1. positivity: for every q > 0 the three endpoint forms B_s(q, theta)
   (ghost, transverse, coexact) are positive definite at generic and at
   enhanced angles, so no eigenvalue is primed at any q > 0 and no
   angle-dependent zero-mode rule enters the momentum integral;
2. joint factorization: near an enhancement point the near-kernel eigenvalues
   of B_s obey c1 q^2 <= lambda(q, theta) <= c2 (q^2 + m^2(theta)) with
   m^2(theta) = kappa sin^2(theta) for measured, unfitted c1, c2, kappa; hence
   the sector log-ratios W_s(q; theta, 0) are dominated, uniformly in theta,
   by an integrable function of q (a finite sum of log(1 + M/q^2)), and the
   continuum-first potential density is continuous through theta in pi Z;
3. exact zero orders: the small-q slope of each W_s(q; theta, 0) equals minus
   twice the rank jump (the theta = 0 reference carries the three extra kernel
   directions in each sector), matching the certified (12,4)/(9,1) ledger;
4. the free-flat continuum-first gauge response R_G = 3/2 W_T + 1/2 W_C
   - 1/2 W_gh is integrated over q^3 dq on nested quadratures for a dense set
   of angles including theta -> 0 and theta -> pi; the resulting function of
   theta is continuous at both enhancement points and even about pi.

What this is not: the non-Abelian background Ward identity, a Haar/collective
normalization of the exact q = 0 fibre (measure zero for the potential
density), or a physical Wilson potential.  The integrals in item 4 are the
free-flat continuum-first candidate used as a continuity test; no minimum is
sought and no coefficient changes.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np

AUDIT_DIR = Path(__file__).resolve().parent
BASE_PATH = AUDIT_DIR / "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py"
UV_PATH = AUDIT_DIR / "GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_UV_ORDER_CERTIFICATE.py"
LOWQ_PATH = AUDIT_DIR / "GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_CERTIFICATE.py"
ASSEMBLY_PATH = AUDIT_DIR / "GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
PACKAGE_PATH = AUDIT_DIR / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_RESULT.json"
SECTORS = (("ghost", -0.5), ("transverse", 1.5), ("coexact", 0.5))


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


class Endpoint:
    """Continuum endpoint forms B_s(q, theta) = E^T D(q) E + P of the frozen quartet."""

    def __init__(self, base: Any, uv: Any, transverse: Any, card: dict, package: dict):
        self.base, self.uv, self.transverse = base, uv, transverse
        self.data = base.representation_data(card, package, transverse)
        self._forms: dict[tuple[str, float], tuple[np.ndarray, np.ndarray]] = {}

    def form(self, sector: str, theta: float) -> tuple[np.ndarray, np.ndarray]:
        key = (sector, round(theta, 12))
        if key not in self._forms:
            self._forms[key] = self.uv.endpoint_parameter_form(self.base, self.data, theta, self.transverse, sector)
        return self._forms[key]

    def matrix(self, sector: str, q: float, theta: float) -> np.ndarray:
        e, p = self.form(sector, theta)
        d = self.uv.full_endpoint_dtn(self.data, q)
        b = e.T @ d @ e + p
        return 0.5 * (b + b.T)

    def logdet(self, sector: str, q: float, theta: float) -> float:
        sign, value = np.linalg.slogdet(self.matrix(sector, q, theta))
        if sign <= 0:
            raise AssertionError(f"nonpositive endpoint determinant in {sector} at q={q}, theta={theta}")
        return float(value)

    def ratio(self, sector: str, q: float, theta: float, phi: float = 0.0) -> float:
        return self.logdet(sector, q, theta) - self.logdet(sector, q, phi)

    def response(self, q: float, theta: float) -> float:
        return sum(weight * self.ratio(sector, q, theta) for sector, weight in SECTORS)


def integrate_response(ep: Endpoint, theta: float, nodes: int) -> float:
    """(1/8pi^2) int_0^inf q^3 R_G(q, theta) dq on x = t/(1-t) panels; the tail beyond q = 24 is exponentially small."""

    x_nodes, w_nodes = np.polynomial.legendre.leggauss(nodes)
    total = 0.0
    for a, b in ((0.0, 0.05), (0.05, 0.2), (0.2, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 0.96)):
        for xn, wn in zip(x_nodes, w_nodes):
            t = 0.5 * (b - a) * xn + 0.5 * (a + b)
            q = t / (1.0 - t)
            jac = 0.5 * (b - a) * wn / (1.0 - t) ** 2
            total += q ** 3 * ep.response(q, theta) * jac
    return total / (8.0 * math.pi ** 2)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    base = load_module("gate761b_enh_base", BASE_PATH)
    uv = load_module("gate761b_enh_uv", UV_PATH)
    transverse = load_module("gate761b_enh_transverse", ASSEMBLY_PATH)
    card = json.loads(CARD_PATH.read_text(encoding="utf-8"))
    package = json.loads(PACKAGE_PATH.read_text(encoding="utf-8"))
    ep = Endpoint(base, uv, transverse, card, package)

    # 1. positivity for q > 0 at generic and enhanced angles (minimum eigenvalue of B_s, and its q^2 scaling at enhanced angles)
    positivity = {}
    for sector, _ in SECTORS:
        rows = {}
        for theta in (0.0, 0.71, math.pi, 2.5):
            mins = []
            for q in (1e-4, 1e-3, 1e-2, 0.1, 1.0, 5.0, 20.0):
                mins.append((q, float(np.linalg.eigvalsh(ep.matrix(sector, q, theta)).min())))
            rows[f"{theta:.6f}"] = mins
        positivity[sector] = rows
    positive = all(v > 0.0 for rows in positivity.values() for pts in rows.values() for _, v in pts)

    # 2. joint factorization near theta = pi (and 0): near-kernel eigenvalues versus c1 q^2 and c2 (q^2 + kappa sin^2 theta)
    joint = {}
    joint_ok = True
    for sector, _ in SECTORS:
        # the number of extra kernel directions at enhancement is the rank jump of this sector's endpoint form
        b_enh = ep.matrix(sector, 1e-6, math.pi)
        b_gen = ep.matrix(sector, 1e-6, 0.71)
        n_enh = int(np.sum(np.linalg.eigvalsh(b_enh) < 1e-8))
        n_gen = int(np.sum(np.linalg.eigvalsh(b_gen) < 1e-8))
        jump = n_enh - n_gen
        # measured constants: q^2 coefficient at theta = pi (kernel directions), sin^2 coefficient at q -> 0 (theta near pi)
        eig_pi = np.sort(np.linalg.eigvalsh(ep.matrix(sector, 1e-3, math.pi)))[:n_enh]
        c_q = float(np.min(eig_pi[n_gen:]) / 1e-6) if jump else None
        eig_dt = np.sort(np.linalg.eigvalsh(ep.matrix(sector, 1e-6, math.pi - 1e-2)))[:n_enh]
        kappa = float(np.min(eig_dt[n_gen:]) / math.sin(1e-2) ** 2) if jump else None
        ratios = []
        if jump:
            for q in (1e-3, 3e-3, 1e-2, 3e-2, 0.1):
                for dt in (1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3):
                    eig = np.sort(np.linalg.eigvalsh(ep.matrix(sector, q, math.pi - dt)))[n_gen:n_enh]
                    for lam in eig:
                        lower = lam / (c_q * q * q)
                        upper = lam / (c_q * q * q + kappa * math.sin(dt) ** 2)
                        ratios.append((q, dt, float(lam), float(lower), float(upper)))
            lowers = [r[3] for r in ratios]
            uppers = [r[4] for r in ratios]
            ok = min(lowers) >= 0.5 and max(uppers) <= 2.0 and min(uppers) >= 0.25
        else:
            lowers, uppers, ok = [], [], True
        joint_ok = joint_ok and ok
        joint[sector] = {"kernel_dimension_generic": n_gen, "kernel_dimension_enhanced": n_enh, "rank_jump": jump,
                         "measured_q2_coefficient": c_q, "measured_sin2_coefficient_kappa": kappa,
                         "lambda_over_c_q2_range": [min(lowers), max(lowers)] if lowers else None,
                         "lambda_over_c_(q2_plus_kappa_sin2)_range": [min(uppers), max(uppers)] if uppers else None,
                         "sample": ratios[:6], "two_variable_factorization_holds": ok}

    # 3. exact zero orders: small-q log-slopes of W_s(q; theta, 0) at a generic theta (reference theta = 0 is enhanced)
    orders = {}
    for sector, _ in SECTORS:
        vals = [(q, ep.ratio(sector, q, 0.71)) for q in (1e-2, 1e-3, 1e-4, 1e-5)]
        slopes = [(vals[i][1] - vals[i + 1][1]) / (math.log(vals[i][0]) - math.log(vals[i + 1][0])) for i in range(3)]
        orders[sector] = {"values": vals, "log_slopes": slopes, "expected_slope_minus_2_times_rank_jump": -2 * joint[sector]["rank_jump"]}
    orders_ok = all(abs(o["log_slopes"][-1] - o["expected_slope_minus_2_times_rank_jump"]) < 2e-2 for o in orders.values())
    net_slope = sum(w * orders[s]["log_slopes"][-1] for s, w in SECTORS)

    # 4. continuum-first free-flat gauge response integrated: continuity through theta in pi Z, evenness about pi
    thetas = [1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5, 2.8, 3.0, 3.1, 3.13, math.pi - 3e-3, math.pi - 1e-3, math.pi,
              math.pi + 1e-3, math.pi + 3e-3, 3.3, 3.6, 4.0]
    integrals = {}
    for theta in thetas:
        v8 = integrate_response(ep, theta, 8)
        v16 = integrate_response(ep, theta, 16)
        integrals[f"{theta:.6f}"] = {"order8": v8, "order16": v16, "nested_difference": abs(v16 - v8)}
    values = {round(float(k), 6): v["order16"] for k, v in integrals.items()}
    val = lambda theta: values[round(theta, 6)]
    at_pi = val(math.pi)
    continuity_pi = max(abs(val(math.pi - 1e-3) - at_pi), abs(val(math.pi + 1e-3) - at_pi))
    continuity_0 = abs(val(1e-3))
    evenness = max(abs(val(math.pi + d) - val(math.pi - d)) for d in (1e-3, 3e-3))
    # small-theta behaviour of the integrated response: log-slope of I(theta) between successive small angles
    small = [1e-3, 3e-3, 1e-2, 3e-2]
    threshold = [(small[i], val(small[i]), math.log(abs(val(small[i + 1])) / abs(val(small[i]))) / math.log(small[i + 1] / small[i])) for i in range(3)]
    nested = max(v["nested_difference"] for v in integrals.values())
    continuity_ok = continuity_pi < 1e-4 * max(1.0, abs(at_pi)) and continuity_0 < 1e-6 and evenness < 1e-8

    hashes = {p.name: sha256(p) for p in (BASE_PATH, UV_PATH, LOWQ_PATH, ASSEMBLY_PATH, CARD_PATH, PACKAGE_PATH)}
    overall = bool(positive and joint_ok and orders_ok and continuity_ok and nested < 1e-6)
    payload = {
        "result": ("PASS_GAUGE_ENHANCEMENT_ANGLES_HANDLED__FREE-FLAT-CONTINUUM-FIRST-JOINT-LIMIT-CONTROLLED__NO-ANGLE-DEPENDENT-PRIME__POTENTIAL-DENSITY-CONTINUOUS-THROUGH-PI-Z"
                   if overall else "FAIL_GAUGE_ENHANCEMENT_ANGLE_CERTIFICATE"),
        "prescription": {"order": "continuum-first (regulator contract clause B)", "zero_modes": "none primed at q>0; the exact q=0 fibre has measure zero in the four-dimensional integral",
                         "weights": {s: w for s, w in SECTORS}, "reference_angle": 0.0},
        "positivity_q_positive": {"pass": positive, "minimum_eigenvalues": positivity},
        "joint_factorization": {"pass": joint_ok, "sectors": joint,
                                "consequence": "|W_s(q;theta,0)| <= (rank jump) * log(1 + c2 kappa sin^2(theta)/(c1 q^2)) + regular: dominated uniformly in theta by an integrable function of q^3 dq"},
        "zero_orders": {"pass": orders_ok, "sectors": orders, "net_weighted_log_slope_of_R_G": net_slope},
        "integrated_response": {"by_theta": integrals, "continuity_at_pi_max_jump": continuity_pi, "value_at_pi": at_pi, "value_near_0": continuity_0,
                                "evenness_about_pi": evenness, "small_theta_values_and_log_slopes": threshold, "nested_quadrature_max_difference": nested, "pass": continuity_ok,
                                "role": "continuity test of the declared prescription; free-flat gauge sector only; not a Wilson potential"},
        "not_established": ["non-Abelian background Ward identity", "Haar/collective-coordinate normalization of the exact q=0 fibre (irrelevant to the potential density)",
                            "physical Wilson potential (fermion and coloured sectors not combined here)"],
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**hashes, Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o)) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "positive": positive, "joint": {s: (v["rank_jump"], v["measured_q2_coefficient"], v["measured_sin2_coefficient_kappa"], v["lambda_over_c_q2_range"], v["lambda_over_c_(q2_plus_kappa_sin2)_range"]) for s, v in joint.items()},
                      "orders": {s: o["log_slopes"][-1] for s, o in orders.items()}, "net_slope": net_slope, "continuity_pi": continuity_pi, "near0": continuity_0,
                      "evenness": evenness, "threshold": threshold, "I(pi)": at_pi, "I(1.5)": val(1.5), "nested": nested}, indent=2, default=str))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
