#!/usr/bin/env python3
"""Finite-sample lepton response diagnostics on the predeclared large-W family (v2).

The uniform high-scale decoupling theorem (decoupling audit) proves Wilson
potential and curvature convergence under hypotheses H1--H6 on each complete
determinant block.  The no-fit sidecar ``GATE761B_NOFIT_LARGE_W_SCALING_FAMILY``
predeclares one coefficient trajectory ``W -> infinity`` (short edge
``ell_w = pi L / (2W)``, high kinetics ``~ s``, cross bridges ``~ sqrt(s)``,
fixed ``M_hh``, fixed long data; ``s = W_0/W``).  This script evaluates
diagnostics at eight finite W values with the frozen engines and the v2
convention installed, using the family certificate's own ``instantiate``.

H1 is a structural support property of the implemented high-edge response.
H2 samples the BARE high response; it does not establish passivity of the
complete canonically normalized reduced boundary response.  H3 compares
sampled Schur complements with a large FINITE W proxy, not a proved limit.
H4 uses finite differences at finitely many q and theta values with no
derivative remainder estimate.  H5 samples a charged kernel at theta=0 and
near-origin singular values; the separate neutral atlas covers only its
stated domains and selected W values.  These diagnostics do not prove the
all-q/all-theta/all-W hypotheses of the decoupling theorem.

The lepton relative integrals are approximated only on 0<q<24, with
Gauss--Legendre orders 8 and 16 at four angles for each W.  Their difference
is an empirical quadrature diagnostic, not a certified error bound.  No
tail beyond q=24 or finite-proxy-to-infinite-W error is certified here.
Neither full convergence nor its rate follows from these samples.

The historical filename is retained for provenance.  Analytical status is
NOT_CERTIFIED even if every existing numerical diagnostic passes.  H6 is
not evaluated by these constant-background fermion determinants.  No gauge
or coloured sector or potential minimum is computed.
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
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))

import mpmath  # noqa: E402

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"
FAMILY_JSON = AUDIT_DIR / "GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json"
FAMILY_CERT = AUDIT_DIR / "GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_CERTIFICATE.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_RESULT.json"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
}
NU, NH, LL, NL = [0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11]
HIGH12 = NU + NH
LONG12 = LL + NL
W0 = 2.0 * math.pi
FAMILY_W = [W0 * 2 ** k for k in range(0, 8)]          # 2pi ... 256 pi
LIMIT_W = W0 * 2 ** 22                                  # numerical proxy for W -> infinity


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


def herm(m: np.ndarray) -> np.ndarray:
    return 0.5 * (m + m.conj().T)


def block_diag(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=complex)
    b = np.asarray(b, dtype=complex)
    out = np.zeros((a.shape[0] + b.shape[0], a.shape[1] + b.shape[1]), dtype=complex)
    out[: a.shape[0], : a.shape[1]] = a
    out[a.shape[0]:, a.shape[1]:] = b
    return out


class Sector:
    """Lepton sectors at one family point, v2 installed on the shared core."""

    def __init__(self, core: Any, convention: Any, cfg: dict[str, Any], core_lr: Any):
        self.core, self.cfg, self.core_lr = core, cfg, core_lr   # core: v2 all-left frame (neutral); core_lr: frozen L/R frame (charged)
        self.signed = convention.wentzell_signed(cfg)
        self.K0, self.M0 = core.local_kinetic_base(cfg), core.local_mass(cfg)
        self.Box = core.Box

    # neutral chart-free block and official log ratio
    def x24(self, q: float, theta: float) -> np.ndarray:
        return self.core.chart_free_x_ball(self.Box(q, q, theta, theta, 0), self.cfg).c

    def r_neutral(self, q: float, theta: float) -> float:
        return float(np.linalg.slogdet(self.x24(q, theta))[1] - np.linalg.slogdet(self.x24(q, 0.0))[1])

    # charged matching matrix and official log ratio
    def charged(self, q: float, theta: float) -> tuple[np.ndarray, np.ndarray]:
        c, s = self.core_lr, self.signed
        n_h, d_h = c.high_nd_ball(q, q, s)
        n_l, d_l = c.long_nd_ball(q, q, theta, theta, s)
        b_h = q * block_diag(s["Z_junction_high_ell"], s["Z_junction_high_e"])
        b_l = q * block_diag(s["Z_junction_long_ell"], s["Z_junction_long_e"])
        br = block_diag(s["lambda_ell"], s["lambda_e"])
        z, i6 = np.zeros((6, 6)), np.eye(6)
        m = np.block([[n_h.c, z, d_h.c, z], [z, n_l.c, z, d_l.c], [b_h, br, i6, z], [br.conj().T, b_l, z, i6]])
        k = np.block([[b_h - np.linalg.solve(d_h.c, n_h.c), br], [br.conj().T, b_l - np.linalg.solve(d_l.c, n_l.c)]])
        return m, k

    def r_charged(self, q: float, theta: float) -> float:
        return float(np.linalg.slogdet(self.charged(q, theta)[0])[1] - np.linalg.slogdet(self.charged(q, 0.0)[0])[1])

    # high-edge responses (angle-blind) and the complete high response seen from the long slots
    def high_response(self, q: float) -> np.ndarray:
        n, d = self.core.high_nd_ball(q, q, self.cfg)
        return -np.linalg.solve(d.c, n.c)

    def long_response(self, q: float, theta: float) -> np.ndarray:
        n, d = self.core.long_nd_ball(q, q, theta, theta, self.cfg)
        return -np.linalg.solve(d.c, n.c)

    def sigma_long(self, q: float) -> np.ndarray:
        """Schur complement of the long-edge-free reduced junction operator onto the 12 Nambu long slots."""

        W12 = np.zeros((12, 12), dtype=complex)
        W12[np.ix_(HIGH12, HIGH12)] = self.high_response(q)
        p_np = np.zeros((12, 12), dtype=complex)
        p_np[3:9, 3:9] = np.eye(6)
        q_np = np.eye(12) - p_np
        s1 = np.block([[q_np, p_np], [p_np, q_np]])
        s2 = np.block([[q_np, -p_np], [-p_np, q_np]])
        bulk = s1.T @ np.block([[np.zeros((12, 12)), -W12.T], [W12, np.zeros((12, 12))]]) @ s2
        K = q * self.K0
        xj = np.block([[self.M0, -K.T], [K, self.M0.conj()]])
        J = bulk + xj
        high = HIGH12 + [12 + i for i in HIGH12]
        long = LONG12 + [12 + i for i in LONG12]
        return J[np.ix_(long, long)] - J[np.ix_(long, high)] @ np.linalg.solve(J[np.ix_(high, high)], J[np.ix_(high, long)])


def integrate_lepton(sector: Sector, theta: float, nodes: int) -> tuple[float, float]:
    """Approximate (1/8pi^2) int_0^24 q^3 (-2 R_e - R_N) dq.

    Returns finite-panel quadrature value and sampled absolute-integrand
    mass.  Neither quadrature remainder nor the omitted q>=24 tail is bounded.
    """

    x_nodes, w_nodes = np.polynomial.legendre.leggauss(nodes)
    total, mass = 0.0, 0.0
    panels = [(0.0, 0.2), (0.2, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 0.96)]   # t in [0, 0.96): x up to 24
    for a, b in panels:
        for xn, wn in zip(x_nodes, w_nodes):
            t = 0.5 * (b - a) * xn + 0.5 * (a + b)
            x = t / (1.0 - t)
            jac = 1.0 / (1.0 - t) ** 2 * 0.5 * (b - a) * wn
            xi = -2.0 * sector.r_charged(x, theta) - sector.r_neutral(x, theta)
            total += x ** 3 * xi * jac
            mass += x ** 3 * abs(xi) * jac
    return total / (8.0 * math.pi ** 2), mass / (8.0 * math.pi ** 2)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    mismatched = [name for name in EXPECTED_HASHES if actual[name] != EXPECTED_HASHES[name]]
    if mismatched:
        raise AssertionError(f"frozen inputs changed: {mismatched}")
    family_hashes = {FAMILY_JSON.name: sha256(FAMILY_JSON), FAMILY_CERT.name: sha256(FAMILY_CERT)}

    core = load_module("gate761b_lw_core", CORE_PATH)
    core.iv.dps = 40
    convention = load_module("gate761b_lw_convention", CONVENTION_PATH)
    neutral = load_module("gate761b_lw_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_lw_parent", PARENT_PATH)
    family = load_module("gate761b_lw_family", FAMILY_CERT)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    core.corrected_local_ledger(neutral)
    convention.install_neutral(core)
    core_lr = load_module("gate761b_lw_core_lr", CORE_PATH)
    core_lr.iv.dps = 40
    core_lr.corrected_local_ledger(neutral)

    def sector_at(W: float) -> tuple[Sector, float]:
        card_W, s = family.instantiate(card, W)
        return Sector(core, convention, neutral.load_configuration(card_W, parent), core_lr), s

    base, s0 = sector_at(W0)
    base_recovery = float(np.abs(base.x24(1.0, 0.9) - Sector(core, convention, neutral.load_configuration(card, parent), core_lr).x24(1.0, 0.9)).max())
    limit, _ = sector_at(LIMIT_W)

    q_grid = np.concatenate([np.linspace(0.03, 1.0, 25), np.linspace(1.2, 8.0, 35)])
    report = {}
    h2_min, h1_max = math.inf, 0.0
    h3_rows = []
    h5_inertia, h5_gap = set(), math.inf
    integrals = {}
    for W in FAMILY_W:
        sec, s = sector_at(W)
        # This self-comparison is only a reproducibility check.  H1's support
        # claim comes from the formula's absence of theta, not this identity.
        h1_max = max(h1_max, float(np.abs(sec.high_response(2.0) - sec.high_response(2.0)).max()))
        # H2 diagnostic samples only the bare high response.  No complete
        # canonically normalized Schur-response passivity test is performed.
        hmin = math.inf
        for q in q_grid:
            Wh = sec.high_response(float(q))
            hmin = min(hmin, float(np.linalg.eigvalsh(herm(Wh)).min()))
            m_l, k = sec.charged(float(q), 0.0)
            eig = np.linalg.eigvalsh(herm(k))
            h5_inertia.add(int(np.sum(eig < 0)))
            h5_gap = min(h5_gap, float(np.abs(eig).min()))
        h2_min = min(h2_min, hmin)
        # H3 diagnostic: Sigma at the finite LIMIT_W is a proxy, not Sigma_inf.
        # The maximum covers the selected q_grid points in the window only.
        window = max(0.5 * math.log(W / W0 * 2 * math.pi), 0.5)
        worst_ratio = 0.0
        for q in q_grid:
            if q > window:
                continue
            diff = float(np.linalg.norm(sec.sigma_long(float(q)) - limit.sigma_long(float(q)), 2))
            worst_ratio = max(worst_ratio, diff * (W / W0) / (1.0 + float(q)))
        h3_rows.append({"W": W, "s": s, "window_q_max": window, "sample_max_norm_diff_to_finite_proxy_times_W_over_W0_over_1_plus_q": worst_ratio})
        # Near-origin finite-tolerance diagnostics; not an exact rank proof at q=0.
        X0 = sec.x24(1e-12, 0.0)
        sv = np.linalg.svd(X0, compute_uv=False)
        heavy = [i for i in range(24) if i not in (0, 1, 2, 12, 13, 14)]
        light = [0, 1, 2, 12, 13, 14]
        def schur(q, t):
            X = sec.x24(q, t)
            return X[np.ix_(light, light)] - X[np.ix_(light, heavy)] @ np.linalg.solve(X[np.ix_(heavy, heavy)], X[np.ix_(heavy, light)])
        h = 1e-4
        A0 = (schur(h, 0.0) - schur(-h, 0.0)) / (2 * h) if False else (schur(h, 0.0) - schur(1e-12, 0.0)) / h
        B0 = (schur(1e-12, h) - schur(1e-12, 0.0)) / h ** 2
        lam = np.linalg.eigvals(np.linalg.solve(A0, B0))
        light_masses = sorted(float(abs(v.imag)) for v in lam if v.imag > 0)
        # Finite-cutoff quadrature diagnostic at two orders (nodes are not nested).
        ints = {}
        for theta in (math.pi / 4, math.pi / 2, 3 * math.pi / 4, math.pi):
            v8, m8 = integrate_lepton(sec, theta, 8)
            v16, m16 = integrate_lepton(sec, theta, 16)
            ints[f"{theta:.6f}"] = {"order8": v8, "order16": v16, "order_difference": abs(v16 - v8), "sampled_abs_integrand_mass": m16}
        integrals[f"{W:.6f}"] = ints
        report[f"{W:.6f}"] = {"s": s, "sampled_bare_high_response_min_eigenvalue": hmin, "near_origin_numerical_nullity": int(np.sum(sv < 1e-10)),
                              "near_origin_q": 1e-12, "nullity_singular_value_threshold": 1e-10,
                              "finite_difference_light_mass_ratios_over_theta2": light_masses}

    # H4 sampled scaled finite differences.  No analytic derivative remainder
    # or continuous-domain bound is supplied by this diagnostic.
    h4 = []
    worst_h4 = 0.0
    for q in np.linspace(0.5, 12.0, 24):
        for theta in (0.3, 1.2, 2.2, 3.0):
            d = 1e-3
            P0 = base.long_response(float(q), theta) - base.long_response(float(q), 0.0)
            P1 = (base.long_response(float(q), theta + d) - base.long_response(float(q), theta - d)) / (2 * d)
            P2 = (base.long_response(float(q), theta + d) - 2 * base.long_response(float(q), theta) + base.long_response(float(q), theta - d)) / d ** 2
            row = [float(np.linalg.norm(P, 2) * math.exp(2 * float(q))) for P in (P0, P1, P2)]
            worst_h4 = max(worst_h4, max(row))
            h4.append({"q": float(q), "theta": theta, "norm_times_exp_2q_j0_j1_j2": row})
    h4_ok = worst_h4 < 1e6 and all(r["norm_times_exp_2q_j0_j1_j2"][0] < 100 for r in h4 if r["q"] >= 4)

    # Observed differences of finite-cutoff quadratures at finite W; not an
    # application or proof of the decoupling theorem's convergence conclusion.
    convergence = {}
    keys = [f"{W:.6f}" for W in FAMILY_W]
    for theta_key in integrals[keys[0]]:
        seq = [integrals[k][theta_key]["order16"] for k in keys]
        diffs = [abs(seq[i + 1] - seq[i]) for i in range(len(seq) - 1)]
        rates = [math.log(diffs[i] / diffs[i + 1]) / math.log(2.0) if diffs[i + 1] > 0 else None for i in range(len(diffs) - 1)]
        convergence[theta_key] = {"values_by_W": seq, "successive_differences": diffs, "observed_convergence_orders_in_W": rates}
    h3_ok = all(r["sample_max_norm_diff_to_finite_proxy_times_W_over_W0_over_1_plus_q"] < 50.0 for r in h3_rows)
    overall = bool(base_recovery < 1e-12 and h1_max == 0.0 and h2_min > 0.0 and h3_ok and h4_ok and h5_inertia == {6} and h5_gap > 0.0
                   and all(v["near_origin_numerical_nullity"] == 6 for v in report.values()))
    payload = {
        "schema_version": 2,
        "result": ("DIAGNOSTICS_PASS__LEPTON_LARGE_W_HYPOTHESES_NOT_CERTIFIED" if overall else "DIAGNOSTICS_FAIL__LEPTON_LARGE_W_HYPOTHESES_NOT_CERTIFIED"),
        "analytical_status": "NOT_CERTIFIED",
        "diagnostics_passed": overall,
        "family": {"id": "support-homogeneous-short-edge-collapse-v1", "W_values": FAMILY_W, "limit_proxy_W": LIMIT_W, "base_card_recovery_error": base_recovery,
                   "limit_proxy_error_certified": False, "hashes": family_hashes},
        "sample_domains": {"q_grid_H2_H3_H5": q_grid.tolist(), "charged_inertia_theta": 0.0,
                           "q_grid_H4": np.linspace(0.5, 12.0, 24).tolist(), "angles_H4": [0.3, 1.2, 2.2, 3.0], "theta_finite_difference_step_H4": 1e-3},
        "H1_strict_support": {"status": "STRUCTURAL_IN_IMPLEMENTED_RESPONSE", "self_comparison_error": h1_max,
                              "note": "high-edge N,D have no theta argument; self-comparison is tautological and supplies no independent mathematical proof"},
        "H2_passivity": {"status": "OPEN_FOR_COMPLETE_REDUCED_RESPONSE", "sampled_bare_response_check_passed": h2_min > 0.0,
                         "minimum_bare_high_response_eigenvalue_over_sample_grid": h2_min,
                         "note": "Bare-response positivity does not prove passivity or a contraction bound for the complete canonically normalized reduced response with all junction and mixing terms."},
        "H3_quantified_limit": {"status": "NOT_CERTIFIED", "sample_check_passed": h3_ok, "diagnostic_threshold": 50.0,
                                "proposed_alpha": 1, "proposed_a": 1, "rows": h3_rows,
                                "note": "Finite-sample maximum relative to finite LIMIT_W; no continuous-q/W supremum or proxy-to-limit error is established."},
        "H4_long_return": {"status": "NOT_CERTIFIED", "sample_check_passed": h4_ok,
                           "sample_max_scaled_finite_difference_norm_j_le_2": worst_h4, "rows": h4,
                           "note": "Long data are fixed in W. This alone does not extend the sampled q/theta bound or control finite-difference truncation and roundoff; thresholds 1e6 and 100 remain diagnostics."},
        "H5_coherent_zero_modes": {"status": "NOT_CERTIFIED_FOR_CONTINUOUS_FAMILY", "sampled_charged_kernel_negative_inertia_counts_at_theta_zero": sorted(h5_inertia), "sampled_charged_kernel_gap_min": h5_gap,
                                   "near_origin_numerical_nullity_six_at_sampled_W": all(v["near_origin_numerical_nullity"] == 6 for v in report.values()),
                                   "neutral_atlas_scope": "GATE761B_V2_LARGE_W_FAMILY_NEUTRAL_ATLAS_RESULT.json covers its stated q/theta boxes at selected W values, not every W on this family."},
        "H6_canonical_residue": {"status": "NOT_EVALUATED_BY_THIS_SCRIPT", "note": "These constant-background fermion determinants do not identify the required canonical residue; a derivative-background calculation is needed."},
        "per_W": report,
        "lepton_relative_integrals": {"definition": "Finite-panel approximation to (1/8pi^2) int_0^24 q^3 (-2 R_e - R_N) dq; leptons only, theta-subtracted, no gauge or coloured sector",
                                      "q_cutoff": 24.0, "quadrature_error_certified": False, "omitted_tail_certified": False,
                                      "continuous_W_convergence_certified": False, "by_W": integrals, "sampled_W_convergence_diagnostics": convergence,
                                      "note": "Gauss-Legendre orders 8 and 16 do not share nested nodes. Their agreement is not a rigorous quadrature error bound."},
        "unresolved_proof_obligations": [
            "Prove passivity or the required contractive reflection estimate for the complete canonically normalized reduced high response, including junction and mixing terms.",
            "Derive the actual W=infinity response and bound its difference from finite W uniformly on the moving continuous-q window; control the finite LIMIT_W proxy error.",
            "Bound exact theta derivatives through order two over the required q/theta/W domain, with valid infrared and ultraviolet estimates.",
            "Prove coherent zero modes and absence of relevant determinant zeros for the whole continuous family, including endpoints, not only selected W atlases or finite-tolerance ranks.",
            "Certify quadrature remainders and the omitted q>=24 tail before using the finite-cutoff observations as full integrals or convergence rates.",
            "Evaluate the canonical residue in a consistent derivative-background theory and include coloured and gauge/BFV blocks for any full physical conclusion.",
        ],
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0, "family_powers_changed": 0},
        "hashes": {**actual, **family_hashes, Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "analytical_status": payload["analytical_status"], "diagnostics_passed": overall,
                      "H2_sample_min": h2_min, "H3": h3_rows, "H4_sample_max": worst_h4, "H5_samples": {"inertia": sorted(h5_inertia), "gap": h5_gap},
                      "per_W": report, "convergence": convergence}, indent=2, default=str))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
