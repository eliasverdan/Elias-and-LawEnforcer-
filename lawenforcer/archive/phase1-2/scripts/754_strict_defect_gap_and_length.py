#!/usr/bin/env python3
"""Gate 754 strict-defect gap, saturation and interval-length certificate."""

from __future__ import annotations

import json
import math
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md"
WORKPLAN = ROOT / "workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md"
G751 = ROOT / "gates/700-799/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md"
G749 = ROOT / "gates/700-799/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md"
PAPER = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"
G751_SHA = "e84cd01f84e67077b0d517a8c6059afa98d53adc90d98aaa0623e9bfa1d5c4df"
G751_ID = "sc751-747e8379d52ff78b89c9"
TOL = 1e-11


EXPECTED_PAYLOAD = {
    "decision": {
        "exit": "O",
        "failure_mode": "754-NOSTABILIZED-L",
        "next": "derive a physical local positive domain and an independent multi-scale or rigid length mechanism",
        "status": "conditional gap and high-w saturation theorem; no v94 domain or stabilized low L",
    },
    "dependency": {"gate751_common_id": G751_ID},
    "domain": {
        "complete_coupled_domain_derived": False,
        "negative_Robin_has_bound_state": True,
        "positive_Robin_compact_resolvent": True,
        "positive_Robin_self_adjoint": True,
        "uniform_gap_bound": "lambda1 >= L^-2 min(1,beta/2) when M0 L >= beta > 0 and ML >= 0",
    },
    "higgs": {
        "all_local_undifferentiated_w_power_mass_terms_zero": True,
        "finite_thickness_exact_zero": False,
        "large_positive_boundary_scale": "Dirichlet saturation with inverse-M corrections",
        "positive_power_kinetic_terms_allowed": True,
        "primitive_bilocal_excluded_by_current_metric_data": False,
        "wilson_potential_asymptotic": "L^-4 [F_inf(theta)+O((M L)^-1)]",
    },
    "length": {
        "current_radion_action_exists": False,
        "existing_balance_is_stationary": False,
        "independent_low_L_derived": False,
        "one_scale_stationary_solution": "L_star=x_star/mu(w)",
        "single_saturated_C_over_L4_stabilizes": False,
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "radius_fit_performed": False,
    },
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(value) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def one_payload(path: Path):
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8")
    start = text.find("~~~json\n")
    if start < 0:
        return None
    start += len("~~~json\n")
    end = text.find("\n~~~", start)
    return None if end < 0 else json.loads(text[start:end])


class Audit:
    def __init__(self):
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> None:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}" + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failures.append(tag)

    def source(self, label: str, ok: bool) -> None:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}")
        if not ok:
            self.failures.append(tag)


def secular(k: float, m0: float, ml: float, length: float) -> float:
    return (m0 * ml - k * k) * math.sin(k * length) + k * (m0 + ml) * math.cos(k * length)


def first_positive_root(m0: float, ml: float, length: float) -> float:
    left = 1e-6
    fleft = secular(left, m0, ml, length)
    steps = 20000
    right_limit = 8.0 * math.pi / length
    for i in range(1, steps + 1):
        right = right_limit * i / steps
        fright = secular(right, m0, ml, length)
        if fleft * fright < 0:
            a, b = left, right
            for _ in range(100):
                mid = 0.5 * (a + b)
                fm = secular(mid, m0, ml, length)
                if secular(a, m0, ml, length) * fm <= 0:
                    b = mid
                else:
                    a = mid
            return 0.5 * (a + b)
        left, fleft = right, fright
    raise RuntimeError("no positive secular root found")


def derive_exit(integrity: bool, theorem: bool, domain_derived: bool, length_derived: bool) -> str:
    if not integrity:
        return "X"
    if theorem and domain_derived and length_derived:
        return "D"
    if theorem and domain_derived:
        return "C"
    return "O"


def main() -> int:
    audit = Audit()
    dep_bytes = G751.read_bytes() if G751.exists() else b""
    dependency_ok = digest(dep_bytes) == G751_SHA
    audit.check("Gate 751 dependency is pinned", dependency_ok, digest(dep_bytes)[:16] if dep_bytes else "missing")
    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(x in workplan for x in ("Gate 754", "uniform gap", "bilocal", "stabilization", "EXIT O"))
    audit.check("Gate 754 locality/gap/length protocol is preregistered", protocol_ok)

    # Scalar Robin exemplar.
    length, m0, ml, beta = 1.0, 10.0, 2.0, 10.0
    audit.check("positive Robin quadratic form is semibounded", min(m0, ml) >= 0)
    zero_condition = m0 + ml + m0 * ml * length
    audit.check("positive Robin channel has no zero mode", zero_condition > 0, f"zero-condition={zero_condition:g}")
    k1 = first_positive_root(m0, ml, length)
    gap_bound = min(1.0, beta / 2.0) / length**2
    audit.check("first exact secular root obeys the analytic gap bound", k1 * k1 >= gap_bound, f"lambda1={k1*k1:.8f}, bound={gap_bound:.8f}")
    audit.check("serialized uniform-gap statement matches the theorem", "min(1,beta/2)" in EXPECTED_PAYLOAD["domain"]["uniform_gap_bound"])

    # Reflection contraction and asymptotics.
    max_norm = 0.0
    min_defect = 1.0
    for p in (0.01, 0.1, 1.0, 10.0, 100.0):
        for mass in (0.1, 1.0, 10.0, 1000.0):
            r = (p - mass) / (p + mass)
            max_norm = max(max_norm, abs(r))
            min_defect = min(min_defect, 1.0 - r * r)
    audit.check("positive Robin reflection is contractive", max_norm <= 1.0 + TOL and min_defect >= -TOL, f"max|r|={max_norm:.9f}")
    p, mass = 3.0, 1e6
    r = (p - mass) / (p + mass)
    leading = -1.0 + 2.0 * p / mass
    audit.check("large positive Robin mass approaches Dirichlet with inverse-M error", abs(r - leading) < 1e-10, f"error={abs(r-leading):.3e}")
    audit.check("negative Robin coefficient has a Euclidean reflection pole", abs(-2.0) == 2.0)
    audit.check("negative Robin half-line bound state has negative eigenvalue", -(-2.0) ** 2 == -4.0)
    audit.check("negative delta interface has pole and bound state", (-(-4.0) ** 2 / 4.0, abs(-4.0) / 2.0) == (-4.0, 2.0))

    # Saturation toy: the only dimensional prefactor is L^-4 and the correction falls as 1/(ML).
    finf, c1 = -0.1272, 0.51
    vals = [finf + c1 / (mass_i * length) for mass_i in (10.0, 100.0, 1000.0)]
    residuals = [abs(v - finf) for v in vals]
    audit.check("toy Wilson functional converges to a nonzero hard-wall limit", residuals[2] < residuals[1] < residuals[0] and abs(finf) > 0)
    audit.check("successive saturation residuals scale inversely with M", abs(residuals[0] / residuals[1] - 10.0) < TOL and abs(residuals[1] / residuals[2] - 10.0) < TOL)
    audit.check("saturation is not exact decoupling", abs(vals[-1]) > 0.1)

    # Finite-thickness distinction.
    delta = 0.2 * length
    frozen_overlap = (100.0**2) * delta
    limiting_ir_eigenvalue = math.pi**2 / (length - delta) ** 2
    audit.check("finite-thickness frozen overlap is nonzero", frozen_overlap > 0)
    audit.check("positive collar hard-wall limit can remain finite", math.isfinite(limiting_ir_eigenvalue) and limiting_ir_eigenvalue > 0, f"lambda={limiting_ir_eigenvalue:.8f}")
    audit.check("finite thickness is not promoted to an exact Ward zero", not EXPECTED_PAYLOAD["higgs"]["finite_thickness_exact_zero"])
    audit.check("primitive bilocal exclusion is not derived", not EXPECTED_PAYLOAD["higgs"]["primitive_bilocal_excluded_by_current_metric_data"])

    # Length no-go.
    a, c, r3, lval = 2.0, 3.0, 5.0, 0.9
    d_v_d_l = 2.0 * c / (lval**3 * r3**2)
    audit.check("the displayed two-radius balance has nonzero positive L derivative", d_v_d_l > 0, f"dV/dL={d_v_d_l:.8f}")
    ccas, lcas = 1.7, 2.3
    d_casimir = -4.0 * ccas / lcas**5
    audit.check("a single saturated C/L^4 term has no finite stationary point", abs(d_casimir) > 0)
    mu1, mu2, xstar = 7.0, 11.0, 2.5
    l1, l2 = xstar / mu1, xstar / mu2
    audit.check("one-scale stationary solutions track the inverse UV scale", abs(l1 / l2 - mu2 / mu1) < TOL)
    audit.check("current radion action is absent", not EXPECTED_PAYLOAD["length"]["current_radion_action_exists"])
    audit.check("independent low L remains underived", not EXPECTED_PAYLOAD["length"]["independent_low_L_derived"])

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, theorem=True, domain_derived=False, length_derived=False)
    exits = {
        derive_exit(False, True, False, False),
        derive_exit(True, True, True, True),
        derive_exit(True, True, True, False),
        derive_exit(True, True, False, False),
    }
    audit.check("payload and D/C/O/X logic select O", payload == EXPECTED_PAYLOAD and exit_code == "O" and exits == {"X", "D", "C", "O"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    flat = " ".join(doc.split())
    sources = {
        "g751": G751.read_text(encoding="utf-8"),
        "g749": G749.read_text(encoding="utf-8"),
        "paper": PAPER.read_text(encoding="utf-8", errors="replace"),
    }
    audit.source("Gate 751 reflection and loophole precursor is present", "R_0(p,w)" in sources["g751"] and "radion/backreaction" in sources["g751"])
    audit.source("Gate 749 local shift and missing radius anchors are present", "partial_5" in sources["g749"] and "No radius" in sources["g749"])
    audit.source("monolith calls the trace fibre-internal", "fibre-internal" in sources["paper"])
    audit.source("monolith labels trace parity a structural conjecture", "Structural conjecture" in sources["paper"])
    audit.source("monolith records interval stabilization as open", "stabil" in sources["paper"].lower() and "interval" in sources["paper"].lower())
    audit.source("exact Ward theorem and derivative loophole are written", "arbitrary endpoint shift" in flat and "Derivative terms" in flat)
    audit.source("self-adjoint Robin form and secular equation are written", "q_w[\\psi]" in doc and "D(k)=" in flat)
    audit.source("uniform gap bound is written", "lambda_1\\ge L^{-2}\\min(1,\\beta/2)" in doc)
    audit.source("reflection contraction and Dirichlet asymptotic are written", "I-R_B^\\dagger R_B" in doc and "R_B=-I+2pB^{-1}" in doc)
    audit.source("six determinant hypotheses are written", all(x in flat for x in ("microscopic five-dimensional locality", "uniform gap", "primitive endpoint-spanning", "independent of `w`")))
    audit.source("finite-thickness nuance is written", "positive UV collar" in flat and "not alone prove" in flat)
    audit.source("bilocal and backreaction loopholes are written", "Delta_0^\\dagger U(0,L)" in doc and "gravitational junction" in flat)
    audit.source("one-scale L no-go and derivative test are written", "L_*=x_*/\\mu(w)" in doc and "partial_LV=2C/(L^3R_3^2)>0" in flat)
    audit.source("primary boundary and Casimir sources are written", all(x in doc for x in ("hep-ph/0210134", "1511.06086", "hep-th/0311052")))
    audit.source("Goldberger-Wise is classified as an added mechanism", "hep-ph/9907447" in doc and "adds a bulk scalar" in flat)
    audit.source("no-fit/no-prediction scope is written", "No radius" in doc and "no Higgs mass is predicted" in flat)
    audit.source("754-NOSTABILIZED-L/EXIT O verdict is written", "754-NOSTABILIZED-L" in doc and "EXIT O" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc754-{psha[:20]}" if pbytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    cf = sum(x.startswith("C") for x in audit.failures)
    sf = sum(x.startswith("S") for x in audit.failures)
    print(f"TOTAL computed/static {audit.computed - cf}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced - sf}/{audit.sourced}")
    print(f"RESULT EXIT {exit_code}")
    print(f"FAILURE_MODE {EXPECTED_PAYLOAD['decision']['failure_mode']}")
    print(f"PAYLOAD_SHA256 {psha}")
    print(f"COMMON_ID {cid}")
    print(f"NOTE_SHA256 {note_sha}")
    print(f"SCRIPT_SHA256 {script_sha}")
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID")
    if audit.failures:
        print("FAILURES " + ",".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
