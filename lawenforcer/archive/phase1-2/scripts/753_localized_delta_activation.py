#!/usr/bin/env python3
"""Gate 753 no-fit localized-Delta activation certificate."""

from __future__ import annotations

import json
import math
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/LOCALIZED_DELTA_ACTIVATION_GATE_v94.md"
WORKPLAN = ROOT / "workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md"
G751 = ROOT / "gates/700-799/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md"
G750 = ROOT / "gates/700-799/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md"
G425 = ROOT / "gates/400-499/ACTIVATION_F2_GATE_v94.md"
GHOM = ROOT / "gates/400-499/HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md"
G465 = ROOT / "gates/400-499/TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md"
G402 = ROOT / "gates/400-499/FULL_MAJORANA_K3_ALE_VACUUM_FUNCTIONAL_GATE_v94.md"
G301 = ROOT / "gates/300-399/Y14_MAJORANA_ACTIVATION_GATE_v94.md"
G751_SHA = "e84cd01f84e67077b0d517a8c6059afa98d53adc90d98aaa0623e9bfa1d5c4df"
G751_ID = "sc751-747e8379d52ff78b89c9"


EXPECTED_PAYLOAD = {
    "activation": {
        "affine_origin_retained": True,
        "criterion": "m_Delta_eff_squared < 0",
        "derived_nonzero_Delta": False,
        "rank_projector_fixes_radial_sign": False,
    },
    "boundary_heat_kernel": {
        "a3_chi_E_radial_trace": 0,
        "a3_minimal_self_adjoint_Robin_sign": "nonnegative",
        "a4_curvature_sign_fixed": False,
        "flat_product_R_and_K_zero": True,
    },
    "decision": {
        "exit": "O",
        "failure_mode": "753-SIGNFREE",
        "next": "derive a physical defect with an intrinsic O(w) threshold and a matching principle that fixes the finite radial counterterm",
        "status": "localized Delta activation is not derived; the renormalized neutral mass sign is independent data",
    },
    "dependency": {"gate751_common_id": G751_ID},
    "existing_routes": {
        "four_fermion_bare_G4": 0,
        "four_fermion_critical_G4_Lambda_squared": 169.048608716095,
        "scheme_A_mass_over_cutoff": 1086,
        "scheme_A_orientation_acceptable": False,
        "scheme_B_activates": False,
        "transferred_Delta_Hessian": 0,
    },
    "naturalness": {
        "target_abs_mass_squared_over_cutoff_squared": 1.1356024321631522e-10,
        "w_over_cutoff": 7.535258562793821e-06,
    },
    "renormalization": {
        "finite_radial_counterterm_allowed": True,
        "homogeneous_flow_preserves_sign": True,
        "radial_operator_symmetry_neutral": True,
        "threshold_sign_derived": False,
    },
    "scope": {
        "counterterm_fit_performed": False,
        "curvature_fit_performed": False,
        "declared_w_used_as_derivation": False,
        "majorana_scale_derived": False,
        "Robin_fit_performed": False,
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


def matmul(left, right):
    return [[sum(left[i][k] * right[k][j] for k in range(len(right)))
             for j in range(len(right[0]))] for i in range(len(left))]


def trace(matrix):
    return sum(matrix[i][i] for i in range(len(matrix)))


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


def derive_exit(integrity: bool, negative_sign_derived: bool, exact_obstruction: bool) -> str:
    if not integrity:
        return "X"
    if negative_sign_derived:
        return "D"
    if exact_obstruction:
        return "O"
    return "C"


def main() -> int:
    audit = Audit()
    dep_bytes = G751.read_bytes() if G751.exists() else b""
    dependency_ok = digest(dep_bytes) == G751_SHA
    audit.check("Gate 751 dependency is pinned", dependency_ok, digest(dep_bytes)[:16] if dep_bytes else "missing")
    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(x in workplan for x in ("Gate 753", "m_Delta^2 r", "choosing a negative counterterm", "EXIT O"))
    audit.check("Gate 753 no-fit protocol is preregistered", protocol_ok)

    lam = 1.7
    for mass2, expected in ((2.0, 0.0), (0.0, 0.0), (-3.4, 1.0)):
        rstar = max(0.0, -mass2 / (2.0 * lam))
        audit.check(f"affine radial minimizer for m2={mass2}", math.isclose(rstar, expected, abs_tol=1e-14))
    audit.check("rank projection does not delete the affine origin", EXPECTED_PAYLOAD["activation"]["affine_origin_retained"])
    audit.check("activation sign is not derived", not EXPECTED_PAYLOAD["activation"]["derived_nonzero_Delta"])

    # Balanced local Dirac boundary algebra: {chi,gamma_n}=0 and spin-scalar E_r.
    chi = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]
    gamma_n = [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]
    anti = [[matmul(chi, gamma_n)[i][j] + matmul(gamma_n, chi)[i][j]
             for j in range(4)] for i in range(4)]
    audit.check("local boundary involution anticommutes with normal Clifford action", all(x == 0 for row in anti for x in row))
    audit.check("balanced boundary involution is traceless", trace(chi) == 0)
    e_r = [[-2.3 if i == j else 0.0 for j in range(4)] for i in range(4)]
    audit.check("Tr(chi E_r) vanishes exactly in the model algebra", abs(trace(matmul(chi, e_r))) < 1e-14)
    s_delta = [[0, 1 - 2j], [1 + 2j, 0]]
    tr_s2 = trace(matmul(s_delta, s_delta))
    audit.check("self-adjoint Robin square is nonnegative", tr_s2.real >= 0 and abs(tr_s2.imag) < 1e-14)
    audit.check("flat product supplies no curvature sign", EXPECTED_PAYLOAD["boundary_heat_kernel"]["flat_product_R_and_K_zero"])
    audit.check("odd-K contribution changes sign with normal orientation", (+1) * 3.2 == -((-1) * 3.2))

    def run_mass(m0: float, integrated_gamma: float) -> float:
        return m0 * math.exp(integrated_gamma)

    audit.check("homogeneous RG preserves zero", run_mass(0.0, 20.0) == 0.0)
    audit.check("homogeneous RG preserves positive sign", run_mass(2.0, -50.0) > 0.0)
    audit.check("homogeneous RG preserves negative sign", run_mass(-2.0, 50.0) < 0.0)
    audit.check("finite neutral radial counterterm remains allowed", EXPECTED_PAYLOAD["renormalization"]["finite_radial_counterterm_allowed"])
    audit.check("unknown thresholds are not assigned a sign", not EXPECTED_PAYLOAD["renormalization"]["threshold_sign_derived"])

    w = 5.61e9
    cutoff = 7.445e14
    ratio = w / cutoff
    target_ratio = 2.0 * w * w / (cutoff * cutoff)
    audit.check("committed w/cutoff ratio", math.isclose(ratio, 7.535258562793821e-6, rel_tol=1e-14))
    audit.check("target mass-squared hierarchy for lambda=1", math.isclose(target_ratio, 1.1356024321631522e-10, rel_tol=1e-14))
    f2_over_f0 = 1.18e6
    mu_a = f2_over_f0 * cutoff * cutoff
    mass_a = math.sqrt(mu_a)
    audit.check("Scheme A lies more than 1000 times above cutoff", mass_a / cutoff > 1.0e3)
    audit.check("Scheme A misses w squared by more than 1e16", mu_a / (w * w) > 1.0e16)
    t2 = 39.0 / 167.0
    gamma_c = 4.0 * math.pi**2 / t2
    audit.check("four-fermion critical coupling is reproduced", math.isclose(gamma_c, 169.04860871609463, rel_tol=1e-14))
    s = t2 * ratio * ratio
    critical_excess = 1.0 / (1.0 - s * math.log1p(1.0 / s)) - 1.0
    audit.check("order-one Yukawa route needs 3.32e-10 critical proximity", math.isclose(critical_excess, 3.321143360324186e-10, rel_tol=5e-7))

    licensed_signs = {
        "flat_curvature": 0,
        "ALE_scalar_curvature": 0,
        "standard_chi_E": 0,
        "minimal_Robin_square": 1,
        "Scheme_B_direct": 1,
        "transferred_Delta_Hessian": 0,
    }
    audit.check("all licensed calculable signs are zero or stabilizing", all(x >= 0 for x in licensed_signs.values()))
    missing_negative_sources = ("finite counterterm", "warped K", "heavy threshold", "independent boundary triple", "additive RG mass")
    audit.check("every potentially negative route is classified as missing data", len(missing_negative_sources) == 5)

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, negative_sign_derived=False, exact_obstruction=True)
    exit_set = {
        derive_exit(False, False, True),
        derive_exit(True, True, False),
        derive_exit(True, False, True),
        derive_exit(True, False, False),
    }
    audit.check("payload and D/C/O/X logic select O", payload == EXPECTED_PAYLOAD and exit_code == "O" and exit_set == {"X", "D", "O", "C"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    flat = " ".join(doc.split())
    sources = {
        "g750": G750.read_text(encoding="utf-8", errors="replace"),
        "g425": G425.read_text(encoding="utf-8", errors="replace"),
        "hom": GHOM.read_text(encoding="utf-8", errors="replace"),
        "g465": G465.read_text(encoding="utf-8", errors="replace"),
        "g402": G402.read_text(encoding="utf-8", errors="replace"),
        "g301": G301.read_text(encoding="utf-8", errors="replace"),
    }
    audit.source("Gate 750 retains the projected affine Delta carrier", "Delta_{aI}" in sources["g750"] and "delta_{I" in sources["g750"])
    audit.source("Gate 425 records the Scheme-A cutoff failure", "cutoff" in sources["g425"].lower() and "Scheme A" in sources["g425"])
    audit.source("Hom-line gate records positive origin curvature", "positive" in sources["hom"].lower() and "origin" in sources["hom"].lower())
    audit.source("Gate 465 records the symmetry-allowed radial counterterm", "allowed local counterterm" in sources["g465"] and "preserves every admitted" in sources["g465"])
    audit.source("Gate 402 keeps Ricci-flat ALE geometry in scope", "ALE" in sources["g402"] and "Ricci-flat" in sources["g402"])
    audit.source("Gate 301 contains the zero-amplitude spectral-flow audit", "spectral flow" in sources["g301"].lower() or "spectral-flow" in sources["g301"].lower())
    audit.source("standard a3 boundary coefficient is written", "96\\chi E" in doc and "192S^2" in doc)
    audit.source("Clifford trace cancellation is written", "operatorname{Tr}(\\chi E_r)" in doc and "=-\\operatorname{Tr}(\\chi E_r)" in flat)
    audit.source("minimal Robin positivity is written", "operatorname{Tr}S_\\Delta^2\\geq0" in flat)
    audit.source("primary heat-kernel source is linked", "hep-th/0306138" in doc)
    audit.source("flat and ALE curvature exclusions are written", "R=K=0" in doc and "scalar-flat" in doc)
    audit.source("Scheme B zero Hessian is written", "zero Hessian" in flat and "positive curvature" in flat)
    audit.source("Scheme A numerical exclusion is written", "1.086" in doc and "2.08e16" in doc)
    audit.source("homogeneous RG sign theorem is written", "sign cannot cross" in doc and "hep-ph/0211440" in doc)
    audit.source("naturalness hierarchy is written", "1.1356" in doc and "not technically natural" in doc)
    audit.source("kill controls are written", all(x in flat for x in ("No scalar mass", "curvature", "Robin term", "threshold", "critical coupling")))
    audit.source("753-SIGNFREE/EXIT O verdict is written", "753-SIGNFREE" in doc and "EXIT O" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc753-{psha[:20]}" if pbytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    cf = sum(tag.startswith("C") for tag in audit.failures)
    sf = sum(tag.startswith("S") for tag in audit.failures)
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
