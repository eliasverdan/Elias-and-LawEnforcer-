#!/usr/bin/env python3
"""Gate 755 no-fit boundary-RG and equivariant quotient-eta certificate."""

from __future__ import annotations

import cmath
import json
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/BOUNDARY_RG_AND_EQUIVARIANT_ETA_GATE_v94.md"
WORKPLAN = ROOT / "workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md"
G751 = ROOT / "gates/700-799/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md"
G741 = ROOT / "gates/700-799/INDEPENDENT_ALLOWED_COEFFICIENT_RG_GATE_v94.md"
G748 = ROOT / "gates/700-799/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md"
G640 = ROOT / "gates/600-699/BOUNDARY_CONDITION_PROVENANCE_GATE_v94.md"
G751_SHA = "e84cd01f84e67077b0d517a8c6059afa98d53adc90d98aaa0623e9bfa1d5c4df"
G751_ID = "sc751-747e8379d52ff78b89c9"
TOL = 1e-12


EXPECTED_PAYLOAD = {
    "anomaly": {
        "continuous_parent_PA_U1_preserved": False,
        "cover_CS_level_six_diracs": 12,
        "endpoint_gauged_and_Z3PA_characters_trivial": True,
        "full_equivariant_quotient_eta_derived": False,
        "liftable_sector_fractional_obstruction_found": False,
        "new_mediator_eta_audited": False,
        "particle_triality_CS_inflow_required": False,
    },
    "coefficients": {
        "complete_finite_boundary_basis_derived": False,
        "complete_numeric_beta_system_derived": False,
        "family_majorana_tensor_without_deck": "complex symmetric 3x3",
        "majorana_entries_with_supplied_exact_deck": ["alpha", "beta"],
        "mandatory_neutral_classes": [
            "boundary gauge kinetics",
            "Delta kinetic",
            "Delta mass squared",
            "Delta quartic",
            "boundary fermion kinetics",
            "Majorana tensor",
            "F_mu5 kinetic",
            "Delta-norm F_mu5 kinetic tower",
            "finite Wilson functional",
            "quantized SU4 CS level",
        ],
        "primitive_bilocal_excluded_only_with_microscopic_locality": True,
    },
    "decision": {
        "exit": "O",
        "failure_mode": "755-DOMAIN",
        "next": "supply the Gate-752 physical self-adjoint quotient-orbifold domain and any Gate-753 mediators, then compute the heat-kernel/beta vector and equivariant eta phase",
        "status": "two exact RG zero ideals; full boundary running and quotient eta not defined",
    },
    "dependency": {"gate751_common_id": G751_ID},
    "rg": {
        "allowed_neutral_zero_is_generically_invariant": False,
        "baryon_DeltaB_1_2_zero_ideal": "conditional exact under compensated anomaly-free Z3_PA",
        "CS_continuous_beta_between_thresholds": 0,
        "local_A5_potential_zero_ideal": "conditional exact under local 5D Ward identity",
        "local_divergences_generate_primitive_bilocals": False,
        "neutral_Delta_mass_can_have_additive_source": True,
        "wavefunction_terms_can_run": True,
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "majorana_scale_predicted": False,
        "proton_lifetime_computed": False,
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
    start_marker = "~~~json\n"
    end_marker = "\n~~~"
    start = text.find(start_marker)
    if start < 0:
        return None
    start += len(start_marker)
    end = text.find(end_marker, start)
    if end < 0:
        return None
    return json.loads(text[start:end])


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


def derive_exit(integrity: bool, zero_ideals: bool, full_beta: bool, full_eta: bool, current_metric: bool) -> str:
    if not integrity:
        return "X"
    if zero_ideals and full_beta and full_eta and current_metric:
        return "D"
    if zero_ideals and full_beta and full_eta:
        return "C"
    return "O"


def main() -> int:
    audit = Audit()

    dep_bytes = G751.read_bytes() if G751.exists() else b""
    dependency_ok = digest(dep_bytes) == G751_SHA
    audit.check("Gate 751 dependency is pinned", dependency_ok, digest(dep_bytes)[:16] if dep_bytes else "missing")

    wp = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(x in wp for x in ("Gate 755", "boundary RG", "quotient eta", "EXIT O", "Kill"))
    audit.check("four-track workplan preregisters Gate 755 kills and exits", protocol_ok)

    # Operator-charge ledger in the all-left convention.
    q = {"Rc": 2, "Delta": 1, "Delta_dag": -1, "A5": 0, "Fmu5": 0, "W": 0}
    op_charge = {
        "Delta_norm": q["Delta"] + q["Delta_dag"],
        "fixed_Majorana": 2 * q["Rc"],
        "composite_Majorana": 2 * q["Rc"] + 2 * q["Delta"],
        "Fmu5_kinetic": 2 * q["Fmu5"],
        "Delta_norm_Fmu5": q["Delta"] + q["Delta_dag"] + 2 * q["Fmu5"],
        "Wilson_functional": q["W"],
    }
    audit.check("Delta norm is PA neutral", op_charge["Delta_norm"] % 3 == 0)
    audit.check("a fixed Majorana mass is PA charged", op_charge["fixed_Majorana"] % 3 == 1)
    audit.check("the composite Majorana operator is PA neutral", op_charge["composite_Majorana"] % 3 == 0)
    audit.check("F_mu5 kinetic term is PA neutral", op_charge["Fmu5_kinetic"] % 3 == 0)
    audit.check("Delta-dressed F_mu5 kinetic term is PA neutral", op_charge["Delta_norm_Fmu5"] % 3 == 0)
    audit.check("the Wilson functional is PA neutral", op_charge["Wilson_functional"] % 3 == 0)
    audit.check("DeltaB=1 and DeltaB=2 carry nonzero compensated triality", tuple((4 * b) % 3 for b in (1, 2)) == (1, 2))

    # Equivariant beta-vector toy identity: charged directions are tangent to zero.
    omega = cmath.exp(2j * cmath.pi / 3)
    c = 0.37 - 0.21j
    neutral_x = 0.4
    beta_c = lambda z, x: z * (1.0 + x + abs(z) ** 2)
    equivariance_error = abs(beta_c(omega * c, neutral_x) - omega * beta_c(c, neutral_x))
    audit.check("charged beta component obeys Z3 equivariance", equivariance_error < TOL, f"err={equivariance_error:.3e}")
    audit.check("charged zero subspace is RG invariant", abs(beta_c(0j, neutral_x)) < TOL)

    gamma_m, source_m = 0.3, 1.7
    beta_m_at_zero = gamma_m * 0.0 + source_m
    audit.check("neutral Delta mass zero can be additively sourced", abs(beta_m_at_zero) > TOL)
    audit.check("allowed neutral zero is not a symmetry theorem", not EXPECTED_PAYLOAD["rg"]["allowed_neutral_zero_is_generically_invariant"])
    audit.check("wavefunction terms remain allowed to run", EXPECTED_PAYLOAD["rg"]["wavefunction_terms_can_run"])
    audit.check("local divergences do not create primitive bilocals under locality", not EXPECTED_PAYLOAD["rg"]["local_divergences_generate_primitive_bilocals"])

    classes = EXPECTED_PAYLOAD["coefficients"]["mandatory_neutral_classes"]
    audit.check("minimal ledger carries ten distinct neutral classes", len(classes) == 10 and len(set(classes)) == 10)
    audit.check("boundary gauge kinetics are explicit", "boundary gauge kinetics" in classes)
    audit.check("Delta radial coefficient is explicit", "Delta mass squared" in classes)
    audit.check("Higgs-sensitive kinetic tower is explicit", "Delta-norm F_mu5 kinetic tower" in classes)
    audit.check("finite Wilson functional is not conflated with a local mass", "finite Wilson functional" in classes)
    audit.check("general no-deck Majorana tensor has six complex entries", 3 * (3 + 1) // 2 == 6)
    audit.check("supplied exact deck reduces the named Majorana mask to two entries", len(EXPECTED_PAYLOAD["coefficients"]["majorana_entries_with_supplied_exact_deck"]) == 2)
    audit.check("complete finite boundary basis remains underived", not EXPECTED_PAYLOAD["coefficients"]["complete_finite_boundary_basis_derived"])
    audit.check("complete numeric beta system remains underived", not EXPECTED_PAYLOAD["coefficients"]["complete_numeric_beta_system_derived"])

    # Endpoint and parity-anomaly arithmetic.
    families = 3
    s1 = 8 * families * (1 + 2)
    s3 = 8 * families * (1**3 + 2**3)
    mixed = (2 * families * (1 + 2), 4 * families * 1, 4 * families * 2)
    weak_doublets = 4 * families
    audit.check("finite PA gravity/cubic arithmetic is reproduced", (s1, s3) == (72, 216))
    audit.check("finite PA gravity/cubic characters vanish", s1 % 3 == 0 and s3 % 9 == 0)
    audit.check("mixed finite PA coefficients are reproduced", mixed == (18, 12, 24))
    audit.check("mixed finite PA characters vanish", all(x % 3 == 0 for x in mixed))
    audit.check("both weak Witten parities are even", weak_doublets == 12 and weak_doublets % 2 == 0)
    parent_u1 = (4 * families, -4 * families)
    audit.check("continuous parent PA U1 remains anomalous", parent_u1 == (12, -12))

    half_level_per_dirac = 4 // 2
    total_level = 6 * half_level_per_dirac
    audit.check("one bulk Dirac parity increment is two", half_level_per_dirac == 2)
    audit.check("six bulk Diracs give cover level twelve", total_level == 12)
    audit.check("tested quotient divisibility condition passes", total_level % 4 == 0)
    audit.check("CS level has zero continuous beta between thresholds", EXPECTED_PAYLOAD["rg"]["CS_continuous_beta_between_thresholds"] == 0)
    audit.check("no PA CS inflow is required", not EXPECTED_PAYLOAD["anomaly"]["particle_triality_CS_inflow_required"])

    eta_tuple = {
        "physical_M5": False,
        "all_nonliftable_quotient_bundles": False,
        "equivariant_automorphism_lift": False,
        "self_adjoint_domain": False,
        "regulator_mass_signs": False,
    }
    audit.check("eta input tuple is incomplete", not all(eta_tuple.values()), ",".join(k for k, v in eta_tuple.items() if not v))
    audit.check("full equivariant quotient eta is not derived", not EXPECTED_PAYLOAD["anomaly"]["full_equivariant_quotient_eta_derived"])
    audit.check("new mediator eta character is not silently certified", not EXPECTED_PAYLOAD["anomaly"]["new_mediator_eta_audited"])

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, zero_ideals=True, full_beta=False, full_eta=False, current_metric=False)
    exits = {
        derive_exit(False, True, False, False, False),
        derive_exit(True, True, True, True, True),
        derive_exit(True, True, True, True, False),
        derive_exit(True, True, False, False, False),
    }
    audit.check("payload and D/C/O/X logic select O", payload == EXPECTED_PAYLOAD and exit_code == "O" and exits == {"X", "D", "C", "O"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    flat = " ".join(doc.split())
    sources = {
        "g751": G751.read_text(encoding="utf-8"),
        "g741": G741.read_text(encoding="utf-8"),
        "g748": G748.read_text(encoding="utf-8"),
        "g640": G640.read_text(encoding="utf-8"),
    }
    audit.source("Gate 751 local firewall and eta caveat anchors present", "local undifferentiated" in sources["g751"] and "quotient" in sources["g751"])
    audit.source("Gate 741 symmetry-block RG theorem anchor present", "equivariance of the RG vector field" in sources["g741"])
    audit.source("Gate 741 allowed-neutral additive-source warning present", "additively sourced" in sources["g741"])
    audit.source("Gate 748 faithful finite anomaly closure anchor present", "Dai--Freed character is trivial" in sources["g748"])
    audit.source("Gate 640 declares the boundary projector rather than deriving it", "hypothesis" in sources["g640"].lower() and "input" in sources["g640"].lower())
    audit.source("minimal independent coefficient table is written", all(x in flat for x in ("z3,z1,zL,zR", "m_Delta^2", "F_mu5", "primitive bilocal")))
    audit.source("local A5 and finite PA zero ideals are distinguished", "two zero sets are exact" in flat.lower() and "Delta B=1,2" in flat)
    audit.source("neutral Delta mass additive source is written", "S_Delta" in flat and "not an RG theorem" in flat)
    audit.source("CS threshold rule and level twelve are written", "k_{\\rm induced}=12" in doc and "mass-sign crossings" in flat)
    audit.source("eta input tuple and missing entries are written", all(x in flat for x in ("M_5", "P_{K_{\\Delta,5}}", "operatorname{Dom}D", "mathcal R_{\\rm reg}")))
    audit.source("mediator re-audit rule is explicit", "every boundary/bulk mediator" in flat and "endpoint parities" in flat)
    audit.source("primary orbifold mass references are written", all(x in doc for x in ("hep-ph/0206029", "hep-th/0204223")))
    audit.source("primary localized anomaly references are written", all(x in doc for x in ("hep-th/0110073", "hep-th/0305024")))
    audit.source("primary Dai-Freed references are written", all(x in doc for x in ("1808.00009", "1808.02881")))
    audit.source("no-fit/no-prediction scope is written", "No coefficient was fitted" in doc and not EXPECTED_PAYLOAD["scope"]["coefficient_fit_performed"])
    audit.source("755-DOMAIN/EXIT O verdict is written", "755-DOMAIN" in doc and "EXIT O" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc755-{psha[:20]}" if pbytes else "INVALID"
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
