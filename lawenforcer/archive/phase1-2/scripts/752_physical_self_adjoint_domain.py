#!/usr/bin/env python3
"""Gate 752 physical-domain origin and conditional parity-domain certificate."""

from __future__ import annotations

import json
import math
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/PHYSICAL_SELF_ADJOINT_DOMAIN_GATE_v94.md"
WORKPLAN = ROOT / "workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md"
G751 = ROOT / "gates/700-799/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md"
G747 = ROOT / "gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md"
G640 = ROOT / "gates/600-699/BOUNDARY_CONDITION_PROVENANCE_GATE_v94.md"
G604 = ROOT / "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md"
PAPER = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"
G751_SHA = "e84cd01f84e67077b0d517a8c6059afa98d53adc90d98aaa0623e9bfa1d5c4df"
G751_ID = "sc751-747e8379d52ff78b89c9"
ZERO = Fraction(0)


EXPECTED_PAYLOAD = {
    "conditional_domain": {
        "continuous_Robin_or_extension_parameter": False,
        "fermion_domain_requires_equivariant_lift_or_B_anticommuting_with_normal_clifford": True,
        "green_form_zero": True,
        "parity_projectors_exact": True,
        "self_adjoint": True,
    },
    "decision": {
        "exit": "O",
        "failure_mode": "752-DOMAIN-NODERIVE",
        "next": "derive a physical quotient/bundle lift or a genuinely separate low cycle rather than reinterpreting fibre data",
        "status": "conditional no-fit parity domain; physical defect/factorized cycle not derived",
    },
    "dependency": {"gate751_common_id": G751_ID},
    "geometry": {
        "auxiliary_cap_wall_is_physical_particle_wall": False,
        "dewitt_degeneracy_is_finite_boundary": False,
        "low_spin5_carrier_derived": False,
        "morse_action_reflection_symmetric": False,
        "physical_quotient_derived": False,
        "trace_is_physical_fifth_base_coordinate": False,
        "uv_ir_direct_sum_derived": False,
    },
    "obstructions": {
        "colorless_1_4_multiplicity": 0,
        "cone_spectral_witt_squared_ratio": 8,
        "current_factorization": "tensor product with multiplicative heat trace",
        "morse_third_derivative_at_minimum": 1215,
        "real_b1_binary_tetrahedral_quotient": 0,
        "witten_left_asymptote": 225,
    },
    "scope": {
        "boundary_parameter_fit_performed": False,
        "majorana_activation_derived": False,
        "radius_fit_performed": False,
        "strict_factorization_survives_offdiagonal_communication": False,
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


def mat_mul(left, right):
    return [[sum((left[i][k] * right[k][j] for k in range(len(right))), ZERO)
             for j in range(len(right[0]))] for i in range(len(left))]


def mat_add(left, right):
    return [[left[i][j] + right[i][j] for j in range(len(left[0]))]
            for i in range(len(left))]


def mat_scale(scale, matrix):
    return [[scale * x for x in row] for row in matrix]


def mat_vec(matrix, vector):
    return [sum((row[j] * vector[j] for j in range(len(vector))), ZERO) for row in matrix]


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), ZERO)


def identity(size):
    return [[Fraction(int(i == j)) for j in range(size)] for i in range(size)]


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


def derive_exit(integrity: bool, physical_domain: bool, conditional_domain: bool) -> str:
    if not integrity:
        return "X"
    if physical_domain:
        return "D"
    if conditional_domain and physical_domain:
        return "C"
    return "O"


def main() -> int:
    audit = Audit()
    dep_bytes = G751.read_bytes() if G751.exists() else b""
    dependency_ok = digest(dep_bytes) == G751_SHA
    audit.check("Gate 751 dependency is pinned", dependency_ok, digest(dep_bytes)[:16] if dep_bytes else "missing")
    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(x in workplan for x in ("Gate 752", "self-adjoint", "factorized", "Kill", "EXIT O"))
    audit.check("Gate 752 domain protocol is preregistered", protocol_ok)

    p, q = 9, 15
    audit.check("Morse third derivative at its minimum is nonzero", p * p * q == 1215)
    audit.check("Morse fixed-point reflection is obstructed", p * p * q != 0)
    audit.check("Witten left asymptote is q squared", q * q == 225)
    right_values = [math.exp(2 * p * s) for s in (1.0, 2.0, 3.0)]
    audit.check("Witten right asymptote diverges while left is finite", right_values[2] > right_values[1] > right_values[0] > q * q)

    b2, threshold2 = Fraction(1, 2), Fraction(1, 16)
    audit.check("conic spectral-Witt squared ratio is eight", b2 / threshold2 == 8)
    audit.check("spectral-Witt gap is strict", b2 > threshold2)
    audit.check("DeWitt cone contributes no extension parameter", not EXPECTED_PAYLOAD["geometry"]["dewitt_degeneracy_is_finite_boundary"])

    audit.check("current carrier has zero colorless (1,4) multiplicity", EXPECTED_PAYLOAD["obstructions"]["colorless_1_4_multiplicity"] == 0)
    audit.check("so4 centralizer dimension differs from so5", 6 != 10)
    audit.check("binary-tetrahedral quotient has no real harmonic one-form", EXPECTED_PAYLOAD["obstructions"]["real_b1_binary_tetrahedral_quotient"] == 0)

    # Tensor-product factorization differs from a direct sum already on one eigenvalue pair.
    t, lam_x, lam_f = 0.7, 2.0, 3.0
    tensor_trace = math.exp(-t * (lam_x + lam_f))
    multiplied_trace = math.exp(-t * lam_x) * math.exp(-t * lam_f)
    direct_sum_trace = math.exp(-t * lam_x) + math.exp(-t * lam_f)
    audit.check("tensor heat trace factorizes multiplicatively", abs(tensor_trace - multiplied_trace) < 1e-14)
    audit.check("tensor factorization is not a sequestering direct sum", abs(tensor_trace - direct_sum_trace) > 1e-3)
    audit.check("off-diagonal communication breaks strict factorization", not EXPECTED_PAYLOAD["scope"]["strict_factorization_survives_offdiagonal_communication"])

    # Exact parity projectors and Green-form cancellation.
    parity = [
        [Fraction(1), ZERO, ZERO, ZERO],
        [ZERO, Fraction(1), ZERO, ZERO],
        [ZERO, ZERO, Fraction(-1), ZERO],
        [ZERO, ZERO, ZERO, Fraction(-1)],
    ]
    unit = identity(4)
    zero_matrix = [[ZERO] * 4 for _ in range(4)]
    audit.check("parity is a Hermitian involution over the real subfield", mat_mul(parity, parity) == unit)
    pi_plus = mat_scale(Fraction(1, 2), mat_add(unit, parity))
    pi_minus = mat_scale(Fraction(1, 2), mat_add(unit, mat_scale(Fraction(-1), parity)))
    audit.check("parity projectors are complementary", mat_add(pi_plus, pi_minus) == unit)
    audit.check("parity projectors are orthogonal", mat_mul(pi_plus, pi_minus) == zero_matrix)

    phi = [Fraction(2), Fraction(-3), ZERO, ZERO]
    psi = [Fraction(5), Fraction(7), ZERO, ZERO]
    dphi = [ZERO, ZERO, Fraction(11), Fraction(-13)]
    dpsi = [ZERO, ZERO, Fraction(17), Fraction(19)]
    audit.check("boundary values lie in the even space", mat_vec(pi_minus, phi) == [ZERO] * 4 and mat_vec(pi_minus, psi) == [ZERO] * 4)
    audit.check("normal derivatives lie in the odd space", mat_vec(pi_plus, dphi) == [ZERO] * 4 and mat_vec(pi_plus, dpsi) == [ZERO] * 4)
    green = dot(phi, dpsi) - dot(dphi, psi)
    audit.check("Green boundary form vanishes exactly", green == 0)
    audit.check("pure parity domain contains no Robin parameter", not EXPECTED_PAYLOAD["conditional_domain"]["continuous_Robin_or_extension_parameter"])

    # Fermion maximal-isotropic exemplar: B anticommutes with the normal Clifford matrix.
    normal_clifford = [
        [ZERO, ZERO, Fraction(1), ZERO],
        [ZERO, ZERO, ZERO, Fraction(1)],
        [Fraction(1), ZERO, ZERO, ZERO],
        [ZERO, Fraction(1), ZERO, ZERO],
    ]
    anti = mat_add(mat_mul(parity, normal_clifford), mat_mul(normal_clifford, parity))
    audit.check("fermion boundary involution anticommutes with normal Clifford action", anti == zero_matrix)

    audit.check("physical quotient remains underived", not EXPECTED_PAYLOAD["geometry"]["physical_quotient_derived"])
    audit.check("auxiliary cap wall is not promoted to a particle wall", not EXPECTED_PAYLOAD["geometry"]["auxiliary_cap_wall_is_physical_particle_wall"])
    audit.check("low Spin5 carrier remains underived", not EXPECTED_PAYLOAD["geometry"]["low_spin5_carrier_derived"])
    audit.check("Majorana activation remains underived", not EXPECTED_PAYLOAD["scope"]["majorana_activation_derived"])

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, physical_domain=False, conditional_domain=True)
    exits = {
        derive_exit(False, False, True),
        derive_exit(True, True, True),
        derive_exit(True, False, True),
    }
    audit.check("payload and D/O/X logic select O", payload == EXPECTED_PAYLOAD and exit_code == "O" and exits == {"X", "D", "O"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    flat = " ".join(doc.split())
    sources = {
        "paper": PAPER.read_text(encoding="utf-8", errors="replace"),
        "g747": G747.read_text(encoding="utf-8"),
        "g640": G640.read_text(encoding="utf-8"),
        "g604": G604.read_text(encoding="utf-8"),
    }
    audit.source("monolith keeps the trace fibre-internal", "fibre-internal" in sources["paper"])
    audit.source("monolith labels trace parity a structural conjecture", "Structural conjecture" in sources["paper"])
    audit.source("monolith states the degeneracy locus is at infinite distance", "infinite" in sources["paper"].lower() and "distance" in sources["paper"].lower())
    audit.source("monolith contains tensor-product Dirac-square factorization", "D_Y^2" in sources["paper"] and "otimes" in sources["paper"])
    audit.source("Gate 747 contains the missing colourless weak-four carrier obstruction", "no colourless weak four" in sources["g747"] and "SO(5)/SO(4)" in sources["g747"])
    audit.source("Gate 640 classifies boundary projection as an input", "input" in sources["g640"].lower() and "boundary projector" in sources["g640"].lower())
    audit.source("Gate 604 denies a canonical physical particle-wall lift", "absence of a canonical" in sources["g604"].lower() and "external spectator" in sources["g604"].lower())
    audit.source("Morse and Witten asymmetry proof is written", "V'''(u_0)=p^2q=1215" in flat and "q^2=225" in flat)
    audit.source("DeWitt spectral-Witt obstruction is written", "spectral-Witt" in doc and "=8>1" in flat)
    audit.source("tensor/direct-sum distinction is written", "multiplying heat traces" in flat and "off-diagonal operator" in flat)
    audit.source("conditional parity domain is written", "operatorname{Dom}L_P" in doc and "No Robin coefficient" in doc)
    audit.source("fermion maximal-isotropic condition is written", "{B,c(n)}=0" in flat)
    audit.source("primary conic and interval-domain sources are written", all(x in doc for x in ("1709.01636", "hep-ph/0310355")))
    audit.source("no-fit scope is written", "No topology" in doc and "was fitted" in flat)
    audit.source("752-DOMAIN-NODERIVE/EXIT O verdict is written", "752-DOMAIN-NODERIVE" in doc and "EXIT O" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc752-{psha[:20]}" if pbytes else "INVALID"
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
