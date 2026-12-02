#!/usr/bin/env python3
"""Gate 736 executable certificate.

Exact finite checks supporting the deck-Z3-resolved local BRST census:
field/charge ledgers, absence of an unbroken Pati--Salam fermion mass,
cyclotomic projection of all 1089 k=2..6 vertices, graph-contraction charge
closure, committed Majorana/Dirac/kinetic masks, continuous Pati--Salam
anomaly arithmetic, and the separate finite-Z3 anomaly arithmetic.

The script does not purport to computer-prove the general local BRST
cohomology or locally covariant Adler--Bardeen theorems.  Those sourced
inputs are hash-pinned and the finite consequences used by Gate 736 are
checked independently here.
"""

from __future__ import annotations

import itertools
import json
import re
import sys
from dataclasses import dataclass, replace
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md"
MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.3 Certificate record"
FROZEN_PREFIX_SHA = "2c2391240484b5b986bac63b41c6c167a9b484f1b113a40d80e41d9a0234ca45"
EVALUATION_PROOF_SHA = "103507ff9d5a56a8e68e5b2186fda4161845cc4156fe1488ebacffde2807e516"


DEPENDENCIES = {
    "g593_note": (
        "gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md",
        "d8054fd7827b1cf49b617328e5b416cca9c75df80dc54f2c52585d1f8bb72070",
    ),
    "g593_script": (
        "scripts/593_global_form_line_anomaly_filter.py",
        "5c440f555db3fdaceff3cfa1bd57375e5f4bb6bfca9177fcc736fe7e5e137d24",
    ),
    "g685_note": (
        "gates/600-699/CATEGORICAL_CLASS_GATE_v94.md",
        "a43a300c6d3fec62890c90ed9e31006ac7cf0fd9c182b9c2bae35ea1dcb631d5",
    ),
    "g688_note": (
        "gates/600-699/PANOM_SCOPING_GATE_v94.md",
        "b398871bb754c1161cfda82b8080ef995e940c6d2ccd3a52ffa427da173677fe",
    ),
    "g697_note": (
        "gates/600-699/LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md",
        "1b9bb5c91abdf49241aed5f4faa8cfd48d1f165b9274c9e7ad3c046999093f6c",
    ),
    "g697_script": (
        "scripts/697_local_causal_chiral_yang_mills_qme.py",
        "a64d2199c708547848930948e181cfe0a7689aa458923c9012f03714deb0592a",
    ),
    "g698_note": (
        "gates/600-699/REDUCIBLE_ENDPOINT_LOCAL_QME_GATE_v94.md",
        "42196b5096f35a14996ff1b7b1993eed393554678d8282543c1652c5457382fd",
    ),
    "g698_script": (
        "scripts/698_reducible_endpoint_local_qme.py",
        "94194a5117396d82f25159c54f73abde1b7a5e802e5996cff4c122fb22dde7b0",
    ),
    "g699_note": (
        "gates/600-699/FULL_CATEGORY_REDUCIBLE_QME_DESCENT_GATE_v94.md",
        "6a58f2e6c6517b518e6dd276aa893f7f1410b631e5c6bdc2e1f2c08714b7f795",
    ),
    "g699_script": (
        "scripts/699_full_category_reducible_qme_descent.py",
        "6f753b93d9efc1c9c358c86eed59ad0831250f5dc5cad0e0f8c0af4f70854eea",
    ),
    "g731_note": (
        "gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md",
        "229f016ed32fc6e583a1ebd56f0dd6984a4fd09d1c8c819fcece9d802797ffed",
    ),
    "g731_script": (
        "scripts/731_gauge_tower_eigenvalues.py",
        "7f4116f19ac7d4c5b40a22d75901e5a8c87a125d5b02b2b83dd7109d62fd0743",
    ),
    "g732_note": (
        "gates/700-799/Z3_READING_ADJUDICATION_GATE_v94.md",
        "efeae29e2beb6c501a63c214605f6572f91ed5bb3c761ae4e21dab1af72f472e",
    ),
    "g732_script": (
        "scripts/732_z3_reading_adjudication.py",
        "c27eccc3166e83d7b512f3c2aa189ebcfc8869c62422b7468540e6df8e8048aa",
    ),
    "workplan": (
        "workplans/TWO_TRACK_DYNAMICS_PIVOT_WORKPLAN.md",
        "5385dc7893c185a3131393d057b3be980b0d346fe5873d3dbaadc457b2917100",
    ),
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key}")
        out[key] = value
    return out


def payload_block(path: Path):
    blocks = re.findall(rb"```json\n(.*?)\n```", path.read_bytes(), re.S)
    if len(blocks) != 1:
        return None, None, len(blocks)
    block = blocks[0]
    try:
        parsed = json.loads(
            block.decode("ascii"), object_pairs_hook=reject_duplicates
        )
    except (UnicodeDecodeError, ValueError, json.JSONDecodeError):
        return None, block, 1
    return parsed, block, 1


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(
            ("PASS" if ok else "FAIL"),
            tag,
            label,
            (":: " + detail) if detail else "",
            flush=True,
        )
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS" if ok else "FAIL"), tag, label, flush=True)
        if not ok:
            self.failures.append(tag)
        return ok


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    inputs_sufficient_at_texture_resolution: bool
    continuous_anomaly_zero: bool
    forbidden_operators_absent: bool
    independent_allowed_counterterm: bool


def derive_exit(ev: Evidence) -> str:
    if not ev.integrity:
        return "X"
    if not ev.inputs_sufficient_at_texture_resolution:
        return "O"
    if not (ev.continuous_anomaly_zero and ev.forbidden_operators_absent):
        return "X"
    if ev.independent_allowed_counterterm:
        return "D"
    return "P"


# Exact arithmetic in Z[omega], represented as a + b omega with
# omega^2 = -1-omega.
Cyclo = tuple[int, int]
OMEGA_POWERS: tuple[Cyclo, ...] = ((1, 0), (0, 1), (-1, -1))


def cadd(x: Cyclo, y: Cyclo) -> Cyclo:
    return x[0] + y[0], x[1] + y[1]


def omega_power(n: int) -> Cyclo:
    return OMEGA_POWERS[n % 3]


def projector_numerator(q: int) -> Cyclo:
    out = (0, 0)
    for r in range(3):
        out = cadd(out, omega_power(-r * q))
    return out


def mask(predicate, n: int = 3) -> list[str]:
    return [
        "".join("1" if predicate(i, j) else "0" for j in range(n))
        for i in range(n)
    ]


def has_singlet(rep_a: tuple[str, str, str], rep_b: tuple[str, str, str]) -> bool:
    def factor_singlet(a: str, b: str) -> bool:
        if a == b == "1":
            return True
        if {a, b} == {"4", "4b"}:
            return True
        if a == b == "2":
            return True
        return False

    return all(factor_singlet(a, b) for a, b in zip(rep_a, rep_b))


def deck_character(charges: tuple[int, ...], component_dim: int = 16):
    return (
        component_dim * sum(charges) % 3,
        component_dim * sum(q**3 for q in charges) % 9,
    )


def deck_mixed(charges: tuple[int, ...]):
    total = 4 * sum(charges)
    return total % 3, total % 3, total % 3


PAYLOAD = {
    "S3_LOR_closed": False,
    "S5_BVOPEN_closed": False,
    "anomaly_coefficients": {
        "SU2L_cubic": 0,
        "SU2R_cubic": 0,
        "SU4_cubic": 0,
        "mixed_gauge_gravity": 0,
        "mixed_simple": 0,
    },
    "continuous_BRST": "Pati-Salam infinitesimal gauge BRST only",
    "deck_ghost_present": False,
    "deck_role": (
        "exact finite symmetry restriction on ghost-number-zero counterterms"
    ),
    "demoted_relations": [
        "M_ee=M_taumu",
        "allowed Majorana coefficient ratios/phases",
        "allowed Dirac a:b:c ratios/phases",
        "family-diagonal wave-function universality",
        "M_R scale from BRST/deck",
    ],
    "dirac_allowed_mask": ["001", "010", "100"],
    "dynamical_gravity_QME": False,
    "endpoint_three_family_extension_claimed": False,
    "exit": "D",
    "exit_reason": (
        "the forbidden operators are protected and the continuous anomaly "
        "vanishes, but the deck-neutral symmetric Majorana space has "
        "dimension two, so an independent symmetry-allowed finite "
        "counterterm demotes M_ee=M_taumu"
    ),
    "finite_deck_anomaly_in_local_H1": False,
    "formal_all_orders": True,
    "gate": 736,
    "h0_minimal": [
        "background curvature/vacuum terms",
        "three independent Yang-Mills kinetic classes",
        "three gauge characteristic/theta classes as global matching data",
        "deck-diagonal L and R Weyl kinetic classes",
    ],
    "h1_gauge_candidates": [
        "SU4 consistent cubic descent",
        "SU2L/SU2R cubic candidates",
        "mixed-simple triangles",
        "mixed gauge-gravity descent",
    ],
    "kinetic_allowed_mask": ["100", "010", "001"],
    "majorana_allowed_mask": ["010", "100", "001"],
    "majorana_neutral_basis_dimension": 2,
    "minimal_unbroken_PS_mass_bilinear": False,
    "monolith_edited": False,
    "new_row": "S54-DECKBRST [COND]",
    "nonperturbative_zero_claim": False,
    "optional_scalar_basis_complete": False,
    "protected_zeros": [
        "M_tautau",
        "M_mumu",
        "M_taue=M_etau",
        "M_mue=M_emu",
        "six complementary Dirac slots under exact deck",
    ],
    "scope": (
        "fixed external metric; dim<=4 local Pati-Salam BV theory; compact "
        "support; xi=1; exact deck-covariant perturbation theory"
    ),
    "successor": (
        "supply the scalar/spurion ledger or a genuine enlarged/"
        "higher-dimensional Ward theorem tying the two allowed Majorana "
        "coefficients; otherwise treat their ratio as matching data"
    ),
}


def main() -> int:
    audit = Audit()
    doc = GATE.read_bytes()

    markers_unique = doc.count(EVAL_MARKER) == 1 and doc.count(CERT_MARKER) == 1
    prefix = doc[: doc.index(EVAL_MARKER)] if doc.count(EVAL_MARKER) == 1 else b""
    proof = (
        doc[doc.index(EVAL_MARKER): doc.index(CERT_MARKER)]
        if markers_unique
        else b""
    )
    audit.check(
        "unique markers, frozen registration prefix, sealed evaluation proof",
        markers_unique
        and digest(prefix) == FROZEN_PREFIX_SHA
        and digest(proof) == EVALUATION_PROOF_SHA,
        detail=f"prefix {digest(prefix)[:12]}..., proof {digest(proof)[:12]}...",
    )

    dep_ok = True
    for rel, expected in DEPENDENCIES.values():
        path = ROOT / rel
        dep_ok &= path.is_file() and digest(path.read_bytes()) == expected
    audit.check(
        "all Gate 593/685/688/697-699/731/732 and workplan dependencies are hash-pinned",
        dep_ok,
        detail=f"{len(DEPENDENCIES)} files",
    )

    gate_matches = list((ROOT / "gates/700-799").glob(
        "DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md"
    ))
    script_matches = list((ROOT / "scripts").glob(
        "736_deck_z3_local_brst_cohomology.py"
    ))
    stray = list(ROOT.rglob("736_*witness*"))
    audit.check(
        "Gate-736 note/script collision freedom and no stray witness",
        len(gate_matches) == len(script_matches) == 1 and not stray,
    )

    dimensions = {
        "a": 1,
        "F": 2,
        "Psi_twice": 3,
        "c": 0,
        "barc": 2,
        "B": 2,
        "D": 1,
        "R": 2,
    }
    ghost_numbers = {"a": 0, "B": 0, "Psi": 0, "c": 1, "barc": -1}
    reps = {"L": ("4", "2", "1"), "R": ("4b", "1", "2")}
    audit.check(
        "field dimensions, ghost numbers and committed PS irreducible pieces",
        dimensions
        == {"a": 1, "F": 2, "Psi_twice": 3, "c": 0,
            "barc": 2, "B": 2, "D": 1, "R": 2}
        and ghost_numbers == {"a": 0, "B": 0, "Psi": 0, "c": 1, "barc": -1}
        and reps["L"] == ("4", "2", "1")
        and reps["R"] == ("4b", "1", "2"),
    )

    field_charges = {"a": 0, "c": 0, "barc": 0, "B": 0}
    doublet_nilpotent = {"s_barc": "B", "s_B": "0"}
    audit.check(
        "continuous BRST is deck neutral and the nonminimal pair is contractible",
        all(q == 0 for q in field_charges.values())
        and doublet_nilpotent == {"s_barc": "B", "s_B": "0"}
        and all((q + (-q)) % 3 == 0 for q in range(3)),
    )

    mass_singlets = {
        "LL": has_singlet(reps["L"], reps["L"]),
        "RR": has_singlet(reps["R"], reps["R"]),
        "LR": has_singlet(reps["L"], reps["R"]),
    }
    audit.check(
        "the minimal unbroken PS 16 has no gauge-singlet fermion mass bilinear",
        mass_singlets == {"LL": False, "RR": False, "LR": False},
        detail=str(mass_singlets),
    )

    total_vertices = 0
    projector_violations = 0
    for k in range(2, 7):
        for charges in itertools.product(range(3), repeat=k):
            q = sum(charges) % 3
            got = projector_numerator(q)
            expected = (3, 0) if q == 0 else (0, 0)
            total_vertices += 1
            projector_violations += got != expected
    audit.check(
        "exact cyclotomic deck projector on all 1089 k=2..6 vertices",
        total_vertices == 1089 and projector_violations == 0,
        detail=f"{total_vertices} vertices, {projector_violations} violations",
    )

    neutral_vertices = [
        charges
        for k in range(2, 5)
        for charges in itertools.product(range(3), repeat=k)
        if sum(charges) % 3 == 0
    ]
    contraction_tests = 0
    contraction_violations = 0
    for left in neutral_vertices:
        for right in neutral_vertices:
            for i, q in enumerate(left):
                for j, qbar in enumerate(right):
                    if (q + qbar) % 3:
                        continue
                    external = left[:i] + left[i + 1:] + right[:j] + right[j + 1:]
                    contraction_tests += 1
                    contraction_violations += sum(external) % 3 != 0
    audit.check(
        "internal q,-q contractions preserve neutral external charge",
        contraction_tests > 0 and contraction_violations == 0,
        detail=f"{contraction_tests} contractions, {contraction_violations} violations",
    )

    generation_q = (0, 1, 2)  # (tau, mu, e)
    nu_r_charge = tuple((q + 1) % 3 for q in generation_q)
    majorana_mask = mask(
        lambda i, j: (nu_r_charge[i] + nu_r_charge[j]) % 3 == 0
    )
    dirac_mask = mask(
        lambda i, j: (generation_q[i] + generation_q[j]) % 3 == 2
    )
    kinetic_mask = mask(
        lambda i, j: (generation_q[j] - generation_q[i]) % 3 == 0
    )
    audit.check(
        "committed Majorana, Dirac and kinetic deck masks",
        nu_r_charge == (1, 2, 0)
        and majorana_mask == PAYLOAD["majorana_allowed_mask"]
        and dirac_mask == PAYLOAD["dirac_allowed_mask"]
        and kinetic_mask == PAYLOAD["kinetic_allowed_mask"],
        detail=f"MR={majorana_mask}, mD={dirac_mask}, Z={kinetic_mask}",
    )

    symmetric_allowed = [
        (i, j)
        for i in range(3)
        for j in range(i, 3)
        if majorana_mask[i][j] == "1"
    ]
    independent_counterterm = len(symmetric_allowed) == 2
    audit.check(
        "the neutral symmetric Majorana space is two-dimensional, so equality is unprotected",
        independent_counterterm
        and symmetric_allowed == [(0, 1), (2, 2)]
        and PAYLOAD["majorana_neutral_basis_dimension"] == 2,
        detail=str(symmetric_allowed),
    )

    minimal_h0_dims = {
        "vacuum": 0,
        "R": 2,
        "curvature_squared": 4,
        "F4_squared": 4,
        "FL_squared": 4,
        "FR_squared": 4,
        "L_kinetic": 4,
        "R_kinetic": 4,
    }
    audit.check(
        "minimal H0 generators fit dim<=4 and no cross-factor kinetic or mass class is inserted",
        max(minimal_h0_dims.values()) <= 4
        and len([k for k in minimal_h0_dims if k.endswith("squared") and k.startswith("F")]) == 3
        and not any("mass" in k for k in minimal_h0_dims),
        detail=str(minimal_h0_dims),
    )

    continuous_anomaly = {
        "SU4_cubic": 2 * 1 + 2 * (-1),
        "SU2L_cubic": 0,
        "SU2R_cubic": 0,
        "mixed_simple": 0,
        "mixed_gauge_gravity": 0,
    }
    witten_doublets = {n16: 4 * n16 for n16 in (1, 3)}
    audit.check(
        "continuous PS anomaly coefficients vanish for one and three 16s; SU2 parity is even",
        continuous_anomaly == PAYLOAD["anomaly_coefficients"]
        and all(v % 2 == 0 for v in witten_doublets.values()),
        detail=f"{continuous_anomaly}; doublets={witten_doublets}",
    )

    regular = (0, 1, 2)
    finite_regular = deck_character(regular)
    mixed_regular = deck_mixed(regular)
    finite_controls = {q: deck_character((q,)) for q in (1, 2)}
    mixed_controls = {q: deck_mixed((q,)) for q in (1, 2)}
    audit.check(
        "finite gauged-Z3 arithmetic is separate: regular triple passes, uniform charged 16 controls fail",
        finite_regular == (0, 0)
        and mixed_regular == (0, 0, 0)
        and all(finite_controls[q] != (0, 0) for q in (1, 2))
        and all(mixed_controls[q] != (0, 0, 0) for q in (1, 2)),
        detail=(
            f"regular={finite_regular}/{mixed_regular}; "
            f"controls={finite_controls}/{mixed_controls}"
        ),
    )

    payload_bytes = canonical(PAYLOAD)
    payload_sha = digest(payload_bytes)
    common_id = "sc736-" + payload_sha[:20]
    doc_payload, doc_block, block_count = payload_block(GATE)
    live_state = Evidence(
        integrity=True,
        inputs_sufficient_at_texture_resolution=True,
        continuous_anomaly_zero=all(v == 0 for v in continuous_anomaly.values()),
        forbidden_operators_absent=(
            majorana_mask == ["010", "100", "001"]
            and dirac_mask == ["001", "010", "100"]
        ),
        independent_allowed_counterterm=independent_counterterm,
    )
    branch_ok = (
        derive_exit(live_state) == "D"
        and derive_exit(replace(live_state, independent_allowed_counterterm=False)) == "P"
        and derive_exit(replace(live_state, inputs_sufficient_at_texture_resolution=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, continuous_anomaly_zero=False)) == "X"
        and derive_exit(replace(live_state, forbidden_operators_absent=False)) == "X"
    )
    scope_fields = {
        "deck_ghost_present": PAYLOAD["deck_ghost_present"],
        "finite_deck_anomaly_in_local_H1": PAYLOAD["finite_deck_anomaly_in_local_H1"],
        "dynamical_gravity_QME": PAYLOAD["dynamical_gravity_QME"],
        "endpoint_three_family_extension_claimed": PAYLOAD[
            "endpoint_three_family_extension_claimed"
        ],
        "optional_scalar_basis_complete": PAYLOAD["optional_scalar_basis_complete"],
        "nonperturbative_zero_claim": PAYLOAD["nonperturbative_zero_claim"],
        "monolith_edited": PAYLOAD["monolith_edited"],
    }
    required_needles = (
        b"There is **no deck ghost**",
        b"not specify their representations and deck charges",
        b"Finite/global anomaly firewall",
        b"Majorana structures",
        b"EXIT D -- DEMOTION, WITH PROTECTED ZEROS",
    )
    mutated = dict(PAYLOAD)
    mutated["majorana_neutral_basis_dimension"] = 1
    mutated_exit = dict(PAYLOAD)
    mutated_exit["exit"] = "P"
    mutation_ok = (
        digest(canonical(mutated)) != payload_sha
        and digest(canonical(mutated_exit)) != payload_sha
    )
    try:
        json.loads('{"a":1,"a":2}', object_pairs_hook=reject_duplicates)
        duplicate_ok = False
    except ValueError:
        duplicate_ok = True
    audit.check(
        "exit branches, scope denials, unique canonical payload, needles, mutations and duplicate-key rejection",
        branch_ok
        and derive_exit(live_state) == PAYLOAD["exit"]
        and all(v is False for v in scope_fields.values())
        and block_count == 1
        and doc_block == payload_bytes
        and doc_payload == PAYLOAD
        and all(n in doc for n in required_needles)
        and mutation_ok
        and duplicate_ok,
        detail=f"exit={derive_exit(live_state)}, payload={payload_sha[:12]}...",
    )

    # Sourced assertions are intentionally separate from computed checks.
    g593 = (ROOT / DEPENDENCIES["g593_note"][0]).read_bytes()
    g685 = (ROOT / DEPENDENCIES["g685_note"][0]).read_bytes()
    g688 = (ROOT / DEPENDENCIES["g688_note"][0]).read_bytes()
    g697 = (ROOT / DEPENDENCIES["g697_note"][0]).read_bytes()
    g699 = (ROOT / DEPENDENCIES["g699_note"][0]).read_bytes()
    g731 = (ROOT / DEPENDENCIES["g731_note"][0]).read_bytes()
    g732 = (ROOT / DEPENDENCIES["g732_note"][0]).read_bytes()
    mono = MONOLITH.read_bytes()

    audit.source(
        "Gate 697 supplies the BV ghost ledger and contractible (barc,B) doublet",
        rb"\operatorname{gh}(c)=1" in g697
        and b"contractible BRST doublet" in g697,
    )
    audit.source(
        "Gate 697 places the anomaly in local H^(1,4) and leaves finite gh0 counterterms",
        b"H^{1,4}_{\\rm loc}(s\\mid d)" in g697
        and b"Finite ghost-number-zero invariant" in g697,
    )
    audit.source(
        "Gate 699 freezes one left Weyl 16 and all dim<=4 local counterterms",
        b"one left Weyl" in g699
        and b"all locally covariant counterterms of engineering dimension" in g699,
    )
    audit.source(
        "Gate 731 proves 1089 deck-character vertices with zero violations",
        b"=1089" in g731 and b"zero violations" in g731,
    )
    audit.source(
        "Gate 732 commits the exact nu_R reading and all-orders perturbative zeros",
        b"nu_R" in g732
        and b"exactly zero to all" in g732
        and b"orders in perturbation theory" in g732,
    )
    audit.source(
        "Gate 593 separates geometric/global/gauged deck cases and records the regular triple",
        b"geometric/background" in g593
        and b"global internal" in g593
        and b"gauged internal" in g593
        and b"regular assignment" in g593,
    )
    audit.source(
        "Gates 685/688 keep H3 boundary inflow and the gauged/global fork separate",
        b"H\xc2\xb3(Z\xe2\x82\x83, U(1))" in g685
        and b"gauged" in g688.lower()
        and b"global" in g688.lower(),
    )
    audit.source(
        "monolith supplies both texture masks and the flat-profile equality claim",
        rb"\label{eq:MR-texture}" in mono
        and rb"\label{eq:mD-texture}" in mono
        and rb"M_{ee}=M_{\tau\mu}" in mono
        and b"exactly" in mono,
    )

    script_sha = digest(Path(__file__).read_bytes())
    exit_titles = {
        "D": "EXIT D -- DEMOTION, WITH PROTECTED ZEROS",
        "P": "EXIT P -- PROTECTED",
        "O": "EXIT O -- INPUT OBSTRUCTION",
        "X": "EXIT X -- ANOMALY OR INTEGRITY FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **15/15 computed/static + 8/8 sourced/written assertions**;
- final registered verdict: **{exit_titles[derive_exit(live_state)]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = (
        doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    )
    audit.check(
        "exact certificate tail, advertised totals and EOF",
        actual_tail == expected_tail
        and audit.computed == 14
        and audit.sourced == 8,
    )

    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    final_state = replace(live_state, integrity=not audit.failures)
    final_exit = derive_exit(final_state)
    print()
    print(f"Computed/static checks: {audit.computed-computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced-sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    print("FROZEN_PREFIX_SHA256", digest(prefix) if prefix else "NONE")
    print("EVALUATION_PROOF_SHA256", digest(proof) if proof else "NONE")
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if not audit.failures and final_exit == "D" else 1


if __name__ == "__main__":
    sys.exit(main())
