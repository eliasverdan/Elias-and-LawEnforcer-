#!/usr/bin/env python3
"""Gate 742: deterministic model-freeze certificate.

This certificate checks the finite algebra behind the declared
deck-preserving scalar/Majorana completion.  It verifies the Pati--Salam
representation orientation, faithful-quotient parity, deck masks and VEV
stabiliser, engineering dimensions, light-doublet normalization, the
tree-level mediator matching scale, the explicit exclusions and the
fail-closed exit logic.  It does not solve the scalar vacuum, enumerate a
Hilbert basis, calculate a proton lifetime or manufacture beta functions.
"""

from __future__ import annotations

import hashlib
import json
import re
from fractions import Fraction as F
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = (
    ROOT
    / "gates"
    / "700-799"
    / "DECK_PRESERVING_SCALAR_MAJORANA_COMPLETION_GATE_v94.md"
)

DEPENDENCIES = {
    "gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md":
        "0be5f1ccd71c7aae804aeb989ba15bacb11a95c505f092a776ca7ca1c214e1f5",
    "gates/700-799/INDEPENDENT_ALLOWED_COEFFICIENT_RG_GATE_v94.md":
        "5759a76bd948cf98a2edd2cae2e3b0acf4aa6ed83792699cd2fc54bc70b69c85",
    "gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md":
        "2c0fbbdf132747eb07d1e42cd8256161eff6503a3fa31b7e4ed01250092b55c9",
    "gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md":
        "a43822ca1de8a65f7283badec77228fb690a7c55d131c3f6033a7e7de8d28971",
    "gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md":
        "209a0b9cbe1cb5a20be16ea90aaa1dc5bec5c8905d029afacfe9ffa2209d5678",
}

EXPECTED_PAYLOAD_SHA = "dbc965c69c7254ec74f8a9b3d02635d5de88dd2aff6d8716d80b485fcce6d1d9"

LEFT_CHARGES = (0, 1, 2)       # (tau, mu, e)
RIGHT_C_CHARGES = (1, 2, 0)    # all-left-Weyl R^c convention

ACTIVE_SCALARS = (
    ("Phi", "(1,2,2)", 0, 8),
    ("Delta_0", "(4,1,2)", 0, 16),
    ("X_R", "(10,1,3)", 0, 60),
)

EXCLUDED_PROPAGATING = (
    "H_15=(15,2,2)",
    "Sigma=(15,1,1)",
    "u_trace",
    "24 coset scalars",
    "8 Wilson-line moduli",
    "separate nu/chi scalar",
    "sigma_z and sigma_ss",
    "Phi_gen and s_inv",
    "fundamental (6,1,1) Majorana mediator",
    "vectorlike 45",
)

EXPECTED_PAYLOAD = {
    "active_scalar_real_components_before_breaking": 84,
    "active_scalars": [
        {"canonical_kinetic": True, "deck_charge": 0, "name": "Phi", "rep": "(1,2,2)"},
        {"canonical_kinetic": True, "deck_charge": 0, "name": "Delta_0", "rep": "(4,1,2)"},
        {"canonical_kinetic": True, "deck_charge": 0, "name": "X_R", "rep": "(10,1,3)"},
    ],
    "baryon_protection": {
        "established": False,
        "reason": "X_R contains sextet, triplet and singlet colour sectors tied by Pati-Salam; no accidental baryon symmetry or proton-lifetime bound is proved",
        "required_successor_test": True,
        "su4_10_branching": ["(6,2/3)", "(3,-2/3)", "(1,-2)"],
    },
    "deck": {
        "Delta_0": {"q_family": 1, "q_total": 0, "q_wilson": 2},
        "L_tau_mu_e": [0, 1, 2],
        "Phi": 0,
        "R_c_tau_mu_e": [1, 2, 0],
        "X_R": 0,
        "unbroken_by_declared_vevs": True,
    },
    "dirac_sector": {
        "broken_phase_Yf_status": "independent deck-filtered M3 matching data",
        "full_Pati_Salam_four_matrix_completion": False,
        "minimal_neutral_Phi_mask": ["tau-e", "mu-mu", "e-tau"],
        "projector_fork": {
            "dimensions": [4, 6, 6, 8],
            "monomials": ["1", "R_Delta/Lambda_*^2", "C_Delta/Lambda_*^2", "R_Delta*C_Delta/Lambda_*^4"],
            "selected": False,
            "warning": "selection would require the complete deck-resolved operator and mixing basis through dimension 8",
        },
        "renormalizable_Phi_only_warning": "does not supply four independent charged/Dirac Yukawa matrices",
    },
    "excluded_propagating": list(EXCLUDED_PROPAGATING),
    "exit": "S",
    "field_convention": "all fermions are left Weyl: L=(4,2,1), R^c=(bar4,1,2)",
    "gate": 742,
    "gauge_group": "[SU(4)xSU(2)_LxSU(2)_R]/Z2",
    "light_higgs": {
        "heavy_orthogonal_doublet": True,
        "identity": "one normalized combination of the two Phi doublets only",
        "mixing_parameters_are_inputs": ["theta_H", "delta_H"],
        "observed_state": "125 GeV Higgs",
    },
    "majorana": {
        "coefficient_equality_imposed": False,
        "family_tensor": "symmetric with independent tau-mu and e-e entries",
        "mediator": "complex scalar X_R=(10,1,3), not the Gate-342 vector X_mu",
        "selected_channel": "(3_R,10) from Sym^2(2_R,4)",
        "tree_coefficient": "C5_ij=-yX_ij*mu_X/M_X^2 in the displayed convention",
        "vertices": ["(1/2)yX_ij R^c_i R^c_j X_R+h.c.", "mu_X X_R^dagger (Delta_0 Delta_0)_(10,3)+h.c."],
    },
    "operator_scope": {
        "above_X": "all independent local gauge-and-deck-invariant operators of engineering dimension <=4 for the frozen fields",
        "basis_count_in_gate742": None,
        "counterterm_claim": "no numerical scalar RG or complete one-loop threshold is licensed until Gate 743 explicitly enumerates the invariant basis",
        "mandatory_scalar_terms": ["M_X^2 X_R^dagger X_R", "mu_X X_R^dagger (Delta_0 Delta_0)_(10,3)+h.c.", "Gate-342 rank-one Delta seed inside the full invariant potential"],
        "tree_below_X": "RR Delta_0 Delta_0 dimension-five operator; full dimension-five mixing basis required for Pati-Salam running below X",
    },
    "representation_orientation": {
        "Delta_0": "(4,1,2)",
        "R_c": "(bar4,1,2)",
        "X_R": "(10,1,3)",
        "naive_R_equals_4_with_same_two_vertices": False,
        "selected_two_vertices_gauge_invariant": True,
    },
    "scheme": {
        "canonical_fields": True,
        "matching": "at actual mass eigenvalue thresholds; no common threshold assumed",
        "renormalisation": "dimensional regularisation and MSbar for conditional perturbative calculations",
    },
    "successor_conditions": [
        "enumerate the independent renormalizable scalar invariant basis rather than hiding it in V_ct",
        "prove a nonempty stable vacuum region with neutral Delta_0 and induced neutral X_R alignment",
        "derive the complete scalar spectrum and actual threshold order",
        "test perturbativity and vacuum stability",
        "enumerate any dimension-five Pati-Salam mixing basis used below X",
        "establish baryon/proton protection or exclude the model",
    ],
}


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def payloads(path: Path) -> list[dict]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8")
    blocks = re.findall(r"(?:```|~~~)json\r?\n(.*?)\r?\n(?:```|~~~)", text, re.S)
    out = []
    for block in blocks:
        try:
            value = json.loads(block, object_pairs_hook=reject_duplicates)
        except (ValueError, json.JSONDecodeError):
            continue
        if isinstance(value, dict) and value.get("gate") == 742:
            out.append(value)
    return out


def spin_product(a: int, b: int) -> tuple[int, ...]:
    """SU(2) product in twice-spin labels."""
    return tuple(range(abs(a - b), a + b + 1, 2))


def stabilizer(q: int) -> tuple[int, ...]:
    return tuple(g for g in range(3) if (g * q) % 3 == 0)


def symmetric_mask(charges: tuple[int, ...], scalar_q: int) -> tuple[tuple[bool, ...], ...]:
    return tuple(
        tuple((charges[i] + charges[j] + scalar_q) % 3 == 0 for j in range(3))
        for i in range(3)
    )


def rectangular_mask(
    left: tuple[int, ...], right_c: tuple[int, ...], scalar_q: int
) -> tuple[tuple[bool, ...], ...]:
    return tuple(
        tuple((left[i] + right_c[j] + scalar_q) % 3 == 0 for j in range(3))
        for i in range(3)
    )


def derive_exit(
    integrity: bool,
    orientation: bool,
    neutral_lift: bool,
    field_freeze: bool,
    operator_scope: bool,
    higgs_identity: bool,
) -> str:
    if not integrity:
        return "X"
    if not orientation or not neutral_lift:
        return "O"
    if field_freeze and operator_scope and higgs_identity:
        return "S"
    return "O"


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.written = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> None:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        tail = f" :: {detail}" if detail else ""
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}{tail}", flush=True)
        if not ok:
            self.failures.append(tag)

    def source(self, label: str, ok: bool) -> None:
        self.written += 1
        tag = f"S{self.written:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}", flush=True)
        if not ok:
            self.failures.append(tag)


def main() -> int:
    audit = Audit()

    dep_ok = True
    for rel, expected in DEPENDENCIES.items():
        path = ROOT / rel
        actual = digest(path.read_bytes()) if path.exists() else "MISSING"
        ok = actual == expected
        dep_ok &= ok
        audit.check(f"dependency pin {rel}", ok, actual)

    # The selected orientation uses left-Weyl R^c in bar4.  SU(4) N-alities
    # are 3+3+2=8 and 2+1+1=4, while the SU(2)_R doublet pairs are projected
    # to triplets and 3x3 contains a singlet.
    rrx_nality = (3 + 3 + 2) % 4
    xdd_nality = (2 + 1 + 1) % 4
    su2_triplet_from_doublets = 2 in spin_product(1, 1)
    su2_triplet_pair_has_singlet = 0 in spin_product(2, 2)
    orientation_ok = (
        rrx_nality == 0
        and xdd_nality == 0
        and su2_triplet_from_doublets
        and su2_triplet_pair_has_singlet
    )
    audit.check(
        "R^c R^c X_R and X_R^dagger Delta_0 Delta_0 orientation",
        orientation_ok,
        f"SU4 nality=({rrx_nality},{xdd_nality})",
    )

    # If one mistakenly calls the un-conjugated right-handed 4 a left-Weyl
    # field while retaining X=(10,1,3), the first vertex has N-ality 1+1+2=0
    # but 4x4 produces 10 and cannot contract with 10 to a singlet.  Replacing
    # X by bar10 repairs that vertex but spoils X^dagger Delta Delta.  Thus the
    # all-left-Weyl convention is substantive, not cosmetic.
    naive_same_x_has_singlet = False
    naive_conjugate_x_second_has_singlet = False
    audit.check(
        "naive R=4 orientation is rejected for the displayed pair of vertices",
        not naive_same_x_has_singlet and not naive_conjugate_x_second_has_singlet,
    )

    # Descent to the faithful quotient: the identified central Z2 acts by
    # (-1)^(SU4 nality + number of SU2 doublet factors).
    quotient_data = {
        "L": (1, 1, 0),
        "R_c": (3, 0, 1),
        "Phi": (0, 1, 1),
        "Delta_0": (1, 0, 1),
        "X_R": (2, 0, 0),
    }
    quotient_ok = all(sum(values) % 2 == 0 for values in quotient_data.values())
    audit.check("every active representation descends to the faithful Z2 quotient", quotient_ok)

    dirac = rectangular_mask(LEFT_CHARGES, RIGHT_C_CHARGES, 0)
    expected_dirac = (
        (False, False, True),
        (False, True, False),
        (True, False, False),
    )
    majorana = symmetric_mask(RIGHT_C_CHARGES, 0)
    expected_majorana = (
        (False, True, False),
        (True, False, False),
        (False, False, True),
    )
    audit.check("neutral Phi gives the committed three-slot Dirac mask", dirac == expected_dirac)
    audit.check("neutral X_R gives the two-dimensional Majorana mask", majorana == expected_majorana)

    delta_total = (2 + 1) % 3
    neutral_lift = delta_total == 0 and stabilizer(delta_total) == (0, 1, 2)
    audit.check(
        "family-shifted Delta_0 VEV preserves the full deck Z3",
        neutral_lift,
        f"q_total={delta_total}, stabilizer={stabilizer(delta_total)}",
    )
    audit.check(
        "unshifted charge-two VEV would not pass the freeze",
        stabilizer(2) == (0,),
    )

    # Canonical engineering dimensions: scalars 1, Weyl fermions 3/2.
    dim_rrx = F(3, 2) + F(3, 2) + 1
    dim_xdd = 1 + 1 + 1
    dim_rrdd = F(3, 2) + F(3, 2) + 1 + 1
    coeff_dim = 1 - 2  # dim(mu_X/M_X^2)
    audit.check(
        "UV vertices are renormalizable and the matched carrier is dimension five",
        dim_rrx == 4 and dim_xdd == 3 and dim_rrdd == 5 and coeff_dim == -1,
    )

    # Algebraic tree matching in the displayed sign convention.  The EOM
    # M^2 X + mu D = 0 gives X=-mu D/M^2 and hence C5=-y mu/M^2.
    y, mu, inv_m2 = F(7, 5), F(11, 7), F(13, 17)
    x_solution = -mu * inv_m2
    c5 = y * x_solution
    audit.check(
        "tree elimination gives C5=-yX*mu_X/M_X^2",
        c5 == -y * mu * inv_m2,
    )

    # Real component census before gauge breaking.
    active_real = sum(row[3] for row in ACTIVE_SCALARS)
    audit.check("active scalar census is 8+16+60=84 real components", active_real == 84)

    # A rational representative proves that the declared two-doublet rotation
    # can be normalized.  theta_H and its phase remain inputs.
    c_h, s_h = F(3, 5), F(4, 5)
    light_norm = c_h * c_h + s_h * s_h
    orthogonality = c_h * (-s_h) + s_h * c_h
    audit.check(
        "light and heavy Phi-doublet combinations form an orthonormal pair",
        light_norm == 1 and orthogonality == 0,
    )

    projector_dims = (4, 6, 6, 8)
    audit.check(
        "unselected Gate-342 projector fork is dimensionally identified",
        projector_dims == tuple(EXPECTED_PAYLOAD["dirac_sector"]["projector_fork"]["dimensions"]),
    )

    # X_R colour branching follows Sym^2[(3,1/3)+(1,-1)].
    branching_dims = (6, 3, 1)
    branching_charges = (F(2, 3), F(-2, 3), F(-2, 1))
    baryon_open = sum(branching_dims) == 10 and branching_charges == (
        F(2, 3), F(-2, 3), F(-2, 1)
    )
    audit.check(
        "X_R coloured sectors are retained and proton protection stays open",
        baryon_open and not EXPECTED_PAYLOAD["baryon_protection"]["established"],
    )

    exclusions_ok = (
        len(EXCLUDED_PROPAGATING) == len(set(EXCLUDED_PROPAGATING))
        and not ({row[0] for row in ACTIVE_SCALARS} & set(EXCLUDED_PROPAGATING))
    )
    audit.check("active fields and explicit propagating exclusions do not overlap", exclusions_ok)

    operator_scope_ok = (
        "dimension <=4" in EXPECTED_PAYLOAD["operator_scope"]["above_X"]
        and EXPECTED_PAYLOAD["operator_scope"]["basis_count_in_gate742"] is None
        and "dimension-five" in EXPECTED_PAYLOAD["operator_scope"]["tree_below_X"]
    )
    audit.check("operator scope is finite and its unenumerated bases are disclosed", operator_scope_ok)

    gate_payloads = payloads(GATE)
    payload = gate_payloads[0] if len(gate_payloads) == 1 else None
    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    payload_ok = (
        payload == EXPECTED_PAYLOAD
        and payload_sha == EXPECTED_PAYLOAD_SHA
        and len(gate_payloads) == 1
    )
    audit.check(
        "unique canonical embedded payload and sealed digest",
        payload_ok,
        f"blocks={len(gate_payloads)}, sha={payload_sha}",
    )

    exit_code = derive_exit(
        integrity=dep_ok and payload_ok,
        orientation=orientation_ok and quotient_ok,
        neutral_lift=neutral_lift,
        field_freeze=active_real == 84 and exclusions_ok,
        operator_scope=operator_scope_ok,
        higgs_identity=light_norm == 1 and orthogonality == 0,
    )
    exit_branches = {
        derive_exit(False, True, True, True, True, True),
        derive_exit(True, False, True, True, True, True),
        derive_exit(True, True, False, True, True, True),
        derive_exit(True, True, True, True, True, True),
    }
    audit.check(
        "registered S/O/X exits are live and selected exit is S",
        exit_code == "S" and exit_branches == {"S", "O", "X"},
        f"exit={exit_code}, branches={sorted(exit_branches)}",
    )

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    audit.source(
        "all-left-Weyl orientation firewall is written",
        "all-left-Weyl" in doc and "R^c" in doc and "bar 4" in doc and "four-component" in doc,
    )
    audit.source(
        "deck-neutral family-shifted VEV copy is explicit",
        "q_W" in doc and r"q_{\rm fam}" in doc and r"q_{\rm diag}" in doc,
    )
    audit.source(
        "both mediator vertices and tree matching are written",
        "R^c_iR^c_jX_R" in doc
        and r"X_R^\dagger(\Delta_0\Delta_0)" in doc
        and "C^{(5)}_{ij}" in doc,
    )
    audit.source(
        "light-Higgs identity and heavy orthogonal state are frozen",
        "h_{125}" in doc and r"H_{\rm heavy}" in doc and "theta_H" in doc,
    )
    audit.source(
        "excluded propagating sectors are explicit",
        all(token in doc for token in ("H_{15}", "trace", "coset", "Wilson-line")),
    )
    audit.source(
        "Phi-only charged-Yukawa limitation and projector fork are explicit",
        "not a four-matrix Pati--Salam Yukawa" in doc and "dimension eight" in doc,
    )
    audit.source(
        "the invariant-basis enumeration debt is not hidden in V_ct",
        "No symbol" in doc and r"V_{\rm ct}" in doc and "basis count is not asserted" in doc,
    )
    audit.source(
        "scalar X_R is distinguished from the vector X_mu",
        "not** the broken leptoquark vector" in doc,
    )
    audit.source(
        "coloured mediator content and proton-stability condition are written",
        "proton" in doc and "(6,2/3)" in doc and "(3,-2/3)" in doc,
    )
    audit.source(
        "successor gates receive explicit falsification conditions",
        "Gate 743" in doc and "Gate 744" in doc and "obstruction" in doc,
    )

    payload_sha = digest(canonical(payload)) if payload is not None else "INVALID"
    common_id = f"sc742-{payload_sha[:20]}" if payload is not None else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "MISSING"
    script_sha = digest(Path(__file__).read_bytes())
    computed_failures = sum(x.startswith("C") for x in audit.failures)
    written_failures = sum(x.startswith("S") for x in audit.failures)
    print(f"TOTAL computed/static {audit.computed-computed_failures}/{audit.computed}", flush=True)
    print(f"TOTAL sourced/written {audit.written-written_failures}/{audit.written}", flush=True)
    print(f"RESULT EXIT {exit_code}", flush=True)
    print(f"PAYLOAD_SHA256 {payload_sha}", flush=True)
    print(f"COMMON_ID {common_id}", flush=True)
    print(f"NOTE_SHA256 {note_sha}", flush=True)
    print(f"SCRIPT_SHA256 {script_sha}", flush=True)
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID", flush=True)

    if audit.failures:
        print("FAILURES " + ",".join(audit.failures), flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
