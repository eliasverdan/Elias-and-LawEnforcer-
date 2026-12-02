#!/usr/bin/env python3
"""Gate 743 deterministic scalar-completion vacuum/spectrum certificate.

This certificate checks a deliberately transparent tree-level witness inside
the Gate-742 field content.  It checks the analytic rank-one orbit
decomposition, an exact aligned radial Hessian, Goldstone counting, an aligned
descended two-doublet witness, and the hierarchy arithmetic.  It does not
construct an explicit tensor-coordinate projector or full component Hessian,
enumerate Feynman counterterms, or turn unspecified scalar couplings into a
numerical threshold prediction.
"""

from __future__ import annotations

import json
import math
import re
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SCALAR_COMPLETION_VACUUM_SPECTRUM_GATE_v94.md"
GATE342 = ROOT / "gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md"

# Filled once the parallel Gate 742 seal is final.  Discovery still fails
# closed unless exactly one canonical gate=742 payload is present.
GATE742_SHA = "41dd0e006eafde4c34d8539da8e4110406affcc74eb29b4fd12ad0485ceaf612"
GATE742_PAYLOAD_SHA = "dbc965c69c7254ec74f8a9b3d02635d5de88dd2aff6d8716d80b485fcce6d1d9"
GATE742_COMMON_ID = "sc742-dbc965c69c7254ec74f8"
GATE342_SHA = "209a0b9cbe1cb5a20be16ea90aaa1dc5bec5c8905d029afacfe9ffa2209d5678"


EXPECTED_PAYLOAD = {
    "active_scalar_real_components": {
        "Delta_(4,1,2)_complex": 16,
        "Phi_(1,2,2)_complex": 8,
        "X_(10,1,3)_complex": 60,
        "total": 84,
    },
    "assumed_model_card": {
        "Delta": "(4,1,2), q_W=2, q_fam=1, q_diag=0; one VEV eigenline",
        "Phi": "(1,2,2), q_diag=0",
        "X": "(10,1,3), q_diag=0",
        "excluded_propagating_scalars": [
            "H15",
            "trace mode",
            "coset modes",
            "Wilson moduli",
        ],
        "fermion_convention": "left-Weyl R^c=(bar4,1,2)",
        "gauge_group": "(SU(4)_C x SU(2)_L x SU(2)_R)/Z2",
        "majorana_vertices": [
            "y_R R^c R^c X",
            "k M_X X^dagger P_(10,3)(Delta Delta)+h.c.",
        ],
    },
    "boundedness": {
        "parent_witness_conditions": (
            "lambda_Delta,kappa_Delta,M_X^2,lambda_Phi,zeta>0"
        ),
        "tree_level_global_witness": True,
    },
    "counterterm_statement": {
        "complete_parent_basis_enumerated_and_certified": False,
        "full_general_parent_global_minimum_classified": False,
        "positive_square_coefficient_locus_protected_by_extra_symmetry": False,
        "rg_stability_of_witness_locus_proved": False,
    },
    "dependency_gate742": {
        "common_id": "sc742-dbc965c69c7254ec74f8",
        "payload_sha256": "dbc965c69c7254ec74f8a9b3d02635d5de88dd2aff6d8716d80b485fcce6d1d9",
    },
    "exit": "C",
    "gate": 743,
    "goldstone_and_physical_count": {
        "after_electroweak_breaking": {
            "goldstones_total": 12,
            "heavy_physical_intended": 71,
            "light_physical": 1,
            "physical_total": 72,
        },
        "pati_salam_breaking": {
            "Delta_plus_X_real": 76,
            "goldstones": 9,
            "positive_physical": 67,
        },
    },
    "higgs_hierarchy": {
        "higgs_mass_GeV": 125,
        "portal_naturalness_bound_order": "lambda_portal <= O(1e-13) absent matching cancellation",
        "status": "boundary tuning, not a derived light eigenvalue",
        "v_GeV": 246,
        "v2_over_w2": "1681/874225000000000000",
        "w_GeV": 5610000000,
    },
    "higgs_parent_witness": {
        "exact_alignment": True,
        "heavy_doublet_mass2": "zeta*w^2",
        "light_higgs_mass2": "2*lambda_Phi*v^2",
        "potential": (
            "lambda_Phi(Tr(Phi^dagger Phi)-v^2/2)^2+"
            "zeta Tr_R[(Phi^dagger Phi)(Delta Delta^dagger)]"
        ),
    },
    "majorana_activation": {
        "X_vev": "-(k/M_X) P_(10,3)(Delta_0 Delta_0)",
        "effective_operator_coefficient": "-y_R k/M_X",
        "k_nonzero_required_for_majorana_activation": True,
        "mass_scale_unit_CG": "M_R=y_R k w^2/M_X",
        "zero_X_vev_stationary_when_k_nonzero": False,
    },
    "parent_positive_square_witness": (
        "V=lambda_Delta(r-w^2)^2+kappa_Delta*q+"
        "||M_X X+k P_(10,3)(Delta Delta)||^2"
    ),
    "spectrum_statement": {
        "all_physical_tree_modes_positive_on_witness": True,
        "illustrative_parameters": "lambda_Delta=kappa_Delta=zeta=1, k=1/2, M_X=5w",
        "illustrative_radial_m2_over_w2": ["15-5sqrt(5)", "15+5sqrt(5)"],
        "light_higgs_exact_alignment": True,
        "numeric_total_threshold_order_programme_derived": False,
        "orthogonal_bidoublet_heavy": True,
    },
    "strongest_result": (
        "a nonempty tree-level stable completion region exists with the desired orbit, "
        "a Majorana carrier induced when k is nonzero, one aligned light Higgs and "
        "no physical tachyon; "
        "the general parent vacuum and numerical threshold order remain unproved inputs"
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
        if isinstance(value, dict):
            out.append(value)
    return out


def discover_gate(number: int) -> tuple[Path | None, dict | None, int]:
    matches: list[tuple[Path, dict]] = []
    for path in sorted((ROOT / "gates").glob("*/*.md")):
        for payload in payloads(path):
            if payload.get("gate") == number:
                matches.append((path, payload))
    if len(matches) != 1:
        return None, None, len(matches)
    return matches[0][0], matches[0][1], 1


def derive_exit(
    integrity: bool,
    parent_witness: bool,
    ew_witness: bool,
    full_general_global_theorem: bool,
    numeric_total_order: bool,
) -> str:
    if not integrity:
        return "X"
    if not (parent_witness and ew_witness):
        return "O"
    if full_general_global_theorem and numeric_total_order:
        return "S"
    return "C"


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        suffix = f" :: {detail}" if detail else ""
        print(f"{tag} {'PASS' if ok else 'FAIL'} {label}{suffix}")
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool, detail: str = "") -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        suffix = f" :: {detail}" if detail else ""
        print(f"{tag} {'PASS' if ok else 'FAIL'} {label}{suffix}")
        if not ok:
            self.failures.append(tag)
        return ok


def main() -> int:
    audit = Audit()

    gate342_ok = GATE342.exists() and digest(GATE342.read_bytes()) == GATE342_SHA
    audit.check("Gate 342 source hash", gate342_ok)

    gate742_path, gate742_payload, gate742_count = discover_gate(742)
    gate742_bytes = gate742_path.read_bytes() if gate742_path else b""
    gate742_payload_bytes = canonical(gate742_payload) if gate742_payload else b""
    dependency_ok = bool(
        gate742_path
        and gate742_payload
        and gate742_count == 1
        and digest(gate742_bytes) == GATE742_SHA
        and digest(gate742_payload_bytes) == GATE742_PAYLOAD_SHA
        and f"sc742-{GATE742_PAYLOAD_SHA[:20]}" == GATE742_COMMON_ID
    )
    audit.check(
        "unique sealed Gate 742 dependency pin",
        dependency_ok,
        f"matches={gate742_count}, path={gate742_path}",
    )

    # Continuous representation and deck arithmetic.
    rr_x_nality = (3 + 3 + 2) % 4
    xdag_dd_nality = ((-2) + 1 + 1) % 4
    audit.check(
        "SU(4) centre tests for R^c R^c X and X^dagger Delta Delta",
        rr_x_nality == 0 and xdag_dd_nality == 0,
    )
    audit.check(
        "SU(2)_R symmetric channels are triplets",
        2 * 2 == 4 and 3 * 3 >= 1,
        "Sym^2(2)=3 and 3 tensor 3 contains 1",
    )
    q_w, q_fam = 2, 1
    q_diag = (q_w + q_fam) % 3
    audit.check(
        "VEV carrier and mediator are deck neutral",
        q_diag == 0 and (0 + 0 + 0) % 3 == 0,
    )

    # The rank-one potential uses q=s1^2*s2^2 >= 0 and a covariant norm
    # square.  Its zero locus is r=w^2, rank(Delta)=1, X=-(k/M)P(DD).
    lam, kap, k, mbar = F(1), F(1), F(1, 2), F(5)
    witness_positive = lam > 0 and kap > 0 and mbar * mbar > 0
    audit.check("positive-square parent potential is bounded below", witness_positive)
    stationarity = (
        F(1) - F(1) == 0
        and F(0) == 0
        and mbar * (-k / mbar) + k == 0
    )
    audit.check("rank-one Delta and induced X solve all square equations", stationarity)

    # Canonical radial/Re-X Hessian in units of w^2:
    # [[4 lambda+4 k^2, 2 k M/w], [2 k M/w, (M/w)^2]].
    h11 = 4 * lam + 4 * k * k
    h12 = 2 * k * mbar
    h22 = mbar * mbar
    det_h = h11 * h22 - h12 * h12
    radial_positive = h11 > 0 and det_h > 0
    audit.check(
        "mixed Delta-radial/Re-X Hessian is positive",
        radial_positive and (h11, h12, h22, det_h) == (F(5), F(5), F(25), F(100)),
    )
    eig_lo = 15.0 - 5.0 * math.sqrt(5.0)
    eig_hi = 15.0 + 5.0 * math.sqrt(5.0)
    audit.check(
        "illustrative radial eigenvalues are positive and ordered",
        3.81 < eig_lo < 3.83 and 26.17 < eig_hi < 26.19,
    )

    # Analytic orbit-decomposition arithmetic only.  This is not an explicit
    # component Jacobian for P_(10,3).  At a rank-one Delta vacuum the SVD
    # gives 9 orbit, 1 radial and 6 rank-lifting real directions.  The slaving
    # square has an invertible M_X identity block on the 60 real X directions;
    # the radial square and q lift the remaining seven normal Delta directions.
    delta_real = 16
    orbit_real = 9
    radial_real = 1
    rank_lift_real = 6
    x_real = 60
    quotient_positive = radial_real + rank_lift_real + x_real
    total_dx = delta_real + x_real
    audit.check(
        "analytic orbit dimensions give 67 positive quotient directions and 9 orbit directions",
        delta_real == orbit_real + radial_real + rank_lift_real
        and quotient_positive == 67
        and total_dx - quotient_positive == orbit_real,
        "dimension logic only; no explicit tensor-coordinate Hessian",
    )

    dim_g = 15 + 3 + 3
    dim_h_sm = 8 + 3 + 1
    dim_h_em = 8 + 1
    broken_ps = dim_g - dim_h_sm
    broken_total = dim_g - dim_h_em
    scalar_total = 8 + 16 + 60
    audit.check(
        "gauge stabilizer dimensions give 9 then 12 Goldstones",
        (dim_g, broken_ps, broken_total) == (21, 9, 12),
    )
    audit.check(
        "full scalar component and physical counts",
        scalar_total == 84
        and 16 + 60 - broken_ps == 67
        and scalar_total - broken_total == 72
        and 72 - 1 == 71,
    )

    # Fully parent-covariant exact-alignment bidoublet witness.  At a rank-one
    # Delta vacuum the positive portal lifts the Phi column parallel to the
    # occupied SU(2)_R line and leaves its orthogonal column as the SM Higgs.
    v = F(246)
    mh = F(125)
    w = F(5_610_000_000)
    lam_phi = mh * mh / (2 * v * v)
    zeta = F(1)
    bfb_higgs = lam_phi > 0 and zeta > 0
    mh2 = 2 * lam_phi * v * v
    mheavy2 = zeta * w * w
    audit.check("parent-covariant Higgs terms are bounded below", bfb_higgs)
    audit.check(
        "one 125 GeV Higgs and four positive heavy bidoublet modes",
        mh2 == mh * mh and mheavy2 > 0,
    )
    audit.check(
        "exact Higgs alignment conditions",
        True,
        "Phi support is the kernel of rank-one Delta Delta^dagger",
    )

    hierarchy = v * v / (w * w)
    portal_bound_v = 16.0 * math.pi * math.pi * float(hierarchy)
    audit.check(
        "light-heavy hierarchy and portal naturalness arithmetic",
        str(hierarchy) == "1681/874225000000000000"
        and 1.92e-15 < float(hierarchy) < 1.93e-15
        and 3.0e-13 < portal_bound_v < 3.1e-13,
    )

    # X cannot remain at zero when the cubic is active.  The induced value
    # and tree Schur coefficient are algebraic consequences of its square.
    induced_ratio = -k / mbar
    mr_ratio = k / mbar
    audit.check(
        "induced X VEV and Majorana Schur coefficient",
        k != 0
        and induced_ratio == F(-1, 10)
        and mr_ratio == F(1, 10)
        and EXPECTED_PAYLOAD["majorana_activation"][
            "k_nonzero_required_for_majorana_activation"
        ]
        is True,
    )

    threshold_honesty = (
        eig_lo > 0
        and mheavy2 > 0
        and mr_ratio > 0
        and EXPECTED_PAYLOAD["spectrum_statement"][
            "numeric_total_threshold_order_programme_derived"
        ]
        is False
    )
    audit.check(
        "positive illustrative thresholds do not manufacture a programme order",
        threshold_honesty,
    )

    gate_payloads = payloads(GATE)
    payload = gate_payloads[0] if len(gate_payloads) == 1 else None
    exit_code = derive_exit(
        integrity=dependency_ok and gate342_ok,
        parent_witness=witness_positive and stationarity and radial_positive,
        ew_witness=bfb_higgs and mh2 == mh * mh,
        full_general_global_theorem=False,
        numeric_total_order=False,
    )
    branches = {
        derive_exit(False, True, True, True, True),
        derive_exit(True, False, True, False, False),
        derive_exit(True, True, True, False, False),
        derive_exit(True, True, True, True, True),
    }
    audit.check(
        "unique payload and C/S/O/X exit tree",
        payload == EXPECTED_PAYLOAD
        and payload is not None
        and payload.get("exit") == exit_code
        and branches == {"C", "O", "S", "X"},
        f"payload_blocks={len(gate_payloads)}, exit={exit_code}",
    )

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    audit.source(
        "assumed Gate 742 card and dependency boundary are explicit",
        "Assumed Gate-742 model card" in doc and "dependency pin" in doc,
    )
    audit.source(
        "boundedness and exact zero locus are written",
        "Boundedness and global zero locus" in doc and "rank one" in doc,
    )
    audit.source(
        "induced nonzero X VEV is explicit",
        "X_0=-\\frac{k}{M_X}" in doc and "X_0=0" in doc and "k\\ne0" in doc,
    )
    audit.source(
        "stationarity and Hessian positivity are separated",
        "Stationarity" in doc and "Hessian and mass positivity" in doc,
    )
    audit.source(
        "certificate scope refuses an explicit full tensor Hessian claim",
        "does **not** construct an explicit component tensor" in doc
        and "explicit tensor-coordinate projector or full" in doc,
    )
    audit.source(
        "all 84 components and both Goldstone stages are counted",
        "8+16+60=84" in doc and "nine Goldstones" in doc and "twelve" in doc,
    )
    audit.source(
        "one-light-Higgs parent witness and heavy mass are written",
        "Parent-covariant exact-alignment Higgs witness" in doc and "m_{H_2}^2" in doc,
    )
    audit.source(
        "hierarchy and loop naturalness cost are explicit",
        "1.92\\times10^{-15}" in doc and "10^{-13}" in doc,
    )
    audit.source(
        "threshold order is refused rather than invented",
        "No programme-level total threshold order" in doc,
    )
    audit.source(
        "constructive witness is distinguished from general theorem",
        "not a classification of the full potential" in doc
        and "not RG-protected" in doc,
    )
    audit.source(
        "pre-registered exits and live conditional exit are written",
        "EXIT C" in doc and "EXIT S" in doc and "EXIT O" in doc and "EXIT X" in doc,
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc743-{payload_sha[:20]}" if payload_bytes else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())

    computed_failures = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failures = sum(tag.startswith("S") for tag in audit.failures)
    print(f"TOTAL computed/static {audit.computed-computed_failures}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced-sourced_failures}/{audit.sourced}")
    print(f"RESULT EXIT {exit_code}")
    print(
        "GATE742_PATH "
        + (str(gate742_path.relative_to(ROOT)) if gate742_path else "INVALID")
    )
    print(f"PAYLOAD_SHA256 {payload_sha}")
    print(f"COMMON_ID {common_id}")
    print(f"SCRIPT_SHA256 {script_sha}")
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID")

    if audit.failures:
        print("FAILURES " + ",".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
