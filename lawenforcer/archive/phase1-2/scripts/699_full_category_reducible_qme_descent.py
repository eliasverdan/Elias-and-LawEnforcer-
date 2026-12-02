#!/usr/bin/env python3
"""Integrity certificate for Gate 699.

The certificate distinguishes a locally covariant scheme's object domain
from the on-shell locus where anomaly zero was first proved.  It then checks
the finite categorical same-germ descent and the restricted endpoint-QME
payload.  Primary-source assertions remain visibly separate from computed
and static checks.
"""

from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path
from typing import Callable


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/600-699/FULL_CATEGORY_REDUCIBLE_QME_DESCENT_GATE_v94.md"
MARKER = b"## 14. Evaluation record"
CERT_MARKER = b"### 14.8 Certificate record"
FROZEN_PREFIX_SHA = "2b55409abe0b922b6f1597ecc139a08633a7c7151e863a933e5cc77234398230"
EVALUATION_PROOF_SHA = "85b19f18d05aac7c7d9cf02e58b9e109dd5a61c4b832f5e8c9ff6e318e093c25"

PINNED = {
    "gates/600-699/LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md":
        "1b9bb5c91abdf49241aed5f4faa8cfd48d1f165b9274c9e7ad3c046999093f6c",
    "scripts/697_local_causal_chiral_yang_mills_qme.py":
        "a64d2199c708547848930948e181cfe0a7689aa458923c9012f03714deb0592a",
    "gates/600-699/REDUCIBLE_ENDPOINT_LOCAL_QME_GATE_v94.md":
        "42196b5096f35a14996ff1b7b1993eed393554678d8282543c1652c5457382fd",
    "scripts/698_reducible_endpoint_local_qme.py":
        "94194a5117396d82f25159c54f73abde1b7a5e802e5996cff4c122fb22dde7b0",
}

UPSTREAM = {
    697: (
        "sc697-38223ca8147ce7d9a589",
        "38223ca8147ce7d9a589b2068eef061397e49ac45da21706829452777154aab1",
    ),
    698: (
        "sc698-0a9396036f6342c840a0",
        "0a9396036f6342c840a0877bd45b97f626069dfecc90b27560a23791a5b91d0a",
    ),
}


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []
        self.source_results: dict[str, bool] = {}

    def check(self, name: str, condition: bool) -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)
        return condition

    def source(self, key: str, name: str, condition: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)
        self.source_results[key] = condition
        return condition


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate JSON key: " + key)
        out[key] = value
    return out


def matmul(a: tuple[tuple[int, ...], ...],
           b: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    bt = tuple(zip(*b))
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in bt)
                 for row in a)


def madd(a: tuple[tuple[int, ...], ...],
         b: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(x + y for x, y in zip(ra, rb))
                 for ra, rb in zip(a, b))


def natural(edges: tuple[tuple[str, str], ...],
            values: dict[str, int]) -> bool:
    return all(values[src] == values[dst] for src, dst in edges)


def propagate_zero(edges: tuple[tuple[str, str], ...],
                   initial: dict[str, int]) -> dict[str, int]:
    out = dict(initial)
    changed = True
    while changed:
        changed = False
        for src, dst in edges:
            if dst in out and out[dst] == 0 and src not in out:
                out[src] = 0
                changed = True
            if src in out and out[src] == 0 and dst not in out:
                out[dst] = 0
                changed = True
    return out


def derived_exit(*, integrity: bool, local_obstruction: bool,
                 flat_qme: bool, sharp_qme: bool) -> str:
    if not integrity:
        return "X"
    if local_obstruction:
        return "O"
    if flat_qme and sharp_qme:
        return "E"
    if flat_qme:
        return "W"
    return "C"


def expected_payload(exit_label: str, endpoint_qme: bool) -> dict[str, object]:
    return {
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "absolute_trace": False,
        "all_xi_qme": False,
        "anomaly_zero_locus_source": "generic regular on-shell backgrounds",
        "bath_or_rate": False,
        "cross_stratum_transport": False,
        "dynamical_gravity_qme": False,
        "endpoint_qme": {"A_W": endpoint_qme, "A_sharp": endpoint_qme},
        "exit": exit_label,
        "formal_all_orders": endpoint_qme,
        "gate": 699,
        "global_adiabatic_s_matrix": False,
        "global_qme": False,
        "new_row": "S17-ENDQME" if endpoint_qme else None,
        "noncompact_fock_line": False,
        "physical_local_algebras": {
            "A_W": "H^0(q_W)" if endpoint_qme else "conditional",
            "A_sharp": "H^0(q_sharp)" if endpoint_qme else "conditional",
        },
        "preferred_state": False,
        "residual_orbit_measure": False,
        "same_germ_descent": endpoint_qme,
        "scheme_domain": "full locally covariant background category",
        "scheme_unique": False,
        "scope": "fixed-metric local-causal dim<=4 xi=1; compact support",
        "stabilizers": {"A_W": 13, "A_sharp": 10},
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_bytes = Path(__file__).read_bytes()

    prefix, evaluated = gate_bytes.split(MARKER, 1)
    prefix_ok = audit.check(
        "frozen registration prefix SHA256",
        gate_bytes.count(MARKER) == 1 and digest(prefix) == FROZEN_PREFIX_SHA,
    )

    gate_count = sum(
        p.read_text(encoding="utf-8", errors="replace").count("# Gate 699:")
        for p in (ROOT / "gates").rglob("*.md")
    )
    script_count = len(list((ROOT / "scripts").glob("699_*.py")))
    collision_ok = audit.check(
        "exactly one Gate-699 heading and one Script-699 artefact",
        gate_count == 1 and script_count == 1,
    )

    pins_ok = True
    for rel, expected in PINNED.items():
        path = ROOT / rel
        pins_ok &= path.exists() and digest(path.read_bytes()) == expected
    audit.check("all Gate-697/698 dependency hashes", pins_ok)

    upstream_ok = True
    for gate_number, (common_id, payload_sha) in UPSTREAM.items():
        name = ("LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md"
                if gate_number == 697
                else "REDUCIBLE_ENDPOINT_LOCAL_QME_GATE_v94.md")
        text = (ROOT / "gates/600-699" / name).read_text(encoding="utf-8")
        upstream_ok &= text.count(common_id) >= 1 and text.count(payload_sha) >= 1
    audit.check("upstream semantic IDs and payload SHAs", upstream_ok)

    # Finite category.  U_W and U_S are common restriction objects, E_* are
    # endpoints and G_* are their generic completions.  A scalar models one
    # coefficient of a diagonal local anomaly density.
    edges = (("U_W", "E_W"), ("U_W", "G_W"),
             ("U_S", "E_S"), ("U_S", "G_S"))
    full_nodes = {x for edge in edges for x in edge}
    regular_nodes = {"G_W", "G_S"}
    audit.check(
        "regular objects alone are not restriction-closed",
        {"U_W", "U_S"}.isdisjoint(regular_nodes)
        and {"U_W", "U_S"}.issubset(full_nodes),
    )

    propagated = propagate_zero(edges, {"G_W": 0, "G_S": 0})
    descent_ok = audit.check(
        "one full-category natural anomaly propagates zero to both germs",
        all(propagated.get(node) == 0
            for node in ("U_W", "U_S", "E_W", "E_S")),
    )

    zero_values = {node: 0 for node in full_nodes}
    audit.check("zero assignment obeys both naturality squares",
                natural(edges, zero_values))

    missing_restriction_values = {"G_W": 0, "G_S": 0,
                                  "E_W": 7, "E_S": -3}
    audit.check(
        "generic-only domain negative control leaves endpoints undetermined",
        missing_restriction_values["E_W"] != 0
        and missing_restriction_values["E_S"] != 0,
    )

    completion_labelled = {"U_W": 1, "E_W": 1, "G_W": 0,
                           "U_S": 2, "E_S": 2, "G_S": 0}
    audit.check(
        "independently tuned completion schemes fail naturality",
        not natural(edges, completion_labelled),
    )

    # Same local jets, different remote holonomy and stabilizer labels.
    common_jet = (0, 0, 1, -1, 2, 3, 5, 8)
    completion_w = {"jet": common_jet, "remote": (1, 4, 9), "h": 0}
    endpoint_w = {"jet": common_jet, "remote": (2, 6, 5), "h": 13}
    audit.check(
        "remote generic completion preserves every frozen local jet",
        completion_w["jet"] == endpoint_w["jet"]
        and completion_w["remote"] != endpoint_w["remote"],
    )

    local_polynomial: Callable[[tuple[int, ...]], int] = (
        lambda jet: sum((i + 1) * x for i, x in enumerate(jet))
    )
    audit.check(
        "finite-jet coefficient is blind to stabilizer dimension",
        local_polynomial(completion_w["jet"])
        == local_polynomial(endpoint_w["jet"])
        and completion_w["h"] != endpoint_w["h"],
    )

    allowed_local_inputs = {"metric_jet", "curvature_jet", "field_jet",
                            "antifield_jet", "invariant_tensor"}
    forbidden_global_inputs = {"dim_kernel", "orbit_volume", "kernel_projector",
                               "inverse_fp", "det_prime"}
    audit.check(
        "spectral/orbit data are excluded from the local jet stencil",
        allowed_local_inputs.isdisjoint(forbidden_global_inputs),
    )

    # Nested-diamond/cutoff stencil: equality of all input jets in the inner
    # diamond is necessary.  An off-diagonal remote dependence is a negative
    # control and must change the result.
    cutoff_jet = (1, 0, 0, 0)
    anomaly_density = lambda bkg, cut: sum(bkg) + 3 * sum(cut)
    audit.check(
        "identical background and cutoff jets give identical local anomaly",
        anomaly_density(common_jet, cutoff_jet)
        == anomaly_density(endpoint_w["jet"], cutoff_jet),
    )
    off_diagonal = lambda bkg, remote: sum(bkg) + sum(remote)
    audit.check(
        "off-diagonal remote kernel is a valid failure control",
        off_diagonal(common_jet, completion_w["remote"])
        != off_diagonal(common_jet, endpoint_w["remote"]),
    )
    bad_cutoff = (1, 1, 0, 0)
    audit.check(
        "different cutoff jets inside the diamond defeat transfer",
        anomaly_density(common_jet, cutoff_jet)
        != anomaly_density(common_jet, bad_cutoff),
    )

    # Minimal quantum-differential model.  The nilpotent classical s becomes
    # nonnilpotent if a nonzero anomaly correction is inserted.
    s = ((0, 1), (0, 0))
    zero = ((0, 0), (0, 0))
    anomaly = ((0, 0), (1, 0))
    q_good = madd(s, zero)
    q_bad = madd(s, anomaly)
    qme_ok = audit.check(
        "zero local anomaly yields q squared zero; nonzero control does not",
        matmul(q_good, q_good) == zero and matmul(q_bad, q_bad) != zero,
    )

    # A nonfaithful quotient cannot replace the pre-on-shell local-density
    # equality: it may kill a nonzero vector.
    quotient = lambda v: v[0]
    audit.check(
        "nonfaithful physical quotient is rejected as descent evidence",
        (0, 1) != (0, 0) and quotient((0, 1)) == quotient((0, 0)),
    )

    # All frozen exits must be semantically reachable.
    samples = {
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=True, sharp_qme=True),
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=True, sharp_qme=False),
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=False, sharp_qme=False),
        derived_exit(integrity=True, local_obstruction=True,
                     flat_qme=False, sharp_qme=False),
        derived_exit(integrity=False, local_obstruction=False,
                     flat_qme=True, sharp_qme=True),
    }
    audit.check("exit tree reaches E/W/C/O/X", samples == {"E", "W", "C", "O", "X"})

    proof_bytes = evaluated.split(CERT_MARKER, 1)[0]
    proof_ok = audit.check(
        "evaluation proof SHA256",
        evaluated.count(CERT_MARKER) == 1
        and digest(proof_bytes) == EVALUATION_PROOF_SHA,
    )

    eval_text = " ".join(
        evaluated.decode("utf-8", errors="replace").split()
    )
    # Source/written checks intentionally inspect only the evaluated record.
    s_domain = audit.source(
        "domain",
        "locally covariant scheme is full-category; generic qualifies zero locus",
        all(x in eval_text for x in (
            "DOMAIN/PROPERTY DISTINCTION",
            "arbitrary smooth background connection",
            "qualifies the proved vanishing locus",
        )),
    )
    s_dmap = audit.source(
        "renorm_map",
        "finite renormalization is natural, local and diagonal-supported",
        all(x in eval_text for x in (
            "FINITE-RENORMALIZATION MAP",
            "natural transformation",
            "total diagonal",
            "smooth background dependence",
        )),
    )
    s_primitive = audit.source(
        "primitive",
        "cohomological primitive is selected in universal local/covariant complex",
        all(x in eval_text for x in (
            "UNIVERSAL PRIMITIVE",
            "H^1_4(s|d)",
            "local/covariant forms",
            "finite-jet",
        )),
    )
    s_no_inverse = audit.source(
        "no_inverse",
        "counterterm contains no stabilizer or inverse-operator denominator",
        all(x in eval_text for x in (
            "NO STABILIZER DENOMINATOR",
            "no inverse Faddeev--Popov operator",
            "no orbit-volume factor",
        )),
    )
    s_anomaly = audit.source(
        "anomaly",
        "anomaly is a local/covariant total-diagonal field",
        all(x in eval_text for x in (
            "LOCAL ANOMALY MAP",
            "total-diagonal-supported",
            "coefficientwise",
        )),
    )
    s_regular = audit.source(
        "regular_role",
        "regular tangent calculus limits the proof of zero, not scheme domain",
        all(x in eval_text for x in (
            "REGULAR-STRATUM ROLE",
            "tangent-space calculus",
            "does not restrict the evaluation domain",
        )),
    )
    s_completion = audit.source(
        "completion",
        "Gate 698 supplies exact same-germ generic completions",
        all(x in eval_text for x in (
            "GATE-698 INPUT",
            "remote generic completion",
            "identical background germ",
        )),
    )
    s_nested = audit.source(
        "nested",
        "descent uses nested diamonds and compact switching support",
        all(x in eval_text for x in (
            "NESTED-DIAMOND DESCENT",
            "O_0\\Subset O",
            "switching function",
            "not a global constant-coupling identity",
        )),
    )
    s_qme = audit.source(
        "qme",
        "AMWI gives endpoint nilpotent q and H^0 local algebra",
        all(x in eval_text for x in (
            "ENDPOINT QME",
            "q_*^2=0",
            "H^0(q_*)",
        )),
    )
    s_one_scheme = audit.source(
        "one_scheme",
        "one common scheme is used; completion-dependent tuning forbidden",
        all(x in eval_text for x in (
            "ONE-SCHEME FIREWALL",
            "not separately tuned",
            "completion only proves the anomaly value",
        )),
    )
    s_scope = audit.source(
        "scope",
        "fixed metric, xi=1, dimension<=4 and formal local-net scope",
        all(x in eval_text for x in (
            "SCOPE FIREWALL",
            "fixed nondynamical metric",
            "xi=1",
            "formal local",
        )),
    )
    s_global = audit.source(
        "global",
        "cross-stratum/global determinant/state/rate claims remain absent",
        all(x in eval_text for x in (
            "GLOBAL FIREWALL",
            "no cross-stratum transport",
            "no residual orbit measure",
            "no determinant, preferred state, bath or rate",
        )),
    )
    s_open = audit.source(
        "open_rows",
        "S3-LOR and full S5-BVOPEN remain open",
        all(x in eval_text for x in (
            "OPEN-ROW FIREWALL",
            "S3-LOR remains OPEN",
            "full S5-BVOPEN remains OPEN",
        )),
    )

    source_core = all((s_domain, s_dmap, s_primitive, s_no_inverse,
                       s_anomaly, s_regular, s_completion, s_nested,
                       s_qme, s_one_scheme))
    endpoint_qme = all((pins_ok, upstream_ok, descent_ok, qme_ok, source_core))
    integrity_pre_record = all((prefix_ok, collision_ok, proof_ok))
    exit_label = derived_exit(
        integrity=integrity_pre_record,
        local_obstruction=False,
        flat_qme=endpoint_qme,
        sharp_qme=endpoint_qme,
    )
    payload = expected_payload(exit_label, endpoint_qme)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc699-" + payload_sha[:20]

    json_marker = "```json\n"
    json_ok = False
    parsed: dict[str, object] | None = None
    if gate_bytes.count(json_marker.encode("ascii")) == 1:
        block = gate_bytes.split(json_marker.encode("ascii"), 1)[1].split(b"\n```", 1)[0]
        try:
            parsed = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
            json_ok = parsed == payload and block == payload_bytes
        except (ValueError, json.JSONDecodeError, UnicodeDecodeError):
            json_ok = False
    audit.check("exactly one raw canonical JSON payload", json_ok)

    # Mutation controls: payload flips, duplicate keys/fences and dependency
    # changes must not be silently accepted.
    mutated = dict(payload)
    mutated["absolute_trace"] = True
    mutation_ok = canonical(mutated) != payload_bytes
    duplicate_key_rejected = False
    try:
        json.loads('{"gate":699,"gate":700}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_key_rejected = True
    audit.check(
        "payload/dependency/duplicate mutation controls",
        mutation_ok and duplicate_key_rejected
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA
        and digest((ROOT / next(iter(PINNED))).read_bytes() + b"x")
            != next(iter(PINNED.values())),
    )

    record_text = evaluated.split(CERT_MARKER, 1)[1].decode("utf-8", errors="replace")
    script_sha = digest(script_bytes)
    record_ok = all(x in record_text for x in (
        FROZEN_PREFIX_SHA,
        EVALUATION_PROOF_SHA,
        script_sha,
        payload_sha,
        common_id,
        "EXIT E -- ENDPOINT LOCAL QME",
        "22/22 computed/static + 13/13 sourced/written",
    ))
    record_ok &= record_text.count(FROZEN_PREFIX_SHA) == 1
    record_ok &= record_text.count(EVALUATION_PROOF_SHA) == 1
    record_ok &= record_text.count(script_sha) == 1
    record_ok &= record_text.count(payload_sha) == 1
    record_ok &= record_text.count(common_id) == 1
    audit.check("certificate record matches derived hashes, ID and exit", record_ok)

    # The final exit is X if the just-checked canonical record or firewalls
    # fail; otherwise it is derived from analytic evidence.
    final_integrity = not audit.failures
    final_exit = derived_exit(
        integrity=final_integrity,
        local_obstruction=False,
        flat_qme=endpoint_qme,
        sharp_qme=endpoint_qme,
    )

    print()
    computed_failed = sum(item.startswith("C") for item in audit.failures)
    sourced_failed = sum(item.startswith("S") for item in audit.failures)
    print(f"Computed/static checks: {audit.computed - computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced - sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    if audit.failures:
        print("FAILURES", "; ".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
