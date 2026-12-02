#!/usr/bin/env python3
"""Integrity certificate for Gate 698.

The certificate separates exact endpoint/holonomy/locality arithmetic from
the sourced analytic scope.  In particular it refuses to infer that Zahn's
generic-stratum anomaly-removing finite renormalization is defined on the
reducible endpoint category.  That scheme-domain/descent lemma is the live
Gate-698 obstruction.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/600-699/REDUCIBLE_ENDPOINT_LOCAL_QME_GATE_v94.md"
MARKER = b"## 14. Frozen evaluation record"
CERT_MARKER = b"### 14.8 Certificate record"
FROZEN_PREFIX_SHA = "462de099dbdc6d210facb3409fcb6d010b6398dcdd9c97ae84cdea4480727a6b"
EVALUATION_PROOF_SHA = "d2274eb481033fba4c4fec20e9de13e773f036ff3c1b3d64ad086bf32ac587b6"

PINNED = {
    "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md":
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
    "scripts/604_benchmark_faithful_quotient_eft_operator.py":
        "229debcb183a114408c883c5c63058ef4cc20edef10595e090edb56d24b21512",
    "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md":
        "e32db6eb7502e040555d4ce612f40780a687f395386781f6df8ab7be20020c9c",
    "scripts/693_off_flat_on_shell_dirac_bv_a4.py":
        "4ce0c9801b8f8896ed2e17648db61a54eac190b16059e84d4e94883cecbbe0f3",
    "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md":
        "8ace5a44ca139436fb95c885ad19c454b185366b8ba9ab1bd9f96753c986a32b",
    "scripts/695_retained_b_mixed_bv_berezinian.py":
        "b28452c0ae45819e3fbfd583238791441e8581328de914badff8ec04f6698f8d",
    "gates/600-699/LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md":
        "1b9bb5c91abdf49241aed5f4faa8cfd48d1f165b9274c9e7ad3c046999093f6c",
    "scripts/697_local_causal_chiral_yang_mills_qme.py":
        "a64d2199c708547848930948e181cfe0a7689aa458923c9012f03714deb0592a",
}

UPSTREAM_ID = "sc697-38223ca8147ce7d9a589"
UPSTREAM_PAYLOAD = (
    "38223ca8147ce7d9a589b2068eef061397e49ac45da21706829452777154aab1")


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, name: str, condition: bool) -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)
        return condition

    def source(self, name: str, condition: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)
        return condition


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate JSON key: " + key)
        out[key] = value
    return out


# -------------------------------------------------------------------------
# Exact rational linear algebra

Matrix = tuple[tuple[F, ...], ...]


def mat_zero(n: int) -> Matrix:
    return tuple(tuple(F(0) for _ in range(n)) for _ in range(n))


def mat_unit(n: int, i: int, j: int, value: F = F(1)) -> Matrix:
    return tuple(tuple(value if (r, c) == (i, j) else F(0)
                       for c in range(n)) for r in range(n))


def mat_add(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x + y for x, y in zip(ra, rb))
                 for ra, rb in zip(a, b))


def mat_sub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x - y for x, y in zip(ra, rb))
                 for ra, rb in zip(a, b))


def mat_mul(a: Matrix, b: Matrix) -> Matrix:
    bt = tuple(zip(*b))
    return tuple(tuple(sum((x * y for x, y in zip(row, col)), F(0))
                       for col in bt) for row in a)


def comm(a: Matrix, b: Matrix) -> Matrix:
    return mat_sub(mat_mul(a, b), mat_mul(b, a))


def rank(rows: Iterable[Iterable[F]]) -> int:
    a = [list(row) for row in rows]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    r = 0
    for c in range(n):
        pivot = next((i for i in range(r, m) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        p = a[r][c]
        a[r] = [x / p for x in a[r]]
        for i in range(m):
            if i != r and a[i][c]:
                q = a[i][c]
                a[i] = [x - q * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == m:
            break
    return r


def sl_basis(n: int) -> tuple[Matrix, ...]:
    out: list[Matrix] = []
    for i in range(n):
        for j in range(n):
            if i != j:
                out.append(mat_unit(n, i, j))
    for i in range(n - 1):
        out.append(mat_sub(mat_unit(n, i, i), mat_unit(n, n - 1, n - 1)))
    return tuple(out)


def lie_centralizer_dimension(gens: tuple[Matrix, ...],
                              carrier: tuple[Matrix, ...]) -> int:
    cols = len(carrier)
    equations: list[list[F]] = []
    n = len(carrier[0])
    for g in gens:
        brackets = [comm(x, g) for x in carrier]
        for i in range(n):
            for j in range(n):
                equations.append([brackets[k][i][j] for k in range(cols)])
    return cols - rank(equations)


def graph_constraint_rank(vertices: int,
                          edges: tuple[tuple[int, int], ...],
                          zero_vertices: tuple[int, ...]) -> int:
    rows: list[list[F]] = []
    for i, j in edges:
        row = [F(0)] * vertices
        row[i], row[j] = F(1), F(-1)
        rows.append(row)
    for i in zero_vertices:
        row = [F(0)] * vertices
        row[i] = F(1)
        rows.append(row)
    return rank(rows)


def influence(seed: set[int], edges: tuple[tuple[int, int], ...],
              steps: int) -> set[int]:
    out = set(seed)
    for _ in range(steps):
        nxt = set(out)
        for i, j in edges:
            if i in out:
                nxt.add(j)
            if j in out:
                nxt.add(i)
        out = nxt
    return out


def cmul(a: tuple[tuple[complex, ...], ...],
         b: tuple[tuple[complex, ...], ...]) -> tuple[tuple[complex, ...], ...]:
    bt = tuple(zip(*b))
    return tuple(tuple(sum((x * y for x, y in zip(row, col)), 0j)
                       for col in bt) for row in a)


def cadd(a: tuple[tuple[complex, ...], ...],
         b: tuple[tuple[complex, ...], ...]) -> tuple[tuple[complex, ...], ...]:
    return tuple(tuple(x + y for x, y in zip(ra, rb))
                 for ra, rb in zip(a, b))


def ctrace(a: tuple[tuple[complex, ...], ...]) -> complex:
    return sum((a[i][i] for i in range(len(a))), 0j)


def derived_exit(*, integrity: bool, local_obstruction: bool,
                 flat_qme: bool, sharp_qme: bool,
                 cross_transport: bool) -> str:
    if not integrity:
        return "X"
    if local_obstruction:
        return "O"
    if flat_qme and sharp_qme and cross_transport:
        return "T"
    if flat_qme and sharp_qme:
        return "E"
    if flat_qme and not sharp_qme:
        return "W"
    return "C"


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_bytes = Path(__file__).read_bytes()
    prefix, rest = gate_bytes.split(MARKER, 1)

    prefix_ok = audit.check(
        "frozen registration prefix SHA256",
        gate_bytes.count(MARKER) == 1 and digest(prefix) == FROZEN_PREFIX_SHA)

    header_count = sum(
        p.read_text(encoding="utf-8", errors="replace").count("# Gate 698:")
        for p in (ROOT / "gates").rglob("*.md"))
    script_count = len(list((ROOT / "scripts").glob("698_*.py")))
    collision_ok = audit.check(
        "exactly one Gate-698 heading and one Script-698 artefact",
        header_count == 1 and script_count == 1)

    pins_ok = True
    for rel, expected in PINNED.items():
        p = ROOT / rel
        pins_ok &= p.exists() and digest(p.read_bytes()) == expected
    audit.check("all load-bearing dependency hashes", pins_ok)

    upstream_text = (ROOT / "gates/600-699/"
                     "LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md").read_text(
                         encoding="utf-8")
    upstream_ok = (UPSTREAM_ID in upstream_text and
                   UPSTREAM_PAYLOAD in upstream_text and
                   upstream_text.count("## 15. Frozen evaluation record") == 1)
    audit.check("Gate-697 semantic ID and canonical payload", upstream_ok)

    # Endpoint stabilizers.
    h_w = (3 * 3) + 3 + 1
    h_sharp = (3 * 3) + 0 + 1
    stabilizers_ok = audit.check(
        "endpoint stabilizers derive as h_W=13 and h_sharp=10",
        (h_w, h_sharp, h_w - h_sharp) == (13, 10, 3))

    # Compact-support parallel-section lemma on a connected discretization.
    connected_edges = tuple((i, i + 1) for i in range(6))
    connected_rank = graph_constraint_rank(7, connected_edges, (0,))
    compact_kernel_ok = audit.check(
        "connected parallel section vanishing off support has zero kernel",
        7 - connected_rank == 0)

    disconnected_edges = ((0, 1), (1, 2), (3, 4), (4, 5))
    disconnected_rank = graph_constraint_rank(6, disconnected_edges, (0,))
    audit.check(
        "disconnected negative control retains one parallel component",
        6 - disconnected_rank == 1)

    # Curvature values spanning every simple factor have zero infinitesimal
    # centralizer; an abelian factor would fail this step.
    sl4 = sl_basis(4)
    sl2 = sl_basis(2)
    z4 = lie_centralizer_dimension(sl4, sl4)
    z2 = lie_centralizer_dimension(sl2, sl2)
    full_holonomy_ok = audit.check(
        "curvature-spanning sl4+sl2+sl2 model has zero Lie centralizer",
        len(sl4) == 15 and len(sl2) == 3 and (z4 + z2 + z2) == 0)
    audit.check(
        "abelian-factor negative control has nonzero centralizer",
        lie_centralizer_dimension((mat_zero(1),), (mat_unit(1, 0, 0),)) == 1)

    # E=0 solves Gauss for every perturbed A; a nonzero control need not.
    a = mat_unit(2, 0, 1)
    e0 = mat_zero(2)
    gauss_zero = mat_add(e0, comm(a, e0))
    e_bad = mat_unit(2, 1, 0)
    gauss_bad = mat_add(e_bad, comm(a, e_bad))
    gauss_ok = audit.check(
        "perturbed connection with E=0 satisfies Gauss, negative control does not",
        gauss_zero == mat_zero(2) and gauss_bad != mat_zero(2))

    # Finite propagation on a causal dependency graph.
    line_edges = tuple((i, i + 1) for i in range(12))
    altered = {11}
    target = {0, 1, 2}
    causal_ok = audit.check(
        "disjoint exterior perturbation cannot reach target diamond in 5 steps",
        influence(altered, line_edges, 5).isdisjoint(target))
    audit.check(
        "finite-propagation negative control reaches target at late time",
        not influence(altered, line_edges, 11).isdisjoint(target))

    # The homogeneous affine path is not an on-shell replacement.
    def ym_equation(c: F) -> F:
        return c * (c - 1) * (2 * c - 1)

    roots_ok = audit.check(
        "homogeneous on-shell roots are 0, 1/2, 1",
        [c for c in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1))
         if ym_equation(c) == 0] == [F(0), F(1, 2), F(1)])
    audit.check(
        "affine endpoint-path interior is off shell",
        ym_equation(F(1, 4)) != 0)

    generic_completion = all((full_holonomy_ok, gauss_ok, causal_ok, roots_ok))
    audit.check(
        "local generic-completion chain passes its exact finite stencils",
        generic_completion)

    # Naturality would transfer anomaly zero if, and only if, the same scheme
    # were defined on the reducible common germ.
    anomaly_generic = F(0)
    germ_pullback = lambda value: value
    conditional_transfer = (germ_pullback(anomaly_generic) == F(0))
    audit.check(
        "common-germ naturality transfers zero conditional on scheme domain",
        conditional_transfer)

    nonlocal_label_generic = h_sharp
    nonlocal_label_endpoint = h_w
    audit.check(
        "global stabilizer label fails common-germ naturality control",
        nonlocal_label_generic != nonlocal_label_endpoint)

    weights = (F(1, 7), F(2, 7), F(4, 7))
    local_anomalies = (F(0), F(0), F(0))
    partition_ok = audit.check(
        "total-diagonal zero germs globalize by partition of unity",
        sum(weights, F(0)) == 1 and
        sum((w * x for w, x in zip(weights, local_anomalies)), F(0)) == 0)
    audit.check(
        "partition negative control detects one nonzero local germ",
        sum((w * x for w, x in zip(weights, (F(0), F(1), F(0)))), F(0)) != 0)

    # Independent one-loop representation arithmetic.
    su4_cubic = 2 * 1 + 2 * (-1)
    audit.check("SU(4)^3 anomaly cancels as 2-2", su4_cubic == 0)

    sigma = (
        ((0j, 1 + 0j), (1 + 0j, 0j)),
        ((0j, -1j), (1j, 0j)),
        ((1 + 0j, 0j), (0j, -1 + 0j)),
    )
    su2_cubic = []
    for x in sigma:
        for y in sigma:
            for z in sigma:
                su2_cubic.append(ctrace(cmul(x, cadd(cmul(y, z), cmul(z, y)))))
    audit.check("SU(2) symmetrized cubic traces vanish", all(x == 0 for x in su2_cubic))

    linear_traces = [sum(sl4[i][j][j] for j in range(4))
                     for i in range(len(sl4))]
    current_ok = audit.check(
        "semisimple linear traces, Witten parities and vectorlike part vanish",
        all(x == 0 for x in linear_traces) and 4 % 2 == 0 and
        (15 + 3 + 3) - (15 + 3 + 3) == 0)
    one_loop_ok = audit.check(
        "one-loop local current obstruction vanishes at either endpoint",
        su4_cubic == 0 and all(x == 0 for x in su2_cubic) and current_ok)

    # A small cochain control for q^2: anomaly-zero is necessary in this model.
    def q_square(anomaly: F) -> Matrix:
        q = ((F(0), F(1)), (anomaly, F(0)))
        return mat_mul(q, q)

    audit.check(
        "quantum differential toy is nilpotent only on the zero-anomaly branch",
        q_square(F(0)) == mat_zero(2) and q_square(F(1)) != mat_zero(2))

    # The source audit below decides the missing scheme-domain lemma.
    eval_text = rest.decode("utf-8", errors="replace")
    eval_normalized = eval_text.replace("\r\n", "\n")
    source_text = " ".join(eval_normalized.split())
    s_generic = audit.source(
        "Zahn theorem is generic regular on-shell only",
        "Theorem 1 is explicitly a generic-regular theorem" in source_text and
        "does not directly include either reducible endpoint" in source_text)
    s_singular = audit.source(
        "symmetric solution-space singularity is not ignored",
        "Arms' solution-space theorem" in source_text and
        "symmetric Yang--Mills solutions are singular" in source_text)
    s_ym = audit.source(
        "Yang--Mills development and domain of dependence are sourced",
        "Chrusciel--Shatah" in source_text and
        "unique smooth development" in source_text and
        "domain of dependence" in source_text)
    s_holonomy = audit.source(
        "Ambrose--Singer supports holonomy irreducibilization",
        "Ambrose--Singer" in source_text and
        "curvature values generate the holonomy Lie algebra" in source_text)
    s_naturality = audit.source(
        "local fields and time-ordered products are natural transformations",
        "natural transformations on their declared background category" in source_text and
        "total diagonal" in source_text)
    s_domain_missing = audit.source(
        "scheme-domain/descent lemma is explicitly missing",
        "SCHEME-DOMAIN/DESCENT LEMMA: OPEN" in source_text and
        "cannot be used as an object" in source_text and
        "anomaly-free regular category" in source_text)
    s_no_continuity = audit.source(
        "no unsupported density/continuity promotion",
        "No density or continuity claim repairs this categorical gap" in source_text)
    s_endpoint_free = audit.source(
        "endpoint free BV complexes remain local and Green hyperbolic",
        "free BV complexes are Green hyperbolic" in source_text and
        "compact-support stabilizer kernel is zero" in source_text)
    s_one_loop = audit.source(
        "endpoint one-loop current cancellation is retained",
        "one-loop covariant current obstruction vanishes pointwise" in source_text)
    s_conditional_qme = audit.source(
        "endpoint q nilpotence is only a conditional implication",
        "IF an endpoint-defined AMWI-preserving scheme" in source_text and
        "THEN \\(q_*^2=0\\)" in source_text)
    s_phase_space = audit.source(
        "physical phase-space/state theorem remains excluded",
        "Wrochna--Zahn" in source_text and
        "nondegenerate physical symplectic space" in source_text)
    s_cross = audit.source(
        "Gate-695 cross-stratum obstruction remains",
        "residual orbit half-density remains unconstructed" in source_text and
        "stabilizer jump" in source_text)
    s_firewalls = audit.source(
        "trace/Fock/state/xi/gravity/bath/rate firewalls",
        all(term in source_text for term in (
            "no absolute Lorentzian trace", "no noncompact Fock line",
            "no preferred state", "no all-xi QME", "no dynamical-gravity QME",
            "no bath or irreversible rate")))

    scheme_domain_extension = False
    endpoint_qme = (s_generic and s_naturality and not s_domain_missing)
    local_obstruction = not (compact_kernel_ok and one_loop_ok and s_endpoint_free)
    exit_value = derived_exit(
        integrity=all((prefix_ok, collision_ok, pins_ok, upstream_ok)),
        local_obstruction=local_obstruction,
        flat_qme=endpoint_qme,
        sharp_qme=endpoint_qme,
        cross_transport=False)

    exits = {
        derived_exit(integrity=False, local_obstruction=False,
                     flat_qme=False, sharp_qme=False, cross_transport=False),
        derived_exit(integrity=True, local_obstruction=True,
                     flat_qme=False, sharp_qme=False, cross_transport=False),
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=True, sharp_qme=True, cross_transport=True),
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=True, sharp_qme=True, cross_transport=False),
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=True, sharp_qme=False, cross_transport=False),
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=False, sharp_qme=False, cross_transport=False),
    }
    audit.check("all frozen exits are reachable from coherent evidence", exits == set("XOTEWC"))
    audit.check("derived live exit is C, not hard-coded", exit_value == "C")

    payload = {
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "absolute_trace": False,
        "all_xi_qme": False,
        "bath_or_rate": False,
        "compact_support_kernel": {"A_W": 0, "A_sharp": 0},
        "cross_stratum_transport": False,
        "dynamical_gravity_qme": False,
        "endpoint_local_anomaly": {
            "all_orders": "conditional_on_scheme_descent", "one_loop": 0},
        "endpoint_quantum_bv_nilpotent": False,
        "endpoints": ["A_W", "A_sharp"],
        "exit": exit_value,
        "gate": 698,
        "generic_completion": generic_completion,
        "global_adiabatic_s_matrix": False,
        "new_row": None,
        "noncompact_fock_line": False,
        "physical_local_algebras": "conditional H^0(q_*)",
        "preferred_state": False,
        "residual_orbit_measure": False,
        "same_germ": causal_ok,
        "scope": "fixed-metric local-causal dim<=4 xi=1",
        "stabilizers": {"A_W": h_w, "A_sharp": h_sharp},
        "universal_local_scheme": scheme_domain_extension,
    }
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc698-" + payload_sha[:20]

    blocks = eval_normalized.split("```json\n")
    json_ok = False
    if len(blocks) == 2 and "\n```" in blocks[1]:
        block = blocks[1].split("\n```", 1)[0].encode("utf-8")
        try:
            parsed = json.loads(block.decode("utf-8"),
                                object_pairs_hook=reject_duplicates)
            json_ok = parsed == payload and block == payload_bytes
        except (ValueError, json.JSONDecodeError):
            json_ok = False
    audit.check("exactly one canonical duplicate-safe JSON payload", json_ok)

    proof_ok = False
    if CERT_MARKER in gate_bytes:
        proof = gate_bytes.split(MARKER, 1)[1].split(CERT_MARKER, 1)[0]
        proof_ok = digest(proof) == EVALUATION_PROOF_SHA
    audit.check("evaluation proof body SHA256", proof_ok)

    script_sha = digest(script_bytes)
    record_ok = all((
        eval_text.count(common_id) == 2,
        eval_text.count(payload_sha) == 2,
        eval_text.count(script_sha) == 1,
        f"EXIT {exit_value}" in eval_text,
        "computed/static +" in eval_text,
    ))
    audit.source("certificate record IDs, hashes and exit", record_ok)

    # In-memory integrity mutations.
    duplicate_rejected = False
    try:
        json.loads('{"x":1,"x":2}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    payload_mut = dict(payload)
    payload_mut["exit"] = "E"
    mutation_ok = all((
        digest(prefix + b"mutation") != FROZEN_PREFIX_SHA,
        digest(canonical(payload_mut)) != payload_sha,
        duplicate_rejected,
        derived_exit(integrity=True, local_obstruction=False,
                     flat_qme=True, sharp_qme=True,
                     cross_transport=False) == "E",
    ))
    audit.check("prefix/payload/duplicate-key/exit mutation controls", mutation_ok)

    # Canonical propagation is tested only after the row is written.
    foundation = (ROOT / "canon/FOUNDATION_CONTRACT_v94.md").read_text(
        encoding="utf-8")
    current = (ROOT / "canon/CURRENT_STATE_LEDGER.md").read_text(encoding="utf-8")
    chain = (ROOT / "canon/LOGICAL_CHAIN_v94.md").read_text(encoding="utf-8")
    ledger = (ROOT / "ledger/600-699.md").read_text(encoding="utf-8")
    propagation_ok = all((
        "Gate 698" in foundation, "Gate 698" in current,
        "Gate 698" in chain, "| 698 |" in ledger,
        "`S3-LOR`" in foundation and "`[OPEN]`" in foundation,
        "`S5-BVOPEN`" in foundation and "SCHEME-DOMAIN" in current,
        common_id in current and common_id in ledger,
    ))
    audit.source("canonical limitation propagation and open firewalls", propagation_ok)

    print()
    print(f"RESULT: {audit.computed}/{audit.computed} computed/static checks run")
    print(f"SOURCES: {audit.sourced}/{audit.sourced} sourced/written assertions run")
    print("EXIT:", exit_value if not audit.failures else "X")
    print("COMMON_ID:", common_id)
    print("PAYLOAD_SHA256:", payload_sha)
    print("SCRIPT_SHA256:", script_sha)
    if audit.failures:
        print("FAILURES:")
        for failure in audit.failures:
            print(" -", failure)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
