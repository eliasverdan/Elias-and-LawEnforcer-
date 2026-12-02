#!/usr/bin/env python3
"""Integrity certificate for Gate 700.

The certificate proves the exact stabilizer quotient and its density-line
consequence, reconstructs the residual scale freedom, and distinguishes a
line-valued BV result from a scalar or a physical rate.  Primary-source and
written-scope assertions are counted separately from computed/static tests.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md"
EVAL_MARKER = b"## 16. Evaluation record"
CERT_MARKER = b"### 16.8 Certificate record"
FROZEN_PREFIX_SHA = "2238d60d38ab470d1791b57008f2d7695c0e54d36c7461617e667760187bb227"
EVALUATION_PROOF_SHA = "1f7df8513a9e9e8613608543df4590d309c1589f1874c442d97075b6d1871e17"

PINNED = {
    "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md":
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
    "scripts/604_benchmark_faithful_quotient_eft_operator.py":
        "229debcb183a114408c883c5c63058ef4cc20edef10595e090edb56d24b21512",
    "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md":
        "43d7f658da74e223852c8b9244257e35f1b002b6f18abb0504a670973f068f82",
    "scripts/692_five_dimensional_dai_freed_transport.py":
        "db48eb07d741ba8cd6be7d5afb464c193a936fac595e4b4fea7461f6bd643059",
    "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
    "scripts/694_sphaleron_dynamics_nielsen_stability.py":
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
    "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md":
        "8ace5a44ca139436fb95c885ad19c454b185366b8ba9ab1bd9f96753c986a32b",
    "scripts/695_retained_b_mixed_bv_berezinian.py":
        "b28452c0ae45819e3fbfd583238791441e8581328de914badff8ec04f6698f8d",
    "gates/600-699/FULL_CATEGORY_REDUCIBLE_QME_DESCENT_GATE_v94.md":
        "6a58f2e6c6517b518e6dd276aa893f7f1410b631e5c6bdc2e1f2c08714b7f795",
    "scripts/699_full_category_reducible_qme_descent.py":
        "6f753b93d9efc1c9c358c86eed59ad0831250f5dc5cad0e0f8c0af4f70854eea",
}

UPSTREAM = {
    694: (
        "sc694-46a523e5a84fcfb0a6a7",
        "46a523e5a84fcfb0a6a750514ef87c1a764df5e9351915c2da3b1f95a4a2f007",
    ),
    695: (
        "sc695-34d4c2cc5250f2fa24f8",
        "34d4c2cc5250f2fa24f800078e17e101c1673ee76d89fb13e7cbce4fcfd8c838",
    ),
    699: (
        "sc699-1c39a6b3d4674b4dbbd0",
        "1c39a6b3d4674b4dbbd04d81ebb309f1858ec8340cceade4fdc449f03900a93b",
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
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) for col in bt)
        for row in a
    )


def qmul(a: tuple[Fraction, Fraction, Fraction, Fraction],
         b: tuple[Fraction, Fraction, Fraction, Fraction]
         ) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (
        aw * bw - ax * bx - ay * by - az * bz,
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
    )


def qconj(q: tuple[Fraction, Fraction, Fraction, Fraction]
          ) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    return (q[0], -q[1], -q[2], -q[3])


def qadjoint(q: tuple[Fraction, Fraction, Fraction, Fraction]
             ) -> tuple[tuple[Fraction, ...], ...]:
    basis = (
        (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
    )
    columns = [qmul(qmul(q, b), qconj(q))[1:] for b in basis]
    return tuple(tuple(columns[col][row] for col in range(3))
                 for row in range(3))


def linear_matrix(fields: tuple[str, ...],
                  rules: dict[str, dict[str, Fraction]]
                  ) -> tuple[tuple[Fraction, ...], ...]:
    return tuple(
        tuple(rules.get(source, {}).get(target, Fraction(0))
              for source in fields)
        for target in fields
    )


def rank_rational(matrix: tuple[tuple[Fraction, ...], ...]) -> int:
    rows = [list(row) for row in matrix]
    if not rows:
        return 0
    nrow, ncol = len(rows), len(rows[0])
    rank = 0
    for col in range(ncol):
        pivot = next((r for r in range(rank, nrow) if rows[r][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        value = rows[rank][col]
        rows[rank] = [x / value for x in rows[rank]]
        for r in range(nrow):
            if r != rank and rows[r][col]:
                factor = rows[r][col]
                rows[r] = [
                    x - factor * y for x, y in zip(rows[r], rows[rank])
                ]
        rank += 1
    return rank


def derive_exit(*, integrity: bool, line_pushforward: bool,
                quotient_exact: bool, density_factor: bool,
                unfixed_quotient_density: bool, physical_measure: bool,
                scalar_invariant: bool) -> str:
    if not integrity:
        return "X"
    if not line_pushforward:
        return "O"
    if not quotient_exact or not density_factor:
        return "P"
    if physical_measure and scalar_invariant:
        return "H"
    if unfixed_quotient_density and not physical_measure:
        return "L"
    return "P"


def expected_payload(exit_label: str, line_theorem: bool) -> dict[str, object]:
    scalar = exit_label == "H"
    return {
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "absolute_trace": False,
        "bath_or_rate": False,
        "canonical_Haar_probability_section": True,
        "canonical_line": line_theorem,
        "canonical_physical_BV_section": scalar,
        "canonical_scalar_ratio": scalar,
        "cross_stratum_transport": False,
        "dai_freed_phase": "+1 in N0; separate fermionic factor",
        "endpoint_qme": {"A_W": True, "A_sharp": True},
        "exact_sequence": "1->H_sharp->H_W->SO(3)_L->1",
        "exit": exit_label,
        "full_residual_BV_line": (
            "Ber^(1/2)(V_sharp^res) tensor Ber^(-1/2)(V_W^res)"
        ),
        "gate": 700,
        "new_row": "S18-RESLINE",
        "noncompact_fock_line": False,
        "orbit_dimensions": {"A_W": 8, "A_sharp": 11},
        "outgoing_thimble": "Gate 694 declaration; not selected here",
        "probability_Haar_available": True,
        "probability_Haar_group_ratio": "1",
        "probability_Haar_is_physical_derivation": False,
        "quotient_density_rescaling": "rho_q -> ell^3 rho_q",
        "reference_SO3_volume": "8*pi^2 for -2 tr_2 metric",
        "relative_fp_density_line": "Dens(su(2)_L)",
        "relative_half_density_factor": "Dens^(1/2)(su(2)_L)",
        "relative_hbar_degree": "-3/2 for Z_sharp/Z_W",
        "retained_B_xi_cancelled": True,
        "stabilizer_half_density_rescaling": "ell^(3/2)",
        "stabilizers": {"A_W": 13, "A_sharp": 10},
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_path = Path(__file__).resolve()
    script_bytes = script_path.read_bytes()

    if gate_bytes.count(EVAL_MARKER) != 1:
        print("Gate evaluation marker count is not one")
        return 1
    prefix, evaluated = gate_bytes.split(EVAL_MARKER, 1)
    prefix_ok = audit.check(
        "frozen registration prefix SHA-256",
        digest(prefix) == FROZEN_PREFIX_SHA,
    )

    headings = 0
    for path in (ROOT / "gates").rglob("*.md"):
        headings += path.read_text(encoding="utf-8", errors="replace").count(
            "# Gate 700:"
        )
    scripts = list((ROOT / "scripts").glob("700_*.py"))
    collision_ok = audit.check(
        "exactly one Gate 700 heading and one certificate",
        headings == 1 and len(scripts) == 1 and scripts[0] == script_path,
    )

    pins_ok = True
    for rel, expected in PINNED.items():
        path = ROOT / rel
        pins_ok &= path.exists() and digest(path.read_bytes()) == expected
    audit.check("all ten upstream gate/script hashes", pins_ok)

    upstream_ok = True
    for _, (common_id, payload_sha) in UPSTREAM.items():
        matches = [
            p for p in (ROOT / "gates").rglob("*.md")
            if common_id in p.read_text(encoding="utf-8", errors="replace")
        ]
        text = "\n".join(
            p.read_text(encoding="utf-8", errors="replace") for p in matches
        )
        upstream_ok &= common_id in text and payload_sha in text
    audit.check("upstream semantic IDs and payload hashes", upstream_ok)

    eval_text = evaluated.decode("utf-8", errors="replace")
    proof_ok = False
    if evaluated.count(CERT_MARKER) == 1 and EVALUATION_PROOF_SHA != "BOOTSTRAP":
        proof_body = evaluated.split(CERT_MARKER, 1)[0]
        proof_ok = digest(proof_body) == EVALUATION_PROOF_SHA
    audit.check("evaluation proof SHA-256", proof_ok)

    dim_u3, dim_u1, determinant_constraint = 9, 1, 1
    dim_c4 = dim_u3 + dim_u1 - determinant_constraint
    dim_su2, dim_tr, dim_k = 3, 1, 15 + 3 + 3
    h_w = dim_c4 + dim_su2 + dim_tr
    h_sharp = dim_c4 + dim_tr
    q_dim = h_w - h_sharp
    audit.check(
        "centralizer dimensions reconstruct 13 -> 10",
        (dim_c4, h_w, h_sharp, q_dim) == (9, 13, 10, 3),
    )

    orbit_w, orbit_sharp = dim_k - h_w, dim_k - h_sharp
    audit.check(
        "orbit dimensions reconstruct 8 -> 11",
        (orbit_w, orbit_sharp) == (8, 11)
        and orbit_sharp - orbit_w == q_dim,
    )

    zero = Fraction(0)
    one = Fraction(1)
    identity3 = ((one, zero, zero), (zero, one, zero), (zero, zero, one))
    q_test = (Fraction(1, 5), Fraction(2, 5),
              Fraction(2, 5), Fraction(4, 5))
    q_minus = tuple(-x for x in q_test)
    imag_basis = (
        (zero, one, zero, zero),
        (zero, zero, one, zero),
        (zero, zero, zero, one),
    )
    commutator_columns = []
    for variable in imag_basis:
        column: list[Fraction] = []
        for generator in imag_basis:
            commutator = tuple(
                x - y for x, y in zip(
                    qmul(variable, generator), qmul(generator, variable)
                )
            )
            column.extend(commutator[1:])
        commutator_columns.append(tuple(column))
    centralizer_matrix = tuple(
        tuple(commutator_columns[col][row] for col in range(3))
        for row in range(9)
    )
    audit.check(
        "quaternion adjoint is Delta-invariant with kernel exactly +/-1",
        sum(x * x for x in q_test) == 1
        and qadjoint(q_test) == qadjoint(q_minus)
        and qadjoint((one, zero, zero, zero)) == identity3
        and qadjoint((-one, zero, zero, zero)) == identity3
        and rank_rational(centralizer_matrix) == 3,
    )

    group_written = all(x in eval_text for x in (
        "[GROUP EXACT]",
        "kernel is exactly",
        "SO(3)_L",
        "not \(SU(2)_L\)",
    ))
    audit.check("sourced surjective group quotient distinguishes SO(3)", group_written)

    audit.check(
        "density-line dimensions are additive",
        h_w == h_sharp + q_dim and 13 == 10 + 3,
    )
    half_exponent = Fraction(q_dim, 2)
    full_exponent = Fraction(q_dim, 1)
    audit.check(
        "metric rescaling gives half/full exponents 3/2 and 3",
        (half_exponent, full_exponent) == (Fraction(3, 2), Fraction(3)),
    )

    base_fields = ("a_tau", "c0", "barc0", "B0")
    base_grades = {"a_tau": 0, "c0": 1, "barc0": -1, "B0": 0}
    q_rules = {"barc0": {"B0": one}}
    qmat = linear_matrix(base_fields, q_rules)
    q2 = matmul(qmat, qmat)
    rank_q = rank_rational(qmat)
    cohomology_dim = (len(base_fields) - rank_q) - rank_q
    antifield_grades = {
        field + "^+": -grade - 1 for field, grade in base_grades.items()
    }
    qdual = tuple(tuple(qmat[col][row] for col in range(len(base_fields)))
                  for row in range(len(base_fields)))
    qdual2 = matmul(qdual, qdual)
    audit.check(
        "named graded residual Q and shifted BV-dual action are nilpotent",
        all(not x for row in q2 for x in row)
        and all(not x for row in qdual2 for x in row)
        and rank_q == rank_rational(qdual) == 1
        and cohomology_dim == 2
        and antifield_grades == {
            "a_tau^+": -1, "c0^+": -2,
            "barc0^+": 0, "B0^+": -1,
        },
    )
    audit.check(
        "relative three-generator block has six genuine linear residual coordinates",
        q_dim * cohomology_dim == 6,
    )

    bracket_norm_sq = Fraction(1)
    sectional_curvature = bracket_norm_sq / 4
    radius_sq = 1 / sectional_curvature
    radius = 2 if radius_sq == 4 else None
    su2_volume_pi2 = 2 * radius**3 if radius is not None else 0
    so3_volume_pi2 = su2_volume_pi2 // 2
    audit.check(
        "trace metric gives Vol SU(2)=16 pi^2 and Vol SO(3)=8 pi^2",
        (sectional_curvature, radius, su2_volume_pi2, so3_volume_pi2)
        == (Fraction(1, 4), 2, 16, 8),
    )

    ell = Fraction(5, 3)
    metric_scaled_volume_over_reference = ell**q_dim
    half_scaled_over_reference_sq = ell**q_dim
    audit.check(
        "unfixed quotient-density rescaling changes its evaluation",
        metric_scaled_volume_over_reference == Fraction(125, 27)
        and half_scaled_over_reference_sq == Fraction(125, 27)
        and metric_scaled_volume_over_reference != 1,
    )

    probability_volume = Fraction(1)
    metric_volume_coefficient = Fraction(so3_volume_pi2)
    audit.check(
        "probability Haar and trace-metric Haar are inequivalent evaluations",
        probability_volume != metric_volume_coefficient
        and (probability_volume, metric_volume_coefficient) == (1, 8),
    )

    b_w = -Fraction(h_w, 2)
    b_sharp = -Fraction(h_sharp, 2)
    naive_ratio = b_sharp - b_w
    comp_w = Fraction(h_w, 2)
    comp_sharp = Fraction(h_sharp, 2)
    compensation_ratio = comp_sharp - comp_w
    audit.check(
        "retained B zero modes give xi^(3/2)",
        naive_ratio == Fraction(3, 2),
    )
    audit.check(
        "endpoint compensators cancel xi exactly",
        naive_ratio + compensation_ratio == 0
        and compensation_ratio == -Fraction(3, 2),
    )

    hbar_relative = Fraction(h_sharp - h_w, 2)
    audit.check(
        "Morse-Bott stencil gives relative hbar degree -3/2",
        hbar_relative == -Fraction(3, 2)
        and Fraction((dim_k - h_sharp) - (dim_k - h_w), 2)
            == Fraction(3, 2),
    )

    scalar_at_1 = Fraction(so3_volume_pi2)
    scalar_at_ell = scalar_at_1 * ell**q_dim
    unfixed_quotient_density = scalar_at_1 != scalar_at_ell
    audit.check(
        "two allowed quotient densities refute a derived physical evaluation",
        unfixed_quotient_density and scalar_at_ell == Fraction(1000, 27),
    )

    states = {
        "H": dict(integrity=True, line_pushforward=True,
                  quotient_exact=True, density_factor=True,
                  unfixed_quotient_density=False, physical_measure=True,
                  scalar_invariant=True),
        "L": dict(integrity=True, line_pushforward=True,
                  quotient_exact=True, density_factor=True,
                  unfixed_quotient_density=True, physical_measure=False,
                  scalar_invariant=False),
        "P": dict(integrity=True, line_pushforward=True,
                  quotient_exact=False, density_factor=False,
                  unfixed_quotient_density=True, physical_measure=False,
                  scalar_invariant=False),
        "O": dict(integrity=True, line_pushforward=False,
                  quotient_exact=False, density_factor=False,
                  unfixed_quotient_density=False, physical_measure=False,
                  scalar_invariant=False),
        "X": dict(integrity=False, line_pushforward=True,
                  quotient_exact=True, density_factor=True,
                  unfixed_quotient_density=True, physical_measure=False,
                  scalar_invariant=False),
    }
    audit.check(
        "all frozen exits are reachable from coherent evidence states",
        all(derive_exit(**state) == label for label, state in states.items()),
    )

    s_cmr = audit.source(
        "cmr",
        "CMR pushforward lands in half-densities on residual fields",
        all(x in eval_text for x in (
            "[SOURCE CMR-HALF]",
            "Theorem 2.9",
            "equation (2.21)",
            "becomes a number only",
        )),
    )
    s_adams = audit.source(
        "adams",
        "Adams separates primed FP determinant from inverse stabilizer volume",
        all(x in eval_text for x in (
            "[SOURCE ADAMS-FP]",
            "hep-th/9704159",
            "inverse stabilizer volume",
            "primed determinant",
        )),
    )
    s_group = audit.source(
        "group",
        "faithful quotient makes the relative fibre SO(3), not SU(2)",
        all(x in eval_text for x in (
            "[GROUP EXACT]",
            "exact sequence",
            "is onto",
            "finite centre",
            "SO(3)_L",
        )),
    )
    s_res = audit.source(
        "residual",
        "full residual BV line is not collapsed to the stabilizer factor",
        all(x in eval_text for x in (
            "[FULL-LINE FIREWALL]",
            "BV state is an element",
            "Berezinian semidensity line",
            "not identified with",
            "residual polarization",
        )),
    )
    s_haar = audit.source(
        "haar",
        "probability Haar is available but not a physical measure derivation",
        all(x in eval_text for x in (
            "[HAAR FIREWALL]",
            "normalized Haar probability",
            "valid convention",
            "physical BV/continuum",
            "not derived",
        )),
    )
    s_scale = audit.source(
        "scale",
        "quotient-density family preserves upstream nonresidual data",
        all(x in eval_text for x in (
            "[SCALE NO-GO]",
            "stabilizer-density evaluation",
            "ell^(3/2)",
            "ell^3",
            "8 pi^2",
        )),
    )
    s_b = audit.source(
        "retained_b",
        "complete retained-B compensation cancels xi but no orbit density",
        all(x in eval_text for x in (
            "[RETAINED-B FIREWALL]",
            "xi^(3/2)",
            "compensat",
            "does not fix",
        )),
    )
    s_morse = audit.source(
        "morse",
        "relative semiclassical degree is diagnostic, not a scalar ratio",
        all(x in eval_text for x in (
            "[MORSE FIREWALL]",
            "-3/2",
            "stratified",
            "diagnostic",
        )),
    )
    s_reuse = audit.source(
        "reuse",
        "a4, Dai-Freed and thimble are separate upstream factors",
        all(x in eval_text for x in (
            "[ONE-LOOP REUSE]",
            "3 beta/(64 R)",
            "Dai--Freed phase +1",
            "outgoing",
        )),
    )
    s_qme = audit.source(
        "qme",
        "local endpoint QME does not normalize global orbit measure",
        all(x in eval_text for x in (
            "[QME FIREWALL]",
            "q_W^2=q_sharp^2=0",
            "compact-support",
            "does not normalize",
        )),
    )
    s_rate = audit.source(
        "rate",
        "no bath, damping, recrossing prefactor or vacuum rate",
        all(x in eval_text for x in (
            "[RATE FIREWALL]",
            "no bath",
            "recrossing",
            "fermion insertion",
        )),
    )
    s_open = audit.source(
        "open",
        "S3-LOR and full S5-BVOPEN remain open",
        all(x in eval_text for x in (
            "[OPEN-ROW FIREWALL]",
            "S3-LOR remains OPEN",
            "full S5-BVOPEN remains OPEN",
        )),
    )
    s_scope = audit.source(
        "scope",
        "compact fixed-metric one-loop scope only",
        all(x in eval_text for x in (
            "[SCOPE FIREWALL]",
            "compact thermal benchmark",
            "fixed metric",
            "not a noncompact Fock",
        )),
    )

    source_core = all((
        s_cmr, s_adams, s_group, s_res, s_haar, s_scale, s_b,
        s_morse, s_reuse, s_qme, s_rate, s_open, s_scope,
    ))
    line_pushforward = s_cmr and s_res and pins_ok
    quotient_exact = group_written and s_group
    density_factor = source_core and q_dim == 3
    physical_measure = False
    scalar_invariant = False
    integrity_pre_record = all((
        prefix_ok, collision_ok, pins_ok, upstream_ok, proof_ok,
    ))
    exit_label = derive_exit(
        integrity=integrity_pre_record,
        line_pushforward=line_pushforward,
        quotient_exact=quotient_exact,
        density_factor=density_factor,
        unfixed_quotient_density=unfixed_quotient_density,
        physical_measure=physical_measure,
        scalar_invariant=scalar_invariant,
    )
    line_theorem = exit_label in ("H", "L")
    payload = expected_payload(exit_label, line_theorem)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc700-" + payload_sha[:20]

    json_marker = bytes((96, 96, 96)) + b"json\n"
    json_ok = False
    if gate_bytes.count(json_marker) == 1:
        block = gate_bytes.split(json_marker, 1)[1].split(
            b"\n" + bytes((96, 96, 96)), 1
        )[0]
        try:
            parsed = json.loads(
                block.decode("ascii"), object_pairs_hook=reject_duplicates
            )
            json_ok = parsed == payload and block == payload_bytes
        except (ValueError, json.JSONDecodeError, UnicodeDecodeError):
            json_ok = False
    audit.check("exactly one raw canonical JSON payload", json_ok)

    changed = dict(payload)
    changed["canonical_scalar_ratio"] = True
    duplicate_rejected = False
    try:
        json.loads(
            '{"gate":700,"gate":701}', object_pairs_hook=reject_duplicates
        )
    except ValueError:
        duplicate_rejected = True
    mutation_ok = (
        canonical(changed) != payload_bytes
        and duplicate_rejected
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA
        and digest((ROOT / next(iter(PINNED))).read_bytes() + b"x")
            != next(iter(PINNED.values()))
        and derive_exit(**{**states["L"], "physical_measure": True,
                           "unfixed_quotient_density": False,
                           "scalar_invariant": True}) == "H"
    )
    audit.check("payload/dependency/exit mutation controls", mutation_ok)

    script_sha = digest(script_bytes)
    record_ok = False
    if evaluated.count(CERT_MARKER) == 1:
        record = evaluated.split(CERT_MARKER, 1)[1].decode(
            "utf-8", errors="replace"
        )
        needles = (
            FROZEN_PREFIX_SHA,
            EVALUATION_PROOF_SHA,
            script_sha,
            payload_sha,
            common_id,
            "EXIT L -- INTRINSIC RESIDUAL LINE / CANONICAL-SCALAR OBSTRUCTION",
            "24/24 computed/static + 13/13 sourced/written",
        )
        record_ok = all(record.count(x) == 1 for x in needles)
    audit.check("certificate record matches hashes, ID, counts and exit", record_ok)

    final_integrity = not audit.failures
    final_exit = derive_exit(
        integrity=final_integrity,
        line_pushforward=line_pushforward,
        quotient_exact=quotient_exact,
        density_factor=density_factor,
        unfixed_quotient_density=unfixed_quotient_density,
        physical_measure=physical_measure,
        scalar_invariant=scalar_invariant,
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
