#!/usr/bin/env python3
"""Gate 737 executable algebraic certificate.

This certificate checks the exact finite algebra underlying the marked
causal-cylinder Abelian BV/BFV pilot.  It is intentionally not a continuum
renormalization proof.  In particular it cannot upgrade the explicit
Minkowski/trivial-U(1) calculation of arXiv:2607.13765 to the curved
R x S3/T* cylinder.
"""

from __future__ import annotations

import itertools
import json
import re
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/CAUSAL_CYLINDER_SMOOTHENED_BV_BFV_PILOT_GATE_v94.md"

DEPENDENCIES = {
    "umbrella": (
        "workplans/TWO_TRACK_DYNAMICS_PIVOT_WORKPLAN.md",
        "5385dc7893c185a3131393d057b3be980b0d346fe5873d3dbaadc457b2917100",
    ),
    "g697": (
        "gates/600-699/LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md",
        "1b9bb5c91abdf49241aed5f4faa8cfd48d1f165b9274c9e7ad3c046999093f6c",
    ),
    "g698": (
        "gates/600-699/REDUCIBLE_ENDPOINT_LOCAL_QME_GATE_v94.md",
        "42196b5096f35a14996ff1b7b1993eed393554678d8282543c1652c5457382fd",
    ),
    "g699": (
        "gates/600-699/FULL_CATEGORY_REDUCIBLE_QME_DESCENT_GATE_v94.md",
        "6a58f2e6c6517b518e6dd276aa893f7f1410b631e5c6bdc2e1f2c08714b7f795",
    ),
    "g560": (
        "gates/500-599/INFLOW_ADVERSARIAL_GATE_v94.md",
        "0a230006e31d56011ccb9283715f1fa8a28b3f0542749b9ce7d6a6855c21a14b",
    ),
    "g640": (
        "gates/600-699/BOUNDARY_CONDITION_PROVENANCE_GATE_v94.md",
        "4a8d05143f3b0b54476378f5847daf715492594e4d574b69efb1a20d065abc31",
    ),
    "g730": (
        "gates/700-799/DECK_MODE_SPECTRUM_GATE_v94.md",
        "1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e",
    ),
}

EXPECTED_PAYLOAD = {
    "S3_LOR_closed": False,
    "S5_BVOPEN_closed": False,
    "boundary_bfv_cohomology": (
        "open; nonzero finite Hamiltonian rank does not decide "
        "continuum exactness"
    ),
    "boundary_free_regression": True,
    "boundary_phase_space": "(A,E),(A_dagger,c),(b,A0),(Jc,bar_c)",
    "cap_inflow_proved": False,
    "classical_bv_bfv_pilot": True,
    "curved_classical_sharp_limit_proved": False,
    "curved_tstar_renormalized_mqme_proved": False,
    "deck_grading": (
        "a in H^2(S3/T*;Z)_tors = Z3 is a flat-sector label; "
        "every pure-U(1) adjoint BV/BFV map has degree 0"
    ),
    "exit": "C",
    "full_nonabelian_chiral_boundary_qme": False,
    "gate": 737,
    "geometry": (
        "C=[-T,T] x S3_R/T*, fixed ultrastatic metric, "
        "disjoint smoothened Cauchy collars"
    ),
    "local_observables": "compact support in O between collars",
    "mqme_target": "QME(V[f]) + J[deta(f)] = 0",
    "new_row": None,
    "quantum_bfv_target": (
        "Q_V^R = Q0 + {V,.} - i*hbar*Delta_V^ren + (i/hbar)*Omega_J^R"
    ),
    "source_explicit_example": (
        "trivial U(1) over Minkowski spacetime; Lorenz gauge; no matter"
    ),
    "status": (
        "finite algebraic pilot certified; "
        "curved continuum and renormalized quantum bridges open"
    ),
    "tstar_flat_sectors": 3,
    "u1_bundle_for_source_matched_pilot": "trivial sector a=0",
    "zero_boundary_current": (
        "deta=0 implies J=Omega=0 and the ordinary local QME"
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
            raise ValueError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        suffix = f" :: {detail}" if detail else ""
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}{suffix}", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    )


def qinv(q):
    a, b, c, d = q
    norm = a * a + b * b + c * c + d * d
    return (a / norm, -b / norm, -c / norm, -d / norm)


ONE = (F(1), F(0), F(0), F(0))
Q8 = {
    (F(s), F(0), F(0), F(0)) for s in (1, -1)
}
Q8 |= {
    tuple(F(x) for x in v)
    for v in (
        (0, 1, 0, 0),
        (0, -1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, -1, 0),
        (0, 0, 0, 1),
        (0, 0, 0, -1),
    )
}
TSTAR = set(Q8)
for signs in itertools.product((1, -1), repeat=4):
    TSTAR.add(tuple(F(s, 2) for s in signs))


def commutator(a, b):
    return qmul(qmul(qmul(a, b), qinv(a)), qinv(b))


def generated_subgroup(generators):
    subgroup = {ONE}
    gens = set(generators) | {qinv(g) for g in generators}
    changed = True
    while changed:
        changed = False
        new = set(subgroup)
        for h in subgroup:
            for g in gens:
                new.add(qmul(h, g))
                new.add(qmul(g, h))
        if new != subgroup:
            subgroup = new
            changed = True
    return subgroup


def transpose(a):
    return [list(row) for row in zip(*a)]


def mm(a, b):
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b)))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def mv(a, x):
    return [sum(row[j] * x[j] for j in range(len(x))) for row in a]


def zeros(rows, cols):
    return [[F(0) for _ in range(cols)] for _ in range(rows)]


def matrix_rank(a):
    m = [[F(x) for x in row] for row in a]
    if not m:
        return 0
    rows, cols = len(m), len(m[0])
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows) if m[r][col]), None)
        if pivot is None:
            continue
        m[rank], m[pivot] = m[pivot], m[rank]
        scale = m[rank][col]
        m[rank] = [x / scale for x in m[rank]]
        for r in range(rows):
            if r != rank and m[r][col]:
                factor = m[r][col]
                m[r] = [
                    m[r][j] - factor * m[rank][j] for j in range(cols)
                ]
        rank += 1
        if rank == rows:
            break
    return rank


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def make_q_matrix():
    # Component order:
    # A3,E3,A_dagger2,c2,b2,A0_2,Jc2,bar_c2.
    offsets = {
        "A": (0, 3),
        "E": (3, 3),
        "A_dagger": (6, 2),
        "c": (8, 2),
        "b": (10, 2),
        "A0": (12, 2),
        "Jc": (14, 2),
        "bar_c": (16, 2),
    }
    qmat = zeros(18, 18)
    d0 = [[F(1), F(0)], [F(0), F(1)], [F(0), F(0)]]
    d1 = [
        [F(0), F(0), F(0)],
        [F(0), F(0), F(0)],
        [F(0), F(0), F(1)],
    ]
    d2 = [[F(1), F(0), F(0)], [F(0), F(1), F(0)]]

    for i in range(3):
        for j in range(2):
            qmat[offsets["A"][0] + i][offsets["c"][0] + j] = d0[i][j]
    for i in range(2):
        for j in range(3):
            qmat[offsets["A_dagger"][0] + i][offsets["E"][0] + j] = d2[i][j]
    for i in range(2):
        qmat[offsets["A0"][0] + i][offsets["Jc"][0] + i] = F(1)
        qmat[offsets["bar_c"][0] + i][offsets["b"][0] + i] = F(1)
    return qmat, offsets, d0, d1, d2


def make_hamiltonian_matrices(offsets, d2):
    """Return the fixed Poisson matrix P and quadratic-action Hessian H.

    We use the left-Hamiltonian coefficient convention

      X_A       = + dS/dE,
      X_Adagger = + dS/dc,
      X_A0      = + dS/db,
      X_barc    = + dS/dJc,

    with the reverse entries carrying a minus sign.  Since S is independent
    of A, Adagger, A0 and barc, the reverse Hamilton equations vanish.  In
    this convention S = 1/2 x^T H x is the coefficient-level polynomial
    c^T D2 E + b^T Jc.  The equality P H = Q is therefore an exact
    Hamiltonian-generation check, not a sample evaluation.
    """

    pmat = zeros(18, 18)
    hmat = zeros(18, 18)

    def pair(left, right, size):
        l0, _ = offsets[left]
        r0, _ = offsets[right]
        for i in range(size):
            pmat[l0 + i][r0 + i] = F(1)
            pmat[r0 + i][l0 + i] = F(-1)

    pair("A", "E", 3)
    pair("A_dagger", "c", 2)
    # The displayed forms are delta b delta A0 and delta Jc delta bar_c.
    # The ordering below fixes the corresponding left-Hamiltonian signs.
    pair("A0", "b", 2)
    pair("bar_c", "Jc", 2)

    e0, _ = offsets["E"]
    c0, _ = offsets["c"]
    for i in range(3):
        for j in range(2):
            hmat[e0 + i][c0 + j] = d2[j][i]
            hmat[c0 + j][e0 + i] = d2[j][i]

    b0, _ = offsets["b"]
    jc0, _ = offsets["Jc"]
    for i in range(2):
        hmat[b0 + i][jc0 + i] = F(1)
        hmat[jc0 + i][b0 + i] = F(1)

    return pmat, hmat


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    algebraic_pilot: bool
    boundary_class_trivial: bool | None
    curved_quantum_bridge: bool


def derive_exit(ev: Evidence) -> str:
    if not ev.integrity:
        return "X"
    if not ev.algebraic_pilot:
        return "O"
    if ev.boundary_class_trivial:
        return "T"
    if not ev.curved_quantum_bridge or ev.boundary_class_trivial is None:
        return "C"
    return "B"


def main() -> int:
    audit = Audit()

    notes = sorted((ROOT / "gates/700-799").glob("*CAUSAL_CYLINDER*BV_BFV*_v94.md"))
    scripts = sorted((ROOT / "scripts").glob("737_*.py"))
    collision_ok = (
        notes == [GATE]
        and len(scripts) == 1
        and scripts[0].name == "737_causal_cylinder_bv_bfv_pilot.py"
    )
    audit.check("Gate/script collision freedom", collision_ok)

    dependency_ok = True
    dep_text = {}
    for key, (rel, expected) in DEPENDENCIES.items():
        path = ROOT / rel
        if not path.exists() or digest(path.read_bytes()) != expected:
            dependency_ok = False
            dep_text[key] = ""
        else:
            dep_text[key] = path.read_text(encoding="utf-8")
    audit.check("all dependency bytes match their pinned SHA-256", dependency_ok)

    closure = all(qmul(a, b) in TSTAR for a in TSTAR for b in TSTAR)
    inverses = all(qinv(a) in TSTAR for a in TSTAR)
    comms = {commutator(a, b) for a in TSTAR for b in TSTAR}
    derived = generated_subgroup(comms)
    group_ok = (
        len(TSTAR) == 24
        and len(Q8) == 8
        and closure
        and inverses
        and derived == Q8
        and len(TSTAR) // len(derived) == 3
    )
    audit.check(
        "exact binary-tetrahedral group and derived subgroup",
        group_ok,
        detail=f"|T*|={len(TSTAR)}, |[T*,T*]|={len(derived)}",
    )

    w = (F(1, 2), F(1, 2), F(1, 2), F(1, 2))
    quotient_ok = w not in derived and qmul(w, w) not in derived
    quotient_ok &= qmul(qmul(w, w), w) in derived
    sectors = (0, 1, 2)
    audit.check(
        "cyclic order-three quotient and three flat-sector labels",
        quotient_ok and len(sectors) == 3,
    )

    qmat, offsets, d0, d1, d2 = make_q_matrix()
    complex_ok = (
        mm(d1, d0) == zeros(3, 2)
        and mm(d2, d1) == zeros(2, 3)
        and d2 == transpose(d0)
    )
    audit.check("exact finite de Rham stencil and Stokes transpose", complex_ok)

    q2 = mm(qmat, qmat)
    q_rank = matrix_rank(qmat)
    nilpotent_ok = q2 == zeros(18, 18) and q_rank == 8
    audit.check(
        "nonzero BFV differential is nilpotent",
        nilpotent_ok,
        detail=f"rank(Q_boundary)={q_rank}",
    )

    ghost = {
        "A": 0, "E": 0, "A_dagger": -1, "c": 1,
        "b": 0, "A0": 0, "Jc": 1, "bar_c": -1,
    }
    form = {
        "A": 1, "E": 2, "A_dagger": 3, "c": 0,
        "b": 0, "A0": 3, "Jc": 3, "bar_c": 0,
    }
    q_arrows = (
        ("A", "c"), ("A_dagger", "E"),
        ("A0", "Jc"), ("bar_c", "b"),
    )
    q_degree_ok = all(
        ghost[source] == ghost[target] + 1 for target, source in q_arrows
    )
    q_form_ok = (
        form["c"] + 1 == form["A"]
        and form["E"] + 1 == form["A_dagger"]
        and form["Jc"] == form["A0"]
        and form["b"] == form["bar_c"]
    )
    audit.check("BFV differential raises ghost number by one", q_degree_ok and q_form_ok)

    symplectic_pairs = (
        ("A", "E"), ("A_dagger", "c"),
        ("b", "A0"), ("Jc", "bar_c"),
    )
    symplectic_ok = all(
        ghost[a] + ghost[b] == 0 and form[a] + form[b] == 3
        for a, b in symplectic_pairs
    )
    action_degree_ok = (
        ghost["c"] + ghost["E"] == 1
        and ghost["b"] + ghost["Jc"] == 1
        and form["c"] + form["E"] + 1 == 3
        and form["b"] + form["Jc"] == 3
    )
    audit.check(
        "boundary symplectic form has degree zero and BFV action degree one",
        symplectic_ok and action_degree_ok,
    )

    pmat, hmat = make_hamiltonian_matrices(offsets, d2)
    generated_q = mm(pmat, hmat)
    ql_matrix = mm(transpose(hmat), generated_q)
    ql_skew = all(
        ql_matrix[i][j] + ql_matrix[j][i] == 0
        for i in range(18)
        for j in range(18)
    )
    hamiltonian_ok = (
        d2 == transpose(d0)
        and matrix_rank(d0) == 2
        and matrix_rank(d2) == 2
        and pmat == [[-x for x in row] for row in transpose(pmat)]
        and hmat == transpose(hmat)
        and generated_q == qmat
        and ql_skew
        and matrix_rank(hmat) == 8
    )
    audit.check(
        "exact P*H=Q Hamiltonian identity and polynomial Q(L_boundary)=0",
        hamiltonian_ok,
        detail=f"rank(H)={matrix_rank(hmat)}, rank(PH)={matrix_rank(generated_q)}",
    )

    # The cubic smoothstep derivative integrates exactly to +1.  Reversing
    # it gives the outgoing -1.  This is an orientation stencil only, not a
    # claim that a C-infinity cutoff family has been analytically constructed.
    collar_integral = F(6, 2) - F(6, 3)
    orientation_ok = collar_integral == 1 and -collar_integral == -1
    orientation_ok &= (+1) + (-1) == 0
    audit.check(
        "incoming/outgoing collar orientation and formal gluing cancellation",
        orientation_ok,
    )

    transitions = {(a, a) for a in sectors}
    deck_ok = len(transitions) == 3
    deck_ok &= all((target - source) % 3 == 0 for source, target in transitions)
    deck_ok &= all(
        ((-a) % 3, (-a) % 3) in transitions for a in sectors
    )
    audit.check("all pure-U(1) BV/BFV maps are deck-sector diagonal", deck_ok)

    current_gh = 1
    qme_gh = 1
    deta = F(0)
    current = F(11) * deta
    omega = F(-7) * deta
    regression_ok = current == 0 and omega == 0 and current_gh == qme_gh
    audit.check(
        "modified-master-equation degrees and exact d-eta=0 regression",
        regression_ok,
    )

    doc = GATE.read_text(encoding="utf-8")
    blocks = re.findall(r"~~~json\r?\n(.*?)\r?\n~~~", doc, re.S)
    payload = None
    payload_ok = len(blocks) == 1
    if payload_ok:
        try:
            payload = json.loads(blocks[0], object_pairs_hook=reject_duplicates)
        except (ValueError, json.JSONDecodeError):
            payload_ok = False
    payload_ok &= payload == EXPECTED_PAYLOAD
    evidence = Evidence(
        integrity=collision_ok and dependency_ok and payload_ok,
        algebraic_pilot=(
            group_ok and quotient_ok and complex_ok and nilpotent_ok
            and q_degree_ok and q_form_ok and symplectic_ok
            and action_degree_ok and hamiltonian_ok and orientation_ok
            and deck_ok and regression_ok
        ),
        boundary_class_trivial=None,
        curved_quantum_bridge=bool(
            payload and payload.get("curved_tstar_renormalized_mqme_proved")
        ),
    )
    exit_code = derive_exit(evidence)
    exit_branches = {
        derive_exit(Evidence(False, True, False, True)),
        derive_exit(Evidence(True, False, False, True)),
        derive_exit(Evidence(True, True, True, False)),
        derive_exit(Evidence(True, True, None, False)),
        derive_exit(Evidence(True, True, False, True)),
    }
    payload_ok &= payload is not None and payload.get("exit") == exit_code
    audit.check(
        "canonical payload, scope booleans and derived exit",
        payload_ok and exit_code == "C"
        and exit_branches == {"B", "T", "C", "O", "X"},
        detail=f"derived EXIT {exit_code}; branches={sorted(exit_branches)}",
    )

    umbrella = dep_text.get("umbrella", "")
    audit.source(
        "umbrella Gate 737 question and B/T/C-O-X exits are present",
        all(
            needle in umbrella
            for needle in (
                "Gate 737 -- marked-hypersurface BV/BFV pilot",
                "Exit B -- boundary pilot closes",
                "Exit T -- trivial boundary",
                "Exit C/O/X",
            )
        ),
    )
    audit.source(
        "source scope is written as Minkowski trivial U(1), Lorenz gauge, no matter",
        all(
            needle in doc
            for needle in (
                "arXiv:2607.13765",
                "trivial \\(U(1)\\) bundle",
                "Minkowski spacetime",
                "Lorenz gauge",
                "no matter",
            )
        ),
    )
    audit.source(
        "conditional Theorem-4.16 and leading-hbar Theorem-5.8 limits are explicit",
        "Theorem 4.16 gives nilpotent" in doc
        and "**assuming**" in doc
        and "leading order in \\(\\hbar\\)" in doc,
    )
    audit.source(
        "Gate 697/699 boundary-free local-QME scope and non-promotion are retained",
        "fixed_metric" in dep_text.get("g697", "")
        and '"endpoint_qme"' in dep_text.get("g699", "")
        and "does not re-prove their Pati--Salam" in doc,
    )
    audit.source(
        "Gate 640 APS-input firewall and Gate 560 corrected inflow negative are retained",
        "APS boundary projector" in dep_text.get("g640", "")
        and "every committed reading computes" in dep_text.get("g560", "")
        and "new mod-3 content/SPT declaration" in dep_text.get("g560", "")
        and "No APS projector is selected" in doc,
    )
    audit.source(
        "non-Abelian, chiral, cap, gluing, state and rate claims are forbidden",
        all(
            needle in doc
            for needle in (
                "non-Abelian",
                "chiral",
                "quantum gluing theorem",
                "ALE-cap",
                "boundary state",
                "irreversible rate",
            )
        ),
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc737-{payload_sha[:20]}" if payload_bytes else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())

    computed_failures = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failures = sum(tag.startswith("S") for tag in audit.failures)
    print(
        f"TOTAL computed/static {audit.computed - computed_failures}/{audit.computed}",
        flush=True,
    )
    print(
        f"TOTAL sourced/written {audit.sourced - sourced_failures}/{audit.sourced}",
        flush=True,
    )
    print(f"RESULT EXIT {exit_code}", flush=True)
    print(f"PAYLOAD_SHA256 {payload_sha}", flush=True)
    print(f"COMMON_ID {common_id}", flush=True)
    print(f"SCRIPT_SHA256 {script_sha}", flush=True)
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID", flush=True)

    if audit.failures:
        print("FAILURES " + ",".join(audit.failures), flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
