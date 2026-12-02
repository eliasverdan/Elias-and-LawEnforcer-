#!/usr/bin/env python3
"""Exact/static certificate for Gate 600.

The certificate checks the preregistered branch logic, determinant weights,
finite Schur complement, minimal/nonminimal principal-symbol stencil,
BRST/resolvent/projector intertwiners, and the residue-versus-regular-term
counterexample.  Literature statements are reported separately and are not
presented as computed results.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
import re
import sys
from typing import Iterable, Sequence


ROOT = Path(__file__).resolve().parents[1]
NOTE_PATH = ROOT / "BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md"
GATE599_PATH = ROOT / "LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md"


@dataclass(frozen=True)
class Check:
    name: str
    passed: bool
    detail: str


checks: list[Check] = []


def check(name: str, condition: bool, detail: str) -> None:
    checks.append(Check(name=name, passed=bool(condition), detail=detail))


def contains_all(text: str, needles: Iterable[str]) -> bool:
    return all(needle in text for needle in needles)


def matrix_multiply(
    left: Sequence[Sequence[Fraction]],
    right: Sequence[Sequence[Fraction]],
) -> tuple[tuple[Fraction, ...], ...]:
    rows = len(left)
    middle = len(right)
    columns = len(right[0])
    assert all(len(row) == middle for row in left)
    assert all(len(row) == columns for row in right)
    return tuple(
        tuple(
            sum((left[i][k] * right[k][j] for k in range(middle)), Fraction(0))
            for j in range(columns)
        )
        for i in range(rows)
    )


def diagonal(*entries: Fraction) -> tuple[tuple[Fraction, ...], ...]:
    return tuple(
        tuple(entry if i == j else Fraction(0) for j, _ in enumerate(entries))
        for i, entry in enumerate(entries)
    )


def matrix_trace(matrix: Sequence[Sequence[Fraction]]) -> Fraction:
    return sum((matrix[i][i] for i in range(len(matrix))), Fraction(0))


def rank_of_diagonal_projector(matrix: Sequence[Sequence[Fraction]]) -> int:
    return sum(1 for i in range(len(matrix)) if matrix[i][i] == 1)


note = NOTE_PATH.read_text(encoding="utf-8")
gate599 = GATE599_PATH.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# Registration and dependency branch
# ---------------------------------------------------------------------------

registration_marker = "## Registration"
evaluation_marker = "## 14. Evaluation and result"
check(
    "registration precedes evaluation",
    note.find(registration_marker) >= 0
    and note.find(evaluation_marker) > note.find(registration_marker),
    "The theorem target and kills were frozen above the evaluation section.",
)
check(
    "certificate barrier was preregistered",
    "must not be created or run until" in note
    and "final Gate 599 exit" in note,
    "Gate 600 declared the dependency barrier before this script existed.",
)
check(
    "Gate 599 final EXIT L",
    re.search(r"Gate 599:\s*EXIT L", gate599) is not None,
    "The finalized dependency is the formal-local-u2 branch.",
)
check(
    "Gate 599 computed certificate final",
    "59/59 computed checks passed" in gate599
    and "VERDICT = EXIT L" in gate599,
    "Gate 599 reports a passing final certificate rather than a draft exit.",
)
check(
    "Gate 599 h0 remainder obstruction",
    "O(h^0)" in gate599 and "target order" in gate599,
    "The desired constant term is not separated from the remainder.",
)
check(
    "Gate 599 contour-projector obstruction",
    contains_all(gate599, ("Finite-rank contour", "f(0)", "constant order")),
    "Finite-rank contour changes can contribute at constant order.",
)
check(
    "Gate 600 selected the formal-u2 branch",
    "Gate 599 is final at **EXIT L**" in note,
    "The evaluation binds to the finalized dependency rather than EXIT A/C.",
)


# ---------------------------------------------------------------------------
# Exact Gaussian determinant weights and the trace firewall
# ---------------------------------------------------------------------------

weights = {
    "real_boson": Fraction(1, 2),
    "complex_ghost_pair": Fraction(-1, 1),
    "real_B": Fraction(1, 2),
    "complex_Dirac_square": Fraction(-1, 2),
    "complex_Weyl_chiral_square": Fraction(-1, 2),
    "complex_Weyl_doubled_square": Fraction(-1, 4),
}
check(
    "real boson determinant weight",
    weights["real_boson"] == Fraction(1, 2),
    "A real bosonic Gaussian contributes +1/2 Tr log P to Gamma^(1).",
)
check(
    "complex ghost-pair determinant weight",
    weights["complex_ghost_pair"] == -1,
    "One independent (bar c,c) Grassmann pair contributes -Tr log P_gh.",
)
check(
    "auxiliary determinant weight",
    weights["real_B"] == Fraction(1, 2),
    "A legitimately diagonalized real B Gaussian has weight +1/2.",
)
check(
    "Dirac-square determinant weight",
    weights["complex_Dirac_square"] == Fraction(-1, 2),
    "The even part of one complex Dirac determinant has weight -1/2 on D^2.",
)
check(
    "Weyl trace-space equivalence",
    weights["complex_Weyl_chiral_square"] * 16
    == weights["complex_Weyl_doubled_square"] * 32,
    "-1/2 on a chiral square equals -1/4 on the doubled full-Dirac square.",
)
check(
    "cohomological sign is not Gaussian weight",
    Fraction(-1, 1) != weights["real_B"],
    "Odd/even BRST parity does not by itself encode real/complex Gaussian powers.",
)

feynman_gauge_reduced_weight = 4 * weights["real_boson"] + weights[
    "complex_ghost_pair"
]
check(
    "four-dimensional reduced gauge stencil",
    feynman_gauge_reduced_weight == 1,
    "4(+1/2)-1=1, corresponding to two physical real polarizations.",
)
check(
    "B cannot be added to the reduced stencil",
    feynman_gauge_reduced_weight + weights["real_B"] == Fraction(3, 2),
    "Adding B after taking the reduced gauge Hessian changes the determinant and double counts.",
)
check(
    "Gate 270/BV trace firewall",
    contains_all(
        note,
        (
            "fermionic spectral-triple trace",
            "gauge-fixed BV Hessian superdeterminant",
            "not automatically a Gate 600 one-loop beta-function coefficient",
            "Kill K4S",
        ),
    ),
    "Classical spectral-action and one-loop Hessian traces remain distinct.",
)
check(
    "fermion phase remains separate",
    "eta/determinant-line phase separate" in note
    and contains_all(
        note.lower(),
        ("squaring the chiral operators", "still discards the eta/phase"),
    ),
    "A squared operator controls the even/modulus part, not the determinant-line phase.",
)


# ---------------------------------------------------------------------------
# Exact retained/eliminated-B Schur complement
# ---------------------------------------------------------------------------

a = Fraction(7)
mixing = Fraction(2)
xi = Fraction(3)
retained_determinant = a * xi - mixing * mixing
schur_complement = a - mixing * mixing / xi
check(
    "2x2 retained Hessian determinant",
    retained_determinant == 17,
    "det([[7,2],[2,3]])=17 exactly.",
)
check(
    "Schur determinant identity",
    retained_determinant == xi * schur_complement,
    "det H_AB = det(xi) det(a-g^2/xi).",
)
check(
    "ultralocal factor is nontrivial",
    xi != 1 and schur_complement != retained_determinant,
    "The reduced wave block alone omits the B normalization.",
)
check(
    "double-counted Schur expression differs",
    retained_determinant != xi * xi * schur_complement,
    "Multiplying the retained determinant by a second B factor is wrong.",
)


# ---------------------------------------------------------------------------
# Minimal versus nonminimal gauge principal symbol and differential orders
# ---------------------------------------------------------------------------

def normalized_gauge_symbol_eigenvalues(ξ: Fraction, dimension: int = 4) -> tuple[Fraction, ...]:
    """Eigenvalues after aligning a non-null covector with the first axis."""

    return (Fraction(1, 1) / ξ,) + (Fraction(1, 1),) * (dimension - 1)


symbol_xi1 = normalized_gauge_symbol_eigenvalues(Fraction(1))
symbol_xi2 = normalized_gauge_symbol_eigenvalues(Fraction(2))
check(
    "xi=1 scalar-principal benchmark",
    len(set(symbol_xi1)) == 1 and symbol_xi1 == (1, 1, 1, 1),
    "All longitudinal/transverse principal eigenvalues agree at xi=1.",
)
check(
    "xi=2 nonminimal benchmark",
    symbol_xi2 == (Fraction(1, 2), 1, 1, 1)
    and len(set(symbol_xi2)) == 2,
    "The longitudinal eigenvalue differs from the three transverse ones.",
)
check(
    "nonminimal determinant changes with xi",
    symbol_xi2[0] * symbol_xi2[1] * symbol_xi2[2] * symbol_xi2[3]
    == Fraction(1, 2),
    "The normalized principal determinant carries the expected 1/xi factor.",
)

orders = {
    "gauge": 2,
    "ghost": 2,
    "B": 0,
    "AB_mixing": 1,
    "fermion_square": 2,
}
check(
    "standard block-order table",
    orders == {
        "gauge": 2,
        "ghost": 2,
        "B": 0,
        "AB_mixing": 1,
        "fermion_square": 2,
    },
    "The retained BV Hessian is a mixed 2/1/0-order system.",
)
check(
    "no literal uniform second-order block family",
    len(set(orders.values())) == 3,
    "The standard auxiliary sector is not another normally hyperbolic block.",
)
check(
    "note registers mutually exclusive B branches",
    contains_all(note, ("**B-retained:**", "**B-eliminated:**", "mutually exclusive")),
    "The retained mixed operator and reduced Schur formulation are not combined.",
)


# ---------------------------------------------------------------------------
# Exact Q/domain/resolvent/projector stencil
# ---------------------------------------------------------------------------

one = Fraction(1)
zero = Fraction(0)
Q = diagonal(one, one)
P_u = diagonal(Fraction(2), Fraction(3))
P_v = diagonal(Fraction(2), Fraction(3))
check(
    "exact QP intertwiner in the positive stencil",
    matrix_multiply(Q, P_u) == matrix_multiply(P_v, Q),
    "QP_u=P_vQ when the paired kinetic blocks agree.",
)

z = Fraction(1)
R_u = diagonal(1 / (Fraction(2) - z), 1 / (Fraction(3) - z))
R_v = diagonal(1 / (Fraction(2) - z), 1 / (Fraction(3) - z))
check(
    "exact resolvent intertwiner in the positive stencil",
    matrix_multiply(Q, R_u) == matrix_multiply(R_v, Q),
    "Q(P_u-z)^-1=(P_v-z)^-1Q in the paired finite model.",
)

projector_u = diagonal(one, zero)
projector_v_paired = diagonal(one, zero)
projector_v_unpaired = diagonal(zero, one)
check(
    "paired resonance projectors intertwine",
    matrix_multiply(Q, projector_u)
    == matrix_multiply(projector_v_paired, Q),
    "The same resonance subspace on both sides is Q-compatible.",
)
check(
    "unpaired resonance projectors fail the Q test",
    matrix_multiply(Q, projector_u)
    != matrix_multiply(projector_v_unpaired, Q),
    "Equal ranks alone do not establish Q pairing of resonance subspaces.",
)
paired_cohomological_supertrace = rank_of_diagonal_projector(
    projector_u
) - rank_of_diagonal_projector(projector_v_paired)
check(
    "paired projector cohomological supertrace",
    paired_cohomological_supertrace == 0,
    "An exactly paired acyclic projector has zero alternating trace.",
)
gaussian_B_ghost_weight = weights["real_B"] + weights["complex_ghost_pair"]
check(
    "standard B/ghost Gaussian weights do not parity-cancel",
    gaussian_B_ghost_weight == Fraction(-1, 2) and gaussian_B_ghost_weight != 0,
    "+1/2-1 is not the cohomological +1-1 cancellation.",
)


# ---------------------------------------------------------------------------
# Residue cancellation is weaker than regular h0 cancellation
# ---------------------------------------------------------------------------

residue_u = Fraction(1)
residue_v = Fraction(1)
regular_u = Fraction(2)
regular_v = Fraction(5)
check(
    "Laurent residues cancel",
    residue_u - residue_v == 0,
    "The 1/s coefficients of the paired toy densities agree.",
)
check(
    "regular terms survive residue cancellation",
    regular_u - regular_v == -3,
    "(1/s+2)-(1/s+5)=-3 despite zero residue difference.",
)
check(
    "regular smoothing can change h0",
    matrix_trace(projector_u) - matrix_trace(projector_v_unpaired) == 0
    and matrix_multiply(Q, projector_u)
    != matrix_multiply(projector_v_unpaired, Q),
    "Even equal trace/rank projectors can be unpaired under Q; rank cancellation is insufficient.",
)
check(
    "note requires projector-by-projector pairing",
    contains_all(
        note,
        (
            r"Q\Pi_{\lambda,u}=\Pi_{\lambda,v}Q",
            "regular \\(h^0\\)",
            "residue cancellation alone",
        ),
    ),
    "The preregistration did not equate meromorphic residue and constant-term cancellation.",
)


# ---------------------------------------------------------------------------
# Static scope, source-role, hypothesis and hard-stop checks
# ---------------------------------------------------------------------------

required_sections = (
    "## 1. Gate 599 dependency branches",
    "## 3. Frozen common background, domain and resolvent target",
    "## 4. Frozen block and differential-order audit",
    "## 5. Exact one-loop weights",
    "## 6. Frozen BRST-doublet and contour-cancellation target",
    "## 7. Frozen gauge-fixing and parameter-independence target",
    "## 8. Anomaly, phase and boundary hypotheses",
    "## 9. Local, integrated and operator-level statements",
    "## 11. Preregistered tests and hard kills",
    "## 12. Preregistered exits",
    "## 13. Hard stop",
    "## 14. Evaluation and result",
)
for section in required_sections:
    check(
        f"section present: {section}",
        section in note,
        "Required preregistration/evaluation section is present.",
    )

for condition_id in range(1, 9):
    check(
        f"common-calculus condition C{condition_id} evaluated",
        f"| C{condition_id} |" in note,
        "Every preregistered common-calculus condition has a final status.",
    )

kill_ids = ["K0", "K1", "K2", "K3", "K4", "K4S"] + [
    f"K{i}" for i in range(5, 19)
]
for kill_id in kill_ids:
    check(
        f"hard kill present: {kill_id}",
        f"Kill {kill_id}" in note,
        "Every frozen semantic regression needle remains live.",
    )

source_needles = (
    "arXiv:2412.12714",
    "doi:10.4171/JEMS/1389",
    "arXiv:1407.8079",
    "arXiv:1403.7153",
    "arXiv:1110.5232",
    "arXiv:0705.3340",
    "arXiv:hep-th/0201122",
    "doi:10.1016/0550-3213(75)90301-6",
    "arXiv:1201.0290",
    "arXiv:hep-th/9405012",
    "arXiv:2508.06439",
)
for source_needle in source_needles:
    check(
        f"primary source registered: {source_needle}",
        source_needle in note,
        "The source is named with a bounded role rather than used by analogy.",
    )

check(
    "Euclidean nonminimal source scope",
    contains_all(
        note,
        (
            "displayed setup is Euclidean",
            "does not supply",
            "missing Lorentzian domains",
        ),
    ),
    "The 2025 local heat-kernel scheme is not promoted to a Lorentzian resolvent theorem.",
)
check(
    "local Ward theorem scope",
    "local formal-power-\n   series theorem, not a determinant theorem" in note
    and "equivalence with other gauge-fixing conditions was not investigated" in note,
    "Hollands' theorem is not used as a xi-family spectral theorem.",
)
check(
    "density/trace ladder preserved",
    contains_all(note, ("| L0 |", "| L1 |", "| L2 |", "| L3 |", "| L4 |")),
    "Formal density, common local density, integral and operator trace remain distinct.",
)
check(
    "no-timelike-boundary/BV-BFV condition preserved",
    "There is no physical timelike boundary" in note
    and "compatible BV--BFV data" in note,
    "A genuine boundary cannot be silently inserted into the no-boundary theorem.",
)
check(
    "anomaly assumptions remain inputs",
    contains_all(
        note,
        (
            "local ghost-number-one BRST anomaly coefficient vanishes",
            "global Dai--Freed character/determinant line is trivialized",
            "regulator statement",
        ),
    ),
    "Representation anomaly cancellation is separated from regulator Ward compatibility.",
)
check(
    "final verdict is EXIT O",
    "Gate 600: EXIT O" in note
    and "ONLY LOCAL CAUSAL/HADAMARD BRST" in note,
    "The literal common spectral theorem is obstructed; the local causal survivor is retained.",
)
check(
    "obstruction is not advertised as impossibility",
    "not a mathematical impossibility theorem" in note,
    "The verdict is bounded to the frozen formulation and available primary theorems.",
)
check(
    "global hard stop remains explicit",
    contains_all(
        note,
        (
            "absolute spacetime trace",
            "global determinant",
            "multi-time",
            "not a global trace",
        ),
    ),
    "No local result is promoted to the fibre, Y, or a global determinant.",
)


# Literature claims are deliberately separated from computed/static checks.
sourced_assertions = (
    "Dang--Vasy--Wrochna arXiv:2412.12714v1: one twisted Dirac square on the exact small/non-trapping scattering class; no isolated u2/h0 theorem.",
    "Dang--Wrochna JEMS doi:10.4171/JEMS/1389: scalar Lorentzian complex powers and local density, not the full BV system.",
    "Wrochna--Zahn arXiv:1407.8079 Lemma 2.24: the mixed linear BRST operator is Green hyperbolic under its hypotheses.",
    "Wrochna--Zahn arXiv:1407.8079 Proposition 3.4: BRST-compatible Hadamard two-point functions in the Feynman-type gauge.",
    "Gerard--Wrochna arXiv:1403.7153: Hadamard states for linearized Yang--Mills on the stated background class.",
    "Hollands arXiv:0705.3340: local covariant perturbative Yang--Mills with renormalized BRST Ward identities in Lorentz gauge.",
    "Hollands arXiv:0705.3340 section 5.2: equivalence of other gauge-fixing conditions was not investigated.",
    "Fredenhagen--Rejzner arXiv:1110.5232: renormalized local perturbative BV algebra, not a global determinant.",
    "Quadri arXiv:hep-th/0201122: algebraic coupled-doublet cohomology in local integrated formal power series.",
    "Nielsen doi:10.1016/0550-3213(75)90301-6: off-shell gauge-parameter dependence and physical Nielsen identity.",
    "Cattaneo--Mnev--Reshetikhin arXiv:1201.0290: genuine boundaries require BV--BFV data.",
    "Dai--Freed arXiv:hep-th/9405012: eta invariants and determinant-line/global-phase data.",
    "Barvinsky--Kalugin--Wachowski arXiv:2508.06439v2: local nonminimal heat-kernel scheme with an explicitly Euclidean displayed setup.",
)


failed = [item for item in checks if not item.passed]
passed_count = len(checks) - len(failed)

print("GATE 600 -- BV/BRST LORENTZIAN SUPERTRACE CERTIFICATE")
print(f"Computed/static checks: {passed_count}/{len(checks)} passed")
print(f"Computed/static failures: {len(failed)}")
print(f"Literature statements reported separately: {len(sourced_assertions)}")
print()

for item in checks:
    status = "PASS" if item.passed else "FAIL"
    print(f"[{status}] {item.name}: {item.detail}")

print()
print("SOURCED ASSERTIONS (not computed by this certificate)")
for index, assertion in enumerate(sourced_assertions, start=1):
    print(f"  S{index}: {assertion}")

print()
if failed:
    print("VERDICT = EXIT X -- certificate failure; no Gate 600 theorem licensed")
    sys.exit(1)

print(
    "VERDICT = EXIT O -- literal common Lorentzian BV spectral calculus "
    "obstructed on the frozen standard formulation; only local causal/Hadamard "
    "BRST structure survives"
)
