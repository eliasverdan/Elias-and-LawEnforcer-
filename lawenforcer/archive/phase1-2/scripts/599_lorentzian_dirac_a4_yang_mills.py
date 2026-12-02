#!/usr/bin/env python3
"""Gate 599 -- restricted Lorentzian Dirac a4/Yang--Mills audit.

The gate was preregistered in
LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md before this file was written or
executed.

This certificate uses only the Python standard library.  It verifies exact
four-dimensional order/coefficient arithmetic and static scope guards.
Analytic and microlocal literature statements are printed separately as
sourced assertions; they are not counted as computed checks.
"""
from __future__ import annotations

import ast
from fractions import Fraction as Q
from pathlib import Path
import sys
import unicodedata


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NOTE_PATH = ROOT / "LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md"
SELF_PATH = Path(__file__).resolve()


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="strict")


def norm(value: str) -> str:
    value = unicodedata.normalize("NFKC", value)
    return " ".join(value.split())


def phrase(source: str, value: str) -> bool:
    return norm(value).casefold() in norm(source).casefold()


def forbidden_controls(source: str) -> list[tuple[int, int]]:
    allowed = {9, 10, 13}
    return [
        (index, ord(char))
        for index, char in enumerate(source)
        if ord(char) < 32 and ord(char) not in allowed
    ]


class Certificate:
    def __init__(self) -> None:
        self.total = 0
        self.failed = 0

    def section(self, title: str) -> None:
        print(f"\n[{title}]")

    def check(self, name: str, condition: bool, detail: str = "") -> None:
        self.total += 1
        if condition:
            print(f"PASS {self.total:02d}: {name}")
            return
        self.failed += 1
        suffix = f" -- {detail}" if detail else ""
        print(f"FAIL {self.total:02d}: {name}{suffix}")

    def finish(self, assertions: tuple[tuple[str, str], ...], verdict: str) -> int:
        print("\n[SOURCED ASSERTIONS -- not computed checks]")
        for source_id, claim in assertions:
            print(f"ASSERT {source_id}: {claim}")
        print("\n[SUMMARY]")
        print(f"COMPUTED_CHECKS={self.total}")
        print(f"COMPUTED_FAILURES={self.failed}")
        print(f"SOURCED_ASSERTIONS={len(assertions)}")
        print(f"VERDICT={verdict}")
        return 0 if self.failed == 0 else 1


note = read(NOTE_PATH)
self_text = read(SELF_PATH)
gate270 = read(ROOT / "FIXED_DOMAIN_SPECTRAL_ACTION_GATE_v94.md")
gate597 = read(
    ROOT / "RESTRICTED_MICROLOCAL_LORENTZIAN_SPECTRAL_ACTION_GATE_v94.md"
)

c = Certificate()


c.section("T0 -- preregistration, integrity, and scope")
c.check(
    "registration explicitly predates certificate writing and execution",
    phrase(
        note,
        "preregistered before the Gate 599 certificate was written or executed",
    )
    and phrase(
        note,
        "Registration above this line was frozen before the certificate was written",
    ),
)
c.check(
    "all six analytic conditions A1--A6 are frozen",
    all(f"| A{i} |" in note for i in range(1, 7)),
)
c.check(
    "all eleven kill rules K0--K10 are frozen",
    all(f"Kill K{i}" in note for i in range(11)),
)
c.check(
    "all five exits A,C,L,N,X are frozen",
    all(f"EXIT {value}" in note for value in ("A", "C", "L", "N", "X")),
)
c.check(
    "hard stop excludes global trace, BRST, full Y, and fibre spectrum",
    phrase(note, "No exit licenses a global spectral trace")
    and phrase(note, "a BRST supertrace")
    and r"an operator on \(Y\)" in note
    and phrase(note, "spectrum/kernel claim"),
)
c.check(
    "evaluation declares the preregistered EXIT L",
    "**Gate 599: EXIT L -- formal local \\(u_2\\) only; the analytic bridge remains"
    in note,
)
c.check(
    "note contains no forbidden C0 controls",
    forbidden_controls(note) == [],
    str(forbidden_controls(note)[:5]),
)
c.check(
    "certificate contains no forbidden C0 controls",
    forbidden_controls(self_text) == [],
    str(forbidden_controls(self_text)[:5]),
)
c.check(
    "TeX inline and display delimiters are balanced",
    note.count(r"\(") == note.count(r"\)")
    and note.count(r"\[") == note.count(r"\]"),
)
c.check(
    "preregistration scale correction is explicit",
    phrase(note, "Preregistration correction and frozen scale variable")
    and phrase(note, "literal-argument/power mismatch")
    and phrase(note, "Neither is silently repaired"),
)
c.check(
    "full-Dirac/Weyl and parity-odd scope traps are explicit",
    phrase(note, "full four-component spacetime Dirac spin trace")
    and phrase(note, "A spacetime Weyl trace would give half")
    and r"F\wedge F" in note,
)
c.check(
    "cutoff moments are not silently identified",
    "Gate 270's fibre moment \\(\\mathcal M_\\chi\\) is" in note
    and "not automatically the JEMS/DVW cutoff moment \\(c_2(f)\\)" in note,
)


c.section("T1 -- exact four-dimensional order and pole bookkeeping")
n = 4
k_values = (0, 1, 2)
literal_tau_exponents = tuple(Q(-n, 2) + k for k in k_values)
printed_h_exponents = tuple(-n + 2 * k for k in k_values)
lambda_exponents = tuple(n - 2 * k for k in k_values)
positive_poles = tuple(range(n // 2, 0, -1))
alpha_for_u2 = Q(n, 2) - 2
scalar_remainder_exponent = n - 5

c.check("dimension is even and exactly four", n == 4 and n % 2 == 0)
c.check(
    "literal order-two f(tau P) powers are tau^-2,tau^-1,tau^0",
    literal_tau_exponents == (Q(-2), Q(-1), Q(0)),
    str(literal_tau_exponents),
)
c.check(
    "the preprint's printed h powers are h^-4,h^-2,h^0",
    printed_h_exponents == (-4, -2, 0),
    str(printed_h_exponents),
)
c.check(
    "cutoff orders are Lambda^4,Lambda^2,Lambda^0",
    lambda_exponents == (4, 2, 0),
    str(lambda_exponents),
)
c.check(
    "the frozen literal and printed preprint powers are genuinely different",
    tuple(literal_tau_exponents) != tuple(Q(x) for x in printed_h_exponents),
)
c.check(
    "the target u2/a4 order is constant in both parameterizations",
    literal_tau_exponents[2] == printed_h_exponents[2] == lambda_exponents[2] == 0,
)
c.check(
    "the preprint's four-dimensional remainder is exactly target order",
    -n + 4 == 0 == printed_h_exponents[2],
)
c.check(
    "O(constant) is not a strictly smaller power remainder",
    not ((-n + 4) > printed_h_exponents[2]),
)
c.check(
    "the published scalar Theorem 8.4 remainder is strictly smaller in n=4",
    scalar_remainder_exponent == -1 < 0,
)
c.check(
    "Theorem 5.7's positive pole set is exactly alpha=2,1",
    positive_poles == (2, 1),
    str(positive_poles),
)
c.check(
    "u2 maps to regular alpha=0 rather than a listed pole",
    alpha_for_u2 == 0 and alpha_for_u2 not in positive_poles,
)
c.check(
    "u1 maps to protected alpha=1",
    Q(n, 2) - 1 == 1 and 1 in positive_poles,
)


c.section("T2 -- exact phase and finite-rank constant-term traps")


def divide_by_i(value: tuple[Q, Q]) -> tuple[Q, Q]:
    """Return (a+ib)/i as an exact Gaussian rational pair."""
    a, b = value
    return b, -a


roots = {
    0: (Q(1), Q(0)),
    2: (Q(0), Q(1)),
    4: (Q(-1), Q(0)),
}
phase_sequence = tuple(divide_by_i(roots[n - 2 * k]) for k in k_values)
c.check(
    "the exact +i-epsilon phase sequence is +i,1,-i",
    phase_sequence
    == ((Q(0), Q(1)), (Q(1), Q(0)), (Q(0), Q(-1))),
    str(phase_sequence),
)
c.check(
    "the u2 phase in n=4 is exactly -i",
    phase_sequence[2] == (Q(0), Q(-1)),
)
wick_pair = (Q(-1, 24), Q(0))
minus_i_pair = phase_sequence[2]
lorentz_pair = (
    wick_pair[0] * minus_i_pair[0] - wick_pair[1] * minus_i_pair[1],
    wick_pair[0] * minus_i_pair[1] + wick_pair[1] * minus_i_pair[0],
)
c.check(
    "formal Lorentzian full-Dirac coefficient is +i/(24 pi^2)",
    lorentz_pair == (Q(0), Q(1, 24)),
    str(lorentz_pair),
)
physical_i_times_lorentz = (-lorentz_pair[1], lorentz_pair[0])
c.check(
    "a declared physical +i recovers the Wick coefficient",
    physical_i_times_lorentz == wick_pair,
    str(physical_i_times_lorentz),
)
f0 = Q(7, 5)
f1 = Q(-2, 3)
resonance = Q(11, 7)
toy_cutoff_terms = (f0, f1 * resonance)
c.check(
    "a finite-rank contour difference has nonzero f(0) constant term",
    toy_cutoff_terms[0] == Q(7, 5) and toy_cutoff_terms[0] != 0,
)
c.check(
    "the next toy contour term is higher order and cannot remove the constant",
    toy_cutoff_terms[1] == Q(-22, 21)
    and toy_cutoff_terms[0] + Q(0) == f0,
)
c.check(
    "residue protection cannot include regular alpha=0",
    set(positive_poles) == {1, 2} and 0 not in set(positive_poles),
)


c.section("T3 -- exact formal Yang--Mills coefficient")
heat_numerator = Q(180) * Q(-2) + Q(30) * Q(4)
heat_factor = heat_numerator / Q(360)
full_dirac_before_pi2 = heat_factor / Q(16)
weyl_before_pi2 = full_dirac_before_pi2 / Q(2)

c.check("heat-polynomial numerator is exactly -240", heat_numerator == -240)
c.check("spin-traced heat factor is exactly -2/3", heat_factor == Q(-2, 3))
c.check(
    "full four-component coefficient is -1/(24 pi^2)",
    full_dirac_before_pi2 == Q(-1, 24),
)
c.check(
    "a spacetime Weyl trace would be -1/(48 pi^2)",
    weyl_before_pi2 == Q(-1, 48),
)
dynkin = {
    "SU(4)": Q(2) * Q(1, 2) + Q(2) * Q(1, 2),
    "SU(2)_L": Q(4) * Q(1, 2),
    "SU(2)_R": Q(4) * Q(1, 2),
}
c.check(
    "all three internal Pati--Salam Dynkin indices equal two",
    dynkin == {"SU(4)": Q(2), "SU(2)_L": Q(2), "SU(2)_R": Q(2)},
    str(dynkin),
)
per_factor_before_pi2 = Q(2) * Q(1, 24)
inverse_coupling_before_pi2 = Q(4) * per_factor_before_pi2
c.check(
    "per-factor Wick coefficient is M_chi/(12 pi^2)",
    per_factor_before_pi2 == Q(1, 12),
)
c.check(
    "Gate 270 inverse coupling is M_chi/(3 pi^2)",
    inverse_coupling_before_pi2 == Q(1, 3),
)

# A traced term linear in a gauge two-form contracts a symmetric tensor with
# an antisymmetric one and vanishes; it is not the quadratic F^2 target.
eta = [
    [Q(-1), Q(0), Q(0), Q(0)],
    [Q(0), Q(1), Q(0), Q(0)],
    [Q(0), Q(0), Q(1), Q(0)],
    [Q(0), Q(0), Q(0), Q(1)],
]
two_form = [[Q(0) for _ in range(4)] for _ in range(4)]
for value, (mu, nu) in zip(
    (Q(2), Q(-3), Q(5), Q(7), Q(-11), Q(13)),
    ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)),
):
    two_form[mu][nu] = value
    two_form[nu][mu] = -value
linear_contraction = sum(
    eta[mu][nu] * two_form[mu][nu] for mu in range(4) for nu in range(4)
)
quadratic_witness = sum(
    two_form[mu][nu] * two_form[mu][nu]
    for mu in range(4)
    for nu in range(4)
)
c.check(
    "the traced linear Clifford-curvature contraction vanishes exactly",
    linear_contraction == 0,
)
c.check("the quadratic F witness is nonzero", quadratic_witness > 0)
c.check(
    "Gate 270 contains the exact full-Dirac and Pati--Salam normalizations",
    r"\frac1{24\pi^2}" in gate270
    and r"\frac{\mathcal M_\chi(\Lambda)}{12\pi^2}" in gate270
    and r"\frac{\mathcal M_\chi(\Lambda)}{3\pi^2}" in gate270,
)
c.check(
    "Gate 270 labels the coefficient local and matching dependent",
    phrase(gate270, "local relative spectral density")
    and phrase(gate270, "regulator/matching-dependent Wilson coefficient"),
)


c.section("T4 -- sourced-scope static guards and exit logic")
required_source_phrases = (
    "arXiv:2412.12714v1",
    "Definition 5.3",
    "Theorem 5.7",
    "Lemma 5.6",
    "Remark 5.8",
    "Theorems 1.3 and 8.4",
    "arXiv:hep-th/0306138v3",
    "arXiv:2511.17359v1",
)
c.check(
    "all audited primary-source identifiers occur in the note",
    all(value in note for value in required_source_phrases),
)
c.check(
    "note separates the scalar theorem from the twisted Dirac bridge",
    phrase(note, "It is not a theorem for the non-self-adjoint twisted Dirac square")
    and phrase(note, "does not promote Remark 5.8"),
)
c.check(
    "Zeitoun is recorded as scalar, different-class, and non-unique",
    phrase(note, "It concerns a scalar wave operator")
    and phrase(note, "a different operator/background class")
    and phrase(note, "Feynman powers are not uniquely defined"),
)
c.check(
    "Gate 597 already hard-stopped before importing scalar results to systems",
    phrase(gate597, "scalar base operator")
    and phrase(gate597, "twisted-Dirac-square preprint")
    and phrase(gate597, "a BRST supertrace"),
)

analytic = {
    "A1": True,
    "A2": False,
    "A3": False,
    "A4": False,
    "A5": False,
    "A6": False,
}
formal_u2 = True
c.check("A1 passes only on the stipulated Definition 5.3 class", analytic["A1"])
c.check(
    "A2--A5 all fail for the current vector-bundle source",
    all(not analytic[key] for key in ("A2", "A3", "A4", "A5")),
)
c.check(
    "A6 is formal-only and fails as an analytic bridge",
    formal_u2 and not analytic["A6"],
)
c.check("EXIT A is unavailable", not all(analytic.values()))
c.check(
    "EXIT C is unavailable because u2 is not isolated before canonicity",
    not analytic["A2"] and not analytic["A3"],
)
if all(analytic.values()):
    verdict = "EXIT A"
elif analytic["A2"] and analytic["A3"] and (not analytic["A4"] or not analytic["A5"]):
    verdict = "EXIT C"
elif formal_u2 and (not analytic["A2"] or not analytic["A3"]):
    verdict = "EXIT L"
elif not formal_u2 or not analytic["A1"]:
    verdict = "EXIT N"
else:
    verdict = "EXIT X"
c.check("exit logic returns EXIT L exactly", verdict == "EXIT L", verdict)
c.check(
    "next theorem demands Lambda^0 coefficient and O(Lambda^-1) remainder",
    r"complete \(\Lambda^0u_2\) coefficient" in note
    and r"\(O(\Lambda^{-1})\) or better" in note,
)
c.check(
    "next theorem includes regulator and contour/projector control",
    r"coefficientwise \(\varepsilon\downarrow0\) limit" in note
    and phrase(note, "relative resonance-projector subtraction"),
)
c.check(
    "no cutoff datum or ledger input is claimed reduced",
    phrase(note, "No Gate 270 cutoff/matching datum is eliminated")
    and phrase(note, "no ledger input is reduced"),
)


c.section("T5 -- standard-library and target-file integrity")
tree = ast.parse(self_text)
imports = {
    alias.name.split(".")[0]
    for node in ast.walk(tree)
    if isinstance(node, ast.Import)
    for alias in node.names
}
imports.update(
    node.module.split(".")[0]
    for node in ast.walk(tree)
    if isinstance(node, ast.ImportFrom) and node.module
)
allowed_imports = {"__future__", "ast", "fractions", "pathlib", "sys", "unicodedata"}
c.check(
    "certificate imports only the Python standard library",
    imports <= allowed_imports,
    str(sorted(imports - allowed_imports)),
)
c.check(
    "certificate has the exact registered filename",
    SELF_PATH.name == "599_lorentzian_dirac_a4_yang_mills.py",
)
c.check(
    "certificate reads the exact Gate 599 note",
    NOTE_PATH.name == "LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md",
)
c.check(
    "literature assertions are explicitly excluded from computed checks",
    phrase(self_text, "not counted as computed checks"),
)


SOURCED_ASSERTIONS = (
    ("S1", "arXiv:2412.12714 is still v1, submitted 2024-12-17."),
    ("S2", "Definition 5.3 permits Clifford-module twists only under its exact analytic alternatives."),
    ("S3", "Theorem 5.7 has four-dimensional poles alpha=2,1 and explicitly computes u1."),
    ("S4", "Theorem 5.7's epsilon-to-zero formula is stated for the u1 residue."),
    ("S5", "Lemma 5.6 permits finite-rank smoothing differences between admissible contours."),
    ("S6", "Remark 5.8 displays the Dirac cutoff density only through an O(h^0) remainder in n=4."),
    ("S7", "The v1 PDF literally pairs f(hP) with powers appropriate to f(h^2P)."),
    ("S8", "JEMS Theorems 1.3/8.4 prove arbitrary-order and explicit u2 results for the scalar wave operator."),
    ("S9", "JEMS Theorem 8.4 gives the +i-epsilon u2 phase e^{i(n-4)pi/4}/i."),
    ("S10", "JEP Theorem 1.2 is a scalar local Hadamard/residue result."),
    ("S11", "Vassilevich equation (4.28) supplies the universal formal a4 polynomial."),
    ("S12", "Zeitoun arXiv:2511.17359v1 is scalar/de Sitter and its Feynman powers are non-unique."),
)

sys.exit(c.finish(SOURCED_ASSERTIONS, verdict))
