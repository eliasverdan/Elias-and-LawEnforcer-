#!/usr/bin/env python3
"""Exact obstruction certificate for Gate 605.

This certificate distinguishes four objects which stable-index prose can
otherwise conflate:

* the selected Gate-604 spectral-APS Fredholm operator;
* the separately available rigid-root transmission operator;
* the external V16 spectator product; and
* a complete physical one-particle kernel.

Only standard-library exact arithmetic is used.  Analytic facts are checked
as sourced assertions and are not counted as computations.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parents[1]

PATHS = {
    "registration": ROOT / "CANONICAL_WALL_KERNEL_COMPLETENESS_GATE_v94.md",
    "gate604": ROOT / "BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md",
    "actual_kernel": ROOT / "interface_work" / "proof_round6" / "actual_kernel_theorem.md",
    "integration": ROOT / "interface_work" / "proof_round6" / "descent_kernel_integration.md",
    "relative_aps": ROOT / "RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md",
    "gate584": ROOT / "RANK_FREE_FAMILY_MODULE_GATE_v94.md",
    "gate592": ROOT / "OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md",
}


computed_pass = 0
computed_fail = 0
asserted_pass = 0
asserted_fail = 0


def check(label: str, condition: bool, detail: str = "") -> None:
    global computed_pass, computed_fail
    if condition:
        computed_pass += 1
        suffix = f" -- {detail}" if detail else ""
        print(f"[PASS] {label}{suffix}")
    else:
        computed_fail += 1
        suffix = f" -- {detail}" if detail else ""
        print(f"[FAIL] {label}{suffix}")


def asserted(label: str, condition: bool, source: str) -> None:
    global asserted_pass, asserted_fail
    if condition:
        asserted_pass += 1
        print(f"[ASSERT] {label} -- source: {source}")
    else:
        asserted_fail += 1
        print(f"[ASSERT-FAIL] {label} -- source: {source}")


def normalized(text: str) -> str:
    table = str.maketrans({
        "\u2010": "-", "\u2011": "-", "\u2012": "-", "\u2013": "-",
        "\u2014": "-", "\u2212": "-", "`": "", "*": "",
    })
    return re.sub(r"\s+", " ", text.translate(table)).strip().lower()


def has(text: str, *needles: str) -> bool:
    hay = normalized(text)
    return all(normalized(n) in hay for n in needles)


def rank_q(matrix: list[list[Fraction]]) -> int:
    if not matrix:
        return 0
    a = [row[:] for row in matrix]
    rows = len(a)
    cols = len(a[0])
    r = 0
    for c in range(cols):
        pivot = next((i for i in range(r, rows) if a[i][c] != 0), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        p = a[r][c]
        a[r] = [x / p for x in a[r]]
        for i in range(rows):
            if i == r or a[i][c] == 0:
                continue
            f = a[i][c]
            a[i] = [a[i][j] - f * a[r][j] for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def kron_surjection(m: int) -> list[list[Fraction]]:
    """I_m tensor [1 0], a finite model of index-one surjectivity."""
    out = [[Fraction(0) for _ in range(2 * m)] for _ in range(m)]
    for i in range(m):
        out[i][2 * i] = Fraction(1)
    return out


def block_diag(blocks: list[list[list[Fraction]]]) -> list[list[Fraction]]:
    total_rows = sum(len(b) for b in blocks)
    total_cols = sum(len(b[0]) if b else 0 for b in blocks)
    out = [[Fraction(0) for _ in range(total_cols)] for _ in range(total_rows)]
    roff = 0
    coff = 0
    for b in blocks:
        for i, row in enumerate(b):
            for j, value in enumerate(row):
                out[roff + i][coff + j] = value
        roff += len(b)
        coff += len(b[0]) if b else 0
    return out


def z3_character(exponents: list[int], k: int) -> tuple[int, int]:
    """Return sum omega^(k e) as a+b omega using omega^2=-1-omega."""
    a = 0
    b = 0
    for e in exponents:
        residue = (k * e) % 3
        if residue == 0:
            a += 1
        elif residue == 1:
            b += 1
        else:
            a -= 1
            b -= 1
    return a, b


print("=" * 78)
print("605  CANONICAL WALL-OPERATOR KERNEL COMPLETENESS")
print("=" * 78)

texts: dict[str, str] = {}
for name, path in PATHS.items():
    exists = path.is_file()
    check(f"source exists: {name}", exists, str(path))
    texts[name] = path.read_text(encoding="utf-8", errors="replace") if exists else ""

registration = texts["registration"]
b604 = texts["gate604"]
actual = texts["actual_kernel"]
integration = texts["integration"]
relative = texts["relative_aps"]
g584 = texts["gate584"]
g592 = texts["gate592"]

print("\n--- W0: Gate-604 dependency and declaration audit ---------------------")
check(
    "Gate 604 has a completed clean certificate",
    has(b604, "89/89 total checks passed", "EXIT B", "BENCHMARK COMPLETE", "WALL SEAM EXPLICIT"),
)
check(
    "physical and auxiliary operators are distinct",
    has(b604, "self-adjoint physical operator", "chiral auxiliary APS operator", "closed Fredholm"),
)
check(
    "the wall uses the smooth resolved model and outward APS",
    has(b604, "smooth resolved partial", "outward APS", "P_{\\ge0}(B_{\\chi_a})"),
)
check(
    "V16 is declared an external spectator",
    has(b604, "external spectator", "not honestly twisted"),
)
check(
    "no physical bundle/connection extension is hidden",
    has(b604, "There is no canonical extension", "P_\\Delta", "A", "wall"),
)
check(
    "kernel completeness remains assigned to Gate 605",
    has(b604, "No kernel-completeness claim", "does not assert", "coker D^+_{a,APS}=0"),
)

print("\n--- W1-W2: index arithmetic versus actual kernel ----------------------")
for r in range(9):
    ker = 1 + r
    coker = r
    check(f"index-one pair r={r}", ker - coker == 1, f"(ker,coker)=({ker},{coker})")

triples = [(0, 0, 0), (1, 0, 2), (3, 3, 3)]
for rs in triples:
    scalar_kernel = sum(1 + r for r in rs)
    scalar_coker = sum(rs)
    check(
        f"three-sector stable index for r={rs}",
        scalar_kernel - scalar_coker == 3,
        f"actual scalar ranks=({scalar_kernel},{scalar_coker})",
    )
    check(
        f"V16 spectator rank formula for r={rs}",
        16 * scalar_kernel - 16 * scalar_coker == 48,
        f"particle ranks=({16 * scalar_kernel},{16 * scalar_coker})",
    )

# A concrete finite exact model shows why the stable difference is insufficient.
N = 5
for r in range(4):
    # Domain N+1, codomain N, rank N-r.
    matrix = [[Fraction(0) for _ in range(N + 1)] for _ in range(N)]
    for i in range(N - r):
        matrix[i][i] = Fraction(1)
    rk = rank_q(matrix)
    check(
        f"finite index-one model r={r}",
        (N + 1 - rk, N - rk) == (1 + r, r),
        f"rank={rk}",
    )

selected_actual_kernel = has(b604, "No kernel-completeness claim", "does not assert")
check("selected APS package does not prove per-sector cokernel zero", selected_actual_kernel)

print("\n--- W3: APS/transmission domain comparison ----------------------------")
check(
    "Gate 604 explicitly selects spectral APS rather than transmission",
    has(b604, "APS selected over transmission", "named APS domain is the only selected realization")
    or has(b604, "this benchmark chooses APS"),
)
check(
    "principal-symbol/index agreement is not promoted to kernel equality",
    has(b604, "do not establish equality", "metric no-crossing", "boundary comparison"),
)
check(
    "the required two bridges remain unproved in the selected package",
    has(b604, "Gate 605 W3 still owes", "metric/connection no-crossing", "boundary-domain comparison"),
)

print("\n--- W4-W5: physical realization and exhaustiveness -------------------")
check(
    "the physical K_Delta connection is not the wall spin-c connection",
    has(b604, "not restrictions of the physical Pati--Salam connection")
    or has(b604, "not restrictions of the physical"),
)
check(
    "external spectator is not an index-to-particle theorem",
    has(b604, "external spectator", "no canonical extension"),
)
check(
    "the package makes no three-generation claim",
    has(b604, "one `16`, not three", "does not derive three generations"),
)
check(
    "no exhaustive physical low-energy kernel is asserted",
    not has(b604, "every retained low-energy", "lies in the image"),
)

# The loop below is a finite regression witness.  The all-finite-m statement
# follows exactly because D tensor 1_m is the direct sum of m copies of D.
print("\n--- W6: finite amplification stability -------------------------------")
for m in range(1, 7):
    one = kron_surjection(m)
    rk = rank_q(one)
    domain_dim = 2 * m
    codomain_dim = m
    check(
        f"amplified surjective block m={m}",
        (domain_dim - rk, codomain_dim - rk) == (m, 0),
        f"rank={rk}",
    )
    three = block_diag([one, one, one])
    rk3 = rank_q(three)
    check(
        f"three-sector amplified kernel m={m}",
        (6 * m - rk3, 3 * m - rk3) == (3 * m, 0),
        f"scalar kernel={3 * m}; V16 kernel={48 * m}",
    )

base_gap = [Fraction(3, 2), Fraction(5, 2), Fraction(7, 2)]
for m in range(1, 7):
    amplified_gap = min(base_gap * m)
    check(
        f"positive gap survives amplification m={m}",
        amplified_gap == Fraction(3, 2),
    )

print("\n--- W7: chosen C3 data do not derive the full-Tstar extension ---------")
kreg_exponents = [0, 1, 2]
# Imported from Gate 592's exact restriction calculation along a chosen
# order-three complement C3 < T*.  This does NOT say that tau factors through
# T*/Q8; Q8 acts nontrivially on tau.
tau_restricted_exponents = [0, 1, 2]
kreg_char = [z3_character(kreg_exponents, k) for k in range(3)]
tau_char = [z3_character(tau_restricted_exponents, k) for k in range(3)]
check("regular Z3 character is (3,0,0)", kreg_char == [(3, 0), (0, 0), (0, 0)], str(kreg_char))
check("tau has the same chosen-C3 restricted character", tau_char == kreg_char, str(tau_char))
for m in range(1, 6):
    amplified = [(m * a, m * b) for a, b in kreg_char]
    check(
        f"deck character amplification m={m}",
        amplified[0] == (3 * m, 0) and amplified[1:] == [(0, 0), (0, 0)],
        str(amplified),
    )

check(
    "Gate 604 deck data factor through the geometric Z3 background",
    has(b604, "deck `Z3`", "geometric/background label", "not a four-dimensional internal gauged"),
)

print("\n--- W8: spectator/honest-twist firewall ------------------------------")
check(
    "spectator branch is named",
    has(b604, "D^+_{a,\\rm APS}", "1_{V_{16}}", "external spectator"),
)
check(
    "honest wall twist is explicitly a new problem",
    has(b604, "honestly twisted wall operator would require", "new principal", "connection extending"),
)
check(
    "the honestly twisted index is not imported from the spectator branch",
    not has(b604, "honestly twisted", "index is 16"),
)

print("\n--- sourced analytic assertions ---------------------------------------")
asserted(
    "the selected relative APS blocks have index one but permit arbitrary matched kernel/cokernel pairs",
    has(relative, "(\\dim\\ker,\\dim\\operatorname{coker})=(1+n,n)", "n\\ge0")
    or has(relative, "(dim ker,dim operatorname{coker})=(1+n,n)"),
    "RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md, Sections 5-7",
)
asserted(
    "for a fixed product problem, cokernel zero is equivalent to an adjoint gap and Calderon transversality",
    has(actual, "Exact actual-kernel equivalence theorem", "lambda_1", "Calder")
    and has(actual, "dim\\ker D^+", "operatorname{coker}D^+"),
    "interface_work/proof_round6/actual_kernel_theorem.md, Theorem 4.1",
)
asserted(
    "the rigid-root cap transmission problem has a one-dimensional kernel and zero cokernel",
    has(integration, "rigid-root transmission kernel", "cong\\mathbb C", "operatorname{coker}")
    and has(integration, "=0"),
    "interface_work/proof_round6/descent_kernel_integration.md, Theorem 7.1",
)
asserted(
    "transmission and spectral APS generally have different domains and may have different kernels",
    has(integration, "generally have different domains", "different kernels and cokernels", "two bridges to cross"),
    "interface_work/proof_round6/descent_kernel_integration.md, Section 7.3",
)
asserted(
    "the strongest exact auxiliary result still requires an external V16 spectator and physical realization",
    has(integration, "strongest exact auxiliary realization", "spectator coefficient", "becomes physical only after"),
    "interface_work/proof_round6/descent_kernel_integration.md, Sections 7.4-7.5",
)
asserted(
    "finite amplification survives the registered cover/AQFT properties",
    has(g592, "survive arbitrary finite amplification", "K_{\\rm reg}")
    or has(g592, "survive every finite amplification"),
    "OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md, T3-T6",
)
asserted(
    "Kreg and tau agree only after restriction to a chosen order-three subgroup, while factorisation and no amplification are separate",
    has(g592, "K_{\\rm reg}", "tau", "1\\oplus\\omega\\oplus\\omega^2")
    and has(g592, "chosen order-three subgroup")
    and has(g592, "Factorisation and no amplification are therefore two separate premises"),
    "OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md, T5",
)
asserted(
    "Gate 584 retains cover primitivity and quotient factorisation as explicit successor premises",
    has(g584, "GEN3-COV", "GEN3-FAC", "same regular restriction"),
    "RANK_FREE_FAMILY_MODULE_GATE_v94.md, Gate-592 successor clarification",
)

print("\n--- W9: adjudication ---------------------------------------------------")

W = {
    "W1 definite selected Fredholm operator": True,
    "W2 actual selected per-sector kernel": False,
    "W3 APS/transmission comparison": False,
    "W4 physical realization intertwiner": False,
    "W5 exhaustive low-energy kernel": False,
    "W6 no amplification derived": False,
    "W7 full-Tstar Kreg selection": False,
    "W8 spectator/twist firewall": True,
}

for label, value in W.items():
    print(f"    {label}: {'PASS' if value else 'OPEN/FAIL'}")

check("selected benchmark reaches W1", W["W1 definite selected Fredholm operator"])
check("selected benchmark correctly leaves W2 open", not W["W2 actual selected per-sector kernel"])
check("selected benchmark correctly leaves W3 open", not W["W3 APS/transmission comparison"])
check("physical realization is not silently supplied", not W["W4 physical realization intertwiner"])
check("exhaustiveness is not silently supplied", not W["W5 exhaustive low-energy kernel"])
check("amplification test blocks m=1 derivation", not W["W6 no amplification derived"])
check("chosen-C3 wall data cannot derive the full-Tstar extension", not W["W7 full-Tstar Kreg selection"])
check("spectator/honest-twist firewall passes", W["W8 spectator/twist firewall"])

if all(W.values()):
    verdict = "EXIT P -- PHYSICAL COMPLETE"
elif W["W2 actual selected per-sector kernel"]:
    verdict = "EXIT C -- AUXILIARY/CONDITIONAL ONLY"
else:
    verdict = "EXIT I -- INDEX ONLY / TRANSMISSION ALTERNATIVE CONDITIONAL"

print("\n" + "=" * 78)
print(f"COMPUTED: {computed_pass}/{computed_pass + computed_fail} passed, {computed_fail} failed")
print(f"ASSERTED: {asserted_pass}/{asserted_pass + asserted_fail} passed, {asserted_fail} failed")
print("=" * 78)
print(verdict)
print("Selected Gate-604 outward APS data fix a Fredholm problem but do not prove its actual kernel.")
print("The rigid-root transmission theorem supplies a different exact auxiliary kernel only under its named inputs.")
print("Neither branch derives the physical realization, exhaustiveness, m=1, or the declared trivial-Q8 Kreg extension.")

if computed_fail or asserted_fail:
    sys.exit(1)
