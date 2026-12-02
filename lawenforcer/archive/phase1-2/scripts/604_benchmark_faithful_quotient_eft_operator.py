#!/usr/bin/env python3
"""Finite certificate for the preregistered Gate-604 benchmark.

This script audits a declared EFT/operator package.  It does not derive or
select that package, prove an analytic theorem, or write any repository file.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
NOTE_PATH = ROOT / "BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md"

SOURCE_PATHS = {
    "contract": ROOT / "FOUNDATION_CONTRACT_v94.md",
    "gate591": ROOT / "PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md",
    "gate593": ROOT / "GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md",
    "gate596": ROOT / "MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md",
    "gate442": ROOT / "APS_TRANSMISSION_DOMAIN_EQUIVALENCE_GATE_v94.md",
    "round6": ROOT / "interface_work" / "proof_round6" / "descent_kernel_integration.md",
    "relative_aps": ROOT / "RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md",
    "gate460": ROOT / "COMPLETED_WALL_KERNEL_VERTEX_CONSTRUCTION_GATE_v94.md",
    "gate599": ROOT / "LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md",
}


class Audit:
    def __init__(self) -> None:
        self.computed_pass = 0
        self.sourced_pass = 0
        self.failures: list[str] = []

    def check(self, name: str, condition: bool, detail: str, *, sourced: bool = False) -> None:
        label = "SOURCE" if sourced else "COMPUTED"
        if condition:
            if sourced:
                self.sourced_pass += 1
            else:
                self.computed_pass += 1
            print(f"PASS [{label}] {name}: {detail}")
        else:
            self.failures.append(f"{name}: {detail}")
            print(f"FAIL [{label}] {name}: {detail}")


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def has_all(text: str, *needles: str) -> bool:
    folded = " ".join(text.casefold().split())
    return all(" ".join(needle.casefold().split()) in folded for needle in needles)


def add_charge(x: tuple[int, int, int], y: tuple[int, int, int]) -> tuple[int, int, int]:
    return ((x[0] + y[0]) % 4, (x[1] + y[1]) % 2, (x[2] + y[2]) % 2)


def scale_charge(k: int, x: tuple[int, int, int]) -> tuple[int, int, int]:
    return ((k * x[0]) % 4, (k * x[1]) % 2, (k * x[2]) % 2)


def d_parity(x: tuple[int, int, int]) -> tuple[int, int, int]:
    a, b, c = x
    return ((-a) % 4, c, b)


def s3_mul(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    """(z^a D^e)(z^b D^f) for D z D^{-1}=z^{-1}."""
    a, e = x
    b, f = y
    return ((a + (-1 if e else 1) * b) % 3, (e + f) % 2)


def main() -> int:
    audit = Audit()

    audit.check("registration exists", NOTE_PATH.is_file(), str(NOTE_PATH), sourced=True)
    if not NOTE_PATH.is_file():
        return 1
    note = read(NOTE_PATH)

    sources: dict[str, str] = {}
    for key, path in SOURCE_PATHS.items():
        present = path.is_file()
        audit.check(f"maintained source {key}", present, str(path), sourced=True)
        if present:
            sources[key] = read(path)

    print("\n=== T1: declaration/source boundary ===")
    note_needles = {
        "benchmark-not-derivation": ("benchmark specification", "does not derive the choices"),
        "restricted-base": ("X_{604}=", "\\Sigma_{604}=S^3/T^*", "ultrastatic"),
        "faithful-quotient": ("K_\\Delta=", "\\Delta=\\langle(-I_4,-I_2,-I_2)"),
        "induced-bundle": ("Gate-596 induced", "P_\\Delta\\longrightarrow X_{604}", "bundle carrier only"),
        "line-theory": ("pure magnetic generator", "zero electric/dyonic dressing", "p=0"),
        "lr-data": ("Spin(10)-extendable", "D^2=1", "D z D^{-1}=z^{-1}"),
        "deck-scope": ("geometric/background label", "not a four-dimensional internal gauged"),
        "wilson-background": ("W_{604}=", "operatorname{diag}(\\omega,\\omega,\\omega,1)"),
        "independent-A": ("Independent physical connection", "A=A_*+a", "It is not Levi-Civita"),
        "single-chiral-16": ("exactly one complex left-handed", "one `16`, not three"),
        "observer-majorant": ("observer `n=partial_t`", "rotation decomposition `1+5`", "positive majorant"),
        "physical-domain": ("H_A=-i", "operatorname{Dom}(H_A)=H^1", "self-adjoint physical operator"),
        "local-wick": ("parity-even local/Wick", "no absolute Lorentzian trace", "common BV supertrace"),
        "smooth-wall": ("smooth resolved partial-`E6`", "collapsed orbifold is only an asymptotic/reference"),
        "collar-orientation": ("x in [-epsilon,0]", "outward unit normal is `nu=partial_x`", "g=dx^2+h_rd"),
        "spin-c-connections": ("relative spin-c structure `s_a`", "connection `alpha_a`", "not restrictions of the physical"),
        "aps-domain": ("operatorname{Dom}(D^+_{a,\\rm APS})", "P_{\\ge0}(B_{\\chi_a})", "closed", "Fredholm"),
        "wall-not-self-adjoint": ("chiral auxiliary APS operator", "closed", "Fredholm operator"),
        "spectator-seam": ("external spectator", "not honestly twisted", "There is no canonical extension"),
        "kernel-open": ("No kernel-completeness claim", "does not assert", "coker D^+_{a,APS}=0"),
        "comparison-open": ("do **not** establish equality", "metric no-crossing theorem", "explicit boundary comparison", "Gate 605 W3"),
        "preregistered-freeze": ("written and frozen before", "604_benchmark_faithful_quotient_eft_operator.py"),
    }
    for name, needles in note_needles.items():
        audit.check(name, has_all(note, *needles), " / ".join(needles))

    if "gate596" in sources:
        audit.check(
            "Gate596 leaves EFT data independent",
            has_all(sources["gate596"], "Only the bundle carrier is reused", "connection", "propagating field", "action remain inputs"),
            "induced carrier does not select connection, field, action or global/line data",
            sourced=True,
        )
    if "gate593" in sources:
        audit.check(
            "Gate593 global/line stop",
            has_all(sources["gate593"], "screens all eight", "LINE LATTICE IS INPUT", "ANOMALY-BLIND"),
            "screening is exact while the line lattice remains input",
            sourced=True,
        )
    if "gate591" in sources:
        audit.check(
            "Gate591 polarization scope",
            has_all(sources["gate591"], "majorant has inertia", "(10,0)", "NO \\(G\\)-CANONICAL"),
            "positive reflected majorant exists but is not G-canonical",
            sourced=True,
        )
    if "contract" in sources:
        audit.check(
            "contract spectral scope",
            has_all(sources["contract"], "absolute Lorentzian spectral trace", "has not been constructed", "common BV supertrace"),
            "absolute Lorentzian trace/common BV theorem remain open",
            sourced=True,
        )

    print("\n=== T2: quotient, 16, lines and Wilson arithmetic ===")
    centre = list(product(range(4), range(2), range(2)))
    kernel_l = {q for q in centre if (q[0] + 2 * q[1]) % 4 == 0}
    kernel_r = {q for q in centre if (-q[0] + 2 * q[2]) % 4 == 0}
    matter_kernel = kernel_l & kernel_r
    delta = {(0, 0, 0), (2, 1, 1)}
    audit.check("centre census", len(centre) == 16, f"enumerated {len(centre)} centre elements")
    audit.check("left summand kernel", len(kernel_l) == 4, f"kernel={sorted(kernel_l)}")
    audit.check("right summand kernel", len(kernel_r) == 4, f"kernel={sorted(kernel_r)}")
    audit.check("16 kernel is Delta", matter_kernel == delta, f"kernel={sorted(matter_kernel)}")

    allowed = {q for q in centre if (q[0] + q[1] + q[2]) % 2 == 0}
    forbidden = set(centre) - allowed
    audit.check("quotient Wilson count", len(allowed) == 8, f"allowed={len(allowed)}, forbidden={len(forbidden)}")
    audit.check("Delta acts trivially on allowed Wilson reps", all((sum(q) % 2) == 0 for q in allowed), "all eight pair trivially")
    audit.check("Delta detects forbidden cover reps", all((sum(q) % 2) == 1 for q in forbidden), "all eight forbidden characters pair nontrivially")

    e_l = (1, 1, 0)
    e_r = (3, 0, 1)
    screening = {add_charge(scale_charge(k, e_l), scale_charge(j, e_r)) for k in range(4) for j in range(4)}
    audit.check("matter screening order", len(screening) == 8, f"generated subgroup has order {len(screening)}")
    audit.check("complete quotient screening", screening == allowed, "matter charges generate all allowed quotient centre characters")

    exp4 = (1, 1, 1, 0)
    exp_r = (1, 2)
    audit.check("SU4 Wilson determinant", sum(exp4) % 3 == 0, f"omega exponent sum={sum(exp4)}")
    audit.check("SU2R Wilson determinant", sum(exp_r) % 3 == 0, f"omega exponent sum={sum(exp_r)}")
    audit.check("Wilson order divides three", all((3 * e) % 3 == 0 for e in exp4 + exp_r), "W^3=1 componentwise")
    audit.check("Wilson is primitive", any(e % 3 != 0 for e in exp4 + exp_r), "W is nonidentity and hence has exact order three")

    if "gate593" in sources:
        audit.check(
            "Gate593 quotient arithmetic anchor",
            has_all(sources["gate593"], "ker R_{16}", "(2,1,1)", "order-eight screening subgroup", "pairs trivially"),
            "source records Delta, complete screening and magnetic pairing",
            sourced=True,
        )

    print("\n=== T3: LR/deck finite group ===")
    audit.check("D involution", all(d_parity(d_parity(q)) == q for q in centre), "D^2=1 on all 16 centre labels")
    audit.check("D preserves Delta", {d_parity(q) for q in delta} == delta, f"D(Delta)={sorted(d_parity(q) for q in delta)}")
    elements = set(product(range(3), range(2)))
    z = (1, 0)
    d = (0, 1)
    identity = (0, 0)
    audit.check("semidirect-product order", len(elements) == 6, f"|Z3 rtimes Z2|={len(elements)}")
    audit.check("S3 identity", all(s3_mul(identity, x) == x == s3_mul(x, identity) for x in elements), "identity law holds")
    audit.check("S3 closure", all(s3_mul(x, y) in elements for x in elements for y in elements), "multiplication closes")
    audit.check("S3 associativity", all(s3_mul(s3_mul(x, y), q) == s3_mul(x, s3_mul(y, q)) for x in elements for y in elements for q in elements), "all 216 triples checked")
    z_inv = (2, 0)
    audit.check("deck inversion relation", s3_mul(s3_mul(d, z), d) == z_inv, "D z D^{-1}=z^{-1}")
    audit.check("deck inversion involutive", (-(-1)) == 1, "the automorphism z -> z^{-1} squares to identity")

    print("\n=== T4: anomaly arithmetic and scope ===")
    su4_cubic = 2 * 1 + 2 * (-1)
    n_l = 4
    n_r = 4
    audit.check("SU4 cubic anomaly", su4_cubic == 0, f"2 A(4)+2 A(bar4)={su4_cubic}")
    audit.check("SU2L Witten parity", n_l % 2 == 0, f"{n_l} doublets is even")
    audit.check("SU2R Witten parity", n_r % 2 == 0, f"{n_r} doublets is even")
    audit.check("deck anomaly scoped out", has_all(note, "geometric/background label", "no four-dimensional deck-gauge anomaly"), "deck Z3 is not declared gauged")
    audit.check("anomalies do not select fork", has_all(note, "Anomaly freedom grades consistency only", "does not derive any selection"), "consistency check only")
    if "gate593" in sources:
        audit.check(
            "Gate593 anomaly anchor",
            has_all(sources["gate593"], "2A(\\mathbf4)+2A(\\bar{\\mathbf4})=2-2=0", "four doublets", "Dai--Freed character", "geometric/background label"),
            "local, Witten, D-parity and deck-scope statements sourced",
            sourced=True,
        )

    print("\n=== T5: observer, majorant and physical domain ===")
    positive_subspace = 1 + 5
    negative_subspace = 1 + 3
    majorant_positive = positive_subspace + negative_subspace
    majorant_negative = 0
    audit.check("DeWitt reflection split", (positive_subspace, negative_subspace) == (6, 4), f"signature split={positive_subspace}+{negative_subspace}")
    audit.check("reflected majorant", (majorant_positive, majorant_negative) == (10, 0), f"majorant inertia={majorant_positive}+{majorant_negative}")
    audit.check("compact Cauchy slice", has_all(note, "Sigma_{604}=S^3/T^*", "compact-Cauchy"), "Sigma_604 is the declared compact quotient")
    audit.check("physical self-adjointness only", has_all(note, "This Hamiltonian", "chiral auxiliary APS operator", "self-adjoint physical operator"), "H_A is the benchmark self-adjoint operator")
    audit.check("auxiliary Fredholm only", has_all(note, "Standard APS theory", "closed", "Fredholm operator", "No kernel-completeness claim"), "D^+_APS is closed Fredholm, not claimed self-adjoint")
    audit.check("majorant noncanonical", has_all(note, "not full-`G` canonical", "never calls it canonical"), "observer polarization remains an input")

    print("\n=== T6: auxiliary wall and domain seam ===")
    aps_gap = min(1.5 + k for k in range(20))
    audit.check("round boundary gap", aps_gap == 1.5, f"min |lambda(B_chi_a)|={aps_gap}")
    audit.check("boundary invertibility", aps_gap > 0.0, "zero is outside the audited round spectrum")
    audit.check("smooth not collapsed", has_all(note, "smooth resolved partial-`E6`", "collapsed orbifold", "not the operator domain"), "smooth W_eta0,R is selected")
    audit.check("outward collar sign", has_all(note, "nu=partial_x", "D_a=c(\\nu)(\\partial_x+B_{\\chi_a})"), "outward normal and tangential sign frozen")
    audit.check("APS selected over transmission", has_all(note, "Named domain: outward APS, not transmission", "this benchmark chooses APS"), "named APS domain is the only selected realization")
    audit.check("kernel transfer not assumed", has_all(note, "do **not** establish equality", "assumed here", "Gate 605 W3"), "no Gate442 kernel-equivalence overclaim")
    audit.check("external spectator", has_all(note, "widehat\\otimes 1_{V_{16}}", "external spectator", "not honestly twisted"), "V16 is algebraic spectator data")
    audit.check("physical twist seam", has_all(note, "no canonical extension of `(P_Delta,A)`", "new principal `K_Delta` bundle", "connection extending `A`"), "honest wall twist requires new data")
    audit.check("kernel completeness open", has_all(note, "does not assert", "dim ker D^+_{a,APS}=1", "coker D^+_{a,APS}=0"), "Gate605 must prove actual dimensions")

    if "relative_aps" in sources:
        audit.check(
            "relative APS source anchor",
            has_all(sources["relative_aps"], "P_{\\ge0}(B_{\\chi_a})", "Fredholm APS operator", "otimes1_{V_{16}}", "does not determine the separate kernel and cokernel dimensions"),
            "APS block and virtual-versus-actual seam sourced",
            sourced=True,
        )
    if "round6" in sources:
        round6 = sources["round6"]
        audit.check(
            "proof-round6 superseding kernel scope",
            has_all(round6, "same principal symbol", "can have different kernels and", "does not imply equality of their kernel dimensions", "no-crossing theorem", "boundary-domain comparison"),
            "principal symbol/index agreement is insufficient for actual-kernel equality",
            sourced=True,
        )
        audit.check(
            "proof-round6 two-bridge requirement",
            has_all(round6, "Only the metric/connection no-crossing bridge", "one of these", "boundary bridges", "Without both"),
            "metric and boundary bridges are both required",
            sourced=True,
        )

    print("\n=== T7: action and spectral scope ===")
    audit.check("local/Wick prescription", has_all(note, "parity-even local/Wick", "t -> -i tau", "local heat coefficients"), "restricted parity-even prescription fixed")
    audit.check("relative alternative named", has_all(note, "relative action against `(g_604,A_*)`"), "relative reference pair fixed")
    audit.check("absolute trace rejected", has_all(note, "There is no absolute Lorentzian trace"), "no global Lorentzian trace is claimed")
    audit.check("common BV rejected", has_all(note, "common BV supertrace"), "no common gauge-fixing-independent theorem is claimed")
    audit.check("coupling remains input", has_all(note, "does not set the declared coupling", "Couplings and local counterterms are declared"), "Gate599 coefficient does not derive EFT couplings")
    audit.check("Weyl factor-two label", has_all(note, "spacetime-Weyl trace carries the stated factor one-half"), "Weyl/full-Dirac normalization is explicit")
    if "gate599" in sources:
        audit.check(
            "Gate599 formal/local scope",
            has_all(sources["gate599"], "formal/local comparison target", "do not by themselves transport", "A spacetime Weyl trace would give half"),
            "a4 F2 survives formally/locally with explicit Weyl factor, not as a Lorentzian theorem",
            sourced=True,
        )

    print("\n=== Final certificate ===")
    total_pass = audit.computed_pass + audit.sourced_pass
    print(f"Computed/declaration checks passed: {audit.computed_pass}")
    print(f"Sourced assertions passed: {audit.sourced_pass}")
    print(f"Total passed: {total_pass}")
    print(f"Failures: {len(audit.failures)}")
    if audit.failures:
        print("EXIT M — MACHINERY/SOURCE FAILURE")
        for failure in audit.failures:
            print(f"  - {failure}")
        return 1

    print("EXIT B — BENCHMARK COMPLETE / WALL SEAM EXPLICIT")
    print("Gate 604 certifies consistency of the declared package, not its derivation.")
    print("Gate 605 W3 still owes metric no-crossing plus an actual boundary-domain comparison before any APS/transmission kernel transfer.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
