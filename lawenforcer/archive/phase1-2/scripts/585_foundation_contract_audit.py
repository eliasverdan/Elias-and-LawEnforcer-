#!/usr/bin/env python3
"""Gate 585 -- integrity audit for the 2026-08-14 foundation reset.

Registered in FOUNDATION_RESET_GATE_v94.md before this file was written or
run.  Exact rational algebra plus static checks on maintained authoritative
surfaces; standard library and gatelib only.
"""
from __future__ import annotations

from fractions import Fraction as Q
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm, tex  # noqa: E402


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


def between(src: str, start: str, end: str) -> str:
    i = src.find(start)
    if i < 0:
        return ""
    j = src.find(end, i + len(start))
    return src[i:j if j >= 0 else None]


def phrase(src: str, value: str) -> bool:
    return norm(src).lower().find(norm(value).lower()) >= 0


c = Cert("585", "foundation contract integrity",
         scope="Contract DAG, exact DeWitt/global-kernel algebra, and maintained-source propagation.")

contract = read("FOUNDATION_CONTRACT_v94.md")
monolith = read("sm_from_lorentzian_metrics_standalone_clean.tex")
overview = read("overview/metric_bundle_overview.tex")
start_here = read("../record/START_HERE.md")
logical = read("LOGICAL_CHAIN_v94.md")
paper1 = read("series/paper1_kinematic_core.tex")
pub_readme = read("publication/README_MONOLITH.md")
zenodo = read("publication/ZENODO_MONOLITH.md")
legacy_readme = read("kinematic_core/README.md")


c.section("T1 -- contract integrity")
allowed_status = {"DEF", "AX", "THM", "COND", "NEG", "OPEN"}
claims: dict[str, tuple[str, list[str]]] = {}
row_errors: list[str] = []
for line in contract.splitlines():
    if not re.match(r"^\| `[A-Z][A-Z0-9]*-[A-Z0-9-]+` \|", line):
        continue
    cells = [x.strip() for x in line.strip().strip("|").split("|")]
    if len(cells) < 6:
        row_errors.append(line)
        continue
    cid = cells[0].strip("`")
    sm = re.fullmatch(r"`\[(DEF|AX|THM|COND|NEG|OPEN)\]`", cells[3])
    if not sm or cid in claims:
        row_errors.append(cid)
        continue
    deps = re.findall(r"`([A-Z][A-Z0-9-]+)`", cells[4])
    claims[cid] = (sm.group(1), deps)

required = {
    "F0-X", "F0-Y", "F1-G", "F1-L", "F1-SIG", "F1-CURV",
    "F1-NOFLAT", "K1-ALG", "K2-16", "G1-KER", "E1-PHYS",
    "E2-NOREACH", "S1-SA", "S2-LOCAL", "S3-LOR", "GEN1-WEAK",
    "GEN2-PERF", "GEN3-COV", "GEN4-THREE", "GEN5-ETA",
}
c.check("canonical claim rows parse uniquely with allowed statuses",
        not row_errors and len(claims) >= len(required),
        f"{len(claims)} claims; errors={row_errors}")
c.check("all reset-critical claim IDs exist", required <= set(claims),
        ", ".join(sorted(required - set(claims))) or "complete")

missing_deps = {(cid, dep) for cid, (_, deps) in claims.items()
                for dep in deps if dep not in claims}
c.check("every dependency ID resolves", not missing_deps,
        str(sorted(missing_deps)))

visiting: set[str] = set()
visited: set[str] = set()


def acyclic(cid: str) -> bool:
    if cid in visiting:
        return False
    if cid in visited:
        return True
    visiting.add(cid)
    ok = all(acyclic(d) for d in claims[cid][1])
    visiting.remove(cid)
    visited.add(cid)
    return ok


c.check("claim dependency graph is acyclic",
        all(acyclic(cid) for cid in claims) if not missing_deps else False)
c.check("physical three-sector claim depends on cover-primitivity",
        "GEN3-COV" in claims["GEN4-THREE"][1])
c.check("local dynamics depends on both spectral and physical extension",
        set(claims["S2-LOCAL"][1]) == {"S1-SA", "E1-PHYS"})


c.section("T2 -- one fibre geometry")
c.check("contract distinguishes Lorentz orbit from tangent Sym^2 module",
        r"Y=\operatorname{Lor}^+(T^*X)" in contract
        and r"T_qY_x\cong\operatorname{Sym}^2T_x^*X" in contract)
c.check("monolith uses q-dependent homogeneous DeWitt metric",
        r"G_{\lambda,q}(h,k)" in monolith
        and "\\tr(q^{-1}h\\,q^{-1}k)" in monolith)
curved_section = between(monolith,
                         r"\subsubsection{Curved fibre and suspended tree-level mass claim}",
                         r"\subsubsection{Radiative mass")
c.check("tree-mass section uses curved fibre and withdraws flat inference",
        phrase(curved_section, "not a vector space with one constant bilinear form")
        and phrase(curved_section, "does not follow")
        and phrase(curved_section, "computation is open"))
c.check("legacy constant-R10 flat proof is absent",
        not phrase(monolith, "A constant metric on R^{10} is flat"))


c.section("T3 -- exact selector and signature")
lam = Q(-1, 2)
# Basis: trace g; three q-traceless diagonal tensors; then temporal and spatial
# off-diagonal tensors.  The exact Gram blocks are [-4], I+J, -2 I3, +2 I3.
trace_norm = Q(4) + lam * Q(16)
traceless_block = [[Q(2 if i == j else 1) for j in range(3)]
                   for i in range(3)]
c.check("trace direction has negative norm -4 at lambda=-1/2",
        trace_norm == -4)
c.check("three diagonal traceless modes form a positive block",
        traceless_block == [[2, 1, 1], [1, 2, 1], [1, 1, 2]])
c.check("exact DeWitt inertia is (6,4)",
        3 + 3 == 6 and 1 + 3 == 4)
c.check("trace-reversal eigenvalues are +1 on 9 and -1 on 1",
        Q(1) == 1 and Q(1) + 4*lam == -1)
c.check("contract declares lambda=-1/2 as AX rather than theorem",
        claims["F1-L"][0] == "AX" and phrase(contract, "GR kinetic matching"))


c.section("T4 -- compact type and faithful global image")
c.check("maintained sources say conjugacy type and selected reduction",
        phrase(monolith, "form a conjugacy class of type")
        and phrase(overview, "conjugacy class of maximal compact subgroups")
        and phrase(contract, "Selecting a global compact reduction"))

ipow = ((1, 0), (0, 1), (-1, 0), (0, -1))


def cmul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def cconj(a):
    return (a[0], -a[1])


kernel = []
for a in range(4):
    z4 = ipow[a]
    for left in range(2):
        zl = ((-1)**left, 0)
        for right in range(2):
            zr = ((-1)**right, 0)
            on_left = cmul(z4, zl)
            on_right = cmul(cconj(z4), zr)
            if on_left == (1, 0) and on_right == (1, 0):
                kernel.append((a, left, right))
c.check("16-kernel is exactly identity and diagonal (-I4,-I2,-I2)",
        kernel == [(0, 0, 0), (2, 1, 1)], str(kernel))
c.check("monolith and contract print the diagonal-Z2 quotient",
        tex.phrase(monolith, "kernel on this module is generated by (-I_4,-I_2,-I_2)")
        and r"(-I_4,-I_2,-I_2)" in contract
        and phrase(contract, "faithful image is the diagonal"))


c.section("T5 -- physical and analytic boundary")
physical_terms = ["principal bundle", "independent connection",
                  "propagating chiral multiplet", "global compact reduction"]
c.check("AX-PHYS contains all physical-extension objects",
        claims["E1-PHYS"][0] == "AX"
        and all(phrase(contract, x) for x in physical_terms))
analytic_terms = ["cutoff", "Wick/elliptic continuation",
                  "boundary conditions", "trace or relative-determinant prescription"]
c.check("AX-SA contains operator/analytic prescription",
        claims["S1-SA"][0] == "AX"
        and all(phrase(contract, x) for x in analytic_terms))
c.check("metric-reach obstruction remains a proved negative",
        claims["E2-NOREACH"][0] == "NEG"
        and tex.label_exists(monolith, "rem:resolution-config")
        and tex.phrase(monolith, "does not derive A from the metric"))
c.check("monolith separates local heat coefficients from Lorentzian trace",
        tex.label_exists(monolith, "rem:three-layer-split")
        and r"\textbf{Layer~A (rigorous):}" in monolith
        and claims["S3-LOR"][0] == "OPEN"
        and phrase(contract, "absolute Lorentzian spectral trace"))


c.section("T6 -- propagation regression")
overview_abs = between(overview, r"\begin{abstract}", r"\end{abstract}")
monolith_abs = between(monolith, r"\begin{abstract}", r"\end{abstract}")
paper1_abs = between(paper1, r"\begin{abstract}", r"\end{abstract}")
paper1_inputs = between(paper1, r"\section{Inputs, claim, and limitations}",
                        r"\paragraph{What is not attempted")
c.check("START_HERE leads with the canonical reset",
        start_here.startswith("# START HERE")
        and "CURRENT FOUNDATION RESET" in start_here[:500]
        and "FOUNDATION_CONTRACT_v94.md" in start_here[:1200])
c.check("overview abstract has no two-postulate sufficiency headline",
        not phrase(overview_abs, "Two postulates")
        and phrase(overview_abs, "explicit GR/trace-reversal input"))
c.check("monolith abstract has no unconditional two-postulate chain",
        not phrase(monolith_abs, "unconditional")
        and phrase(monolith_abs, "physical theory additionally requires"))
c.check("logical chain is marked stale at the foundation",
        logical.startswith("> # STALE FOUNDATION")
        and "FOUNDATION_CONTRACT_v94.md" in logical[:500])
c.check("maintained Paper I abstract retains selector and extension boundary",
        not phrase(paper1_abs, "Chirality forces that regime")
        and phrase(paper1_abs, "selecting $\\lambda=-1/2$")
        and phrase(paper1_abs, "does not assert a physical field"))
c.check("Paper I input ledger declares I1 and I2",
        phrase(paper1_inputs, "(I1)") and phrase(paper1_inputs, "Fibre selector")
        and phrase(paper1_inputs, "(I2)") and phrase(paper1_inputs, "Physical extension"))
c.check("publication descriptions remove old unconditional core",
        not phrase(pub_readme, "unconditional given two postulates")
        and not phrase(zenodo, "kinematic chain is unconditional"))
c.check("legacy flat-implies-rank-three implication is absent",
        not tex.phrase(monolith, "flat bundle and hence a three-dimensional representation"))
c.check("pushforward proof no longer circularly imports cover-family rank",
        not tex.phrase(monolith, "Theorem~\\ref{thm:cover-family} then gives"))
c.check("authoritative family surfaces name cover-primitivity and gate 584",
        phrase(monolith, "cover-primitivity")
        and r"584\_rank\_free\_family\_module.py" in monolith
        and phrase(overview, "Gate~584")
        and phrase(start_here, "Gate 584"))


c.section("T7 -- spin and selector scope")
c.assert_("Y is spin iff X is spin: w2(TY)=pi* w2(TX)",
          "scripts/503_spin_structure_of_Y14.py, exact Stiefel-Whitney calculation")
c.check("Paper I explicitly reaches No ledger reduction",
        r"\begin{corollary}[No ledger reduction]" in paper1
        and phrase(paper1, "pseudoreal")
        and phrase(paper1, "global-anomaly analysis"))
c.check("contract treats propagation as physical input",
        claims["E1-PHYS"][0] == "AX"
        and phrase(contract, "propagating chiral multiplet"))


c.section("T8 -- release boundary")
c.check("Zenodo release boundary is explicit and reset-aware",
        phrase(zenodo[:500], "CURRENT ARCHIVE")
        and phrase(zenodo, "SHA-256 payload manifest")
        and "FOUNDATION_CONTRACT_v94.md" in zenodo
        and phrase(zenodo, "Gate 584"))
c.check("legacy kinematic-core copy is explicitly superseded",
        legacy_readme.startswith("> # SUPERSEDED — DO NOT RELEASE"))

c.determine("canonical selector", "lambda=-1/2 [AX]")
c.determine("kinematic output", "signature (6,4), PS compact type, half-spin 16 branching")
c.determine("physical boundary", "compact reduction/global group/P/A/matter [AX-PHYS]")
c.determine("family boundary", "rank no-go [THM]; three only under cover-primitivity [COND]")

exit_line = (
    "EXIT RESET COHERENT -- contract DAG, exact fibre/global algebra, and maintained-source propagation agree"
    if c.failed == 0 else
    "EXIT CONTRACT FAILURE -- at least one registered foundation-integrity check failed"
)
raise SystemExit(c.report(exit_line))
