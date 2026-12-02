#!/usr/bin/env python3
"""Gate 598 -- propagate and release-check Gates 595--597.

Registered in FRONTIER_MECHANISM_PROPAGATION_GATE_v94.md before this file was
written or executed.  The pre-execution topology correction recorded there is
part of this certificate's scope.  This gate checks maintained semantics and
release currentness; it does not recompute Gates 595--597.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
import re
import sys
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


def sem(value: str) -> str:
    value = re.sub(r"(?m)^\s*>\s?", "", value)
    value = re.sub(
        r"\\(?:emph|textbf|textit|texttt|textsf)\{([^{}]*)\}", r"\1", value
    )
    return norm(value).casefold()


def has(body: str, phrase: str) -> bool:
    return sem(phrase) in sem(body)


def has_all(body: str, *phrases: str) -> bool:
    return all(has(body, phrase) for phrase in phrases)


def row(body: str, claim_id: str) -> str:
    prefix = f"| `{claim_id}` |"
    return next((line for line in body.splitlines() if line.startswith(prefix)), "")


def ledger_row(body: str, number: int) -> str:
    prefix = f"| {number} |"
    return next((line for line in body.splitlines() if line.startswith(prefix)), "")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


c = Cert(
    "598",
    "frontier mechanism propagation and release boundary",
    scope=("Maintained semantics and release state for the interacting-family, "
           "vertical-frame and microlocal Lorentzian audits."),
)

contract = read("FOUNDATION_CONTRACT_v94.md")
start = read("../record/START_HERE.md")
readme = read("../record/README_working_repository.md")
zenodo = read("ZENODO_DESCRIPTION.md")
pub_zenodo = read("publication/ZENODO_MONOLITH.md")
overview = read("overview/metric_bundle_overview.tex")
overview_readme = read("overview/README.md")
monolith = read("sm_from_lorentzian_metrics_standalone_clean.tex")
logical = read("LOGICAL_CHAIN_v94.md")
ledger = read("ledger/500-599.md")
script_ledger = read("SCRIPT_NUMBER_LEDGER.md")
gate_index = read("GATE_INDEX.md")
builder = read("scripts/489_build_publication_packages.py")
gate596 = read("MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md")

maintained = {
    "contract": contract,
    "START_HERE": start,
    "README": readme,
    "Zenodo": zenodo,
    "publication Zenodo": pub_zenodo,
    "overview": overview,
    "monolith": monolith,
    "logical chain": logical,
}

c.section("P1 -- interacting family commutant")
for claim in ("GEN3-NOAQFT", "GEN3-NOGLOBAL", "GEN3-COV", "GEN3-FAC"):
    c.check(f"contract contains {claim}", bool(row(contract, claim)))
noglobal = row(contract, "GEN3-NOGLOBAL")
c.check("contract gives exact interaction-commutant formula",
        has_all(noglobal, "B_{\\rm int}", "1\\otimes B_{\\rm int}'"))
c.check("generic connected mixing breaks but does not select",
        has_all(noglobal, "generic connected mixing", "for every $m$"))
c.check("permission is distinguished from microscopic production",
        has_all(noglobal, "permitted", "permission is not"))
c.check("full-T* fork remains independent",
        has(noglobal, "K_{\\rm reg}/\\tau")
        and all(bool(row(contract, x)) for x in ("GEN3-COV", "GEN3-FAC")))
c.check("no maintained no-global-implies-one-copy slogan",
        not any(has(body, "no global symmetry, therefore $m=1$")
                or has(body, "no global symmetry therefore m=1")
                for body in maintained.values()))
c.check("monolith reports the m=2 noncommuting witness and hard stop",
        has_all(monolith, "Z=\\operatorname{diag}(1,-1)",
                "X=", "does not select", "m=1"))
c.check("entry surfaces report Gate 595 as a non-selector",
        all(has_all(body, "Gate 595", "does not")
            for body in (start, readme, zenodo)))

c.section("P2 -- corrected vertical-frame topology and relative home")
for claim in ("K4-VFTOPO", "G1-KER", "E1-PHYS", "E4-VFHOME"):
    c.check(f"contract contains {claim}", bool(row(contract, claim)))
vftopo = row(contract, "K4-VFTOPO")
vfhome = row(contract, "E4-VFHOME")
c.check("rank-four symmetric-square Stiefel--Whitney formula retained",
        has_all(vftopo, "w_1(\\operatorname{Sym}^2E)=w_1(E)",
                "w_2(\\operatorname{Sym}^2E)=w_1(E)^2"))
c.check("corrected positive/negative-bundle classes equal w2(TX)",
        has_all(vftopo, "w_2(V_+)=w_2(V_-)=w_2(TX)", "obstruction vanishes"))
c.check("fixed spacetime spin induces compatible product lift",
        has(vftopo, "fixed spacetime spin structure induces a compatible lift")
        and has(vfhome, "induces the extra product-cover lift"))
c.check("Clifford double cover and universal cover are distinguished",
        has_all(row(contract, "G1-KER"), "Clifford double cover",
                "universal cover"))
c.check("embedded compact group is the diagonal quotient",
        has_all(vfhome, "K_\\Delta", "diagonal-quotient sector"))
c.check("leastness is only equality class in registered A1--A7 preorder",
        has_all(vfhome, "[C_{\\rm VF}]=[C_{\\rm PB}(P=P_\\Delta)]",
                "A1--A7", "relative bookkeeping"))
c.check("only q_P carrier credit is awarded",
        has_all(vfhome, "q_P", "arbitrary $A$", "propagating $\\psi$",
                "operator and action remain inputs"))
c.check("Gate 596 itself contains the topology correction",
        has_all(gate596, "w_2(V_+)=w_2(V_-)=w_2(TX)",
                "w_2(TX)=0", "compatible product lift"))
c.check("monolith corrects the embedded maximal compact",
        has_all(monolith, "K_\\Delta", "Clifford double cover",
                "universal cover"))
c.check("overview and entry surfaces retain relative-only scope",
        has_all(overview, "Gate~596", "relative")
        and has_all(start, "Gate 596", "RELATIVE ONLY")
        and has_all(readme, "Gate 596", "bundle carrier"))
c.check("vertical-frame home never generates A or a propagating field",
        not any(has(body, "vertical frame bundle generates the connection")
                or has(body, "vertical frame bundle generates matter")
                for body in maintained.values()))

c.section("P3 -- restricted direct Lorentzian density")
for claim in ("S1-SA", "S2-LOCAL", "S3-LOR", "S4-MICRO", "S5-BVOPEN"):
    c.check(f"contract contains {claim}", bool(row(contract, claim)))
micro = row(contract, "S4-MICRO")
bvopen = row(contract, "S5-BVOPEN")
c.check("published scalar theorem is local/on-diagonal and background-restricted",
        has_all(micro, "on-diagonal trace density", "non-trapping",
                "complete ultrastatic", "restricted Schwartz"))
c.check("restricted result is not a global trace or theorem on Y",
        has_all(micro, "not a global trace", "not", "result on $Y$"))
c.check("Dirac-square result is identified as preprint and a2 not a4F2",
        "preprint" in micro and "a_2/u_1" in micro and "u_2" in micro
        and "Gate 599" in row(contract, "S6-A4FORMAL")
        and "formal Wick/local" in row(contract, "S6-A4FORMAL")
        and "not a directly Lorentzian" in row(contract, "S6-A4FORMAL"))
c.check("full BV/BRST supertrace remains open",
        has_all(bvopen, "BV/BRST", "remain open"))
c.check("S3-LOR remains OPEN",
        "| `[OPEN]` |" in row(contract, "S3-LOR"))
c.check("monolith states published/preprint/open hierarchy",
        has_all(monolith, "published scalar", "preprint",
                "BV/BRST", "global trace", "a_4"))
c.check("overview states local density rather than global trace",
        has_all(overview, "on-diagonal", "not a global trace", "Gate~597"))
c.check("entry surfaces report the restricted result and remaining open legs",
        all(has_all(body, "Gate 597", "global trace")
            and (has(body, "BV/BRST") or has(body, "BV supertrace"))
            for body in (start, readme, zenodo)))
c.check("no maintained base result is promoted to full Y",
        not any(has(body, "Gate 597 proves the spectral action on $Y$")
                or has(body, "Gate 597 proves the full Lorentzian spectral action")
                for body in maintained.values()))

c.section("P4 -- ledgers, generated index and builder surface")
for number in (595, 596, 597, 598):
    c.check(f"detailed ledger contains script {number}",
            bool(ledger_row(ledger, number)))
c.check("script-number ledger reflects four new entries",
        "| 500-599 | 80 |" in script_ledger
        and "**314 entries total.**" in script_ledger)
c.check("generated gate index contains Gates 595--598",
        all(re.search(rf"(?m)^\|\s*{number}\s*\|", gate_index)
            for number in (595, 596, 597, 598)))
c.check("builder template retains the Gates 595--598 frontier in the current range",
        has(builder, "Gates 584--605")
        and has_all(builder, "no-global", "vertical", "on-diagonal"))
c.check("builder template retains all three scoped verdicts",
        has_all(builder, "no-global", "vertical", "on-diagonal"))
c.check("overview README points to corrected frontier scope",
        has_all(overview_readme, "Gate 596", "Gate 597"))

c.section("P5 -- release-currentness determination")
zip_path = ROOT / "publication" / "monolith" / "metric_bundle_SM_v94.zip"
release_ok = False
release_detail = "archive absent"
try:
    with zipfile.ZipFile(zip_path) as archive:
        names = set(archive.namelist())
        top = "metric_bundle_SM_v94"
        notes = (
            "FAMILY_COMMUTANT_NO_GLOBAL_SYMMETRY_GATE_v94.md",
            "MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md",
            "RESTRICTED_MICROLOCAL_LORENTZIAN_SPECTRAL_ACTION_GATE_v94.md",
            "FRONTIER_MECHANISM_PROPAGATION_GATE_v94.md",
        )
        scripts = (
            "595_family_commutant_no_global_symmetry.py",
            "596_minimal_physical_extension_classification.py",
            "597_restricted_microlocal_lorentzian_spectral_action.py",
            "598_frontier_mechanism_propagation.py",
        )
        required = ({f"{top}/notes/{name}" for name in notes}
                    | {f"{top}/scripts/{name}" for name in scripts})
        source_name = f"{top}/sm_from_lorentzian_metrics_standalone_clean.tex"
        pdf_name = f"{top}/sm_from_lorentzian_metrics_standalone_clean.pdf"
        manifest_name = f"{top}/PACKAGE_MANIFEST.sha256"
        release_ok = (
            required <= names
            and source_name in names
            and pdf_name in names
            and manifest_name in names
            and hashlib.sha256(archive.read(source_name)).hexdigest()
                == sha256(ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex")
            and hashlib.sha256(archive.read(pdf_name)).hexdigest()
                == sha256(ROOT / "sm_from_lorentzian_metrics_standalone_clean.pdf")
            and sha256(ROOT / "publication" / "monolith"
                       / "sm_from_lorentzian_metrics_standalone_clean.tex")
                == sha256(ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex")
            and sha256(ROOT / "publication" / "monolith"
                       / "sm_from_lorentzian_metrics_standalone_clean.pdf")
                == sha256(ROOT / "sm_from_lorentzian_metrics_standalone_clean.pdf")
        )
        release_detail = (
            f"{len(required & names)}/{len(required)} frontier files; "
            "manifest present; live/archive/publication source+PDF hashes checked"
        )
except (OSError, zipfile.BadZipFile, KeyError) as exc:
    release_detail = f"{type(exc).__name__}: {exc}"
c.determine("current archive contains Gates 595--598 and byte-current monolith",
            release_ok)
c.determine("archive audit detail", release_detail)

if c.failed:
    exit_line = "EXIT CONTRADICTED -- maintained semantics/control surfaces fail"
elif release_ok:
    exit_line = "EXIT PROPAGATED / RELEASE VERIFIED"
else:
    exit_line = "EXIT PROPAGATED / RELEASE REBUILD REQUIRED"
raise SystemExit(c.report(exit_line))
