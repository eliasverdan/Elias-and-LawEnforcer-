#!/usr/bin/env python3
"""Gate 586 -- whole-surface foundation semantics and release audit.

Registered in FOUNDATION_SEMANTIC_PROPAGATION_GATE_v94.md before execution.
Standard library plus gatelib only.  This gate deliberately audits semantic
windows and forbidden legacy conclusions, not mere keyword presence.
"""
from __future__ import annotations

import ast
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


def has(src: str, phrase: str) -> bool:
    return norm(phrase).casefold() in norm(src).casefold()


def semantic_norm(src: str) -> str:
    """Normalise prose across LaTeX wraps and Markdown blockquote lines."""
    return norm(re.sub(r"(?m)^\s*>\s?", "", src)).casefold()


def phrase_hits(src: str, phrases: tuple[str, ...]) -> list[str]:
    """Return the registered semantic regressions still present in *src*."""
    body = semantic_norm(src)
    return [phrase for phrase in phrases if semantic_norm(phrase) in body]


def window(src: str, start: str, end: str, span: int = 12000) -> str:
    i = src.find(start)
    if i < 0:
        return ""
    j = src.find(end, i + len(start))
    if j < 0:
        j = min(len(src), i + span)
    return src[i:j]


def ledger_row(src: str, number: int) -> str:
    prefix = f"| {number} |"
    return next((line for line in src.splitlines() if line.startswith(prefix)), "")


c = Cert(
    "586", "foundation semantic propagation and release repair",
    scope=("Whole maintained surfaces; connection/field, curvature/a2, "
           "topology/family, prediction and archive reproducibility semantics."),
)

contract = read("FOUNDATION_CONTRACT_v94.md")
readme = read("../record/README_working_repository.md")
zenodo = read("ZENODO_DESCRIPTION.md")
start = read("../record/START_HERE.md")
overview = read("overview/metric_bundle_overview.tex")
monolith = read("sm_from_lorentzian_metrics_standalone_clean.tex")
predictions = read("PREDICTIONS_LEDGER_v94.md")
pub_readme = read("publication/README_MONOLITH.md")
pub_zenodo = read("publication/ZENODO_MONOLITH.md")
builder = read("scripts/489_build_publication_packages.py")


c.section("T1 -- canonical public semantics")
public = {
    "README": readme,
    "Zenodo": zenodo,
    "START_HERE": start,
    "overview": overview,
    "publication README": pub_readme,
    "publication Zenodo": pub_zenodo,
}
for name, body in public.items():
    c.check(f"{name} points to the foundation contract",
            "FOUNDATION_CONTRACT_v94.md" in body or
            "FOUNDATION\\_CONTRACT\\_v94.md" in body)
c.check("public entry points name the physical extension",
        all(has(body, "AX-PHYS") or has(body, "E1-PHYS")
            for body in public.values()))
c.check("public entry points name the rank-three dependency",
        all(has(body, "GEN3-COV") or has(body, "cover-primitivity")
            for body in public.values()))
c.check("public entry points retain the open Lorentzian trace",
        all(has(body, "S3-LOR") or has(body, "absolute Lorentzian")
            for body in (readme, zenodo, overview, pub_readme, pub_zenodo)))
legacy_public = (
    "unconditional given two postulates",
    "family label is not a gauged continuous symmetry",
    "hence predicts `r = 0`",
    "no freedom anywhere in the derivation",
    "its matter content is exactly one generation",
)
c.check("whole public surfaces exclude legacy sufficiency headlines",
        not any(has(body, phrase) for body in public.values()
                for phrase in legacy_public))


c.section("T2 -- connection, fields and physical group")
intro = window(monolith, "\\section{Introduction}", "\\section{Geometric")
action_status = window(monolith, "\\label{rem:action-status}",
                       "\\end{remark}")
single_form = window(monolith, "\\label{thm:single-functional-unification}",
                     "\\end{theorem}")
nu_prop = window(monolith, "\\label{prop:nu-propagates}",
                 "\\end{proof}")
step_17_20 = window(monolith, "\\noindent\\textbf{Step 17.}",
                    "\\noindent\\textbf{Step 21.}")
c.check("introduction does not claim spectral action supplies A",
        not has(intro, "provides it") and has(intro, "does not provide"))
c.check("later action-status block does not resolve the connection by heat kernel",
        not has(action_status, "This is resolved by")
        and has(action_status, "not resolved by a heat-kernel expansion"))
c.check("single-functional block treats A as supplied, not read from a2",
        has(single_form, "independent connection supplied by")
        and not has(single_form, "read off from its $a_2$ coefficient"))
c.check("obsolete three-item complete-input claim is absent",
        not has(monolith, "The complete set of inputs is: (i)"))
c.check("nu kinetic proposition proves form, not existence",
        has(nu_prop, "physical-extension input")
        and has(nu_prop, "not the existence of the field or connection"))
c.check("Step 17--20 carries AX-PHYS and no zero-mode assertion",
        has(step_17_20, "AX-PHYS")
        and not has(step_17_20, "untwisted (zero mode)"))
c.check("Wilson table is character-only",
        "\\textbf{Wilson character}" in monolith
        and "\\textbf{Zero mode?}" not in monolith)
c.check("representation occurrence is explicitly not field/multiplicity",
        has(monolith, "Representation occurrence alone supplies no field or multiplicity"))


c.section("T2b -- whole-body connection and quantisation regressions")
connection_substitution_claims = (
    "they require the spectral action's auxiliary structure",
    "the gauge bosons are fluctuations of the spectral-action sector",
    "the spectral action supplies the connection",
    "the spectral action provides the gauge connection",
)
connection_hits = phrase_hits(monolith, connection_substitution_claims)
c.check("whole monolith never substitutes spectral action for AX-PHYS connection",
        not connection_hits
        and has(monolith,
                "independent connection as part of \\texttt{AX-PHYS}")
        and has(monolith,
                "the spectral action then gives conditional dynamics for it"),
        f"legacy hits={connection_hits}")

geometry_determined_quantisation = (
    (r"\item \emph{Measure:} the DeWitt supermetric, uniquely determined "
     r"by Schur's lemma and the positive energy condition"),
    "both fixed by the bundle geometry",
    (r"The O'Neill decomposition accounts for all \emph{bosonic} terms in "
     r"\eqref{eq:full-action} from a single geometric functional"),
    "A fully unified derivation from a single functional---the spectral action",
    (r"The O'Neill decomposition (Appendix~\ref{app:ONeill}) derives the "
     r"bosonic action"),
    r"derives the fermionic action, from the geometry of~$Y^{14}$",
)
quantisation_hits = phrase_hits(monolith, geometry_determined_quantisation)
c.check("whole monolith excludes geometry-determined measure/action claims",
        not quantisation_hits,
        f"legacy hits={quantisation_hits}")
c.check("whole monolith conditions quantum bookkeeping on AX-PHYS/AX-SA",
        has(monolith, r"after \texttt{AX-PHYS} and \texttt{AX-SA}")
        and has(monolith,
                "bookkeeping, not a proof of a common underlying measure")
        and has(monolith,
                "physical bundle/connection/matter data, the contour and measure")
        and has(monolith, "remain declared inputs"))


c.section("T3 -- one curved fibre, a2/a4 and operator scope")
lich = window(monolith, "\\subsection{The Lichnerowicz square}",
              "\\subsection{Summary: two operators")
a2 = window(monolith, "\\subsection{Conditional local spectral-action bookkeeping}",
            "\\subsubsection{Pseudo-Riemannian extension}")
spectrum = window(monolith,
                  "\\subsubsection{Trace-reversal localisation: scalar test",
                  "\\begin{remark}[Topological generation")
c.check("curvature sign is R_F/4=-9",
        "$R_F/4$ & $-36/4=-9$" in lich)
c.check("negative curvature is not advertised as a positive mass bound",
        has(lich, "no positive mass bound in split signature")
        and "KK mass${}^2\\sim M_{\\mathrm{Pl}}^2" not in lich)
c.check("a2 distinguishes scalar +1/6 and Dirac -1/12 weights",
        "a_2^{\\rm scalar}" in a2 and "-1/12" in a2)
c.check("a2 uses supplied connection and R_F=-36 sign",
        has(a2, "supplied submersion connection") and "- 36" in a2)
c.check("total-space a2 is separated from four-dimensional twisted a4",
        has(a2, "four-dimensional twisted Dirac operator")
        and has(a2, "gauge-curvature square occurs in $a_4$"))
c.check("withdrawn gauge/Newton matching is absent from the a2 claim",
        not has(a2, "g_{\\mathrm{PS}}^2 = 1/(2M_{\\mathrm{Pl}}^2)")
        and has(a2, "former $1{:}1$ and $g_{\\rm PS}$ conclusions are withdrawn"))
c.check("curved spinor spectrum is not inferred from scalar rank test",
        has(spectrum, "scalar regular representation")
        and has(spectrum, "physical Krein operator/domain remains open")
        and not has(spectrum, "resolved definitively in the negative")
        and not has(spectrum, "has purely continuous spectrum and no normalisable"))
c.check("false F9 contractibility no-go is withdrawn everywhere active",
        has(monolith, "F^9\\simeq S^3")
        and has(monolith, "\\pi_3(F^9)\\cong\\Z")
        and "diffeomorphic to $\\R^9$ via Iwasawa" not in monolith)


c.section("T4 -- topology, family and prediction statuses")
c.check("overview declares ADE rather than forcing it from ontology",
        has(overview, "D1-ADE") and has(overview, "does not select ADE"))
c.check("overview keeps AX-PHYS and GEN3-COV independently load-bearing",
        has(overview, "Declaring one of them does not remove the others"))
for n, status in ((6, "[NEG]"), (8, "[COND]"), (10, "[OPEN]"),
                  (18, "[COND]"), (22, "[NEG]")):
    c.check(f"prediction row {n} has current status {status}",
            status in ledger_row(predictions, n))
c.check("row 8 retires the false m_bb 0.01-eV falsifier",
        has(ledger_row(predictions, 8), "does not falsify")
        and has(ledger_row(predictions, 8), "not a bound"))
c.check("rows 2 and 10 carry the Gates 579--583 resolved-core frontier",
        has(ledger_row(predictions, 2), "Gates 579--583")
        and has(ledger_row(predictions, 10), "Gates 579--583")
        and has(ledger_row(predictions, 10), "factor two"))
c.check("row 18 requires an explicit baryon-violating completion",
        has(ledger_row(predictions, 18), "Delta B=1")
        and has(ledger_row(predictions, 18), "supplies no proton-decay amplitude"))
c.check("row 22 is a census, not a prediction of r",
        has(ledger_row(predictions, 22), "not a parameter-free prediction")
        and has(ledger_row(predictions, 22), "No physical value of `r` is predicted"))
c.check("historical U label is explicitly retired",
        has(predictions[:1800], "historical label retired by Gate 586"))

r_zero_legacy = (
    "ROW 22 STANDS AS ORIGINALLY WRITTEN: `r = 0`, status U, BOTH branches",
    "The `r = 0` prediction is **not withdrawn**",
    "The **local** branch predicts `r = 0`",
    "`r = 0` and `r = 0.0037` are now both live framework outcomes",
    "**`r = 0.0037`** | **PREDICTED, LiteBIRD-testable**",
)
r_zero_hits = {
    name: phrase_hits(body, r_zero_legacy)
    for name, body in {
        "monolith": monolith,
        "overview": overview,
        "predictions": predictions,
    }.items()
}
r_zero_hits = {name: hits for name, hits in r_zero_hits.items() if hits}
c.check("whole maintained bodies exclude superseded physical r claims",
        not r_zero_hits,
        f"legacy hits={r_zero_hits}")

unscoped_proton_claims = (
    "yields linked predictions for proton decay",
    "proton-decay tension (a longer predicted $\\tau_p$)",
    r"\emph{Falsifiable prediction.} At the forward determinant value",
    "The proton-decay prediction is therefore deliberately",
    "The robust prediction remains that a leptoquark scale",
    "The robust qualitative signal remains the",
)
proton_hits = phrase_hits(monolith, unscoped_proton_claims)
c.check("whole monolith excludes uncompleted proton predictions",
        not proton_hits,
        f"legacy hits={proton_hits}")
c.check("whole monolith gives the canonical Delta-B completion scope",
        has(monolith, "Canonical proton-decay status")
        and has(monolith,
                "every proton lifetime, channel ratio or bound involving $M_X$ is")
        and has(monolith,
                "conditional on a separately specified baryon-violating completion")
        and has(monolith,
                "candidate scale ledger, not the existence of proton decay"))

zero_parameter_rhetoric = (
    "the sole open continuous scale of the construction",
    "the sole open continuous scale",
    r"\emph{(ii)~No free parameters.}",
    r"}_{\text{zero parameters}}",
    "zero adjustable parameters",
    r"with \emph{no free parameters} for the trace direction",
)
zero_parameter_hits = {
    name: phrase_hits(body, zero_parameter_rhetoric)
    for name, body in {
        "monolith": monolith,
        "overview": overview,
        "predictions": predictions,
    }.items()
}
zero_parameter_hits = {
    name: hits for name, hits in zero_parameter_hits.items() if hits
}
c.check("whole maintained bodies exclude framework-wide zero-parameter rhetoric",
        not zero_parameter_hits,
        f"legacy hits={zero_parameter_hits}")
c.check("monolith positively limits parameter-count claims",
        has(monolith, "not a zero-parameter theorem of the foundation")
        and has(monolith, "not a zero-parameter prediction table")
        and has(monolith,
                "do not define a parameter-free quantum formulation"))

c.check("overview scopes hypercharge to a supplied physical extension",
        has(overview, "Once (PG) and the standard Pati--Salam embedding are supplied")
        and has(overview,
                "This identity does not select the global group, bundle or connection")
        and has(overview, "it does not create propagating gauge fields"))
c.check("overview gives only completion-conditional proton scope",
        has(overview,
                "No proton-decay channel follows from Pati--Salam gauge exchange alone")
        and has(overview,
                "conditional on a separately specified $\\Delta B=1$ completion")
        and not has(overview, r"\tau_p")
        and not has(overview, "proton lifetime"))


c.section("T5 -- release and reproducibility boundary")
ast_ok = True
try:
    ast.parse(builder)
except SyntaxError:
    ast_ok = False
c.check("package builder parses", ast_ok)
c.check("builder packages the repository CC BY licence",
        'license_src = ROOT / "LICENSE"' in builder
        and "Apache-2.0" not in builder)
c.check("builder includes numerical sidecar suffixes",
        all(s in builder for s in ('".npy"', '".npz"')))
data_dirs = (
    "family_admission_data", "invariant_potential_data",
    "k3_period_comparison_data", "k3_period_lift_data",
    "k3_realization_data", "model_family_seed_data",
    "physical_family_matching_data", "quotient_adjudication_data",
    "regulator_family_data",
)
c.check("builder includes every maintained numerical data root",
        all(d in builder and (ROOT / d).is_dir() for d in data_dirs))
c.check("builder emits environment metadata and SHA-256 manifest",
        "VERIFICATION_ENVIRONMENT.json" in builder
        and "PACKAGE_MANIFEST.sha256" in builder
        and "manifest_ok" in builder)
c.check("generated README cannot restore old foundation semantics",
        "unconditional given two postulates" not in builder
        and "hence predicts `r = 0`" not in builder
        and "CC BY 4.0" in builder)
c.check("publication docs distinguish standalone LaTeX from script suite",
        has(pub_readme, "verification suite is not")
        and has(pub_zenodo, "heterogeneous verification suite"))
# Post-build extension (2026-08-14): once the registered stale state was
# cleared, verify the resulting archive rather than preserving a false banner.
archive_path = ROOT / "publication" / "monolith" / "metric_bundle_SM_v94.zip"
series_path = (ROOT / "publication" / "spectral_series" /
               "y14_standalone_spectral_algebra_series.zip")
archive_ok = False
archive_detail = "archive missing"
try:
    top = "metric_bundle_SM_v94"
    manifest_name = f"{top}/PACKAGE_MANIFEST.sha256"
    with zipfile.ZipFile(archive_path) as archive:
        rows = archive.read(manifest_name).decode("utf-8").splitlines()
        payload_ok = True
        current = True
        for row in rows:
            digest, arc = row.split("  ", 1)
            payload_ok &= hashlib.sha256(archive.read(arc)).hexdigest() == digest
            rel = arc.removeprefix(f"{top}/")
            if rel == "VERIFICATION_ENVIRONMENT.json":
                continue
            if rel == "LICENSE":
                source = ROOT / "LICENSE"
            elif rel == "../record/README_working_repository.md":
                source = ROOT / "publication" / "README_MONOLITH.md"
            elif rel.startswith("notes/ledger/"):
                source = ROOT / "ledger" / rel.removeprefix("notes/ledger/")
            elif rel.startswith("notes/"):
                source = ROOT / rel.removeprefix("notes/")
            else:
                source = ROOT / rel
            current &= (source.is_file()
                        and hashlib.sha256(source.read_bytes()).hexdigest()
                        == digest)
        mono_crc = archive.testzip() is None
    with zipfile.ZipFile(series_path) as archive:
        series_crc = archive.testzip() is None
    archive_ok = payload_ok and current and mono_crc and series_crc
    archive_detail = (
        f"payloads={len(rows)}; current={current}; "
        f"mono_crc={mono_crc}; series_crc={series_crc}"
    )
except (FileNotFoundError, KeyError, OSError, ValueError, zipfile.BadZipFile) as exc:
    archive_detail = f"{type(exc).__name__}: {exc}"

c.check("rebuilt archives are current and their payload manifest verifies",
        archive_ok
        and (has(pub_readme, "rebuilt and verified 2026-08-14")
             or has(pub_readme, "rebuilt and verified 2026-08-15"))
        and (has(pub_zenodo, "CURRENT ARCHIVE")
             or has(pub_zenodo, "PUBLIC ARCHIVE CURRENT"))
        and (has(zenodo, "ARCHIVE CURRENT")
             or has(zenodo, "CURRENT ARCHIVE")
             or has(zenodo, "PUBLIC ARCHIVE CURRENT"))
        and (has(readme, "current archives were rebuilt after Gate 594")
             or has(readme, "current archives were rebuilt after Gate 598")
             or has(readme, "current archives were rebuilt through Gate 605"))
        and (has(start, "Release rebuilt through Gate 594")
             or has(start, "Release rebuilt through Gate 598")
             or (has(start, "PUBLIC ARCHIVE CURRENT")
                 and has(start, "Gate 605"))),
        archive_detail)

longtable_begins = monolith.count(r"\begin{longtable}")
longtable_ends = monolith.count(r"\end{longtable}")
longtable_loaded = bool(re.search(
    r"\\usepackage(?:\[[^\]]*\])?\{[^}]*\blongtable\b[^}]*\}",
    monolith,
))
c.check("monolith loads and retains balanced longtable environments",
        longtable_loaded and longtable_begins >= 1
        and longtable_begins == longtable_ends,
        (f"loaded={longtable_loaded}; begins={longtable_begins}; "
         f"ends={longtable_ends}"))

required_sidecars = {
    "_423_Ccan_heavy.npy", "_423_orphan_mask.npy",
    "_448_stable_point.npz", "_451_shells.npz",
    "_564_ensemble.npz", "_582_envelope.npz", "_582_overlaps.npz",
    "_583_eta_scan.npz",
}
missing_sidecars = sorted(name for name in required_sidecars
                          if not (HERE / name).is_file())
c.check("required numerical sidecars consumed by maintained scripts exist",
        not missing_sidecars and all(s in builder for s in ('".npy"', '".npz"')),
        f"{len(required_sidecars)} required; missing={missing_sidecars}")


c.section("T6 -- successor frontier is not overstated")
successors = {
    587: "CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md",
    588: "HKT_LAMBDA_SELECTOR_GATE_v94.md",
    589: "APS_BERRY_CURVATURE_SPAN_GATE_v94.md",
    590: "FINITE_TRIPLE_WEIGHT_VACUUM_GATE_v94.md",
}
c.check("Gates 587--590 exist and were not absorbed into Gate 586",
        all((ROOT / name).is_file() for name in successors.values()))
c.determine("successor frontier",
            "587 physical Krein OPEN; 588 HKT bridge axiomatic; "
            "589 PS Berry span rank 0; 590 no positive trace-weight rescue")

verdict = (
    "SEMANTIC PROPAGATION COMPLETE / RELEASE VERIFIED"
    if c.failed == 0 else
    "RESET CONTRADICTED -- SEE NAMED WHOLE-BODY/RELEASE FAILURES"
)
raise SystemExit(c.report(verdict))
